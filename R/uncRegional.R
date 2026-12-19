# Regional index (10 km default; 1 / 5 km on request) with uncertainty: per-replicate CELL MEANS of the 200 m predictions.
#
# This module only produces the sufficient statistics: for every species, grid size, year and replicate, the mean probability of
# occurrence of the 200 m pixels inside each coarse cell. The pixels are masked with the German national outline (GADM level 0, the
# same source and the same rule as the baseline regional index, `aggregateSpeciesToGrid()`) BEFORE they are averaged, so a border cell
# holds German pixels only. The index (100 x cell mean / baseline cell mean, geometric mean over species) and the percentile intervals
# are computed by runIndex_Monitor::computeRegionalIndexUncertainty(), as for the national indices. No smoothing here or there:
# smoothing is applied only to the final raw result.
#
# Steps (tools/runUncertaintyTask.R): `regionband` (species x band: partial sums per coarse cell) -> `regionassemble` (species:
# add the bands up -> `regional_means_<km>km.rds`) -> `regionindex` (once: runIndex_Monitor).

#' lon/lat (degrees, GRS80/WGS84) -> ETRS89-LAEA Europe (EPSG:3035) easting/northing (m), closed form (Snyder 1987; EPSG Guidance Note 7-2)
#'
#' A copy of dataPrep_Monitor's `lonLatToLAEA()` so this module does not depend on another one. Pure R, NO GDAL/PROJ: on EVE the
#' EPSG:3035 axis order of terra/sf transformations depends on which geo library initialised first and came out SWAPPED in some
#' sessions (DECISIONS.md 2026-10-05; again 2026-10-08 in a plain terra job, where the German outline got x and y exchanged and
#' `crop()` stopped with "extents do not overlap"). This formula cannot flip.
uncLonLatToLAEA <- function(lon, lat) {
  a <- 6378137; f <- 1 / 298.257222101; e2 <- 2 * f - f^2; e <- sqrt(e2)
  qf <- function(phi) { s <- sin(phi); (1 - e2) * (s / (1 - e2 * s^2) - (1 / (2 * e)) * log((1 - e * s) / (1 + e * s))) }
  phi <- lat * pi / 180; lam <- lon * pi / 180; phi0 <- 52 * pi / 180; lam0 <- 10 * pi / 180
  q <- qf(phi); qp <- qf(pi / 2); q0 <- qf(phi0)
  Rq <- a * sqrt(qp / 2); beta <- asin(q / qp); beta0 <- asin(q0 / qp)
  m1 <- cos(phi0) / sqrt(1 - e2 * sin(phi0)^2); D <- a * m1 / (Rq * cos(beta0))
  B <- Rq * sqrt(2 / (1 + sin(beta0) * sin(beta) + cos(beta0) * cos(beta) * cos(lam - lam0)))
  cbind(x = 4321000 + B * D * cos(beta) * sin(lam - lam0),
        y = 3210000 + (B / D) * (cos(beta0) * sin(beta) - sin(beta0) * cos(beta) * cos(lam - lam0)))
}

#' The study area (reporting area) in EPSG:3035 (DECISIONS.md 2026-10-21): the spec in `options("birdMonitor.studyAreaSpec")` (set by tools/sharedConfig.R from `sharedStudyArea`,
#' i.e. Germany unless changed) or the one given, built by `buildStudyArea()` (studyArea.R, identical in every module) from the lon/lat vertices with the closed-form `uncLonLatToLAEA()`
#' (never through a GDAL/PROJ transformation, see above) and labelled with the CRS of the predictions. The name is historical (it was the German outline).
#' @param gadmDir folder of the geodata cache (inputs/predictors/raw/gadm); @param crs CRS of the rasters it will be used with; @param spec study-area spec or NULL.
uncOutlineLAEA <- function(gadmDir, crs, spec = getOption("birdMonitor.studyAreaSpec")) {
  if (is.null(spec)) spec <- list(label = "Germany", countries = "DEU", regions = NULL, shapefile = NULL)      # the default of the pipeline when no spec has been set
  buildStudyArea(spec, gadmDir, crs)
}

#' Cells of `template` that belong to the reported area (v7, 2026-12-19): at least `minCover` of the cell lies inside the outline (area-weighted, `rasterize(cover = TRUE)`); 1 there, NA elsewhere.
#' v6 and older: every cell the outline touched (`touches = TRUE`), which kept cells with a few metres of land (and, with the GADM outline, 6,627 cells with less than a quarter inside).
#' @param outline SpatVector. @param template SpatRaster. @param minCover Numeric 0..1 (`sharedMinCoverShare`, option birdMonitor.minCoverShare; default 0.25).
uncInsideMask <- function(outline, template, minCover = getOption("birdMonitor.minCoverShare", 0.25)) {
  cv <- terra::rasterize(outline, terra::rast(template[[1]]), cover = TRUE, background = 0)
  terra::ifel(cv >= minCover - 1e-9, 1, NA)
}

#' Study-area outline for the regional step, in the CRS `crs` of the predictions (inputs/predictors/raw/gadm cache)
uncGermanyBoundary <- function(cfg, crs) uncOutlineLAEA(file.path(cfg$inputRoot, "predictors", "raw", "gadm"), crs)

#' Coarse grid of one cell size: the 200 m window cropped to the outline, then aggregated by the same factor as the baseline
#' (`aggregateSpeciesToGrid()`: crop to the boundary, `aggregate(fact = round(cellSizeM / res))`), so the cells are the same.
uncRegionalGrid <- function(win, bProj, cellSizeM) {
  fact <- max(1L, as.integer(round(cellSizeM / terra::res(win)[1])))
  list(template = terra::aggregate(terra::crop(win, bProj), fact = fact), fact = fact)
}

#' Is a regional band piece (`band<kk>.rds`) finished for ALL requested years? FALSE if the file is missing, unreadable, or lacks a requested year (2026-11-26).
uncRegionalPieceComplete <- function(file, years, sizesM = NULL) {
  if (!file.exists(file)) return(FALSE)
  x <- tryCatch(readRDS(file), error = function(e) NULL)
  # 2026-11-26: `sizesM` (grid sizes in metres, optional) also has to be in the piece, so a grid size added later (1 and 5 km) is not mistaken for "cached".
  !is.null(x) && all(years %in% x$years) && (is.null(sizesM) || all(as.character(sizesM) %in% names(x$bySize)))
}

#' Partial sums for one species and one band: for every year, per coarse cell and replicate, the sum of the predictions of the German
#' pixels of this band and their number. Written per run label under `regional/<label>/band<kk>.rds`; finished files are skipped.
#'
#' @param win window template (`uncBands(cfg, sp)$window`); @param bProj outline in the CRS of `win`.
uncRegionalBand <- function(cfg, sp, band, win, bProj, cellSizesM) {
  labs <- uncRunLabels(cfg, sp)
  if (!length(labs)) { message(sp, ": no replicate predictions found -- nothing to do"); return(invisible(NULL)) }
  outOf <- function(lab) file.path(uncSpDir(cfg, sp, "regional", lab), sprintf("band%02d.rds", band$k))
  # 2026-11-26: a finished piece is skipped only if it already holds EVERY requested year. Before, "the file exists" was enough, so a year added to a finished run (2026) never reached the regional index.
  todo <- labs[!vapply(labs, function(l) uncRegionalPieceComplete(outOf(l), cfg$outYears, cellSizesM), logical(1))]
  if (!length(todo)) return(invisible("cached"))

  # 2026-11-26: a piece that holds all years but lacks some requested grid sizes (1 and 5 km added later) only gets the MISSING sizes computed and added; the sizes
  # already in it (the verified 10 km grid) are kept as they are. A piece that lacks years is recomputed for the requested sizes plus the sizes it already had.
  old <- list(); sizesNow <- list()
  for (lab in todo) {
    o <- if (file.exists(outOf(lab))) tryCatch(readRDS(outOf(lab)), error = function(e) NULL) else NULL
    have <- if (is.null(o)) character() else names(o$bySize)
    canMerge <- !is.null(o) && all(cfg$outYears %in% o$years)
    old[[lab]] <- if (canMerge) o else NULL
    sizesNow[[lab]] <- if (canMerge) setdiff(as.character(cellSizesM), have) else union(as.character(cellSizesM), have)
    rm(o)
  }
  allSizes <- unique(unlist(sizesNow, use.names = FALSE))

  tmpl <- band$template
  ger <- uncInsideMask(bProj, tmpl)                                      # v7: cells with at least 25% inside the outline (sharedMinCoverShare); v6: touches = TRUE
  gerIdx <- which(!is.na(terra::values(ger)[, 1])); rm(ger)
  lookup <- list(); nGer <- list()
  for (cs in as.numeric(allSizes)) {
    g <- uncRegionalGrid(win, bProj, cs)
    cg <- rep(NA_integer_, terra::ncell(tmpl))
    if (length(gerIdx)) cg[gerIdx] <- as.integer(terra::cellFromXY(g$template, terra::xyFromCell(tmpl, gerIdx)))
    lookup[[as.character(cs)]] <- cg
    nGer[[as.character(cs)]] <- tabulate(cg[!is.na(cg)], nbins = terra::ncell(g$template))
  }
  for (lab in todo) {
    csNow <- as.numeric(sizesNow[[lab]])
    perSize <- lapply(csNow, function(cs) list(nGerman = nGer[[as.character(cs)]], perYear = list()))
    names(perSize) <- as.character(csNow)
    ids <- NULL; yearsDone <- integer(0)
    for (yr in cfg$outYears) {
      f <- file.path(uncSpDir(cfg, sp, "pred", lab), sprintf("%d_band%02d.rds", yr, band$k))
      if (!file.exists(f)) next
      p <- uncReadInt16(f); ids <- p$ids; yearsDone <- c(yearsDone, yr)
      for (cs in csNow) {
        cg <- lookup[[as.character(cs)]][p$idx]; keep <- !is.na(cg)
        if (!any(keep)) next
        P <- p$P[keep, , drop = FALSE]; ok <- !is.na(P); P[!ok] <- 0
        S <- rowsum(P, cg[keep], reorder = TRUE); N <- rowsum(ok * 1, cg[keep], reorder = TRUE)
        perSize[[as.character(cs)]]$perYear[[as.character(yr)]] <- list(cells = as.integer(rownames(S)), S = S, N = N)
      }
      rm(p)
    }
    bySize <- if (!is.null(old[[lab]])) c(old[[lab]]$bySize, perSize) else perSize
    uncSaveRDS(list(species = sp, band = band$k, label = lab, ids = ids, years = yearsDone, bySize = bySize), outOf(lab))
    message(sp, " band ", band$k, " (", lab, "): regional partial sums for ", length(yearsDone), " years, ",
            length(csNow), " grids computed (", length(bySize), " in the piece), ", length(gerIdx), " German pixels")
  }
  invisible("done")
}

#' Add the band pieces up per species: `regional/regional_means_<km>km.rds` with the mean probability per coarse cell, year and replicate
#' (array cells x years x replicates, NA where a cell has no data), the German pixel count per cell and the grid geometry.
uncRegionalAssemble <- function(cfg, sp, win, bProj, cellSizesM) {
  labs <- uncRunLabels(cfg, sp); years <- cfg$outYears
  if (!length(labs)) { message(sp, ": no replicate predictions found"); return(invisible(NULL)) }
  natRows <- list()                                   # German national area means (all German pixels), from the first default grid's sums
  natSizeM <- if (10000 %in% cellSizesM) 10000 else -1
  for (cs in cellSizesM) {
    km <- cs / 1000; g <- uncRegionalGrid(win, bProj, cs); nc <- terra::ncell(g$template)
    pieces <- list(); idsAll <- integer(0); nGerAll <- NULL
    for (lab in labs) {
      fs <- file.path(uncSpDir(cfg, sp, "regional", lab), sprintf("band%02d.rds", seq_len(cfg$nBands)))
      if (!all(file.exists(fs))) { warning(sp, " ", lab, ": ", sum(!file.exists(fs)), " regional band pieces missing -- run skipped", call. = FALSE); next }
      parts <- lapply(fs, readRDS)
      ids <- parts[[1]]$ids
      S <- array(0, c(nc, length(years), length(ids))); N <- S; nGer <- numeric(nc)
      for (pt in parts) {
        b <- pt$bySize[[as.character(cs)]]; nGer <- nGer + b$nGerman
        for (yi in seq_along(years)) {
          e <- b$perYear[[as.character(years[yi])]]
          if (is.null(e)) next
          S[e$cells, yi, ] <- S[e$cells, yi, ] + e$S; N[e$cells, yi, ] <- N[e$cells, yi, ] + e$N
        }
      }
      # 2026-11-26: the national means are taken from the 10 km grid (the default), so a 1/5 km-only run does not rewrite them (same numbers up to
      # floating-point summation order, which would break the byte-for-byte comparison with the verified files); with no default grid in the run they are left as they are.
      if (cs == natSizeM) {                                       # national mean over the German pixels = sum of the cell sums / number of pixels
        Sy <- apply(S, c(2, 3), sum); Ny <- apply(N, c(2, 3), sum)
        nr <- data.frame(species = sp, replicate = rep(ids, each = length(years)), year = rep(years, times = length(ids)),
                         areaMean = as.vector(Sy / Ny), nCells = as.vector(Ny))
        natRows[[lab]] <- nr[nr$nCells > 0, ]
      }
      m <- S / N; m[N == 0] <- NA_real_
      pieces[[lab]] <- m; idsAll <- c(idsAll, ids); if (is.null(nGerAll)) nGerAll <- nGer
    }
    if (!length(pieces)) next
    mean3 <- array(unlist(pieces, use.names = FALSE), c(nc, length(years), length(idsAll)))
    keep <- which(nGerAll > 0)
    out <- list(species = sp, cellSizeM = cs, fact = g$fact, years = years, ids = idsAll, cells = keep,
                nGerman = nGerAll[keep], mean = mean3[keep, , , drop = FALSE],
                grid = list(nrow = terra::nrow(g$template), ncol = terra::ncol(g$template), ext = as.vector(terra::ext(g$template)),
                            crs = terra::crs(g$template)))
    f <- file.path(uncSpDir(cfg, sp, "regional"), sprintf("regional_means_%dkm.rds", km))
    uncSaveRDS(out, f)
    message(sp, ": ", km, " km grid: ", length(keep), " cells x ", length(years), " years x ", length(idsAll), " replicates -> ", basename(f))
  }
  if (length(natRows)) {
    nat <- do.call(rbind, natRows)
    utils::write.csv(nat, file.path(uncSpDir(cfg, sp), "area_mean_replicates_germany.csv"), row.names = FALSE)
    message(sp, ": German-only area means of ", length(unique(nat$replicate)), " replicates x ", length(unique(nat$year)), " years -> area_mean_replicates_germany.csv")
  }
  invisible(TRUE)
}

#' Germany-only COPIES of the finished uncertainty maps of one species (`maps/` -> `maps_germany/`) or of the community maps
#' (`community/` -> `community_germany/`, `sp = NULL`): same files, pixels outside the German outline set to NA. The originals stay.
#' TEMPORARY (DECISIONS.md 2026-10-08): the proper fix is to cut all inputs to the study area at the source.
uncMaskMaps <- function(cfg, sp = NULL, outline = NULL) {
  src <- if (is.null(sp)) file.path(uncRoot(cfg), paste0("community", cfg$groupSuffix)) else uncSpDir(cfg, sp, "maps")                      # cfg$groupSuffix: species group ("" = "all", as always)
  dst <- if (is.null(sp)) file.path(uncRoot(cfg), paste0("community", cfg$groupSuffix, "_germany")) else file.path(uncSpDir(cfg, sp), "maps_germany")
  fs <- list.files(src, pattern = "[.]tif$", full.names = TRUE)
  if (!length(fs)) { message("No maps to mask in ", src); return(invisible(NULL)) }
  dir.create(dst, recursive = TRUE, showWarnings = FALSE)
  r1 <- terra::rast(fs[1])
  if (is.null(outline)) outline <- uncGermanyBoundary(cfg, terra::crs(r1))
  mk <- uncInsideMask(outline, r1[[1]])                                  # v7: cover rule (v6: touches = TRUE)
  for (f in fs) {
    out <- file.path(dst, basename(f))
    if (file.exists(out) && file.mtime(out) >= file.mtime(f)) next      # 2026-11-26: a copy older than its source is stale (trend/change maps have no year in their name) and is made again
    r <- terra::rast(f); m <- if (isTRUE(terra::compareGeom(r, mk, stopOnError = FALSE))) mk else uncInsideMask(outline, r[[1]])
    part <- sub("[.]tif$", ".part.tif", out)
    terra::writeRaster(terra::mask(r, m), part, overwrite = TRUE, datatype = "FLT4S", gdal = c("COMPRESS=DEFLATE", "PREDICTOR=3"))
    file.rename(part, out)
  }
  message("Germany-only maps: ", length(fs), " files -> ", dst)
  invisible(dst)
}
