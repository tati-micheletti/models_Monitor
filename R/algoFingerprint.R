#' Fingerprint of one fitted ensemble member (GLM / GAM / RF / NN) -- added 2026-12-09 for run v6
#'
#' WHY. `algoScaleRun()` used to reuse a model file whenever it existed ("model exists -- reused"), without asking what the model was made from. A model
#' copied from an older run, or left over from before a change of the fitting code (for example the GAM's collinearity pruning), was kept silently, and
#' the block-CV files, maps and ensemble made from it with it.
#'
#' WHAT. The fingerprint is a hash of everything the fit depends on: species, scale, algorithm, the training table (response, spatial fold and the
#' predictors), the predictor set, whether the GAM is pruned at this scale (`BIRDMONITOR_GAM_PRUNE_SCALES`), and the code of the fitting functions (their
#' normalised source, so comments and spacing do not count). It is stored INSIDE the model (`fit$fingerprint`), so it travels with the file when a scale is
#' copied from one run to another: a copy is reused only if the second run would have fitted the same model, otherwise it is refitted (or the job stops, see below).
#'
#' RULES (used by `algoScaleRun()`):
#'   fingerprint equal                                  -> model reused
#'   different, or none (a model from before v6)        -> refitted; its block-CV files (perf, cvpred, oofhab) are deleted and remade; the maps are remade
#'                                                         because the new model is newer than they are
#'   `BIRDMONITOR_STALE_MODEL=stop`                     -> the job stops instead of refitting (use it when a scale was copied and must not be refitted)
#'   `BIRDMONITOR_ALLOW_UNSTAMPED=1`                    -> a model WITHOUT a fingerprint is reused with a warning (to resume a run made before v6)
#'
#' NOT COVERED: the bootstrap replicates (uncFit.R) and the ensemble maps keep their own checks; they are made from the models of the same run.
algoFingerprintFunctions <- c("algoFit", "algoRefit", "algoGamCapped", "algoFitGLM", "algoFitGAM", "algoFitRF", "algoFitNN",
                              "gamPrunedPredictors", "select07BlockcvGam", "computeUnivarCVGam")

algoFitFingerprint <- function(sp, scale, algo, tbl, predSel, response = "occurrence") {
  pruned <- algo == "gam" && scale %in% gamPruneScales()
  code <- vapply(intersect(algoFingerprintFunctions, ls(envir = environment(algoFitFingerprint), all.names = TRUE)), function(f)
    paste(deparse(get(f, mode = "function", envir = environment(algoFitFingerprint)), control = c("keepNA", "keepInteger")), collapse = "\n"), character(1))
  tbl <- tbl[, intersect(c(response, "foldID", predSel), names(tbl)), drop = FALSE]
  digest::digest(list(sp = sp, scale = scale, algo = algo, pruned = pruned, predSel = predSel, tbl = tbl, code = code), algo = "xxhash64")
}

#' Decide about an existing model file. Returns the model (fit) if it can be reused, else NULL (the stale files are deleted).
algoReuseOrDiscard <- function(fMod, staleFiles, fp, tag) {
  if (!file.exists(fMod)) return(NULL)
  fit <- readRDS(fMod)
  old <- fit$fingerprint
  if (identical(old, fp)) { message(tag, ": model exists, fingerprint equal -- reused"); return(fit) }
  if (is.null(old) && identical(Sys.getenv("BIRDMONITOR_ALLOW_UNSTAMPED"), "1")) {
    warning(tag, ": model has no fingerprint (made before v6) -- reused because BIRDMONITOR_ALLOW_UNSTAMPED=1"); return(fit)
  }
  why <- if (is.null(old)) "the model has no fingerprint (made before v6 or by other code)" else "the fingerprint differs (other training data, predictors, pruning setting or fitting code)"
  if (identical(Sys.getenv("BIRDMONITOR_STALE_MODEL"), "stop")) stop(tag, ": ", why, " and BIRDMONITOR_STALE_MODEL=stop -- not refitting: ", fMod)
  message(tag, ": ", why, " -- the model is refitted, its block-CV files are remade")
  unlink(c(fMod, staleFiles))
  NULL
}
