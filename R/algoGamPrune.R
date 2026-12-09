#' Collinearity pruning of the GAM's predictors (select07, block-CV ranked) -- added 2026-12-08 for run v6
#'
#' WHY ONLY THE GAM. mgcv's `s(x, k = 4)` has no term selection (no `select = TRUE`, no `step()`): all candidate predictors stay in the model, and with
#' 19 strongly correlated bioclimatic predictors the fit becomes unstable (many non-convergence fallbacks, see algoFitGAM's ladder). The GLM already runs an
#' AIC `step()` that drops redundant terms and showed no difference when pruned; BRT, RF and the NN are insensitive to collinearity for prediction.
#' Check of 2026-12-08 (climate scale, 14 species, `/work/michelet/birdMonitor_checks/collinearity/`): GAM block-CV AUC improved by pruning in 12 of 14 species, GLM unchanged.
#'
#' WHAT IT DOES. The SAME rule as `resolveEuropeSpeciesPredictors()` in inputs_Monitor (Wiedenroth et al. `select07_blockcv`): rank the candidates by univariate
#' block-CV explained deviance, walk down the ranking and drop every less important predictor with |Spearman r| >= 0.7 to a kept one, then keep at most
#' floor(min(presences, absences) / 10) predictors. The result is the candidate set handed to `algoFit("gam", ...)`; the BRT, GLM, RF and NN keep all predictors.
#' Everything downstream (block-CV refits, bootstrap replicates, out-of-fold meta-model inputs, maps) reads the predictors from the fitted GAM (`fit$predSel`), so
#' nothing else changes. `select07Blockcv()` and `computeUnivarCV()` are COPIES of the inputs_Monitor functions (a SpaDES module is self-contained; keep them in step).
#'
#' SWITCH: `BIRDMONITOR_GAM_PRUNE_SCALES` = comma list of scales whose GAM is pruned (default "climate,landscape,habitat" from v6: block-validated guard test of 2026-12-08, tools/gamPruneTest.R, passed at both scales; "none" = no pruning, as in v1-v5;
#' "climate" = climate scale only).
gamPruneScales <- function() {
  x <- trimws(strsplit(Sys.getenv("BIRDMONITOR_GAM_PRUNE_SCALES", "climate,landscape,habitat"), ",")[[1]])
  setdiff(x[nzchar(x)], "none")
}

#' @return list(pred = predictors kept, dropped = predictors removed, cap = maximum number allowed)
gamPrunedPredictors <- function(tbl, predSel, response = "occurrence", threshold = 0.7) {
  d <- tbl[stats::complete.cases(tbl[, c(response, "foldID", predSel), drop = FALSE]), , drop = FALSE]
  nP <- sum(d[[response]] == 1); nA <- sum(d[[response]] == 0)
  sel <- select07BlockcvGam(X = d[, predSel, drop = FALSE], y = d[[response]], threshold = threshold, ks = d$foldID, weights = rep(1, nrow(d)))
  cap <- max(floor(min(nP, nA) / 10), 1)
  keep <- stats::na.omit(sel$pred_sel[seq_len(min(cap, length(sel$pred_sel)))])
  list(pred = as.character(keep), dropped = setdiff(predSel, keep), cap = cap)
}

#' Copy of inputs_Monitor::select07Blockcv() (same ranking and exclusion rule; `ks` = fold ids)
select07BlockcvGam <- function(X, y, threshold = 0.7, ks, weights, family = "binomial", method = "spearman") {
  imp <- apply(X, 2, computeUnivarCVGam, response = y, family = family, ks = ks, weights = weights)
  cm <- stats::cor(X, method = method, use = "complete.obs")
  sortImp <- colnames(X)[order(imp, decreasing = TRUE)]
  pairs <- which(abs(cm) >= threshold, arr.ind = TRUE)
  pairs <- pairs[pairs[, 1] != pairs[, 2], , drop = FALSE]
  exclude <- NULL
  for (i in seq_along(sortImp)) {
    if ((sortImp[i] %in% row.names(pairs)) & ((sortImp[i] %in% exclude) == FALSE)) {
      cv <- cm[setdiff(row.names(cm), exclude), sortImp[i]]
      cv <- cv[setdiff(names(cv), sortImp[1:i])]
      exclude <- c(exclude, names(which(abs(cv) >= threshold)))
    }
  }
  list(D2 = sort(imp, decreasing = TRUE), cor_mat = cm, pred_sel = sortImp[!(sortImp %in% unique(exclude))])
}

#' Copy of inputs_Monitor::computeUnivarCV() (univariate block-CV explained deviance; model form chosen by the number of unique values)
computeUnivarCVGam <- function(variable, response, family, ks, weights) {
  preds <- numeric(length(response))
  df <- data.frame(occ = response, env = variable)
  nUn <- vapply(sort(unique(ks)), function(m) length(unique(df$env[!ks == m])), numeric(1))
  univar <- if (any(nUn <= 2)) "glm1" else if (any(nUn < 5)) "glm2" else "gam"
  for (n in sort(unique(ks))) {
    trainDf <- df[!ks == n, ]; testDf <- df[ks == n, ]
    m1 <- switch(univar,
                 glm1 = stats::glm(occ ~ env, data = trainDf, family = family, weights = weights[!ks == n]),
                 glm2 = stats::glm(occ ~ stats::poly(env, 2), data = trainDf, family = family, weights = weights[!ks == n]),
                 gam = mgcv::gam(occ ~ s(env, k = 4), data = trainDf, family = family, weights = weights[!ks == n]))
    preds[ks == n] <- stats::predict(m1, newdata = testDf, type = "response")
  }
  d2 <- explDeviance(response, preds, weights = weights)
  ifelse(d2 < 0, 0, d2)
}
