# Performance metrics for sim-est comparisons

#' Calculate performance metrics comparing EM output to OM truth.
#'
#' @param dat OM output from run_om().
#' @param em  EM diagnostic output from run_em_diag().
#' @return Named list of scalar and vector metrics.
calc_metrics <- function(dat, em) {
  ny <- dat$par$nyear
  nr <- dat$par$nreg
  nb <- dat$par$nbin

  pct_bias <- function(est, true) (mean(est) - mean(true)) / mean(true) * 100

  tr <- dat$ssb[, 1] / dat$ssb[, 2]
  er <- em$ssb[, 1]  / em$ssb[, 2]

  pearson <- array(NA, dim = c(ny, nr, nb))
  for (y in 1:ny) for (r in 1:nr) {
    p <- pmax(em$comp_pred[y, r, ], 1e-10)
    pearson[y, r, ] <- (dat$comp_len_obs[y, r, ] - p) / sqrt(p * (1 - p) / 500)
  }

  list(
    true_ssb_ratio    = tr,
    est_ssb_ratio     = er,
    true_mean_ratio   = mean(tr),
    est_mean_ratio    = mean(er),
    ratio_bias_pct    = pct_bias(er, tr),
    total_bias_pct    = pct_bias(rowSums(em$ssb), rowSums(dat$ssb)),
    ssb_bias_by_reg   = sapply(1:nr, function(r) pct_bias(em$ssb[, r], dat$ssb[, r])),
    true_depletion    = sum(dat$ssb[ny, ]) / dat$ssb0,
    est_depletion     = sum(em$ssb[ny, ])  / em$ssb0,
    pearson           = pearson,
    mean_abs_pearson  = sapply(1:nr, function(r) mean(abs(pearson[, r, ])))
  )
}
