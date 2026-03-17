# Estimation model shared setup: fixed quantities, CPUE scaling, parameter helpers

#' EM fixed quantities derived from OM true parameters.
#' Uses uniform growth (= region 1) for weight, maturity, and ALK.
#'
#' @param dat Output from run_om().
em_fixed <- function(dat) {
  p   <- dat$par
  len <- vb_growth(p$ages, p$Linf[1], p$K[1], p$t0)
  list(
    wt  = len_to_wt(len, p$a_lw, p$b_lw),
    mat = logistic(p$ages, p$mat50, p$mat50 + 1.5),
    ALK = calc_ALK(p$ages, p$Linf[1], p$K[1], p$t0, p$cv_la, p$lbin_lo, p$lbin_hi),
    len = len
  )
}

#' Resolve the regional scaling factor from a config entry.
#'
#' config$scaling:
#'   "none" or NULL -> no scaling (returns NULL)
#'   "true"         -> use true RSF from OM
#'   numeric vector -> used directly (max-normalised)
#'
#' @return NULL or a 2-element max-normalised RSF vector.
resolve_rsf <- function(dat, config) {
  sc <- config$scaling
  if (is.null(sc) || identical(sc, "none")) return(NULL)
  if (identical(sc, "true")) return(dat$true_rsf)
  rsf <- as.numeric(sc)
  rsf / max(rsf)
}

#' Scale CPUE following Hoyle & Langley (2020):
#'   eta[y,r] = (cpue_obs[y,r] / mean(cpue_obs[,r])) * RSF[r]
#' With RSF = NULL, returns raw CPUE (no scaling).
#'
#' @param cpue_obs Observed CPUE matrix [nyear x nreg].
#' @param rsf RSF vector or NULL.
scale_cpue <- function(cpue_obs, rsf) {
  if (is.null(rsf)) return(cpue_obs)
  eta <- cpue_obs
  for (r in 1:ncol(cpue_obs))
    eta[, r] <- (cpue_obs[, r] / mean(cpue_obs[, r])) * rsf[r]
  eta
}

#' Build starting parameter list for nlminb.
#'
#' @param dat Output from run_om().
#' @param config Named list with fields: uniform_sel, est_movement, scaling.
em_start_pars <- function(dat, config) {
  rsf         <- resolve_rsf(dat, config)
  use_scaling <- !is.null(rsf)

  pars <- list(
    log_R0    = log(dat$par$R0),
    log_Fmult = log(dat$par$Fmult)
  )

  # Single shared q with scaling; independent q per region without.
  pars$log_q <- if (use_scaling) log(1e-6) else rep(log(1e-6), 2)

  if (config$uniform_sel) {
    pars$log_sel_L50 <- log(90)
    pars$log_sel_L95 <- log(120)
  } else {
    pars$log_sel_L50 <- rep(log(90),  2)
    pars$log_sel_L95 <- rep(log(120), 2)
  }

  if (config$est_movement == "constant") {
    pars$logit_p12 <- 0
    pars$logit_p21 <- 0
  } else if (config$est_movement == "ontogenetic") {
    pars$log_move_slope <- 0
    pars$move_a50       <- 6
    pars$logit_pmax     <- 0
    pars$logit_p21      <- -2
  }

  pars
}

#' Get catchability vector [2] from estimated parameters.
#' Shared q (length-1 log_q) if scaling active; independent otherwise.
em_get_q <- function(pars, config) {
  if (length(pars$log_q) == 1) rep(exp(pars$log_q), 2)
  else exp(pars$log_q)
}

#' Get effective age-selectivity by region via ALK mapping.
#' Returns list(sel1, sel2), each a vector of length nage.
#'
#' @param pars Estimated parameter list.
#' @param config Config list.
#' @param lbin_mid Length bin midpoints.
#' @param ALK Age-length key [nage x nbin].
em_get_sel <- function(pars, config, lbin_mid, ALK) {
  if (config$uniform_sel) {
    sl <- logistic(lbin_mid, exp(pars$log_sel_L50), exp(pars$log_sel_L95))
    sa <- len_sel_to_age(sl, ALK)
    list(sel1 = sa, sel2 = sa)
  } else {
    sl1 <- logistic(lbin_mid, exp(pars$log_sel_L50[1]), exp(pars$log_sel_L95[1]))
    sl2 <- logistic(lbin_mid, exp(pars$log_sel_L50[2]), exp(pars$log_sel_L95[2]))
    list(sel1 = len_sel_to_age(sl1, ALK),
         sel2 = len_sel_to_age(sl2, ALK))
  }
}

#' Get movement probabilities by age from estimated parameters.
#' Returns list(p12, p21), each a vector of length nage.
em_get_move <- function(pars, config, ages) {
  n <- length(ages)
  if (config$est_movement == "constant") {
    list(p12 = rep(plogis(pars$logit_p12), n),
         p21 = rep(plogis(pars$logit_p21), n))
  } else if (config$est_movement == "ontogenetic") {
    list(p12 = plogis(pars$logit_pmax) *
                 plogis(exp(pars$log_move_slope) * (ages - pars$move_a50)),
         p21 = rep(plogis(pars$logit_p21), n))
  } else {
    list(p12 = rep(0, n), p21 = rep(0, n))
  }
}
