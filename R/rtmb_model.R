# RTMB negative log-likelihood and AD function construction

#' Build the RTMB AD objective function.
#'
#' The EM is age-based with uniform growth (region 1). Selectivity is
#' parameterised at length and converted to age-selectivity via ALK:
#'   sel_a = ALK %*% sel_l
#' When the growth assumption is wrong this mapping introduces bias.
#'
#' @param dat  Output from run_om().
#' @param config Named list: uniform_sel, est_movement, comp_weight, scaling.
#' @return List with elements obj (RTMB ADFun) and par_init (starting values).
make_rtmb_obj <- function(dat, config) {
  p        <- dat$par
  fix      <- em_fixed(dat)
  wt       <- fix$wt
  mat      <- fix$mat
  ALK      <- fix$ALK
  lbin_mid <- p$lbin_mid
  nage     <- p$nage
  nyear    <- p$nyear
  nbin     <- p$nbin
  ages     <- p$ages
  M        <- p$M
  h        <- p$h
  sigma    <- 0.2
  ess      <- 500
  cwt      <- config$comp_weight

  rsf      <- resolve_rsf(dat, config)
  cpue_fit <- scale_cpue(dat$cpue_obs, rsf)
  comp_obs <- dat$comp_len_obs

  par_init <- em_start_pars(dat, config)

  nll_fn <- function(pars) {
    getAll(pars)

    R0 <- exp(log_R0)
    Fm <- exp(log_Fmult)
    q1 <- exp(log_q[1])
    q2 <- if (length(log_q) == 1) q1 else exp(log_q[2])

    sel <- em_get_sel(pars, config, lbin_mid, ALK)
    mv  <- em_get_move(pars, config, ages)
    s1  <- sel$sel1; s2  <- sel$sel2
    p12 <- mv$p12;   p21 <- mv$p21

    # Initialise equilibrium numbers
    N1 <- N2 <- numeric(nage)
    N1[1] <- R0[1]; N2[1] <- R0[2]
    for (a in 2:nage) {
      sv1  <- N1[a - 1] * exp(-M)
      sv2  <- N2[a - 1] * exp(-M)
      N1[a] <- (1 - p12[a - 1]) * sv1 + p21[a - 1] * sv2
      N2[a] <-      p12[a - 1]  * sv1 + (1 - p21[a - 1]) * sv2
    }
    ssb0 <- sum(N1 * wt * mat) + sum(N2 * wt * mat)

    nll <- 0
    for (y in 1:nyear) {
      Z1 <- M + Fm[1] * s1
      Z2 <- M + Fm[2] * s2

      # CPUE likelihood
      nll <- nll +
        0.5 * ((log(cpue_fit[y, 1]) - log(q1 * sum(N1 * wt * s1))) / sigma)^2 +
        0.5 * ((log(cpue_fit[y, 2]) - log(q2 * sum(N2 * wt * s2))) / sigma)^2

      # Length composition likelihood (multinomial via age->length via ALK)
      C1  <- N1 * (Fm[1] * s1 / Z1) * (1 - exp(-Z1))
      C2  <- N2 * (Fm[2] * s2 / Z2) * (1 - exp(-Z2))
      lp1 <- as.vector(C1 %*% ALK); lp1 <- lp1 / sum(lp1 + 1e-20)
      lp2 <- as.vector(C2 %*% ALK); lp2 <- lp2 / sum(lp2 + 1e-20)

      for (l in 1:nbin) {
        if (comp_obs[y, 1, l] > 0)
          nll <- nll - cwt * ess * comp_obs[y, 1, l] * log(lp1[l] + 1e-15)
        if (comp_obs[y, 2, l] > 0)
          nll <- nll - cwt * ess * comp_obs[y, 2, l] * log(lp2[l] + 1e-15)
      }

      # Population update
      if (y < nyear) {
        S1 <- N1 * exp(-Z1); S2 <- N2 * exp(-Z2)
        N1n <- N2n <- numeric(nage)
        for (a in 2:nage) {
          N1n[a] <- (1 - p12[a - 1]) * S1[a - 1] + p21[a - 1] * S2[a - 1]
          N2n[a] <-      p12[a - 1]  * S1[a - 1] + (1 - p21[a - 1]) * S2[a - 1]
        }
        # Plus group
        N1n[nage] <- N1n[nage] + (1 - p12[nage]) * S1[nage] + p21[nage] * S2[nage]
        N2n[nage] <- N2n[nage] +      p12[nage]  * S1[nage] + (1 - p21[nage]) * S2[nage]

        R     <- bh_recruit(sum(N1 * wt * mat) + sum(N2 * wt * mat), ssb0, h, sum(R0))
        N1n[1] <- R * R0[1] / sum(R0)
        N2n[1] <- R * R0[2] / sum(R0)
        N1 <- N1n; N2 <- N2n
      }
    }
    nll
  }

  list(
    obj      = MakeADFun(nll_fn, par_init, silent = TRUE),
    par_init = par_init
  )
}
