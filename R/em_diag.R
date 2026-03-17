# Diagnostic forward model: re-runs the EM at optimised parameters
# to recover trajectories for plotting and metric calculation

#' Run the EM forward at optimised parameters to produce trajectories.
#'
#' @param opt_pars Optimised parameter list (from obj$env$parList()).
#' @param dat      Output from run_om().
#' @param config   Config list.
#' @return List with N, ssb, ssb0, cpue_pred, comp_pred, sel_a, sel_l,
#'   p12, p21, ALK, wt, len, R0, Fmult, q.
run_em_diag <- function(opt_pars, dat, config) {
  p   <- dat$par
  fix <- em_fixed(dat)
  wt  <- fix$wt; mat <- fix$mat; ALK <- fix$ALK

  R0    <- exp(opt_pars$log_R0)
  Fm    <- exp(opt_pars$log_Fmult)
  q_vec <- em_get_q(opt_pars, config)
  sel   <- em_get_sel(opt_pars, config, p$lbin_mid, ALK)
  mv    <- em_get_move(opt_pars, config, p$ages)
  s     <- rbind(sel$sel1, sel$sel2)

  # Length-selectivity curves (for plotting)
  if (config$uniform_sel) {
    sl       <- logistic(p$lbin_mid, exp(opt_pars$log_sel_L50), exp(opt_pars$log_sel_L95))
    sel_l_est <- rbind(sl, sl)
  } else {
    sel_l_est <- rbind(
      logistic(p$lbin_mid, exp(opt_pars$log_sel_L50[1]), exp(opt_pars$log_sel_L95[1])),
      logistic(p$lbin_mid, exp(opt_pars$log_sel_L50[2]), exp(opt_pars$log_sel_L95[2]))
    )
  }

  N          <- array(0, dim = c(p$nyear, 2, p$nage))
  ssb        <- cpue_pred <- matrix(0, p$nyear, 2)
  comp_pred  <- array(0, dim = c(p$nyear, 2, p$nbin))

  # Equilibrium initialisation
  N1 <- N2 <- numeric(p$nage)
  N1[1] <- R0[1]; N2[1] <- R0[2]
  for (a in 2:p$nage) {
    m     <- apply_move(N1[a - 1] * exp(-p$M), N2[a - 1] * exp(-p$M), mv$p12, mv$p21, a - 1)
    N1[a] <- m$N1; N2[a] <- m$N2
  }
  ssb0      <- sum(N1 * wt * mat) + sum(N2 * wt * mat)
  N[1, 1, ] <- N1; N[1, 2, ] <- N2

  for (y in 1:p$nyear) {
    N1 <- N[y, 1, ]; N2 <- N[y, 2, ]
    Z1 <- p$M + Fm[1] * s[1, ]; Z2 <- p$M + Fm[2] * s[2, ]

    cpue_pred[y, ] <- c(q_vec[1] * sum(N1 * wt * s[1, ]),
                        q_vec[2] * sum(N2 * wt * s[2, ]))
    ssb[y, ]       <- c(sum(N1 * wt * mat), sum(N2 * wt * mat))

    for (r in 1:2) {
      Nr  <- if (r == 1) N1 else N2
      Zr  <- if (r == 1) Z1 else Z2
      Cr  <- Nr * (Fm[r] * s[r, ] / Zr) * (1 - exp(-Zr))
      cl  <- as.vector(Cr %*% ALK)
      comp_pred[y, r, ] <- cl / sum(cl)
    }

    if (y < p$nyear) {
      S1 <- N1 * exp(-Z1); S2 <- N2 * exp(-Z2)
      N1n <- N2n <- numeric(p$nage)
      for (a in 2:p$nage) {
        m      <- apply_move(S1[a - 1], S2[a - 1], mv$p12, mv$p21, a - 1)
        N1n[a] <- m$N1; N2n[a] <- m$N2
      }
      mp         <- apply_move(S1[p$nage], S2[p$nage], mv$p12, mv$p21, p$nage)
      N1n[p$nage] <- N1n[p$nage] + mp$N1
      N2n[p$nage] <- N2n[p$nage] + mp$N2
      R      <- bh_recruit(ssb[y, 1] + ssb[y, 2], ssb0, p$h, sum(R0))
      N1n[1] <- R * R0[1] / sum(R0)
      N2n[1] <- R * R0[2] / sum(R0)
      N[y + 1, 1, ] <- N1n; N[y + 1, 2, ] <- N2n
    }
  }

  list(N = N, ssb = ssb, ssb0 = ssb0, cpue_pred = cpue_pred,
       comp_pred = comp_pred, sel_a = s, sel_l = sel_l_est,
       p12 = mv$p12, p21 = mv$p21, ALK = ALK, wt = wt, len = fix$len,
       R0 = R0, Fmult = Fm, q = q_vec)
}
