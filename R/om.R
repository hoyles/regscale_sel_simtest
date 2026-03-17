# Operating model: age-length structured, length-based selectivity
#
# State: N[year, region, age, length_bin]
# Region-specific growth transitions. Fish carry length when moving.
# F and Z vary by length bin: sel_l operates on size, not age.

#' Run the operating model forward.
#'
#' @param par Parameter list from make_params().
#' @return List with N, C_al, ssb, cpue_true, cpue_obs, comp_len_obs,
#'   comp_len_true, sel_l, len_aa, wt_aa, wt_l, mat, move, G,
#'   realized_ALK, recruit_ldist, ssb0, true_rsf, par.
run_om <- function(par) {
  with(par, {

    # ---- Pre-compute ----
    len_aa <- wt_aa <- matrix(NA, nreg, nage)
    sel_l  <- matrix(NA, nreg, nbin)
    G      <- array(NA, dim = c(nreg, nbin, nbin))
    wt_l   <- len_to_wt(lbin_mid, a_lw, b_lw)
    mat    <- logistic(ages, mat50, mat50 + 1.5)

    for (r in 1:nreg) {
      len_aa[r, ] <- vb_growth(ages, Linf[r], K[r], t0)
      wt_aa[r, ]  <- len_to_wt(len_aa[r, ], a_lw, b_lw)
      sel_l[r, ]  <- logistic(lbin_mid, sel_L50[r], sel_L95[r])
      G[r, , ]    <- calc_growth_trans(Linf[r], K[r], lbin_lo, lbin_hi, lbin_mid, cv_grow)
    }

    # Recruit length distribution per region
    recruit_ldist <- matrix(0, nreg, nbin)
    for (r in 1:nreg) {
      mu <- vb_growth(1, Linf[r], K[r], t0)
      sd <- max(mu * cv_la, 0.5)
      hi <- ifelse(is.finite(lbin_hi), lbin_hi, mu + 10 * sd)
      recruit_ldist[r, ] <- pnorm(hi, mu, sd) - pnorm(lbin_lo, mu, sd)
      recruit_ldist[r, ] <- recruit_ldist[r, ] / sum(recruit_ldist[r, ])
    }

    # ---- Unfished equilibrium: N_eq[nreg, nage, nbin] ----
    N_eq <- array(0, dim = c(nreg, nage, nbin))
    for (r in 1:nreg) N_eq[r, 1, ] <- R0[r] * recruit_ldist[r, ]

    for (a in 2:nage) {
      S      <- N_eq[, a - 1, ] * exp(-M)
      S_grown <- S
      for (r in 1:nreg) S_grown[r, ] <- as.vector(S[r, ] %*% G[r, , ])
      for (l in 1:nbin)
        N_eq[, a, l] <- as.vector(t(move[, , a - 1]) %*% S_grown[, l])
    }

    ssb0 <- sum(sapply(1:nreg, function(r) sum(N_eq[r, , ] * outer(mat, wt_l))))

    # ---- Forward simulation ----
    N     <- array(0, dim = c(nyear, nreg, nage, nbin))
    N[1, , , ] <- N_eq
    ssb   <- cpue <- matrix(0, nyear, nreg)
    C_al  <- array(0, dim = c(nyear, nreg, nbin))

    for (y in 1:nyear) {

      # Observe (F and Z vary by length)
      for (r in 1:nreg) {
        F_l <- Fmult[r] * sel_l[r, ]
        Z_l <- M + F_l
        for (a in 1:nage)
          C_al[y, r, ] <- C_al[y, r, ] + N[y, r, a, ] * (F_l / Z_l) * (1 - exp(-Z_l))
        ssb[y, r]  <- sum(N[y, r, , ] * outer(mat, wt_l))
        cpue[y, r] <- sum(N[y, r, , ] * outer(rep(1, nage), sel_l[r, ] * wt_l))
      }

      # Update: survive -> grow -> move -> age
      if (y < nyear) {
        S <- array(0, dim = c(nreg, nage, nbin))
        for (r in 1:nreg) {
          Z_l <- M + Fmult[r] * sel_l[r, ]
          for (a in 1:nage) S[r, a, ] <- N[y, r, a, ] * exp(-Z_l)
        }

        S_grown <- S
        for (r in 1:nreg) for (a in 1:nage)
          S_grown[r, a, ] <- as.vector(S[r, a, ] %*% G[r, , ])

        S_moved <- array(0, dim = c(nreg, nage, nbin))
        for (a in 1:nage) for (l in 1:nbin)
          S_moved[, a, l] <- as.vector(t(move[, , a]) %*% S_grown[, a, l])

        for (a in 2:nage) N[y + 1, , a, ] <- S_moved[, a - 1, ]
        N[y + 1, , nage, ] <- N[y + 1, , nage, ] + S_moved[, nage, ]

        R <- bh_recruit(sum(ssb[y, ]), ssb0, h, sum(R0))
        for (r in 1:nreg)
          N[y + 1, r, 1, ] <- R * (R0[r] / sum(R0)) * recruit_ldist[r, ]
      }
    }

    # ---- Observations ----
    set.seed(42)
    comp_len_true <- comp_len_obs <- array(0, dim = c(nyear, nreg, nbin))
    for (y in 1:nyear) for (r in 1:nreg) {
      comp_len_true[y, r, ] <- C_al[y, r, ] / sum(C_al[y, r, ])
      comp_len_obs[y, r, ]  <- rmultinom(1, 500, comp_len_true[y, r, ]) / 500
    }
    cpue_obs <- cpue * exp(matrix(rnorm(nyear * nreg, 0, 0.2), nyear, nreg))

    # Realized ALK from equilibrium population
    realized_ALK <- array(0, dim = c(nreg, nage, nbin))
    for (r in 1:nreg) for (a in 1:nage) {
      tot <- sum(N_eq[r, a, ])
      if (tot > 0) realized_ALK[r, a, ] <- N_eq[r, a, ] / tot
    }

    # True regional scaling factor: ratio of mean vulnerable biomass, max-normalised
    mean_vb  <- colMeans(cpue)
    true_rsf <- mean_vb / max(mean_vb)

    list(N = N, C_al = C_al, ssb = ssb, cpue_true = cpue, cpue_obs = cpue_obs,
         comp_len_obs = comp_len_obs, comp_len_true = comp_len_true,
         sel_l = sel_l, len_aa = len_aa, wt_aa = wt_aa, wt_l = wt_l,
         mat = mat, move = move, G = G, realized_ALK = realized_ALK,
         recruit_ldist = recruit_ldist, ssb0 = ssb0, true_rsf = true_rsf,
         par = par)
  })
}
