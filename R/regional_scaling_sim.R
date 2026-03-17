##############################################################################
# Regional scaling simulation test framework
#
# OM:  N[year, region, age, length_bin]. Region-specific growth transitions.
#      Length-based selectivity. Fish carry length when moving.
# EM:  Age-based, length-selectivity → effective age-sel via ALK.
#      Growth uniform (= region 1) unless correct_growth = TRUE (self-test).
#      Regional scaling via normalised CPUE with shared q.
#      Fitted by RTMB + nlminb with optional starting-value jitter.
#
# SCENARIOS: growth, availability, movement
# CONFIGS cross: selectivity (uniform/regional) × scaling (none/true/biased)
#   × correct_growth (FALSE/TRUE for self-test)
##############################################################################

library(tidyverse)
library(RTMB)


# ============================================================================
# 1. UTILITIES
# ============================================================================

bh_recruit <- function(ssb, ssb0, h, R0) (4*h*R0*ssb) / (ssb0*(1-h) + ssb*(5*h-1))
logistic   <- function(x, x50, x95) 1 / (1 + exp(-log(19) * (x-x50) / (x95-x50)))
vb_growth  <- function(ages, Linf, K, t0) Linf * (1 - exp(-K * (ages - t0)))
len_to_wt  <- function(len, a, b) a * len^b

#' Length-selectivity → effective age-selectivity via ALK
len_sel_to_age <- function(sel_l, ALK) as.vector(ALK %*% sel_l)

#' Static age-length key [nage × nbin]
calc_ALK <- function(ages, Linf, K, t0, cv, lbin_lo, lbin_hi) {
  mu <- vb_growth(ages, Linf, K, t0); sd <- pmax(mu * cv, 0.5)
  nbin <- length(lbin_lo)
  ALK <- matrix(0, length(ages), nbin)
  for (a in seq_along(ages)) {
    hi <- ifelse(is.finite(lbin_hi), lbin_hi, mu[a] + 10*sd[a])
    ALK[a, ] <- pnorm(hi, mu[a], sd[a]) - pnorm(lbin_lo, mu[a], sd[a])
    ALK[a, ] <- ALK[a, ] / sum(ALK[a, ])
  }
  ALK
}

#' Growth transition matrix [nbin × nbin]
calc_growth_trans <- function(Linf, K, lbin_lo, lbin_hi, lbin_mid, cv_grow) {
  nbin <- length(lbin_lo)
  G <- matrix(0, nbin, nbin)
  for (l in 1:nbin) {
    incr <- max((Linf - lbin_mid[l]) * (1 - exp(-K)), 0)
    mu <- lbin_mid[l] + incr; sd <- max(cv_grow * incr, 0.5)
    hi <- ifelse(is.finite(lbin_hi), lbin_hi, mu + 10*sd)
    G[l, ] <- pnorm(hi, mu, sd) - pnorm(lbin_lo, mu, sd)
    G[l, ] <- G[l, ] / sum(G[l, ])
  }
  G
}

make_move_array <- function(nage, p12, p21) {
  move <- array(0, dim = c(2, 2, nage))
  for (a in 1:nage)
    move[,,a] <- matrix(c(1-p12[a], p12[a], p21[a], 1-p21[a]), 2, 2, byrow = TRUE)
  move
}

apply_move <- function(S1, S2, p12, p21, a) {
  list(N1 = (1-p12[a])*S1 + p21[a]*S2, N2 = p12[a]*S1 + (1-p21[a])*S2)
}

# Plot helpers
RCOL <- c("blue","red"); RCOL2 <- c("steelblue","tomato")

plot_true_est <- function(years, true, est, main, ylab) {
  plot(years, true, type="l", lwd=2, main=main, xlab="Year", ylab=ylab)
  lines(years, est, lwd=2, col="red", lty=2)
  legend("topright", c("True","Est"), col=c("black","red"), lty=1:2, lwd=2, cex=0.8)
}

plot_bubble <- function(x, y, resid, main, xlab, ylab) {
  col <- ifelse(resid>0, RCOL2[1], RCOL2[2])
  plot(x, y, cex=sqrt(abs(resid))*0.6, col=col, pch=16,
       main=main, xlab=xlab, ylab=ylab)
  ref <- c(1,2,4)
  legend("topright", legend=c(paste0("+",ref), paste0("-",ref)),
         col=rep(RCOL2,each=3), pt.cex=sqrt(ref)*0.6, pch=16, ncol=2, cex=0.6, title="|r|")
}


# ============================================================================
# 2. PARAMETERS
# ============================================================================

make_params <- function(scenario = c("growth", "availability", "movement")) {
  scenario <- match.arg(scenario)
  nage <- 15; nyear <- 30; ages <- 1:nage
  lbin_lo <- seq(20, 200, by = 10); nbin <- length(lbin_lo)
  lbin_hi <- c(lbin_lo[-1], Inf)
  lbin_mid <- c(lbin_lo[-nbin] + 5, lbin_lo[nbin] + 10)

  p <- list(nage=nage, nyear=nyear, nreg=2, ages=ages,
    nbin=nbin, lbin_lo=lbin_lo, lbin_hi=lbin_hi, lbin_mid=lbin_mid,
    M=0.2, Linf=c(170,170), K=c(0.2,0.2), t0=-0.5, cv_la=0.10, cv_grow=0.30,
    a_lw=2.5e-5, b_lw=3.0, mat50=3, h=0.75,
    R0=c(0.6,0.4), sel_L50=c(90,90), sel_L95=c(120,120),
    move=make_move_array(nage, rep(0.1,nage), rep(0.1,nage)),
    Fmult=c(0.15,0.20), scenario=scenario)

  if (scenario == "growth")       { p$Linf <- c(155,190); p$K <- c(0.25,0.15) }
  if (scenario == "availability") { p$sel_L50 <- c(90,120); p$sel_L95 <- c(120,150) }
  if (scenario == "movement") {
    p$R0 <- c(0.9,0.1)
    p$move <- make_move_array(nage, 0.4*plogis(1.2*(ages-6)), rep(0.05,nage))
  }
  p
}


# ============================================================================
# 3. OPERATING MODEL
# ============================================================================

run_om <- function(par, seed = 42) {
  with(par, {
    len_aa <- wt_aa <- matrix(NA, nreg, nage)
    sel_l <- matrix(NA, nreg, nbin)
    G <- array(NA, dim = c(nreg, nbin, nbin))
    wt_l <- len_to_wt(lbin_mid, a_lw, b_lw)
    mat <- logistic(ages, mat50, mat50 + 1.5)

    for (r in 1:nreg) {
      len_aa[r,] <- vb_growth(ages, Linf[r], K[r], t0)
      wt_aa[r,]  <- len_to_wt(len_aa[r,], a_lw, b_lw)
      sel_l[r,]  <- logistic(lbin_mid, sel_L50[r], sel_L95[r])
      G[r,,]     <- calc_growth_trans(Linf[r], K[r], lbin_lo, lbin_hi, lbin_mid, cv_grow)
    }

    recruit_ldist <- matrix(0, nreg, nbin)
    for (r in 1:nreg) {
      mu <- vb_growth(1, Linf[r], K[r], t0); sd <- max(mu*cv_la, 0.5)
      hi <- ifelse(is.finite(lbin_hi), lbin_hi, mu + 10*sd)
      recruit_ldist[r,] <- pnorm(hi, mu, sd) - pnorm(lbin_lo, mu, sd)
      recruit_ldist[r,] <- recruit_ldist[r,] / sum(recruit_ldist[r,])
    }

    # Equilibrium
    N_eq <- array(0, dim = c(nreg, nage, nbin))
    for (r in 1:nreg) N_eq[r, 1, ] <- R0[r] * recruit_ldist[r,]
    for (a in 2:nage) {
      S <- N_eq[, a-1, ] * exp(-M)
      S_g <- S; for (r in 1:nreg) S_g[r,] <- as.vector(S[r,] %*% G[r,,])
      for (l in 1:nbin) N_eq[, a, l] <- as.vector(t(move[,,a-1]) %*% S_g[, l])
    }
    ssb0 <- sum(sapply(1:nreg, function(r) sum(N_eq[r,,] * outer(mat, wt_l))))

    # Forward simulation
    N <- array(0, dim = c(nyear, nreg, nage, nbin)); N[1,,,] <- N_eq
    ssb <- cpue <- matrix(0, nyear, nreg)
    C_al <- array(0, dim = c(nyear, nreg, nbin))

    for (y in 1:nyear) {
      for (r in 1:nreg) {
        F_l <- Fmult[r] * sel_l[r,]; Z_l <- M + F_l
        for (a in 1:nage)
          C_al[y,r,] <- C_al[y,r,] + N[y,r,a,] * (F_l/Z_l) * (1-exp(-Z_l))
        ssb[y,r]  <- sum(N[y,r,,] * outer(mat, wt_l))
        cpue[y,r] <- sum(N[y,r,,] * outer(rep(1,nage), sel_l[r,] * wt_l))
      }
      if (y < nyear) {
        S <- array(0, dim = c(nreg, nage, nbin))
        for (r in 1:nreg) {
          Z_l <- M + Fmult[r] * sel_l[r,]
          for (a in 1:nage) S[r,a,] <- N[y,r,a,] * exp(-Z_l)
        }
        S_g <- S; for (r in 1:nreg) for (a in 1:nage)
          S_g[r,a,] <- as.vector(S[r,a,] %*% G[r,,])
        S_m <- array(0, dim = c(nreg, nage, nbin))
        for (a in 1:nage) for (l in 1:nbin)
          S_m[,a,l] <- as.vector(t(move[,,a]) %*% S_g[,a,l])
        for (a in 2:nage) N[y+1,,a,] <- S_m[,a-1,]
        N[y+1,,nage,] <- N[y+1,,nage,] + S_m[,nage,]
        R <- bh_recruit(sum(ssb[y,]), ssb0, h, sum(R0))
        for (r in 1:nreg) N[y+1,r,1,] <- R * (R0[r]/sum(R0)) * recruit_ldist[r,]
      }
    }

    # Observations (stochastic)
    set.seed(seed)
    comp_len_true <- comp_len_obs <- array(0, dim = c(nyear, nreg, nbin))
    for (y in 1:nyear) for (r in 1:nreg) {
      comp_len_true[y,r,] <- C_al[y,r,] / sum(C_al[y,r,])
      comp_len_obs[y,r,]  <- rmultinom(1, 500, comp_len_true[y,r,]) / 500
    }
    cpue_obs <- cpue * exp(matrix(rnorm(nyear*nreg, 0, 0.2), nyear, nreg))

    mean_vb <- colMeans(cpue); true_rsf <- mean_vb / max(mean_vb)

    realized_ALK <- array(0, dim = c(nreg, nage, nbin))
    for (r in 1:nreg) for (a in 1:nage) {
      tot <- sum(N_eq[r,a,]); if (tot > 0) realized_ALK[r,a,] <- N_eq[r,a,] / tot
    }

    list(N=N, C_al=C_al, ssb=ssb, cpue_true=cpue, cpue_obs=cpue_obs,
         comp_len_obs=comp_len_obs, comp_len_true=comp_len_true,
         sel_l=sel_l, len_aa=len_aa, wt_aa=wt_aa, wt_l=wt_l,
         mat=mat, move=move, G=G, realized_ALK=realized_ALK,
         recruit_ldist=recruit_ldist, ssb0=ssb0, true_rsf=true_rsf, par=par)
  })
}


# ============================================================================
# 4. OM CHECKS
# ============================================================================

check_om <- function(dat, tol = 1e-8, verbose = TRUE) {
  p <- dat$par; checks <- list()
  msg <- function(name, pass, detail = "") {
    checks[[name]] <<- pass
    if (verbose) cat(sprintf("  [%s] %s%s\n", if(pass) "PASS" else "FAIL", name,
      if(nzchar(detail)) paste0(" — ", detail) else ""))
  }
  if (verbose) cat("=== OM Checks ===\n")

  msg("M > 0", p$M > 0)
  msg("h in (0.2,1]", p$h > 0.2 && p$h <= 1)
  msg("R0 positive", all(p$R0 > 0))
  msg("Movement valid", all(sapply(1:p$nage, function(a) {
    m <- dat$move[,,a]; all(m >= -tol & m <= 1+tol) && all(abs(rowSums(m)-1) < tol) })))
  msg("Growth trans valid", all(sapply(1:p$nreg, function(r)
    all(abs(rowSums(dat$G[r,,]) - 1) < 1e-6))))
  msg("Sel_l in [0,1]", all(dat$sel_l >= -tol & dat$sel_l <= 1+tol))
  msg("N non-negative", all(dat$N >= -tol))
  msg("No NA/Inf", !any(is.na(dat$N)) && all(is.finite(dat$ssb)))

  msg("Baranov consistent", {
    ok <- TRUE
    for (y in c(1, p$nyear %/% 2, p$nyear)) for (r in 1:p$nreg) {
      F_l <- p$Fmult[r] * dat$sel_l[r,]; Z_l <- p$M + F_l
      C_chk <- numeric(p$nbin)
      for (a in 1:p$nage) C_chk <- C_chk + dat$N[y,r,a,] * (F_l/Z_l) * (1-exp(-Z_l))
      if (max(abs(C_chk - dat$C_al[y,r,])) > tol) ok <- FALSE
    }; ok })

  msg("Mass conserved", {
    max_err <- 0
    for (y in 1:(p$nyear-1)) {
      S <- array(0, dim = c(p$nreg, p$nage, p$nbin))
      for (r in 1:p$nreg) { Z_l <- p$M + p$Fmult[r]*dat$sel_l[r,]
        for (a in 1:p$nage) S[r,a,] <- dat$N[y,r,a,] * exp(-Z_l) }
      pre <- sum(S)
      S_g <- S; for (r in 1:p$nreg) for (a in 1:p$nage)
        S_g[r,a,] <- as.vector(S[r,a,] %*% dat$G[r,,])
      max_err <- max(max_err, abs(sum(S_g) - pre))
      S_m <- array(0, dim = c(p$nreg, p$nage, p$nbin))
      for (a in 1:p$nage) for (l in 1:p$nbin)
        S_m[,a,l] <- as.vector(t(dat$move[,,a]) %*% S_g[,a,l])
      max_err <- max(max_err, abs(sum(S_m) - pre))
      max_err <- max(max_err, abs(sum(S_m) - sum(dat$N[y+1,,-1,])))
    }; max_err < tol })

  msg("BH recruitment", {
    max_err <- 0
    for (y in 1:(p$nyear-1)) {
      R_exp <- bh_recruit(sum(dat$ssb[y,]), dat$ssb0, p$h, sum(p$R0))
      max_err <- max(max_err, abs(sum(dat$N[y+1,,1,]) - R_exp))
    }; max_err < tol })

  msg("SSB identity", {
    ok <- TRUE
    for (y in c(1,p$nyear)) for (r in 1:p$nreg) {
      chk <- sum(dat$N[y,r,,] * outer(dat$mat, dat$wt_l))
      if (abs(chk - dat$ssb[y,r]) > tol) ok <- FALSE
    }; ok })

  msg("Lcomp sums", all(abs(apply(dat$comp_len_true, 1:2, sum) - 1) < 1e-6))

  p0 <- p; p0$Fmult <- c(0,0); p0$nyear <- 50; d0 <- run_om(p0)
  ratio <- sum(d0$ssb[50,]) / d0$ssb0
  msg("Unfished stable", abs(ratio-1) < 0.01, sprintf("%.4f", ratio))

  depl <- sum(dat$ssb[p$nyear,]) / dat$ssb0
  msg("Depletion ok", depl > 0.05 && depl < 1, sprintf("%.3f", depl))

  n <- length(checks); np <- sum(unlist(checks))
  if (verbose) {
    cat(sprintf("\n%d/%d passed\n", np, n))
    if (np < n) cat("FAILED:", paste(names(checks)[!unlist(checks)], collapse="; "), "\n")
  }
  invisible(np == n)
}

plot_om_checks <- function(dat) {
  p <- dat$par; years <- 1:p$nyear; par(mfrow = c(3, 2))
  plot(years, apply(dat$N, 1, sum), type="l", lwd=2, main="Total N", xlab="Year", ylab="N")
  matplot(dat$ssb, type="l", lty=1, lwd=2, col=RCOL, main="SSB", xlab="Year", ylab="SSB")
  abline(h=dat$ssb0/p$nreg, lty=3, col="grey50")
  rec <- sapply(years, function(y) sum(dat$N[y,,1,]))
  plot(years, rec, type="l", lwd=2, main="Recruitment", xlab="Year", ylab="Age-1 N")
  ssb_t <- rowSums(dat$ssb); R_n <- c(sapply(2:p$nyear, function(y) sum(dat$N[y,,1,])), NA)
  plot(ssb_t[-p$nyear], R_n[-p$nyear], pch=16, main="S-R", xlab="SSB", ylab="R")
  sq <- seq(0, max(ssb_t)*1.1, length=100)
  lines(sq, bh_recruit(sq, dat$ssb0, p$h, sum(p$R0)), col="red", lwd=2)
  for (y in c(1, p$nyear)) {
    Na <- sapply(1:p$nage, function(a) c(sum(dat$N[y,1,a,]), sum(dat$N[y,2,a,])))
    barplot(Na, beside=TRUE, names.arg=p$ages, col=RCOL2, main=paste("N-at-age yr",y))
  }
}


# ============================================================================
# 5. EM SHARED SETUP
# ============================================================================

#' EM fixed quantities — always returns per-region arrays.
#' With correct_growth = TRUE (self-test), uses true regional growth.
#' With correct_growth = FALSE (default), uses region 1 growth for both.
em_fixed <- function(dat, config) {
  p <- dat$par; correct <- isTRUE(config$correct_growth)
  wt <- mat_a <- matrix(NA, 2, p$nage)
  ALK <- array(NA, dim = c(2, p$nage, p$nbin))
  len <- matrix(NA, 2, p$nage)
  for (r in 1:2) {
    Lr <- if (correct) p$Linf[r] else p$Linf[1]
    Kr <- if (correct) p$K[r]    else p$K[1]
    len[r,]   <- vb_growth(p$ages, Lr, Kr, p$t0)
    wt[r,]    <- len_to_wt(len[r,], p$a_lw, p$b_lw)
    mat_a[r,] <- logistic(p$ages, p$mat50, p$mat50 + 1.5)
    ALK[r,,]  <- calc_ALK(p$ages, Lr, Kr, p$t0, p$cv_la, p$lbin_lo, p$lbin_hi)
  }
  list(wt = wt, mat = mat_a, ALK = ALK, len = len)
}

#' Resolve RSF: "none" → NULL, "true" → true RSF, numeric → used directly
resolve_rsf <- function(dat, config) {
  sc <- config$scaling
  if (is.null(sc) || identical(sc, "none")) return(NULL)
  if (identical(sc, "true")) return(dat$true_rsf)
  rsf <- as.numeric(sc); rsf / max(rsf)
}

#' Normalise and scale CPUE by RSF. NULL rsf = no change.
scale_cpue <- function(cpue_obs, rsf) {
  if (is.null(rsf)) return(cpue_obs)
  eta <- cpue_obs
  for (r in 1:ncol(eta)) eta[,r] <- (cpue_obs[,r] / mean(cpue_obs[,r])) * rsf[r]
  eta
}

em_start_pars <- function(dat, config) {
  use_scaling <- !is.null(resolve_rsf(dat, config))
  pars <- list(log_R0 = log(dat$par$R0), log_Fmult = log(dat$par$Fmult))
  pars$log_q <- if (use_scaling) log(1e-6) else rep(log(1e-6), 2)
  if (config$uniform_sel) {
    pars$log_sel_L50 <- log(90); pars$log_sel_L95 <- log(120)
  } else {
    pars$log_sel_L50 <- rep(log(90), 2); pars$log_sel_L95 <- rep(log(120), 2)
  }
  if (config$est_movement == "constant") {
    pars$logit_p12 <- 0; pars$logit_p21 <- 0
  } else if (config$est_movement == "ontogenetic") {
    pars$log_move_slope <- 0; pars$move_a50 <- 6
    pars$logit_pmax <- 0; pars$logit_p21 <- -2
  }
  pars
}

#' Effective age-selectivity per region. ALK is [2, nage, nbin].
em_get_sel <- function(pars, config, lbin_mid, ALK) {
  if (config$uniform_sel) {
    sl <- logistic(lbin_mid, exp(pars$log_sel_L50), exp(pars$log_sel_L95))
    list(sel1 = len_sel_to_age(sl, ALK[1,,]), sel2 = len_sel_to_age(sl, ALK[2,,]))
  } else {
    sl1 <- logistic(lbin_mid, exp(pars$log_sel_L50[1]), exp(pars$log_sel_L95[1]))
    sl2 <- logistic(lbin_mid, exp(pars$log_sel_L50[2]), exp(pars$log_sel_L95[2]))
    list(sel1 = len_sel_to_age(sl1, ALK[1,,]), sel2 = len_sel_to_age(sl2, ALK[2,,]))
  }
}

em_get_move <- function(pars, config, ages) {
  n <- length(ages)
  if (config$est_movement == "constant")
    list(p12 = rep(plogis(pars$logit_p12), n), p21 = rep(plogis(pars$logit_p21), n))
  else if (config$est_movement == "ontogenetic")
    list(p12 = plogis(pars$logit_pmax) * plogis(exp(pars$log_move_slope) * (ages-pars$move_a50)),
         p21 = rep(plogis(pars$logit_p21), n))
  else list(p12 = rep(0, n), p21 = rep(0, n))
}

em_get_q <- function(pars) {
  if (length(pars$log_q) == 1) rep(exp(pars$log_q), 2) else exp(pars$log_q)
}

#' Jitter parameter vector (log-scale perturbation)
jitter_pars <- function(par_vec, sd = 0.3) {
  par_vec + rnorm(length(par_vec), 0, sd)
}


# ============================================================================
# 6. RTMB OBJECTIVE
# ============================================================================

make_rtmb_obj <- function(dat, config) {
  p <- dat$par; fix <- em_fixed(dat, config)
  # Per-region fixed arrays (captured by closure)
  wt1 <- fix$wt[1,]; wt2 <- fix$wt[2,]
  mt1 <- fix$mat[1,]; mt2 <- fix$mat[2,]
  ALK1 <- fix$ALK[1,,]; ALK2 <- fix$ALK[2,,]
  lbin_mid <- p$lbin_mid
  nage <- p$nage; nyear <- p$nyear; nbin <- p$nbin; ages <- p$ages
  M <- p$M; h <- p$h; sigma <- 0.2; ess <- 500; cwt <- config$comp_weight
  rsf <- resolve_rsf(dat, config)
  cpue_fit <- scale_cpue(dat$cpue_obs, rsf)
  comp_obs <- dat$comp_len_obs

  par_init <- em_start_pars(dat, config)

  nll_fn <- function(pars) {
    getAll(pars)
    R0 <- exp(log_R0); Fm <- exp(log_Fmult)
    q1 <- exp(log_q[1]); q2 <- if (length(log_q)==1) q1 else exp(log_q[2])
    sel <- em_get_sel(pars, config, lbin_mid, fix$ALK)
    mv <- em_get_move(pars, config, ages)
    s1 <- sel$sel1; s2 <- sel$sel2; p12 <- mv$p12; p21 <- mv$p21

    N1 <- N2 <- numeric(nage)
    N1[1] <- R0[1]; N2[1] <- R0[2]
    for (a in 2:nage) {
      sv1 <- N1[a-1]*exp(-M); sv2 <- N2[a-1]*exp(-M)
      N1[a] <- (1-p12[a-1])*sv1 + p21[a-1]*sv2
      N2[a] <- p12[a-1]*sv1 + (1-p21[a-1])*sv2
    }
    ssb0 <- sum(N1*wt1*mt1) + sum(N2*wt2*mt2)

    nll <- 0
    for (y in 1:nyear) {
      Z1 <- M + Fm[1]*s1; Z2 <- M + Fm[2]*s2
      nll <- nll +
        0.5*((log(cpue_fit[y,1]) - log(q1*sum(N1*wt1*s1)))/sigma)^2 +
        0.5*((log(cpue_fit[y,2]) - log(q2*sum(N2*wt2*s2)))/sigma)^2

      C1 <- N1*(Fm[1]*s1/Z1)*(1-exp(-Z1)); C2 <- N2*(Fm[2]*s2/Z2)*(1-exp(-Z2))
      lp1 <- as.vector(C1 %*% ALK1); lp1 <- lp1/sum(lp1+1e-20)
      lp2 <- as.vector(C2 %*% ALK2); lp2 <- lp2/sum(lp2+1e-20)
      for (l in 1:nbin) {
        if (comp_obs[y,1,l] > 0) nll <- nll - cwt*ess*comp_obs[y,1,l]*log(lp1[l]+1e-15)
        if (comp_obs[y,2,l] > 0) nll <- nll - cwt*ess*comp_obs[y,2,l]*log(lp2[l]+1e-15)
      }

      if (y < nyear) {
        S1 <- N1*exp(-Z1); S2 <- N2*exp(-Z2)
        N1n <- N2n <- numeric(nage)
        for (a in 2:nage) {
          N1n[a] <- (1-p12[a-1])*S1[a-1] + p21[a-1]*S2[a-1]
          N2n[a] <- p12[a-1]*S1[a-1] + (1-p21[a-1])*S2[a-1]
        }
        N1n[nage] <- N1n[nage] + (1-p12[nage])*S1[nage] + p21[nage]*S2[nage]
        N2n[nage] <- N2n[nage] + p12[nage]*S1[nage] + (1-p21[nage])*S2[nage]
        R <- bh_recruit(sum(N1*wt1*mt1)+sum(N2*wt2*mt2), ssb0, h, sum(R0))
        N1n[1] <- R*R0[1]/sum(R0); N2n[1] <- R*R0[2]/sum(R0)
        N1 <- N1n; N2 <- N2n
      }
    }
    nll
  }
  list(obj = MakeADFun(nll_fn, par_init, silent = TRUE), par_init = par_init)
}


# ============================================================================
# 7. DIAGNOSTIC FORWARD MODEL
# ============================================================================

run_em_diag <- function(opt_pars, dat, config) {
  p <- dat$par; fix <- em_fixed(dat, config)

  R0 <- exp(opt_pars$log_R0); Fm <- exp(opt_pars$log_Fmult)
  q_vec <- em_get_q(opt_pars)
  sel <- em_get_sel(opt_pars, config, p$lbin_mid, fix$ALK)
  mv <- em_get_move(opt_pars, config, p$ages)
  s <- rbind(sel$sel1, sel$sel2)

  # Length-selectivity curves for diagnostics
  if (config$uniform_sel) {
    sl <- logistic(p$lbin_mid, exp(opt_pars$log_sel_L50), exp(opt_pars$log_sel_L95))
    sel_l_est <- rbind(sl, sl)
  } else {
    sel_l_est <- rbind(
      logistic(p$lbin_mid, exp(opt_pars$log_sel_L50[1]), exp(opt_pars$log_sel_L95[1])),
      logistic(p$lbin_mid, exp(opt_pars$log_sel_L50[2]), exp(opt_pars$log_sel_L95[2])))
  }

  N <- array(0, dim = c(p$nyear, 2, p$nage))
  ssb <- cpue_pred <- matrix(0, p$nyear, 2)
  comp_pred <- array(0, dim = c(p$nyear, 2, p$nbin))

  N1 <- N2 <- numeric(p$nage)
  N1[1] <- R0[1]; N2[1] <- R0[2]
  for (a in 2:p$nage) {
    m <- apply_move(N1[a-1]*exp(-p$M), N2[a-1]*exp(-p$M), mv$p12, mv$p21, a-1)
    N1[a] <- m$N1; N2[a] <- m$N2
  }
  ssb0 <- sum(N1*fix$wt[1,]*fix$mat[1,]) + sum(N2*fix$wt[2,]*fix$mat[2,])
  N[1,1,] <- N1; N[1,2,] <- N2

  for (y in 1:p$nyear) {
    N1 <- N[y,1,]; N2 <- N[y,2,]
    Z1 <- p$M + Fm[1]*s[1,]; Z2 <- p$M + Fm[2]*s[2,]
    cpue_pred[y,] <- c(q_vec[1]*sum(N1*fix$wt[1,]*s[1,]),
                        q_vec[2]*sum(N2*fix$wt[2,]*s[2,]))
    ssb[y,] <- c(sum(N1*fix$wt[1,]*fix$mat[1,]), sum(N2*fix$wt[2,]*fix$mat[2,]))
    for (r in 1:2) {
      Nr <- if(r==1) N1 else N2; Zr <- if(r==1) Z1 else Z2
      Cr <- Nr*(Fm[r]*s[r,]/Zr)*(1-exp(-Zr))
      cl <- as.vector(Cr %*% fix$ALK[r,,]); comp_pred[y,r,] <- cl/sum(cl)
    }
    if (y < p$nyear) {
      S1 <- N1*exp(-Z1); S2 <- N2*exp(-Z2)
      N1n <- N2n <- numeric(p$nage)
      for (a in 2:p$nage) {
        m <- apply_move(S1[a-1], S2[a-1], mv$p12, mv$p21, a-1)
        N1n[a] <- m$N1; N2n[a] <- m$N2
      }
      mp <- apply_move(S1[p$nage], S2[p$nage], mv$p12, mv$p21, p$nage)
      N1n[p$nage] <- N1n[p$nage]+mp$N1; N2n[p$nage] <- N2n[p$nage]+mp$N2
      R <- bh_recruit(ssb[y,1]+ssb[y,2], ssb0, p$h, sum(R0))
      N1n[1] <- R*R0[1]/sum(R0); N2n[1] <- R*R0[2]/sum(R0)
      N[y+1,1,] <- N1n; N[y+1,2,] <- N2n
    }
  }
  list(N=N, ssb=ssb, ssb0=ssb0, cpue_pred=cpue_pred, comp_pred=comp_pred,
       sel_a=s, sel_l=sel_l_est, p12=mv$p12, p21=mv$p21,
       ALK=fix$ALK, wt=fix$wt, len=fix$len, R0=R0, Fmult=Fm, q=q_vec)
}


# ============================================================================
# 8. FIT WRAPPER (with jitter)
# ============================================================================

fit_model <- function(dat, config, njitter = 3) {
  tmb <- make_rtmb_obj(dat, config); obj <- tmb$obj

  best <- list(objective = Inf)
  for (j in 1:njitter) {
    start <- if (j == 1) obj$par else jitter_pars(obj$par)
    opt <- tryCatch(
      nlminb(start, obj$fn, obj$gr,
             control = list(eval.max=2000, iter.max=1500, rel.tol=1e-10)),
      error = function(e) list(convergence=99, objective=Inf, par=start))
    if (is.finite(opt$objective) && opt$objective < best$objective) best <- opt
  }

  opt_pars <- obj$env$parList(x = best$par)
  em <- run_em_diag(opt_pars, dat, config)
  mg <- tryCatch(max(abs(obj$gr(best$par))), error = function(e) NA)

  list(fit=best, em=em, obj=obj, opt_pars=opt_pars, max_grad=mg)
}


# ============================================================================
# 9. PERFORMANCE METRICS
# ============================================================================

calc_metrics <- function(dat, em) {
  ny <- dat$par$nyear; nr <- dat$par$nreg; nb <- dat$par$nbin
  pct_bias <- function(est, true) (mean(est)-mean(true))/mean(true)*100
  tr <- dat$ssb[,1]/dat$ssb[,2]; er <- em$ssb[,1]/em$ssb[,2]
  pearson <- array(NA, dim=c(ny,nr,nb))
  for (y in 1:ny) for (r in 1:nr) {
    p <- pmax(em$comp_pred[y,r,], 1e-10)
    pearson[y,r,] <- (dat$comp_len_obs[y,r,]-p)/sqrt(p*(1-p)/500)
  }
  list(true_ssb_ratio=tr, est_ssb_ratio=er,
       true_mean_ratio=mean(tr), est_mean_ratio=mean(er),
       ratio_bias_pct=pct_bias(er, tr),
       total_bias_pct=pct_bias(rowSums(em$ssb), rowSums(dat$ssb)),
       ssb_bias_by_reg=sapply(1:nr, function(r) pct_bias(em$ssb[,r], dat$ssb[,r])),
       true_depletion=sum(dat$ssb[ny,])/dat$ssb0,
       est_depletion=sum(em$ssb[ny,])/em$ssb0,
       pearson=pearson,
       mean_abs_pearson=sapply(1:nr, function(r) mean(abs(pearson[,r,]))))
}


# ============================================================================
# 10. EXPERIMENT RUNNER
# ============================================================================

#' Default config set. Override by passing your own configs list.
default_configs <- function() {
  list(
    # No scaling, baseline selectivity comparison
    uniform_sel        = list(uniform_sel=TRUE,  est_movement="none", comp_weight=1,
                              scaling="none", correct_growth=FALSE),
    region_sel         = list(uniform_sel=FALSE, est_movement="none", comp_weight=1,
                              scaling="none", correct_growth=FALSE),
    # With true regional scaling
    scaled_uniform     = list(uniform_sel=TRUE,  est_movement="none", comp_weight=1,
                              scaling="true", correct_growth=FALSE),
    scaled_regional    = list(uniform_sel=FALSE, est_movement="none", comp_weight=1,
                              scaling="true", correct_growth=FALSE),
    # Biased RSF (R2 abundance underestimated by ~30% relative to truth)
    biased_uniform     = list(uniform_sel=TRUE,  est_movement="none", comp_weight=1,
                              scaling=c(1.0, 0.5), correct_growth=FALSE),
    biased_regional    = list(uniform_sel=FALSE, est_movement="none", comp_weight=1,
                              scaling=c(1.0, 0.5), correct_growth=FALSE),
    # Self-test: correct growth in EM (should recover truth)
    selftest_uniform   = list(uniform_sel=TRUE,  est_movement="none", comp_weight=1,
                              scaling="none", correct_growth=TRUE),
    selftest_regional  = list(uniform_sel=FALSE, est_movement="none", comp_weight=1,
                              scaling="none", correct_growth=TRUE)
  )
}

#' Run experiment with nrep replicate datasets per scenario.
#' Each replicate uses a different observation error seed.
#' Returns list(results = tibble, fits = list of last-replicate fits for diagnostics)
run_experiment <- function(nrep = 1, scenarios = c("growth","availability","movement"),
                           configs = default_configs(), njitter = 3) {
  results <- list(); last_fits <- list()

  for (sc in scenarios) {
    cat("\n=== Scenario:", sc, "===\n")
    par <- make_params(sc)
    # Check OM once (deterministic population is the same across reps)
    dat0 <- run_om(par, seed = 42)
    if (!check_om(dat0, verbose = FALSE)) cat("  WARNING: OM checks failed\n")
    cat("  True RSF:", round(dat0$true_rsf, 3), "\n")

    for (rep in 1:nrep) {
      dat <- run_om(par, seed = 41 + rep)
      if (nrep > 1) cat("  Rep", rep, "/", nrep, "\n")

      for (cfg in names(configs)) {
        if (nrep == 1) cat("  ", cfg, "... ")
        res <- fit_model(dat, configs[[cfg]], njitter = njitter)
        met <- calc_metrics(dat, res$em)

        if (nrep == 1)
          cat(sprintf("ratio_bias=%.1f%%  |P| R1=%.2f R2=%.2f  max|g|=%.1e  conv=%d\n",
              met$ratio_bias_pct, met$mean_abs_pearson[1], met$mean_abs_pearson[2],
              res$max_grad, res$fit$convergence))

        key <- paste(sc, cfg, rep, sep = "_")
        results[[key]] <- tibble(
          scenario=sc, config=cfg, rep=rep,
          scaling = if(!is.null(configs[[cfg]]$scaling)) paste(configs[[cfg]]$scaling, collapse=",") else "none",
          correct_growth = isTRUE(configs[[cfg]]$correct_growth),
          true_ratio=met$true_mean_ratio, est_ratio=met$est_mean_ratio,
          ratio_bias=met$ratio_bias_pct, total_bias=met$total_bias_pct,
          pearson_r1=met$mean_abs_pearson[1], pearson_r2=met$mean_abs_pearson[2],
          max_grad=res$max_grad, conv=res$fit$convergence, nll=res$fit$objective)

        # Keep last rep's fits for diagnostic plotting
        if (rep == nrep) last_fits[[paste(sc, cfg, sep="_")]] <- list(dat=dat, res=res, metrics=met)
      }
    }
  }

  res_df <- bind_rows(results)

  # Summary across replicates
  summary_df <- res_df %>%
    group_by(scenario, config, scaling, correct_growth) %>%
    summarize(
      n = n(),
      mean_ratio_bias = mean(ratio_bias),
      sd_ratio_bias   = sd(ratio_bias),
      mean_total_bias = mean(total_bias),
      mean_pearson_r1 = mean(pearson_r1),
      mean_pearson_r2 = mean(pearson_r2),
      pct_converged   = mean(conv == 0) * 100,
      .groups = "drop") %>%
    mutate(across(where(is.numeric), ~round(., 2)))

  cat("\n=== SUMMARY ===\n")
  print(summary_df, n = 100)

  invisible(list(results = res_df, summary = summary_df, fits = last_fits))
}


# ============================================================================
# 11. DIAGNOSTIC PLOTS
# ============================================================================

plot_om <- function(dat, title = dat$par$scenario) {
  p <- dat$par; lm <- p$lbin_mid; par(mfrow = c(2, 3))
  matplot(dat$cpue_true, type="l", lty=1, lwd=2, col=RCOL,
          main=paste(title,"CPUE"), xlab="Year", ylab="CPUE")
  for (r in 1:2)
    barplot(dat$comp_len_obs[p$nyear,r,], names.arg=lm, col=RCOL2[r],
            main=paste("Length R",r), xlab="cm", ylab="Prop", las=2, cex.names=0.6)
  matplot(lm, t(dat$sel_l), type="l", lty=1, lwd=2, col=RCOL,
          main="Sel (length)", xlab="cm", ylab="Sel")
  matplot(t(dat$len_aa), type="l", lty=1, lwd=2, col=RCOL,
          main="Length-at-age", xlab="Age", ylab="cm")
  p12 <- dat$move[1,2,]; p21 <- dat$move[2,1,]
  matplot(cbind(p12,p21), type="l", lty=1, lwd=2, col=RCOL,
          main="Movement", xlab="Age", ylab="P(move)", ylim=c(0,max(c(p12,p21))*1.2))
}

plot_em <- function(fit_result, label) {
  dat <- fit_result$dat; em <- fit_result$res$em; met <- fit_result$metrics
  years <- 1:dat$par$nyear; lm <- dat$par$lbin_mid; par(mfrow = c(3, 2))
  for (r in 1:2) plot_true_est(years, dat$ssb[,r], em$ssb[,r], paste(label,"SSB R",r), "SSB")
  plot_true_est(years, met$true_ssb_ratio, met$est_ssb_ratio, paste(label,"SSB ratio"), "R1/R2")
  plot(lm, dat$sel_l[1,], type="l", lwd=2, col=RCOL[1], ylim=c(0,1),
       main=paste(label,"Sel(L)"), xlab="cm", ylab="Sel")
  lines(lm, dat$sel_l[2,], lwd=2, col=RCOL[2])
  lines(lm, em$sel_l[1,], lwd=2, col=RCOL[1], lty=2)
  lines(lm, em$sel_l[2,], lwd=2, col=RCOL[2], lty=2)
  legend("bottomright", c("True R1","True R2","Est R1","Est R2"),
         col=rep(RCOL,2), lty=c(1,1,2,2), lwd=2, cex=0.7)
  for (r in 1:2)
    plot_bubble(rep(years, dat$par$nbin), rep(lm, each=dat$par$nyear),
                as.vector(met$pearson[,r,]), paste(label,"Pearson R",r), "Year", "cm")
}

plot_comp <- function(fit_result, year, label) {
  dat <- fit_result$dat; em <- fit_result$res$em; lm <- dat$par$lbin_mid
  par(mfrow = c(1, 2))
  for (r in 1:2) {
    obs <- dat$comp_len_obs[year,r,]; pred <- em$comp_pred[year,r,]
    bp <- barplot(obs, names.arg=lm, col="grey70", ylim=c(0,max(obs,pred)*1.1),
                  main=paste(label,"Yr",year,"R",r), xlab="cm", ylab="Prop", las=2, cex.names=0.6)
    lines(bp, pred, col="red", lwd=2, type="o", pch=16, cex=0.5)
  }
}

plot_compare <- function(f1, f2, lab1, lab2) {
  m1 <- f1$metrics; m2 <- f2$metrics; lm <- f1$dat$par$lbin_mid
  years <- seq_along(m1$true_ssb_ratio); par(mfrow = c(2, 2))
  barplot(rbind(m1$mean_abs_pearson, m2$mean_abs_pearson), beside=TRUE,
          names.arg=c("R1","R2"), col=RCOL2, main="Mean |Pearson|", ylab="|r|")
  legend("topright", c(lab1,lab2), fill=RCOL2, cex=0.8)
  yl <- range(m1$true_ssb_ratio, m1$est_ssb_ratio, m2$est_ssb_ratio)
  plot(years, m1$true_ssb_ratio, type="l", lwd=2, ylim=yl,
       main="SSB ratio", xlab="Year", ylab="R1/R2")
  lines(years, m1$est_ssb_ratio, lwd=2, col=RCOL2[1], lty=2)
  lines(years, m2$est_ssb_ratio, lwd=2, col=RCOL2[2], lty=2)
  legend("topright", c("True",lab1,lab2), col=c("black",RCOL2), lty=c(1,2,2), lwd=2, cex=0.7)
  barplot(rbind(c(m1$ratio_bias_pct, m1$total_bias_pct),
                c(m2$ratio_bias_pct, m2$total_bias_pct)),
          beside=TRUE, names.arg=c("Ratio %","Total %"), col=RCOL2, main="Bias"); abline(h=0, lty=3)
  plot(lm, f1$dat$sel_l[1,], type="l", lwd=1, col="grey50", ylim=c(0,1),
       main="Sel(L) estimated", xlab="cm", ylab="Sel")
  lines(lm, f1$dat$sel_l[2,], lwd=1, col="grey50", lty=3)
  for (i in 1:2) {
    lines(lm, f1$res$em$sel_l[i,], lwd=2, col=RCOL2[1], lty=i)
    lines(lm, f2$res$em$sel_l[i,], lwd=2, col=RCOL2[2], lty=i)
  }
}

plot_ALK <- function(dat, config = list(correct_growth=FALSE)) {
  ages <- dat$par$ages; lm <- dat$par$lbin_mid; pal <- hcl.colors(20, "YlOrRd", rev=TRUE)
  par(mfrow = c(2, 3))
  for (r in 1:2) {
    th <- calc_ALK(ages, dat$par$Linf[r], dat$par$K[r], dat$par$t0,
                   dat$par$cv_la, dat$par$lbin_lo, dat$par$lbin_hi)
    image(ages, lm, th, main=paste("Theoretical ALK R",r), xlab="Age", ylab="cm", col=pal)
  }
  fix <- em_fixed(dat, config)
  image(ages, lm, fix$ALK[1,,], main="EM ALK R1", xlab="Age", ylab="cm", col=pal)
  for (r in 1:2)
    image(ages, lm, dat$realized_ALK[r,,], main=paste("Realized ALK R",r),
          xlab="Age", ylab="cm", col=pal)
  th2 <- calc_ALK(ages, dat$par$Linf[2], dat$par$K[2], dat$par$t0,
                  dat$par$cv_la, dat$par$lbin_lo, dat$par$lbin_hi)
  image(ages, lm, dat$realized_ALK[2,,]-th2, main="Realized-Theoretical R2",
        xlab="Age", ylab="cm", col=hcl.colors(20, "Blue-Red 3"))
}

#' Bias distribution across replicates
plot_bias_dist <- function(results, scenario = "growth") {
  df <- results %>% filter(scenario == !!scenario, !correct_growth)
  par(mfrow = c(1, 1))
  boxplot(ratio_bias ~ config, data = df, las = 2, cex.axis = 0.7,
          main = paste(scenario, "— Ratio bias (%) across replicates"),
          ylab = "Ratio bias (%)")
  abline(h = 0, lty = 3, col = "red")
}


# ============================================================================
# RUN
# ============================================================================
# # Single replicate (quick test)
# out <- run_experiment(nrep = 1, njitter = 3)
#
# # Self-test should show near-zero bias:
# out$summary %>% filter(correct_growth)
#
# # Diagnostic plots (uses last replicate's fits)
# plot_om(out$fits$growth_uniform_sel$dat)
# plot_ALK(out$fits$growth_uniform_sel$dat)
#
# plot_em(out$fits$growth_selftest_regional, "Self-test")
# plot_em(out$fits$growth_uniform_sel, "Uniform sel")
# plot_em(out$fits$growth_scaled_regional, "Scaled+Regional")
#
# plot_compare(out$fits$growth_scaled_uniform, out$fits$growth_scaled_regional,
#              "Scaled+Uniform", "Scaled+Regional")
#
# # Full experiment with replicates
# out50 <- run_experiment(nrep = 50, njitter = 5)
# plot_bias_dist(out50$results, "growth")