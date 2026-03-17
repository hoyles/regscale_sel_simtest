# OM validation checks and diagnostic plots

#' Run a suite of checks on OM output.
#'
#' @param dat Output from run_om().
#' @param tol Numeric tolerance for identity checks.
#' @param verbose Print results to console.
#' @return Invisibly returns TRUE if all checks pass.
check_om <- function(dat, tol = 1e-8, verbose = TRUE) {
  p      <- dat$par
  checks <- list()

  msg <- function(name, pass, detail = "") {
    checks[[name]] <<- pass
    if (verbose)
      cat(sprintf("  [%s] %s%s\n",
                  if (pass) "PASS" else "FAIL", name,
                  if (nzchar(detail)) paste0(" — ", detail) else ""))
  }

  if (verbose) cat("=== OM Checks ===\n")

  msg("M > 0",         p$M > 0)
  msg("h in (0.2,1]",  p$h > 0.2 && p$h <= 1)
  msg("R0 positive",   all(p$R0 > 0))
  msg("Linf positive", all(p$Linf > 0))
  msg("K positive",    all(p$K > 0))

  msg("Movement valid", all(sapply(1:p$nage, function(a) {
    m <- dat$move[, , a]
    all(m >= -tol & m <= 1 + tol) && all(abs(rowSums(m) - 1) < tol)
  })))

  msg("Growth trans valid", all(sapply(1:p$nreg, function(r)
    all(abs(rowSums(dat$G[r, , ]) - 1) < 1e-6))))

  msg("Growth monotonic", all(sapply(1:p$nreg, function(r)
    all(diff(dat$len_aa[r, ]) > 0))))

  msg("Sel_l in [0,1]", all(dat$sel_l >= -tol & dat$sel_l <= 1 + tol))
  msg("N non-negative",  all(dat$N >= -tol))
  msg("No NA/Inf",       !any(is.na(dat$N)) && all(is.finite(dat$ssb)))

  # Baranov with length-based F
  msg("Baranov consistent", {
    ok <- TRUE
    for (y in c(1, p$nyear %/% 2, p$nyear)) for (r in 1:p$nreg) {
      F_l   <- p$Fmult[r] * dat$sel_l[r, ]
      Z_l   <- p$M + F_l
      C_chk <- numeric(p$nbin)
      for (a in 1:p$nage)
        C_chk <- C_chk + dat$N[y, r, a, ] * (F_l / Z_l) * (1 - exp(-Z_l))
      if (max(abs(C_chk - dat$C_al[y, r, ])) > tol) ok <- FALSE
    }
    ok
  })

  # Mass conservation through growth + movement
  msg("Mass conserved", {
    max_err <- 0
    for (y in 1:(p$nyear - 1)) {
      S <- array(0, dim = c(p$nreg, p$nage, p$nbin))
      for (r in 1:p$nreg) {
        Z_l <- p$M + p$Fmult[r] * dat$sel_l[r, ]
        for (a in 1:p$nage) S[r, a, ] <- dat$N[y, r, a, ] * exp(-Z_l)
      }
      pre  <- sum(S)
      S_g  <- S
      for (r in 1:p$nreg) for (a in 1:p$nage)
        S_g[r, a, ] <- as.vector(S[r, a, ] %*% dat$G[r, , ])
      max_err <- max(max_err, abs(sum(S_g) - pre))
      S_m <- array(0, dim = c(p$nreg, p$nage, p$nbin))
      for (a in 1:p$nage) for (l in 1:p$nbin)
        S_m[, a, l] <- as.vector(t(dat$move[, , a]) %*% S_g[, a, l])
      max_err <- max(max_err, abs(sum(S_m) - pre))
      aged    <- sum(S_m[, -p$nage, ]) + sum(S_m[, p$nage, ])
      max_err <- max(max_err, abs(aged - sum(dat$N[y + 1, , -1, ])))
    }
    max_err < tol
  })

  msg("BH recruitment", {
    max_err <- 0
    for (y in 1:(p$nyear - 1)) {
      R_exp   <- bh_recruit(sum(dat$ssb[y, ]), dat$ssb0, p$h, sum(p$R0))
      max_err <- max(max_err, abs(sum(dat$N[y + 1, , 1, ]) - R_exp))
    }
    max_err < tol
  })

  msg("R allocation", all(sapply(2:p$nyear, function(y) {
    fracs <- sapply(1:p$nreg, function(r) sum(dat$N[y, r, 1, ]))
    fracs <- fracs / sum(fracs)
    all(abs(fracs - p$R0 / sum(p$R0)) < tol)
  })))

  msg("SSB identity", {
    ok <- TRUE
    for (y in c(1, p$nyear)) for (r in 1:p$nreg) {
      chk <- sum(dat$N[y, r, , ] * outer(dat$mat, dat$wt_l))
      if (abs(chk - dat$ssb[y, r]) > tol) ok <- FALSE
    }
    ok
  })

  msg("True lcomp sums 1",
      all(abs(apply(dat$comp_len_true, 1:2, sum) - 1) < 1e-6))
  msg("Obs lcomp sums ~1",
      all(abs(apply(dat$comp_len_obs,  1:2, sum) - 1) < 0.01))

  # Unfished stability check
  p0        <- p; p0$Fmult <- c(0, 0); p0$nyear <- 50
  d0        <- run_om(p0)
  ratio     <- sum(d0$ssb[50, ]) / d0$ssb0
  msg("Unfished stable", abs(ratio - 1) < 0.01, sprintf("SSB/SSB0 = %.4f", ratio))

  depl <- sum(dat$ssb[p$nyear, ]) / dat$ssb0
  msg("Depletion in (0.05,1)", depl > 0.05 && depl < 1, sprintf("%.3f", depl))

  n  <- length(checks)
  np <- sum(unlist(checks))
  if (verbose) {
    cat(sprintf("\n%d/%d passed\n", np, n))
    if (np < n)
      cat("FAILED:", paste(names(checks)[!unlist(checks)], collapse = "; "), "\n")
  }
  invisible(np == n)
}

#' Diagnostic plots for OM output.
#'
#' @param dat Output from run_om().
plot_om_checks <- function(dat) {
  p     <- dat$par
  years <- 1:p$nyear
  par(mfrow = c(3, 2))

  plot(years, apply(dat$N, 1, sum), type = "l", lwd = 2,
       main = "Total N", xlab = "Year", ylab = "N")

  matplot(dat$ssb, type = "l", lty = 1, lwd = 2, col = RCOL,
          main = "SSB by region", xlab = "Year", ylab = "SSB")
  abline(h = dat$ssb0 / p$nreg, lty = 3, col = "grey50")

  rec <- sapply(years, function(y) sum(dat$N[y, , 1, ]))
  plot(years, rec, type = "l", lwd = 2,
       main = "Recruitment", xlab = "Year", ylab = "Age-1 N")
  abline(h = sum(p$R0), lty = 3)

  ssb_t  <- rowSums(dat$ssb)
  R_next <- c(sapply(2:p$nyear, function(y) sum(dat$N[y, , 1, ])), NA)
  plot(ssb_t[-p$nyear], R_next[-p$nyear], pch = 16, cex = 0.8,
       main = "Stock-recruit", xlab = "SSB", ylab = "R(y+1)")
  sq <- seq(0, max(ssb_t) * 1.1, length = 100)
  lines(sq, bh_recruit(sq, dat$ssb0, p$h, sum(p$R0)), col = "red", lwd = 2)

  for (y in c(1, p$nyear)) {
    N_age <- sapply(1:p$nage, function(a)
      c(sum(dat$N[y, 1, a, ]), sum(dat$N[y, 2, a, ])))
    barplot(N_age, beside = TRUE, names.arg = p$ages, col = RCOL2,
            main = paste("N-at-age yr", y), xlab = "Age", ylab = "N")
  }
}
