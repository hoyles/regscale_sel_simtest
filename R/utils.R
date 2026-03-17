# Utility functions: biology, growth, movement, and plot helpers

# ---- Biological functions ----

bh_recruit <- function(ssb, ssb0, h, R0) {
  (4 * h * R0 * ssb) / (ssb0 * (1 - h) + ssb * (5 * h - 1))
}

logistic <- function(x, x50, x95) {
  1 / (1 + exp(-log(19) * (x - x50) / (x95 - x50)))
}

vb_growth <- function(ages, Linf, K, t0) {
  Linf * (1 - exp(-K * (ages - t0)))
}

len_to_wt <- function(len, a, b) {
  a * len^b
}

#' Static age-length key [nage x nbin], rows sum to 1
calc_ALK <- function(ages, Linf, K, t0, cv, lbin_lo, lbin_hi) {
  mu  <- vb_growth(ages, Linf, K, t0)
  sd  <- pmax(mu * cv, 0.5)
  nbin <- length(lbin_lo)
  ALK <- matrix(0, length(ages), nbin)
  for (a in seq_along(ages)) {
    hi <- ifelse(is.finite(lbin_hi), lbin_hi, mu[a] + 10 * sd[a])
    ALK[a, ] <- pnorm(hi, mu[a], sd[a]) - pnorm(lbin_lo, mu[a], sd[a])
    ALK[a, ] <- ALK[a, ] / sum(ALK[a, ])
  }
  ALK
}

#' Growth transition matrix [nbin x nbin]: P(bin l' | currently in bin l)
calc_growth_trans <- function(Linf, K, lbin_lo, lbin_hi, lbin_mid, cv_grow) {
  nbin <- length(lbin_lo)
  G    <- matrix(0, nbin, nbin)
  for (l in 1:nbin) {
    incr <- max((Linf - lbin_mid[l]) * (1 - exp(-K)), 0)
    mu   <- lbin_mid[l] + incr
    sd   <- max(cv_grow * incr, 0.5)
    hi   <- ifelse(is.finite(lbin_hi), lbin_hi, mu + 10 * sd)
    G[l, ] <- pnorm(hi, mu, sd) - pnorm(lbin_lo, mu, sd)
    G[l, ] <- G[l, ] / sum(G[l, ])
  }
  G
}

#' 2-region age-specific movement array [2, 2, nage]
make_move_array <- function(nage, p12, p21) {
  move <- array(0, dim = c(2, 2, nage))
  for (a in 1:nage)
    move[, , a] <- matrix(c(1 - p12[a], p12[a], p21[a], 1 - p21[a]), 2, 2, byrow = TRUE)
  move
}

#' Apply 2-region movement at one age (plain R)
apply_move <- function(S1, S2, p12, p21, a) {
  list(
    N1 = (1 - p12[a]) * S1 + p21[a]       * S2,
    N2 =      p12[a]  * S1 + (1 - p21[a]) * S2
  )
}

#' Convert length-selectivity to effective age-selectivity via ALK
#' sel_l: vector [nbin]; ALK: matrix [nage x nbin] -> vector [nage]
len_sel_to_age <- function(sel_l, ALK) as.vector(ALK %*% sel_l)

# ---- Plot helpers ----

RCOL  <- c("blue", "red")
RCOL2 <- c("steelblue", "tomato")

plot_true_est <- function(years, true, est, main, ylab) {
  plot(years, true, type = "l", lwd = 2, main = main, xlab = "Year", ylab = ylab)
  lines(years, est, lwd = 2, col = "red", lty = 2)
  legend("topright", c("True", "Est"), col = c("black", "red"),
         lty = 1:2, lwd = 2, cex = 0.8)
}

plot_bubble <- function(x, y, resid, main, xlab, ylab) {
  col <- ifelse(resid > 0, RCOL2[1], RCOL2[2])
  plot(x, y, cex = sqrt(abs(resid)) * 0.6, col = col, pch = 16,
       main = main, xlab = xlab, ylab = ylab)
  ref <- c(1, 2, 4)
  legend("topright",
         legend = c(paste0("+", ref), paste0("-", ref)),
         col    = rep(RCOL2, each = 3),
         pt.cex = sqrt(ref) * 0.6,
         pch    = 16, ncol = 2, cex = 0.6, title = "|r|")
}
