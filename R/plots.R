# Diagnostic and comparison plots

#' OM overview plots (CPUE, length comps, selectivity, growth, movement).
#'
#' @param dat   Output from run_om().
#' @param title Plot title prefix.
plot_om <- function(dat, title = dat$par$scenario) {
  p  <- dat$par
  lm <- p$lbin_mid
  par(mfrow = c(2, 3))

  matplot(dat$cpue_true, type = "l", lty = 1, lwd = 2, col = RCOL,
          main = paste(title, "CPUE"), xlab = "Year", ylab = "CPUE")

  for (r in 1:2)
    barplot(dat$comp_len_obs[p$nyear, r, ], names.arg = lm, col = RCOL2[r],
            main = paste("Length comp R", r), xlab = "cm", ylab = "Prop",
            las = 2, cex.names = 0.6)

  matplot(lm, t(dat$sel_l), type = "l", lty = 1, lwd = 2, col = RCOL,
          main = "Length selectivity", xlab = "Length (cm)", ylab = "Sel")

  matplot(t(dat$len_aa), type = "l", lty = 1, lwd = 2, col = RCOL,
          main = "Mean length-at-age", xlab = "Age", ylab = "cm")

  p12 <- dat$move[1, 2, ]; p21 <- dat$move[2, 1, ]
  matplot(cbind(p12, p21), type = "l", lty = 1, lwd = 2, col = RCOL,
          main = "Movement", xlab = "Age", ylab = "P(move)",
          ylim = c(0, max(c(p12, p21)) * 1.2))
}

#' EM diagnostic plots: SSB, SSB ratio, selectivity, Pearson residuals.
#'
#' @param fit_result One element of out$fits (list with dat, res, metrics).
#' @param label      String label for plot titles.
plot_em <- function(fit_result, label) {
  dat   <- fit_result$dat
  em    <- fit_result$res$em
  met   <- fit_result$metrics
  years <- 1:dat$par$nyear
  lm    <- dat$par$lbin_mid

  par(mfrow = c(3, 2))

  for (r in 1:2)
    plot_true_est(years, dat$ssb[, r], em$ssb[, r], paste(label, "SSB R", r), "SSB")

  plot_true_est(years, met$true_ssb_ratio, met$est_ssb_ratio,
                paste(label, "SSB ratio"), "R1/R2")

  # Length-selectivity: true vs estimated by region
  plot(lm, dat$sel_l[1, ], type = "l", lwd = 2, col = RCOL[1], ylim = c(0, 1),
       main = paste(label, "Sel (length)"), xlab = "Length (cm)", ylab = "Sel")
  lines(lm, dat$sel_l[2, ], lwd = 2, col = RCOL[2])
  lines(lm, em$sel_l[1, ],  lwd = 2, col = RCOL[1], lty = 2)
  lines(lm, em$sel_l[2, ],  lwd = 2, col = RCOL[2], lty = 2)
  legend("bottomright", c("True R1", "True R2", "Est R1", "Est R2"),
         col = rep(RCOL, 2), lty = c(1, 1, 2, 2), lwd = 2, cex = 0.7)

  for (r in 1:2)
    plot_bubble(
      rep(years, dat$par$nbin),
      rep(lm, each = dat$par$nyear),
      as.vector(met$pearson[, r, ]),
      paste(label, "Pearson R", r), "Year", "cm"
    )
}

#' Length composition fit for a single year.
#'
#' @param fit_result One element of out$fits.
#' @param year       Year index to plot.
#' @param label      String label for plot titles.
plot_comp <- function(fit_result, year, label) {
  dat <- fit_result$dat
  em  <- fit_result$res$em
  lm  <- dat$par$lbin_mid

  par(mfrow = c(1, 2))
  for (r in 1:2) {
    obs  <- dat$comp_len_obs[year, r, ]
    pred <- em$comp_pred[year, r, ]
    bp   <- barplot(obs, names.arg = lm, col = "grey70",
                    ylim = c(0, max(obs, pred) * 1.1),
                    main = paste(label, "Yr", year, "R", r),
                    xlab = "cm", ylab = "Prop", las = 2, cex.names = 0.6)
    lines(bp, pred, col = "red", lwd = 2, type = "o", pch = 16, cex = 0.5)
  }
}

#' Side-by-side comparison of two configs: Pearson, SSB ratio, bias, selectivity.
#'
#' @param f1   First fit_result element.
#' @param f2   Second fit_result element.
#' @param lab1 Label for f1.
#' @param lab2 Label for f2.
plot_compare <- function(f1, f2, lab1, lab2) {
  m1 <- f1$metrics; m2 <- f2$metrics
  lm <- f1$dat$par$lbin_mid
  years <- seq_along(m1$true_ssb_ratio)
  par(mfrow = c(2, 2))

  barplot(rbind(m1$mean_abs_pearson, m2$mean_abs_pearson),
          beside = TRUE, names.arg = c("R1", "R2"), col = RCOL2,
          main = "Mean |Pearson|", ylab = "|r|")
  legend("topright", c(lab1, lab2), fill = RCOL2, cex = 0.8)

  yl <- range(m1$true_ssb_ratio, m1$est_ssb_ratio, m2$est_ssb_ratio)
  plot(years, m1$true_ssb_ratio, type = "l", lwd = 2, ylim = yl,
       main = "SSB ratio", xlab = "Year", ylab = "R1/R2")
  lines(years, m1$est_ssb_ratio, lwd = 2, col = RCOL2[1], lty = 2)
  lines(years, m2$est_ssb_ratio, lwd = 2, col = RCOL2[2], lty = 2)
  legend("topright", c("True", lab1, lab2),
         col = c("black", RCOL2), lty = c(1, 2, 2), lwd = 2, cex = 0.7)

  barplot(rbind(c(m1$ratio_bias_pct, m1$total_bias_pct),
                c(m2$ratio_bias_pct, m2$total_bias_pct)),
          beside = TRUE, names.arg = c("Ratio %", "Total %"), col = RCOL2,
          main = "Bias")
  abline(h = 0, lty = 3)

  # Length-selectivity comparison
  plot(lm, f1$dat$sel_l[1, ], type = "l", lwd = 1, col = "grey50", ylim = c(0, 1),
       main = "Length selectivity (est)", xlab = "cm", ylab = "Sel")
  lines(lm, f1$dat$sel_l[2, ], lwd = 1, col = "grey50", lty = 3)
  for (i in 1:2) {
    lines(lm, f1$res$em$sel_l[i, ], lwd = 2, col = RCOL2[1], lty = i)
    lines(lm, f2$res$em$sel_l[i, ], lwd = 2, col = RCOL2[2], lty = i)
  }
}

#' Age-length key visualisation: theoretical, EM (uniform), and realised.
#'
#' @param dat Output from run_om().
plot_ALK <- function(dat) {
  ages <- dat$par$ages
  lm   <- dat$par$lbin_mid
  pal  <- hcl.colors(20, "YlOrRd", rev = TRUE)
  par(mfrow = c(2, 3))

  for (r in 1:2) {
    th <- calc_ALK(ages, dat$par$Linf[r], dat$par$K[r], dat$par$t0,
                   dat$par$cv_la, dat$par$lbin_lo, dat$par$lbin_hi)
    image(ages, lm, th,
          main = paste("Theoretical ALK R", r), xlab = "Age", ylab = "cm", col = pal)
  }

  image(ages, lm, em_fixed(dat)$ALK,
        main = "EM ALK (uniform)", xlab = "Age", ylab = "cm", col = pal)

  for (r in 1:2)
    image(ages, lm, dat$realized_ALK[r, , ],
          main = paste("Realized ALK R", r), xlab = "Age", ylab = "cm", col = pal)

  th2 <- calc_ALK(ages, dat$par$Linf[2], dat$par$K[2], dat$par$t0,
                  dat$par$cv_la, dat$par$lbin_lo, dat$par$lbin_hi)
  image(ages, lm, dat$realized_ALK[2, , ] - th2,
        main = "Realized - Theoretical R2", xlab = "Age", ylab = "cm",
        col = hcl.colors(20, "Blue-Red 3"))
}
