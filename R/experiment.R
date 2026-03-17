# Experiment runner: loops over all scenario x config combinations

#' Define the full scenario x config grid and run all fits.
#'
#' Scenarios change one OM mechanism (growth, availability, movement).
#' Configs vary EM assumptions (selectivity, movement estimation, RSF scaling).
#'
#' @return Invisibly: list with results (tidy tibble) and fits (nested list).
run_experiment <- function() {

  scenarios <- c("growth", "availability", "movement")

  # scaling = "none"  -> independent q per region (no RSF)
  # scaling = "true"  -> true RSF applied (shared q)
  configs <- list(
    uniform_sel         = list(uniform_sel = TRUE,  est_movement = "none",     comp_weight = 1, scaling = "none"),
    region_sel          = list(uniform_sel = FALSE, est_movement = "none",     comp_weight = 1, scaling = "none"),
    scaled_uniform_sel  = list(uniform_sel = TRUE,  est_movement = "none",     comp_weight = 1, scaling = "true"),
    scaled_region_sel   = list(uniform_sel = FALSE, est_movement = "none",     comp_weight = 1, scaling = "true"),
    scaled_uniform_move = list(uniform_sel = TRUE,  est_movement = "constant", comp_weight = 1, scaling = "true"),
    scaled_region_move  = list(uniform_sel = FALSE, est_movement = "constant", comp_weight = 1, scaling = "true")
  )

  results  <- list()
  all_fits <- list()

  for (sc in scenarios) {
    cat("\n=== Scenario:", sc, "===\n")
    dat <- run_om(make_params(sc))

    if (!check_om(dat, verbose = FALSE))
      cat("  WARNING: OM checks failed\n")

    cat("  True SSB ratio:", round(mean(dat$ssb[, 1] / dat$ssb[, 2]), 3),
        " True RSF:", round(dat$true_rsf, 3), "\n")

    for (cfg in names(configs)) {
      cat("  ", cfg, "... ")
      res <- fit_model(dat, configs[[cfg]])
      met <- calc_metrics(dat, res$em)

      cat(sprintf(
        "ratio_bias=%.1f%%  total_bias=%.1f%%  |P| R1=%.2f R2=%.2f  max|g|=%.1e  conv=%d\n",
        met$ratio_bias_pct, met$total_bias_pct,
        met$mean_abs_pearson[1], met$mean_abs_pearson[2],
        res$max_grad, res$fit$convergence
      ))

      key           <- paste(sc, cfg, sep = "_")
      results[[key]] <- tibble(
        scenario  = sc,
        config    = cfg,
        scaling   = if (!is.null(configs[[cfg]]$scaling)) configs[[cfg]]$scaling else "none",
        true_ratio  = met$true_mean_ratio,
        est_ratio   = met$est_mean_ratio,
        ratio_bias  = met$ratio_bias_pct,
        total_bias  = met$total_bias_pct,
        pearson_r1  = met$mean_abs_pearson[1],
        pearson_r2  = met$mean_abs_pearson[2],
        max_grad    = res$max_grad,
        conv        = res$fit$convergence,
        nll         = res$fit$objective
      )
      all_fits[[key]] <- list(dat = dat, res = res, metrics = met)
    }
  }

  res_df <- bind_rows(results)

  cat("\n=== SUMMARY ===\n")
  print(res_df |> mutate(across(where(is.numeric), \(x) round(x, 2))))

  invisible(list(results = res_df, fits = all_fits))
}
