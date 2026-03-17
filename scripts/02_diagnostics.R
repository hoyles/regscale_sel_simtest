# Diagnostic and comparison plots.
# Run after 01_run_experiment.R has saved results.

source("scripts/00_setup.R")

out <- readRDS("results/experiment_out.rds")

dir.create("figures", showWarnings = FALSE)

# ---- Single-scenario OM checks ----
dat_growth <- run_om(make_params("growth"))
check_om(dat_growth)

png("figures/om_checks_growth.png", width = 1200, height = 900)
plot_om_checks(dat_growth)
dev.off()

png("figures/alk_growth.png", width = 1200, height = 900)
plot_ALK(dat_growth)
dev.off()

# ---- OM overview by scenario ----
for (sc in c("growth", "availability", "movement")) {
  png(paste0("figures/om_", sc, ".png"), width = 1400, height = 800)
  plot_om(run_om(make_params(sc)), title = sc)
  dev.off()
}

# ---- EM diagnostics (growth scenario) ----
png("figures/em_growth_scaled_uniform.png", width = 1200, height = 1200)
plot_em(out$fits$growth_scaled_uniform_sel, "Growth / Scaled+Uniform")
dev.off()

png("figures/comp_growth_yr25.png", width = 900, height = 450)
plot_comp(out$fits$growth_scaled_uniform_sel, 25, "Scaled+Uniform")
dev.off()

# ---- Config comparisons ----

# No scaling: uniform vs regional selectivity
png("figures/compare_growth_uniform_vs_region.png", width = 1200, height = 900)
plot_compare(out$fits$growth_uniform_sel, out$fits$growth_region_sel,
             "Uniform", "Regional")
dev.off()

# With scaling: uniform vs regional selectivity
png("figures/compare_growth_scaled_uniform_vs_region.png", width = 1200, height = 900)
plot_compare(out$fits$growth_scaled_uniform_sel, out$fits$growth_scaled_region_sel,
             "Scaled+Uniform", "Scaled+Regional")
dev.off()

# Effect of scaling: regional sel without vs with scaling
png("figures/compare_growth_scaling_effect.png", width = 1200, height = 900)
plot_compare(out$fits$growth_region_sel, out$fits$growth_scaled_region_sel,
             "No scaling", "With scaling")
dev.off()

cat("Figures saved to figures/\n")
