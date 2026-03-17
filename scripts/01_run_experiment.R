# Run the full scenario x config experiment grid and save results.
# Working directory must be the project root.

source("scripts/00_setup.R")

out <- run_experiment()

dir.create("results", showWarnings = FALSE)
saveRDS(out, "results/experiment_out.rds")

cat("\nResults saved to results/experiment_out.rds\n")
