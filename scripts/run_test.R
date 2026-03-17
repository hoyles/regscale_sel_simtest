source("R/regional_scaling_sim.R")

# Check OM
dat <- run_om(make_params("growth"))
check_om(dat)

# Quick single-rep test
out <- run_experiment(nrep = 1, scenarios = "growth",
                      configs = default_configs()[c("selftest_regional", 
                                                     "uniform_sel", 
                                                     "region_sel")])