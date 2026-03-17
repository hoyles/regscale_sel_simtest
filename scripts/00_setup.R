# Load packages and source all R/ functions.
# Source this at the top of every other script.

library(tidyverse)
library(RTMB)

r_files <- c(
  "utils.R",
  "params.R",
  "om.R",
  "om_checks.R",
  "em_setup.R",
  "rtmb_model.R",
  "em_diag.R",
  "fit.R",
  "metrics.R",
  "experiment.R",
  "plots.R"
)

for (f in r_files) source(file.path("R", f))
