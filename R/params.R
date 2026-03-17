# Simulation parameter definitions

#' Build parameter list for a given scenario.
#'
#' @param scenario One of "growth", "availability", or "movement".
#'   - growth:       Linf/K differ between regions
#'   - availability: length-selectivity differs between regions
#'   - movement:     ontogenetic migration R1 -> R2 with age
make_params <- function(scenario = c("growth", "availability", "movement")) {
  scenario <- match.arg(scenario)
  nage <- 15; nyear <- 30; ages <- 1:nage

  lbin_lo  <- seq(20, 200, by = 10)
  nbin     <- length(lbin_lo)
  lbin_hi  <- c(lbin_lo[-1], Inf)
  lbin_mid <- c(lbin_lo[-nbin] + 5, lbin_lo[nbin] + 10)

  p <- list(
    nage = nage, nyear = nyear, nreg = 2, ages = ages,
    nbin = nbin, lbin_lo = lbin_lo, lbin_hi = lbin_hi, lbin_mid = lbin_mid,
    M         = 0.2,
    Linf      = c(170, 170),
    K         = c(0.2, 0.2),
    t0        = -0.5,
    cv_la     = 0.10,
    cv_grow   = 0.30,
    a_lw      = 2.5e-5,
    b_lw      = 3.0,
    mat50     = 3,
    h         = 0.75,
    R0        = c(0.6, 0.4),
    sel_L50   = c(90, 90),
    sel_L95   = c(120, 120),
    move      = make_move_array(nage, rep(0.1, nage), rep(0.1, nage)),
    Fmult     = c(0.15, 0.20),
    scenario  = scenario
  )

  if (scenario == "growth") {
    p$Linf <- c(155, 190)
    p$K    <- c(0.25, 0.15)
  }

  if (scenario == "availability") {
    p$sel_L50 <- c(90, 120)
    p$sel_L95 <- c(120, 150)
  }

  if (scenario == "movement") {
    p$R0   <- c(0.9, 0.1)
    p$move <- make_move_array(nage,
                              0.4 * plogis(1.2 * (ages - 6)),
                              rep(0.05, nage))
  }

  p
}
