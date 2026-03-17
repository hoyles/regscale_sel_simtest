# Model fitting wrapper

#' Fit the EM to simulated data.
#'
#' Builds the RTMB objective, optimises with nlminb, and runs the
#' diagnostic forward model at the solution.
#'
#' @param dat    Output from run_om().
#' @param config Named list: uniform_sel, est_movement, comp_weight, scaling.
#' @return List with fit (nlminb output), em (run_em_diag output),
#'   obj (RTMB ADFun), opt_pars, and max_grad.
fit_model <- function(dat, config) {
  tmb <- make_rtmb_obj(dat, config)
  obj <- tmb$obj

  opt <- tryCatch(
    nlminb(obj$par, obj$fn, obj$gr,
           control = list(eval.max = 2000, iter.max = 1500, rel.tol = 1e-10)),
    error = function(e) list(convergence = 99, objective = Inf, par = obj$par)
  )

  opt_pars <- obj$env$parList(x = opt$par)
  em       <- run_em_diag(opt_pars, dat, config)

  list(
    fit      = opt,
    em       = em,
    obj      = obj,
    opt_pars = opt_pars,
    max_grad = max(abs(obj$gr(opt$par)))
  )
}
