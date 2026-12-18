# Primary analysis under conditionally independent right censoring.
source("fit_aft.R")

run_conditionally_independent <- function(dat, covariates = c("L1", "L2", "L3"),
                                          time = 2, M = 15, seed = 101L, ...) {
  fit <- fit_aft(dat, covariates, fit_censoring = FALSE, seed = seed, ...)
  list(fit = fit, summary = g_compute(fit, time, M, seed))
}
