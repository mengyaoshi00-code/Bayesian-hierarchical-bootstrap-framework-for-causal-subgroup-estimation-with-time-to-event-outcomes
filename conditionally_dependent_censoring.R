# Sensitivity analysis for input data with conditionally dependent censoring.
# The two working likelihoods omit the unobserved common cause of both times.
source("fit_aft.R")

run_conditionally_dependent <- function(dat, covariates = c("L1", "L2", "L3"),
                                        time = 2, M = 15, seed = 101L, ...) {
  fit <- fit_aft(dat, covariates, fit_censoring = TRUE, seed = seed, ...)
  list(fit = fit, summary = g_compute(fit, time, M, seed))
}
