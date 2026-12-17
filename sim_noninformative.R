# This interface accepts a simulated data set and a user-supplied AFT fitter.
# The fitter returns a function delta(g) based on a single set of posterior draws.
source("standardize.R")
run_independent <- function(dat, fit_aft, t=2, M=15) {
  stopifnot(all(c("group","time","event","treatment") %in% names(dat)))
  delta <- fit_aft(dat, time=t, censoring="independent")
  standardize(dat$group, delta, M)
}
