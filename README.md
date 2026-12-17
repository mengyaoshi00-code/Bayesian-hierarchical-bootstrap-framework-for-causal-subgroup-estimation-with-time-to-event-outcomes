# Subgroup survival simulation framework

This repository provides the standardization step of the simulation study for the Bayesian hierarchical bootstrap framework. The public examples use synthetic inputs. The full data generators, study-specific fitting configuration and replication scripts are omitted. The examples do not reproduce the manuscript tables.

Run from the repository root in base R. The two entry points support conditionally independent censoring and a dependent-censoring scenario. The file names retain the original naming convention.

- `sim_noninformative.R` defines `run_independent()`.
- `sim_informative.R` defines `run_dependent()`.
- `standardize.R` compares empirical averaging, within-group BB and fixed-M HBB.

Supply a simulated data frame and a function `fit_aft(dat, time, censoring)` that fits the outcome model once and returns a function of the subgroup label g. For each g, return a matrix with one row per posterior draw and one column per observation, in the original order. Each entry is the survival probability under treatment 1 minus that under treatment 0 evaluated at the same covariates and subgroup g. Use the intercept and treatment coefficient for g even when the covariates come from a different subgroup.

The following example illustrates the averaging step with artificial contrasts. No fitted model is required.

```r
source("standardize.R")
set.seed(101)
group <- rep(1:3, c(10, 20, 30))
x <- rnorm(length(group))
shift <- rnorm(500, 0.1, 0.05)
delta <- function(g) {
  baseline <- x + g/10
  plogis(outer(shift, baseline, "+")) -
    matrix(plogis(baseline), nrow=length(shift), ncol=length(x), byrow=TRUE)
}
standardize(group, delta, M=15)
```

HBB uses one pooled weight vector per posterior draw across all subgroups. Weights are common to both treatments. The output reports expected weight from other subgroups, posterior mean survival differences and central 95% intervals.
