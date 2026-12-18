# Bayesian hierarchical bootstrap for subgroup survival contrasts

## Section 3 · Simulation study

The public code compares **EMP**, **BB** and **HBB** on existing simulated data. All three estimators use the same hierarchical Weibull accelerated failure time (AFT) fit for each data set. Each estimates the subgroup survival probability under treatment 1 minus that under treatment 0 at time 2. The reference size for HBB is fixed at 15.

For a given subgroup allocation, the example pairs each of the two covariate settings with each of the two censoring settings. Each input contains four subgroups. Repeat the comparison for decreasing, equal or front-heavy allocation by supplying the corresponding files. The repository contains no input data or data generation scripts.

| Setting in the manuscript | Entry point | Fitted likelihood |
| --- | --- | --- |
| Conditionally independent censoring (primary analysis) | [conditionally_independent_censoring.R](conditionally_independent_censoring.R) | Event time, accounting for right censoring |
| Conditionally dependent censoring (sensitivity analysis) | [conditionally_dependent_censoring.R](conditionally_dependent_censoring.R) | Event time and a separate Weibull censoring time model |

In the second setting the fitted event and censoring models have separate parameters and independent priors. The model omits the shared latent variable that induces residual dependence in the simulated data.

## Input

Run R from the repository root with **rstan** and a working C++ toolchain. The code was tested with R 4.4.3 and rstan 2.32.7. Each row of the input file represents one observation.

| Column | Meaning |
| --- | --- |
| `time` | Positive observed follow-up time, in the same units as the evaluation time |
| `event` | 1 for an observed event, 0 for right censoring |
| `treatment` | 1 for intervention, 0 for control |
| `group` | Observed subgroup label |
| `L1`, `L2`, `L3` | Numeric baseline covariates. Supply a different set of column names with `covariates` if needed. |

## Compare the three estimators

Supply the four CSV files named below, or replace the names with your own paths. The example compiles the Stan model once and fits it separately to each input.

```r
source("conditionally_independent_censoring.R")
source("conditionally_dependent_censoring.R")
model <- rstan::stan_model("weibull_aft.stan", auto_write = FALSE)

comparison <- function(file, run) {
  dat <- read.csv(file)
  stopifnot(length(unique(dat$group)) == 4L)
  fit <- run(dat, time = 2, M = 15, model = model)
  fit$summary[, c("group", "size", "method", "estimate", "lower", "upper")]
}

results <- list(
  gaussian_independent = comparison("gaussian_independent.csv", run_conditionally_independent),
  gamma_independent   = comparison("gamma_independent.csv", run_conditionally_independent),
  gaussian_dependent  = comparison("gaussian_dependent.csv", run_conditionally_dependent),
  gamma_dependent     = comparison("gamma_dependent.csv", run_conditionally_dependent)
)
results
```

Each comparison returns 12 rows, one per subgroup and estimator, with posterior means and central 95% credible intervals on the probability scale. The defaults use two chains of 2,000 iterations each, including 1,000 warmup iterations. Check sampler diagnostics before interpreting the results.

## From the fitted model to subgroup contrasts

[weibull_aft.stan](weibull_aft.stan) specifies the priors and likelihood. The event model has a common covariate coefficient vector and hierarchical subgroup intercepts and treatment shifts. For target subgroup $g$ and treatment $a$, [fit_aft.R](fit_aft.R) evaluates

$$
\eta_{gi}(a) = \alpha_T + \gamma_g + (X_i-\bar X)^\top\beta + a\tau_g,
\qquad
s_{gi}(a) = \frac{\exp\{\eta_{gi}(a)\}}{\Gamma(1+1/\kappa)}.
$$

The conditional survival probability is $\exp\{-(t/s_{gi}(a))^\kappa\}$. Both predictions use the intercept and treatment shift of the **target subgroup** even when the covariate vector comes from another subgroup.

[standardize.R](standardize.R) uses the same AFT draws for all three estimators. EMP averages over observations in the subgroup with equal weights. BB draws Dirichlet weights over those observations. HBB draws one pooled vector $\pi$ per posterior draw and shares it across all subgroups. With $\alpha_g=nM/n_g$, the conditional HBB weights follow

$$
\omega_g \mid \pi \sim \operatorname{Dirichlet}\!\left(
  \alpha_g\pi_1 + \mathbf{1}\{G_1=g\},\ldots,
  \alpha_g\pi_n + \mathbf{1}\{G_n=g\}
\right).
$$

Both treatment predictions use the same weights. BB and HBB intervals include the variation from the bootstrap draws.
