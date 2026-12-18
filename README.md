# Bayesian hierarchical bootstrap for subgroup survival contrasts

This repository implements the hierarchical Weibull accelerated failure time (AFT) model and posterior g-computation for right-censored survival data. It accompanies *Bayesian hierarchical bootstrap framework for causal subgroup estimation with a time-to-event outcome*.

The code starts with an existing data set. It estimates survival under treatment 1 minus survival under treatment 0 in each subgroup. A positive contrast means higher survival under treatment 1 at the chosen time. The repository covers the estimation step of the simulation study. It omits data generation, study data, batch replication scripts and the separate BART comparison.

## Choose the analysis

| Setting in the manuscript | Entry point | Fitted likelihood |
| --- | --- | --- |
| Conditionally independent censoring (primary analysis) | [conditionally_independent_censoring.R](conditionally_independent_censoring.R) | Event time, accounting for right censoring |
| Conditionally dependent censoring (sensitivity analysis) | [conditionally_dependent_censoring.R](conditionally_dependent_censoring.R) | Event time and a separate Weibull censoring time model |

The names describe the assumptions or conditions under which the input data were collected or simulated. In the sensitivity analysis the two fitted processes have independent priors and no shared latent effect. Fitting the censoring process leaves the marginal event-time posterior unchanged for the same input data, up to Monte Carlo error. The analysis measures performance in the presence of residual dependence. It does not correct for an unobserved common cause of both times.

## Fit the model

Run R from the repository root with **rstan** and a working C++ toolchain. The code was tested with R 4.4.3 and rstan 2.32.7. Each row of the input file represents one observation.

| Column | Meaning |
| --- | --- |
| `time` | Positive observed follow-up time, in the same units as the evaluation time |
| `event` | 1 for an observed event, 0 for right censoring |
| `treatment` | 1 for intervention, 0 for control |
| `group` | Observed subgroup label |
| `L1`, `L2`, `L3` | Numeric baseline covariates. Supply a different set of column names with `covariates` if needed. |

```r
source("conditionally_independent_censoring.R")
dat <- read.csv("your_observations.csv")
primary <- run_conditionally_independent(dat, time = 2, M = 15)
primary$summary
print(primary$fit$stanfit, pars = c("gamma_g", "tau_g", "shape_T"))
```

For the second setting, supply the corresponding input file. The same compiled Stan model can be reused.

```r
source("conditionally_dependent_censoring.R")
dat_dep <- read.csv("your_sensitivity_observations.csv")
sensitivity <- run_conditionally_dependent(
  dat_dep, time = 2, M = 15, model = primary$fit$stanfit@stanmodel
)
sensitivity$summary
```

The defaults use two chains of 2,000 iterations each, including 1,000 warmup iterations. Check convergence and sampler diagnostics before interpreting the results. To change the reference size or evaluation time, reuse the fitted posterior.

```r
other_M <- g_compute(primary$fit, time = 2, M = 10)
result <- g_compute(primary$fit, time = 2, M = 15, keep_draws = TRUE)
result$summary
head(result$draws[[1]])
```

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

Each estimator averages the paired survival differences using common weights for both treatments. The output reports the posterior mean and central 95% credible interval on the probability scale. For HBB, `outside_weight` is the expected total weight $b_g$ assigned to other subgroups. `D_g` compares the mean fitted contrast over covariates from other subgroups with the mean within the target subgroup (other minus target). After averaging over the weights, the HBB and BB means differ by $b_g D_g$. The `integrated_mean` column checks this identity. Credible intervals use the full weight draws.

## Check the calculations

Run `Rscript checks.R` from the repository root. These base R checks use fixed predictions to verify the Weibull transformation, target subgroup parameters, common pooled weights and integrated contrasts. They require no input files or Stan compilation.
