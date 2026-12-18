# Section 3 · Simulation study

This is the analysis portion of the simulation scripts for the Bayesian hierarchical bootstrap study. Each run compares **EMP**, **BB** and **HBB** in four subgroups using one hierarchical Weibull AFT fit. The data generators and simulation inputs are omitted.

## Run the analysis

Use R with rstan and a working C++ toolchain. From the repository root, supply a censoring setting, an existing CSV file, a seed and a new output path.

```sh
Rscript fit_aft.R conditionally_independent_censoring input1.csv 101 results1.csv
Rscript fit_aft.R conditionally_dependent_censoring input2.csv 102 results2.csv
```

Each input has one row per observation. The original column names are `V` (subgroup 1 through 4), `A` (treatment 0 or 1), `time` (observed follow-up), `delta` (1 for an observed event and 0 for right censoring), and `L1`, `L2`, `L3` (baseline covariates). All four subgroups must be represented.

For each allocation, the Gaussian and Gamma inputs use the same analysis within a censoring setting.

| Covariates | Conditionally independent censoring | Conditionally dependent censoring |
| --- | --- | --- |
| Gaussian | `conditionally_independent_censoring` | `conditionally_dependent_censoring` |
| Gamma | `conditionally_independent_censoring` | `conditionally_dependent_censoring` |

The primary analysis uses [weibull_aft.stan](weibull_aft.stan). The second setting uses [weibull_aft_with_censoring.stan](weibull_aft_with_censoring.stan), which also fits a separate censoring model. The two models omit the unobserved common cause of event and censoring times in the second setting.

## Subgroup comparison

[standardize.R](standardize.R) estimates survival under treatment 1 minus survival under treatment 0 at time 2. All predictions for a target subgroup use its own intercept and treatment coefficient. EMP gives equal weight to observations in the subgroup. BB assigns random weights within that subgroup. HBB uses a reference size of 15 and shares the pooled weights across all four subgroups at each posterior draw.

Each output contains 12 rows with the subgroup size, method, expected external weight, posterior mean, mean integrated over the bootstrap weights, 95% credible interval and fit diagnostics. The script also accepts previously saved BB draws through the optional `bb_draws` argument of `standardize()`.
