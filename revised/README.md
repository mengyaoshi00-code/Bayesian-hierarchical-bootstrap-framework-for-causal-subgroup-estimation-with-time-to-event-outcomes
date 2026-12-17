# Revised subgroup survival analysis

Use this directory for the revised AFT, BB and HBB analyses. The original scripts at the repository root are historical. All commands below run from this directory.

## Simulation

R with rstan and a supported C++ compiler is required. Install SeBR 1.1.0 for the optional sampled-concentration comparison.

```sh
Rscript simulation.R independent 6 1 independent-6-1.csv
Rscript simulation.R dependent 6 1 dependent-6-1.csv
```

Each call fits one simulated data set. Use scenario 1 through 6 and replicate 1 through 1000, with a distinct output path per call. The pairs of scenarios use decreasing, equal and front-heavy allocation respectively. Odd numbers select Gaussian covariates and even numbers select Gamma. The dependent setting includes an unobserved common cause of event and censoring times. The output reports survival differences at time 2 on the probability scale.

The same outcome draws enter empirical standardization, within-group BB, and HBB with M = 15. The intercept and treatment shift always belong to the subgroup being estimated, including at covariate values observed in other subgroups. Each iteration shares a pooled weight vector across subgroups and uses identical weights for both treatment levels. The estimated contrast uses full Dirichlet draws. The integrated column provides a mean-weight check. The compact BB implementation uses a separate random stream, so individual Monte Carlo summaries can differ slightly from archived runs. Pass archived BB contrast draws as a list of four vectors to standardize() for an exact BB comparison. The unchanged BART comparator is outside this compact workflow.

## Interval-censored application

No registry records or posterior files are distributed. Authorized users need cmdstanr with CmdStan, posterior, and SeBR 1.1.0. The input directory contains cohort.rds, a list with X (design matrix), G (integer subgroup indices from 1 through K), labels in index order, and D (the matching Stan data list defined in interval.stan). Time is in years. Observations without follow-up can contribute baseline covariates but must be absent from the likelihood indices. Supply log upper times for events, log lower times for interval events, and log last observation times for right censoring.

```sh
Rscript interval_fit.R INPUT_DIR
Rscript interval_gcomp.R INPUT_DIR OUTPUT_DIR
```

Skip fitting if INPUT_DIR already contains interval_fit.rds with posterior draws. The contrast is the difference in cumulative event probabilities at 6 and 9 months in percentage points, exposed minus unexposed. The primary analysis uses M = 30. The sensitivity analysis uses SeBR::concen_hbb, the concentration sampler used by hbb with sample_alphas enabled. Its default gamma prior has shape 30 times the number of groups and rate 1. The update uses group counts. It does not measure covariate similarity. Each outcome draw shares one pooled weight vector across groups, with 24 conditional weight draws per group. Each weight draw is reused across treatments and time points.
