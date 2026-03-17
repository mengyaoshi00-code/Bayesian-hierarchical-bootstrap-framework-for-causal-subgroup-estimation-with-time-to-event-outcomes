# Bayesian Hierarchical Bootstrap Framework for Causal Subgroup Estimation with Time-to-Event Outcomes

## Overview

This repository contains the code for a Bayesian causal inference framework that estimates
subgroup-specific treatment effects on time-to-event outcomes. The method combines:

- A **Bayesian AFT (accelerated failure time) model** fitted via Stan (RStan) to
  estimate posterior distributions of survival parameters under either a Weibull
  (simulation) or log-normal (application) event time distribution
- A **Hierarchical Bayesian Bootstrap (HBB)** weighting scheme for causal g-computation,
  targeting subgroup-specific marginal risks while borrowing strength across subgroups
- **Multiple imputation** (MICE, m = 50) to handle missing baseline covariate values
  in the applied analysis
- A **SLURM parallel computing** pipeline to run imputations and simulations simultaneously
  on a high-performance cluster

The motivating application is a cohort study of paediatric Primary Sclerosing Cholangitis
(PSC) patients, examining the causal effect of ursodeoxycholic acid (Urso) on disease
progression across four age-at-diagnosis subgroups (0-5, 6-10, 11-15, >15 years).

---

## Repository Structure

```
repo/
|
|-- README.md
|
|-- simulation/
|   |-- sim_combined_noninformative.R     # Main simulation: EMP/BB/HBB/BART-NP
|   |-- sim_combined_informative.R        # Sensitivity: informative censoring
|   |-- submit_combined_noninformative.sh # SLURM array job (non-informative)
|   +-- submit_combined_informative.sh    # SLURM array job (informative)
|
|-- application/
|   |-- make_mi_datasets_m50.R            # Step 1: data cleaning + MICE
|   |-- run_one_mi_analysis_m50.R         # Step 2: Stan + HBB per imputation
|   |-- combine_mi_results_m50.R          # Step 3: pool draws + CSV outputs
|   |-- plot_mi_results_m50.R             # Step 4: results plots
|   +-- submit_psc_mi_m50.sh             # SLURM array job (50 imputations)
|
|-- sensitivity/
|   |-- sensitivity_1.R                   # No GGT adjustment (complete case)
|   +-- sensitivity_2.R                   # MI with same Stan model
|
+-- data/
    +-- .gitkeep                          # Data not tracked -- see Data section
```

---

## Statistical Methods

### Bayesian AFT Model

A Weibull AFT model (simulation) or log-normal AFT model (application) is fitted with:

- **Hierarchical treatment effects**: tau_k ~ Normal(mu_tau, sigma_tau) across K subgroups,
  allowing partial pooling while permitting subgroup heterogeneity
- **Subgroup random effects**: gamma_k ~ Normal(0, sigma_gamma) for baseline stratum differences
- **Covariate adjustment**: centred continuous covariates to reduce posterior correlation
- **Efficient likelihood**: events and censored observations pre-indexed in
  `transformed data` for vectorised Stan computation

Under **non-informative censoring**, the likelihood conditions on event times only.
Under **informative (treatment-dependent) censoring**, a joint event + censoring
likelihood is used, with censoring parameters estimated as nuisance quantities.

### Hierarchical Bayesian Bootstrap (HBB)

For each posterior draw and each subgroup v, HBB:

1. Draws Dirichlet weights centred on the full-sample empirical distribution with
   concentration alpha_v = N x M / n_v, upweighting within-subgroup observations
2. Computes weighted counterfactual risks F(t | A=1) and F(t | A=0) under each arm
3. Averages over H = 50-100 HBB draws to stabilise Monte Carlo error

This targets a subgroup-specific average treatment effect (SATE) marginalised over
the within-subgroup covariate distribution, without requiring a separate propensity
score model.

**Competing methods** compared in simulation:

| Method   | Description |
|----------|-------------|
| EMP      | Empirical (within-stratum only) weights, parametric Stan AFT |
| BB       | Standard Bayesian bootstrap weights, parametric Stan AFT |
| HBB      | Hierarchical Bayesian bootstrap weights, parametric Stan AFT |
| BART-NP  | AFT-BART nonparametric (Henderson et al. 2020 / Hu et al. 2021), bootstrap CI |

### Multiple Imputation (Application Only)

Baseline GGT (log-transformed) was missing for a subset of PSC patients. Imputed using
predictive mean matching (PMM) via `mice` (m = 50, maxit = 20). Posterior draws are
pooled across all 50 imputed datasets, propagating both parameter and imputation
uncertainty.

---

## Simulation Study

### Design

Two censoring settings x 2 covariate settings x 3 stratum probability scenarios = 12
simulation scenarios, each run for 1,000 replications (100 SLURM jobs x 10 sims/job).

**Censoring settings:**

| Setting         | Description                                      | Stan likelihood        |
|-----------------|--------------------------------------------------|------------------------|
| Non-informative | C independent of treatment arm                   | Event-only             |
| Informative     | C treatment-dependent (psi = -0.1 log-scale shift) | Joint event + censoring |

**Covariate settings:**

| Setting  | L3 distribution                                 |
|----------|-------------------------------------------------|
| Gaussian | L3 ~ Normal(mu_v, 1), stratum-specific means    |
| Gamma    | L3 ~ Gamma(shape_v, 1), stratum-specific shapes |

**Stratum probability scenarios:**

| Scenario    | Stratum weights (1-4)    |
|-------------|--------------------------|
| Decreasing  | 0.40, 0.30, 0.20, 0.10   |
| Equal       | 0.25, 0.25, 0.25, 0.25   |
| Front-heavy | 0.40, 0.40, 0.10, 0.10   |

**True treatment effects (log-scale):** tau = (0.35, 0.15, 0, -0.25) across strata 1-4.

### Performance Metrics

- **Bias**: mean(estimate - true ATE)
- **RMSE**: root mean squared error
- **Coverage**: proportion of 95% intervals covering the true ATE
- **Mean width**: average credible/confidence interval width
- **Relative MSE**: MSE relative to HBB (lower = better than HBB)
- **Divergence rate**: proportion of Stan fits with any divergent transitions

### Running the Simulation

**Local test (single job, 10 sims):**

```bash
Rscript simulation/sim_combined_noninformative.R 1 10 ./results_noninformative
Rscript simulation/sim_combined_informative.R    1 10 ./results_informative
```

**Cluster (100 jobs x 10 sims = 1000 total):**

```bash
sbatch simulation/submit_combined_noninformative.sh
sbatch simulation/submit_combined_informative.sh
```

**Combine results after all jobs finish:**

```bash
Rscript combine_results.R ./results_noninformative
Rscript combine_results.R ./results_informative
```

### Simulation Settings

| Parameter       | Non-informative   | Informative       |
|-----------------|-------------------|-------------------|
| N per dataset   | 300               | 300               |
| Stan iterations | 1000 (500 warmup) | 2000 (1000 warmup)|
| Stan chains     | 2                 | 2                 |
| adapt_delta     | 0.99              | 0.99              |
| HBB draws (H)   | 50                | 50                |
| Borrowing (M)   | 30                | 30                |
| BART ndpost     | 1000              | 1000              |
| Bootstrap reps  | 1000              | 1000              |
| Base seed       | 77777             | 54321             |

---

## Application: PSC Cohort Analysis

### Running the Analysis

**Step 1**: Upload data and scripts to cluster

```bash
cd application/
scp psc_ggt_reduced_dataset_v2.xlsx \
    make_mi_datasets_m50.R run_one_mi_analysis_m50.R \
    combine_mi_results_m50.R plot_mi_results_m50.R \
    submit_psc_mi_m50.sh \
    shimen25@narval.computecanada.ca:/project/def-kuan/shimen25/psc_mi_m50/
```

**Step 2**: Run MICE and save imputed datasets

```bash
module --force purge && module load StdEnv/2023 r/4.3.1
export R_LIBS_USER="$HOME/R/library"
Rscript make_mi_datasets_m50.R
```

**Step 3**: Submit 50 parallel Stan jobs

```bash
sbatch submit_psc_mi_m50.sh
```

**Step 4**: Pool and summarise (with automatic dependency)

```bash
JOB=$(sbatch --parsable submit_psc_mi_m50.sh)
sbatch --dependency=afterok:$JOB \
  --wrap="cd /project/def-kuan/shimen25/psc_mi_m50 && Rscript combine_mi_results_m50.R" \
  --job-name=psc_combine --time=01:00:00 --mem=8G --account=def-kuan \
  --output=logs/combine_%j.out
```

**Step 5**: Generate plots and download

```bash
Rscript plot_mi_results_m50.R

scp -r narval:/project/def-kuan/shimen25/psc_mi_m50/mi_m50_objects/*.csv ./results/
scp -r narval:/project/def-kuan/shimen25/psc_mi_m50/mi_m50_objects/plots/ ./results/
```

### Application MCMC Settings

| Parameter           | Value |
|---------------------|-------|
| Stan iterations     | 1500 (750 warmup) |
| Stan chains         | 4     |
| adapt_delta         | 0.99  |
| max_treedepth       | 15    |
| Posterior draws used| 1000  |
| HBB draws (H)       | 100   |
| Borrowing (M)       | 30    |
| Imputations (m)     | 50    |

### Output Files

| File                              | Description |
|-----------------------------------|-------------|
| `pooled_summary_mi_m50.csv`       | Full posterior summary per subgroup / time / estimand |
| `pooled_table_mi_m50_wide.csv`    | Manuscript-ready wide table |
| `pooled_table_mi_m50.csv`         | Long format: mean (lo, hi) |
| `mi_divergence_table_m50.csv`     | Divergent transitions per imputation |
| `plots/risk_difference.png/.pdf`  | Risk difference + 95% CrI |
| `plots/absolute_risk.png/.pdf`    | Absolute risk Urso vs No Urso |
| `plots/rd_posterior_density.png/.pdf` | Posterior density of risk difference |
| `plots/rd_over_time.png/.pdf`     | Risk difference trend across time |

---

## Requirements

### R packages

```r
install.packages(c(
  "rstan", "dplyr", "tidyr", "mice",
  "readxl", "janitor", "ggplot2", "scales", "parallel"
))

# AFTrees (for BART-NP comparator in simulation only)
devtools::install_github("nchenderson/AFTrees")
```

RStan requires a working C++ toolchain. See the
[RStan installation guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started).

### Cluster (Narval, Compute Canada)

```bash
module load StdEnv/2023 r/4.3.1
export R_LIBS_USER="$HOME/R/library"
```

---

## Data

The PSC patient dataset (`psc_ggt_reduced_dataset_v2.xlsx`) is not included in this
repository due to patient confidentiality. Researchers wishing to access the data should
contact the corresponding author.

The simulation scripts are fully self-contained and generate synthetic data internally --
no external data files are required to reproduce the simulation results.

---

## Sensitivity Analyses

| Analysis              | Script                              | Description |
|-----------------------|-------------------------------------|-------------|
| Sensitivity 1         | `sensitivity/sensitivity_1.R`       | Complete case, GGT removed from adjustment |
| Sensitivity 2         | `sensitivity/sensitivity_2.R`       | MI analysis, same Stan model as main |
| Informative censoring | `simulation/sim_combined_informative.R` | Joint likelihood, psi = -0.1 |

---

## Notes

- Zero divergent transitions were observed across all 50 imputations in the PSC
  application, indicating reliable posterior geometry
- The Stan `transformed data` block pre-indexes events and censored observations to
  avoid repeated conditional checks inside the model block, improving sampling efficiency
- Simulation base seeds differ between non-informative (77777) and informative (54321)
  scripts to ensure independent replication streams
- Cluster wall time: ~1-3 hours per imputation (application); ~2-4 hours per simulation
  job depending on scenario and node load

---

## Citation

If you use this code, please cite:

> [Your citation here]

---

## Contact

For questions about the code or methods, please contact the corresponding author.
