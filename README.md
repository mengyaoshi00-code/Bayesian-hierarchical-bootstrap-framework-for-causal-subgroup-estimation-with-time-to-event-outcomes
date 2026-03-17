# Bayesian Hierarchical Bootstrap Framework for Causal Subgroup Estimation with Time-to-Event Outcomes

## Overview

This repository contains the code for a Bayesian causal inference framework that estimates
subgroup-specific treatment effects on time-to-event outcomes. The method combines:

- A **Bayesian log-normal accelerated failure time (AFT) model** fitted via Stan (RStan) to
  estimate posterior distributions of survival parameters
- A **Hierarchical Bayesian Bootstrap (HBB)** weighting scheme for causal g-computation,
  targeting subgroup-specific marginal risks while borrowing strength across subgroups
- **Multiple imputation** (MICE, m = 50) to handle missing baseline covariate values
- A **SLURM parallel computing** pipeline to run all 50 imputations simultaneously on a
  high-performance cluster

The motivating application is a cohort study of paediatric Primary Sclerosing Cholangitis
(PSC) patients, examining the causal effect of ursodeoxycholic acid (Urso) on disease
progression across four age-at-diagnosis subgroups (0–5, 6–10, 11–15, >15 years).

---

## Statistical Methods

### Bayesian AFT Model

For each imputed dataset, a log-normal AFT model is fitted with the following structure:

- **Outcome**: Time to liver transplant or death (months), right-censored
- **Treatment**: Ursodeoxycholic acid (Urso: Yes/No)
- **Subgroups**: Age at PSC diagnosis (K = 4 groups), with hierarchical treatment effects
- **Covariates**: IBD status (L1), large duct disease (L2), scaled log baseline GGT (L3),
  liver type PSC vs PSC-AIH (L4)
- **Hierarchical prior**: Treatment effects τ_k ~ Normal(μ_τ, σ_τ) across age subgroups

The likelihood separates events and censored observations for computational efficiency,
using `lognormal_lpdf` for events and `lognormal_lccdf` for censored times.

### Hierarchical Bayesian Bootstrap (HBB)

To estimate subgroup-specific marginal risks under each treatment arm, we use a
Hierarchical Bayesian Bootstrap weighting scheme. For each posterior draw and each
subgroup v:

1. Draw Dirichlet weights centred on the full-sample empirical distribution, with
   concentration α_v = N × M / n_v (where n_v is the subgroup sample size and M
   controls the strength of within-subgroup borrowing)
2. Upweight observations within the target subgroup
3. Compute weighted average of individual counterfactual risks F(t | A=1) and F(t | A=0)
4. Average across H = 100 HBB draws to stabilise the Monte Carlo estimate

Risk differences (RD = Risk under Urso − Risk under No Urso) are computed for each
posterior draw, yielding a full posterior distribution of the causal estimand.

### Multiple Imputation

Baseline GGT (log-transformed) was missing for a subset of patients. Missing values were
imputed using predictive mean matching (PMM) via the `mice` R package (m = 50,
maxit = 20). The imputation model used age group, Urso, IBD status, large duct disease,
liver type, follow-up time, and event indicator as predictors.

Posterior draws were pooled across all 50 imputed datasets, yielding a combined posterior
that propagates both parameter uncertainty and imputation uncertainty.

---

## Repository Structure

```
project/
│
├── make_mi_datasets_m50.R        # Step 1: data cleaning, MICE imputation, save datasets
├── run_one_mi_analysis_m50.R     # Step 2: Stan model + HBB for one imputed dataset
├── combine_mi_results_m50.R      # Step 3: pool draws, summarise, save CSV outputs
├── plot_mi_results_m50.R         # Step 4: generate all results plots
├── submit_psc_mi_m50.sh          # SLURM array job script (50 tasks in parallel)
│
├── sensitivity/
│   ├── sensitivity_1.R           # Sensitivity 1: complete case, no GGT adjustment
│   └── sensitivity_2.R           # Sensitivity 2: MI with same Stan model
│
├── data/
│   └── psc_ggt_reduced_dataset_v2.xlsx   # Raw data (not tracked in git)
│
└── results/
    └── mi_m50_objects/
        ├── mi_datasets/              # 50 completed imputed datasets (.rds)
        ├── mi_results/               # Per-imputation posterior draws (.rds)
        ├── plots/                    # All output plots (PNG + PDF)
        ├── pooled_summary_mi_m50.csv # Main results table
        ├── pooled_table_mi_m50_wide.csv  # Manuscript-ready wide table
        ├── mi_divergence_table_m50.csv   # MCMC diagnostics per imputation
        └── mi_densityplot_log_ggt0.png   # MICE diagnostic plots
```

---

## Requirements

### R packages

```r
install.packages(c(
  "dplyr", "tidyr", "mice", "readxl", "janitor",
  "rstan", "ggplot2", "scales", "parallel"
))
```

RStan requires a working C++ toolchain. See the
[RStan installation guide](https://github.com/stan-dev/rstan/wiki/RStan-Getting-Started)
for platform-specific instructions.

### Cluster environment (Narval, Compute Canada)

```bash
module load StdEnv/2023 r/4.3.1
export R_LIBS_USER="$HOME/R/library"
```

---

## Usage

### Local (desktop) — single combined script

For testing with reduced settings (m = 5 imputations, 2 Stan chains):

```bash
cd "path/to/project"
nohup Rscript psc_mi_local.R > run_$(date +%Y%m%d_%H%M%S).log 2>&1 &
```

Monitor progress:

```bash
tail -f run_*.log
```

### Cluster (Narval) — parallel pipeline

**Step 1**: Upload data and scripts

```bash
cd "path/to/project"
scp psc_ggt_reduced_dataset_v2.xlsx \
    make_mi_datasets_m50.R \
    run_one_mi_analysis_m50.R \
    combine_mi_results_m50.R \
    plot_mi_results_m50.R \
    submit_psc_mi_m50.sh \
    shimen25@narval.computecanada.ca:/project/def-kuan/shimen25/psc_mi_m50/
```

**Step 2**: Run MICE and save imputed datasets (once, on login node)

```bash
module --force purge
module load StdEnv/2023 r/4.3.1
export R_LIBS_USER="$HOME/R/library"
cd /project/def-kuan/shimen25/psc_mi_m50
Rscript make_mi_datasets_m50.R
```

**Step 3**: Submit parallel array job (50 imputations simultaneously)

```bash
sbatch submit_psc_mi_m50.sh
```

Monitor:

```bash
squeue -u shimen25
```

**Step 4**: Pool results (after all 50 tasks complete)

```bash
Rscript combine_mi_results_m50.R
```

Or submit automatically with dependency:

```bash
JOB=$(sbatch --parsable submit_psc_mi_m50.sh)
sbatch --dependency=afterok:$JOB \
  --wrap="
    module --force purge; module load StdEnv/2023 r/4.3.1
    export R_LIBS_USER=\$HOME/R/library
    cd /project/def-kuan/shimen25/psc_mi_m50
    Rscript combine_mi_results_m50.R
  " \
  --job-name=psc_combine --output=logs/combine_%j.out \
  --time=01:00:00 --mem=8G --account=def-kuan
```

**Step 5**: Generate plots

```bash
Rscript plot_mi_results_m50.R
```

**Step 6**: Download results

```bash
scp -r shimen25@narval.computecanada.ca:/project/def-kuan/shimen25/psc_mi_m50/mi_m50_objects/*.csv \
    path/to/local/results/
scp -r shimen25@narval.computecanada.ca:/project/def-kuan/shimen25/psc_mi_m50/mi_m50_objects/plots/ \
    path/to/local/results/
```

---

## Output Files

| File | Description |
|---|---|
| `pooled_summary_mi_m50.csv` | Full posterior summary: mean, median, 95% CrI, SD per subgroup / time / estimand |
| `pooled_table_mi_m50_wide.csv` | Manuscript-ready table: one column per estimand |
| `pooled_table_mi_m50.csv` | Long format: formatted as `mean (lo, hi)` |
| `mi_divergence_table_m50.csv` | Number of divergent transitions per imputation |
| `plots/risk_difference.png` | Risk difference point estimates + 95% CrI |
| `plots/absolute_risk.png` | Absolute risk under Urso vs No Urso |
| `plots/rd_posterior_density.png` | Full posterior density of risk difference |
| `plots/rd_over_time.png` | Risk difference trend across 12 / 24 / 36 months |
| `plots/divergences.png` | MCMC diagnostic: divergences per imputation |
| `mi_densityplot_log_ggt0.png` | MICE diagnostic: imputed vs observed density |
| `mi_stripplot_log_ggt0.png` | MICE diagnostic: imputed values per dataset |

---

## Estimands

For each age subgroup v ∈ {0–5, 6–10, 11–15, >15} and each time point
t ∈ {12, 24, 36} months, we report:

- **Risk under Urso**: E[F(t | A=1)] — marginal event probability if all patients received Urso
- **Risk under No Urso**: E[F(t | A=0)] — marginal event probability if no patients received Urso
- **Risk Difference**: E[F(t | A=1)] − E[F(t | A=0)] — causal contrast

All estimands are marginalised over the observed covariate distribution within each
subgroup using HBB weights, targeting a subgroup-specific average treatment effect (SATE).

---

## MCMC Settings

| Parameter | Value |
|---|---|
| Iterations per chain | 1500 |
| Warmup per chain | 750 |
| Chains | 4 |
| adapt_delta | 0.99 |
| max_treedepth | 15 |
| Posterior draws used | 1000 |
| HBB draws (H) | 100 |
| Borrowing strength (M) | 30 |

---

## Sensitivity Analyses

| Analysis | Description |
|---|---|
| **Sensitivity 1** | Complete case analysis removing baseline GGT from the adjustment set entirely |
| **Sensitivity 2** | Full MI analysis — same Stan model, posterior pooled across 50 imputed datasets |

---

## Notes

- The Stan model uses a local block in `transformed data` to pre-index events and
  censored observations for efficient likelihood evaluation
- All chains showed zero divergent transitions across all 50 imputations, indicating
  good posterior geometry and reliable inference
- Cluster wall time per imputation: approximately 1–3 hours depending on node load
- Total compute: 50 × 4 chains = 200 chain-runs, completed in parallel on Narval

---

## Contact

For questions about the code or methods, please contact the corresponding author.
