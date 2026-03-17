## =========================================================
## sim_informative.R
## Simulation study — informative (treatment-dependent) censoring
## Methods: EMP / BB / HBB with Bayesian Weibull AFT (Stan)
##          Joint event + censoring likelihood
##
## Censoring design:
##   log C^a_i = alpha_C + psi*a + beta_C*X + eps_C
##   psi = -0.1: treated arm censored slightly earlier
##   Stan uses JOINT likelihood to account for non-ancillary censoring
##
## Usage:
##   Rscript sim_informative.R <array_index> <n_sim_per_job> <out_dir>
##
## Example (single run):
##   Rscript sim_informative.R 1 10 ./results_informative
##
## Example (cluster array, 100 jobs x 10 sims = 1000 total):
##   sbatch submit_combined_informative.sh
## =========================================================

suppressPackageStartupMessages({
  library(rstan)
  library(dplyr)
})

rstan_options(auto_write = TRUE)
options(mc.cores = 1L)

## ---------------------------------------------------------
## Parse command-line arguments
## ---------------------------------------------------------
args          <- commandArgs(trailingOnly = TRUE)
array_index   <- as.integer(args[1])
n_sim_per_job <- as.integer(args[2])
out_dir       <- args[3]

if (is.na(array_index))   array_index   <- 1L
if (is.na(n_sim_per_job)) n_sim_per_job <- 10L
if (is.na(out_dir))       out_dir       <- "./results_informative"

dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat(sprintf(
  "Job index: %d | Sims per job: %d | Output: %s\n",
  array_index, n_sim_per_job, out_dir
))

## ---------------------------------------------------------
## Global settings
## ---------------------------------------------------------
CENSORING  <- "informative"
N          <- 300L
K          <- 4L
T_EVAL     <- 2
H          <- 50L
M          <- 30L
STAN_ITER  <- 2000L
STAN_WARM  <- 1000L
STAN_CHAIN <- 2L
BASE_SEED  <- 54321L

job_seed <- BASE_SEED + (array_index - 1L) * 100000L

## ---------------------------------------------------------
## Scenarios — same 6 as non-informative
## ---------------------------------------------------------
scenarios <- expand.grid(
  setting        = c("gaussian", "gamma"),
  probs_scenario = c("decreasing", "equal", "front_heavy"),
  stringsAsFactors = FALSE
)

## ---------------------------------------------------------
## Stratum probability scenarios
## ---------------------------------------------------------
get_stratum_probs <- function(probs_scenario, K = 4) {
  probs <- switch(probs_scenario,
    "decreasing"  = c(0.40, 0.30, 0.20, 0.10),
    "equal"       = c(0.25, 0.25, 0.25, 0.25),
    "front_heavy" = c(0.40, 0.40, 0.10, 0.10),
    stop(paste("Unknown probs_scenario:", probs_scenario))
  )
  probs[1:K] / sum(probs[1:K])
}

## ---------------------------------------------------------
## Data generation — informative (treatment-dependent) censoring
##
## Event times identical to non-informative script.
## Censoring: log C^a_i = alpha_C + PSI*a + beta_C*X + eps_C
##   PSI = -0.1: treated patients censored slightly earlier
## ---------------------------------------------------------
PSI <- -0.1

simulate_informative <- function(n = 300, K = 4, seed = 123,
                                 setting = "gaussian",
                                 probs_scenario = "decreasing",
                                 shape_T = 1.5, shape_C = 1.2) {
  set.seed(seed)
  probs <- get_stratum_probs(probs_scenario, K)
  V     <- sample(1:K, n, replace = TRUE, prob = probs)

  L1 <- rnorm(n, 0, 1)
  L2 <- rnorm(n, 0, 1)
  L3 <- if (setting == "gaussian")
    rnorm(n, mean = c(-1.5, 0, 1, 2.5)[1:K][V], sd = 1)
  else
    rgamma(n, shape = c(8, 5.67, 3.33, 1)[1:K][V], rate = 1)

  eta_A_v <- c(0, -0.2, 0.2, 0.3)[1:K]
  beta_A  <- c(0.1, 0.1, 0.15)
  A <- rbinom(n, 1, plogis(eta_A_v[V] + beta_A[1]*L1 +
                             beta_A[2]*L2 + beta_A[3]*L3))

  alpha_T  <- 1.5
  gamma_v  <- c(0, 0.1, -0.1, 0.2)[1:K]
  beta_T   <- c(0.20, 0.15, 0.10)
  tau_true <- c(0.35, 0.15, 0, -0.25)[1:K]

  eta_T0 <- alpha_T + gamma_v[V] + beta_T[1]*L1 + beta_T[2]*L2 + beta_T[3]*L3
  eta_T1 <- eta_T0 + tau_true[V]
  T0 <- rweibull(n, shape_T, exp(eta_T0) / gamma(1 + 1/shape_T))
  T1 <- rweibull(n, shape_T, exp(eta_T1) / gamma(1 + 1/shape_T))

  alpha_C <- 2.5
  beta_C  <- c(0.05, 0.05, 0.03)
  eta_C0  <- alpha_C + beta_C[1]*L1 + beta_C[2]*L2 + beta_C[3]*L3
  eta_C1  <- eta_C0 + PSI

  C0 <- rweibull(n, shape_C, exp(eta_C0) / gamma(1 + 1/shape_C))
  C1 <- rweibull(n, shape_C, exp(eta_C1) / gamma(1 + 1/shape_C))

  T_obs <- ifelse(A == 1, T1, T0)
  C_obs <- ifelse(A == 1, C1, C0)
  time  <- pmin(T_obs, C_obs)
  delta <- as.integer(T_obs <= C_obs)

  dat <- data.frame(id = 1:n, V = V, L1 = L1, L2 = L2, L3 = L3,
                    A = A, time = time, delta = delta, T0 = T0, T1 = T1)
  attr(dat, "tau_true")       <- tau_true
  attr(dat, "shape_T")        <- shape_T
  attr(dat, "shape_C")        <- shape_C
  attr(dat, "psi")            <- PSI
  attr(dat, "setting")        <- setting
  attr(dat, "censoring")      <- "informative"
  attr(dat, "probs_scenario") <- probs_scenario
  dat
}

## ---------------------------------------------------------
## Stan model — joint event + censoring likelihood
##
## For events (delta=1):   f_T(t|A,X) * S_C(t|A,X)
## For censored (delta=0): S_T(t|A,X) * f_C(t|A,X)
##
## Censoring parameters phi = (alpha_C, psi, c1, c2, c3, kappa_C)
## are nuisance — only event parameters drive g-computation.
## ---------------------------------------------------------
stan_code_informative <- "
data {
  int<lower=1> N; int<lower=1> K;
  vector<lower=0>[N] time;
  array[N] int<lower=0,upper=1> delta;
  vector[N] L1; vector[N] L2; vector[N] L3;
  array[N] int<lower=0,upper=1> A;
  array[N] int<lower=1,upper=K> V;
}
transformed data {
  vector[N] L1c = L1 - mean(L1);
  vector[N] L2c = L2 - mean(L2);
  vector[N] L3c = L3 - mean(L3);
  int n_e = sum(delta); int n_c = N - n_e;
  array[n_e] int idx_e; array[n_c] int idx_c;
  {
    int je = 0; int jc = 0;
    for (i in 1:N) {
      if (delta[i] == 1) { je += 1; idx_e[je] = i; }
      else               { jc += 1; idx_c[jc] = i; }
    }
  }
}
parameters {
  real alpha_T; real<lower=0.01> sigma_gamma; vector[K] gamma_raw;
  real b1; real b2; real b3;
  real mu_tau; real<lower=0.01> sigma_tau; vector[K] tau_raw;
  real<lower=0.8,upper=2.5> shape_T;
  real alpha_C; real c1; real c2; real c3;
  real psi;
  real<lower=0.8,upper=2.0> shape_C;
}
transformed parameters {
  vector[K] gamma_v = sigma_gamma * gamma_raw;
  vector[K] tau_v   = mu_tau + sigma_tau * tau_raw;
  vector[N] eta_T0; vector[N] eta_T1;
  vector[N] eta_C0; vector[N] eta_C1;
  for (i in 1:N) {
    eta_T0[i] = alpha_T + gamma_v[V[i]] + b1*L1c[i] + b2*L2c[i] + b3*L3c[i];
    eta_T1[i] = eta_T0[i] + tau_v[V[i]];
    eta_C0[i] = alpha_C + c1*L1c[i] + c2*L2c[i] + c3*L3c[i];
    eta_C1[i] = eta_C0[i] + psi;
  }
}
model {
  alpha_T ~ normal(1.5,1); sigma_gamma ~ exponential(5);
  gamma_raw ~ std_normal();
  b1 ~ normal(0,0.5); b2 ~ normal(0,0.5); b3 ~ normal(0,0.5);
  mu_tau ~ normal(0,0.5); sigma_tau ~ exponential(5);
  tau_raw ~ std_normal(); shape_T ~ normal(1.5,0.3);
  alpha_C ~ normal(2.5,1);
  c1 ~ normal(0,0.3); c2 ~ normal(0,0.3); c3 ~ normal(0,0.3);
  psi ~ normal(0,0.3);
  shape_C ~ normal(1.2,0.3);
  {
    vector[n_e] t_e = time[idx_e];
    vector[n_e] lp_Te; vector[n_e] lp_Ce;
    for (j in 1:n_e) { int i = idx_e[j];
      lp_Te[j] = A[i]==1 ? eta_T1[i] : eta_T0[i];
      lp_Ce[j] = A[i]==1 ? eta_C1[i] : eta_C0[i]; }
    target += weibull_lpdf(t_e  | shape_T, exp(lp_Te - lgamma(1+1/shape_T)));
    target += weibull_lccdf(t_e | shape_C, exp(lp_Ce - lgamma(1+1/shape_C)));

    vector[n_c] t_c = time[idx_c];
    vector[n_c] lp_Tc; vector[n_c] lp_Cc;
    for (j in 1:n_c) { int i = idx_c[j];
      lp_Tc[j] = A[i]==1 ? eta_T1[i] : eta_T0[i];
      lp_Cc[j] = A[i]==1 ? eta_C1[i] : eta_C0[i]; }
    target += weibull_lccdf(t_c | shape_T, exp(lp_Tc - lgamma(1+1/shape_T)));
    target += weibull_lpdf(t_c  | shape_C, exp(lp_Cc - lgamma(1+1/shape_C)));
  }
}
generated quantities {
  vector[K] treatment_effects = tau_v;
  vector[N] eta_baseline      = eta_T0;
  real kappa                  = shape_T;
  real psi_est                = psi;
}
"

## ---------------------------------------------------------
## Stan helpers
## ---------------------------------------------------------
prep_stan_data <- function(dat) {
  list(N = nrow(dat), K = length(unique(dat$V)),
       time = pmax(dat$time, 1e-8), delta = as.integer(dat$delta),
       L1 = dat$L1, L2 = dat$L2, L3 = dat$L3,
       A = as.integer(dat$A), V = as.integer(dat$V))
}

init_stan_informative <- function(K) {
  function() list(
    alpha_T = 1.5, sigma_gamma = 0.15, gamma_raw = rnorm(K, 0, 0.1),
    b1 = 0.2, b2 = 0.15, b3 = 0.1,
    mu_tau = 0.05, sigma_tau = 0.2, tau_raw = rnorm(K, 0, 0.1),
    shape_T = 1.5,
    alpha_C = 2.5, c1 = 0.05, c2 = 0.05, c3 = 0.03,
    psi = -0.1, shape_C = 1.2
  )
}

## ---------------------------------------------------------
## Weibull survival helper
## ---------------------------------------------------------
weibull_surv <- function(t, eta, kappa) {
  exp(-(t / exp(eta - lgamma(1 + 1/kappa)))^kappa)
}

## ---------------------------------------------------------
## Weight functions: EMP / BB / HBB
## ---------------------------------------------------------
draw_emp_weights <- function(V, v, N) {
  w <- rep(0, N); idx <- which(V == v)
  if (length(idx) > 0) w[idx] <- 1 / length(idx)
  w
}

draw_bb_weights <- function(V, v, N) {
  w <- rep(0, N); idx <- which(V == v)
  if (length(idx) > 0) { g <- rgamma(length(idx), 1, 1); w[idx] <- g / sum(g) }
  w
}

draw_hbb_weights <- function(V, v, N, M = 30) {
  idx <- which(V == v); n_v <- length(idx)
  if (n_v == 0) return(rep(1/N, N))
  alpha_v  <- (N * M) / n_v
  pi0      <- rgamma(N, 1, 1); pi0 <- pi0 / sum(pi0)
  eta      <- alpha_v * pi0; eta[idx] <- eta[idx] + 1
  w        <- rgamma(N, eta, 1); w / sum(w)
}

## ---------------------------------------------------------
## Population ATE (truth) — defined by event process only
## ---------------------------------------------------------
compute_population_ate <- function(v, t_eval, setting = "gaussian",
                                   n_mc = 200000) {
  set.seed(99999)
  L1 <- rnorm(n_mc, 0, 1); L2 <- rnorm(n_mc, 0, 1)
  L3 <- if (setting == "gaussian")
    rnorm(n_mc, c(-1.5, 0, 1, 2.5)[v], 1)
  else
    rgamma(n_mc, c(8, 5.67, 3.33, 1)[v], 1)
  alpha_T  <- 1.5; gamma_v <- c(0, 0.1, -0.1, 0.2)
  beta_T   <- c(0.20, 0.15, 0.10); tau_true <- c(0.35, 0.15, 0, -0.25)
  eta_0    <- alpha_T + gamma_v[v] + beta_T[1]*L1 + beta_T[2]*L2 + beta_T[3]*L3
  mean(weibull_surv(t_eval, eta_0 + tau_true[v], 1.5) -
       weibull_surv(t_eval, eta_0, 1.5))
}

precompute_population_ates <- function(t_eval = 2, setting = "gaussian") {
  sapply(1:4, function(v) compute_population_ate(v, t_eval, setting))
}

## ---------------------------------------------------------
## G-computation: EMP / BB / HBB
## Uses only event model posterior (theta) — censoring
## parameters (phi) are nuisance and do not enter here
## ---------------------------------------------------------
gcomp_hte <- function(dat, fit, t_eval = 2, H = 50, M = 30,
                      pop_ates = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  post       <- rstan::extract(fit)
  eta0_post  <- post$eta_baseline
  tau_post   <- post$treatment_effects
  kappa_post <- post$kappa
  n_post     <- length(kappa_post)
  N          <- nrow(dat); K <- length(unique(dat$V))
  tau_true   <- attr(dat, "tau_true")
  setting    <- attr(dat, "setting")
  results    <- list()

  for (v in 1:K) {
    n_v <- sum(dat$V == v); if (n_v == 0) next
    ATE_pop <- if (!is.null(pop_ates)) pop_ates[v] else
      compute_population_ate(v, t_eval, setting)

    ATE_emp <- ATE_bb <- ATE_hbb <- numeric(n_post)

    for (m in 1:n_post) {
      eta0_m  <- eta0_post[m, ]
      eta1_m  <- eta0_m + tau_post[m, v]
      kappa_m <- kappa_post[m]
      ITE <- weibull_surv(t_eval, eta1_m, kappa_m) -
             weibull_surv(t_eval, eta0_m, kappa_m)

      ATE_emp[m] <- sum(draw_emp_weights(dat$V, v, N) * ITE)
      bb_s <- 0; hbb_s <- 0
      for (h in 1:H) {
        bb_s  <- bb_s  + sum(draw_bb_weights(dat$V, v, N)     * ITE)
        hbb_s <- hbb_s + sum(draw_hbb_weights(dat$V, v, N, M) * ITE)
      }
      ATE_bb[m]  <- bb_s  / H
      ATE_hbb[m] <- hbb_s / H
    }

    for (method in c("EMP", "BB", "HBB")) {
      draws <- switch(method, EMP = ATE_emp, BB = ATE_bb, HBB = ATE_hbb)
      ci    <- quantile(draws, c(0.025, 0.975))
      results[[length(results) + 1]] <- data.frame(
        stratum = v, n_v = n_v, method = method,
        estimate = mean(draws), post_sd = sd(draws),
        ci_lo = ci[1], ci_hi = ci[2], width = ci[2] - ci[1],
        ate_true = ATE_pop, tau_true = tau_true[v],
        covers = (ATE_pop >= ci[1]) & (ATE_pop <= ci[2])
      )
    }
  }
  do.call(rbind, results)
}

## ---------------------------------------------------------
## Compile Stan model once per job
## ---------------------------------------------------------
cat("Compiling Stan model (joint event + censoring likelihood)...\n")
sm <- stan_model(model_code = stan_code_informative)
cat("Stan model compiled.\n\n")

## ---------------------------------------------------------
## Main simulation loop — all 6 scenarios
## ---------------------------------------------------------
all_results <- list()

for (sc_i in seq_len(nrow(scenarios))) {
  setting_sc <- scenarios$setting[sc_i]
  probs_sc   <- scenarios$probs_scenario[sc_i]

  cat(sprintf("\n--- Scenario %d/%d: setting=%s | probs=%s ---\n",
              sc_i, nrow(scenarios), setting_sc, probs_sc))

  pop_ates <- precompute_population_ates(T_EVAL, setting_sc)
  cat("Population ATEs (true):", round(pop_ates, 4), "\n")

  sim_results     <- list()
  divergent_count <- 0L

  for (s in seq_len(n_sim_per_job)) {
    sim_seed <- job_seed + (sc_i - 1L) * 1000L + s
    cat(sprintf("  sim %d/%d (seed=%d)\n", s, n_sim_per_job, sim_seed))

    dat <- simulate_informative(
      n = N, K = K, seed = sim_seed,
      setting = setting_sc, probs_scenario = probs_sc
    )

    fit <- tryCatch(
      sampling(sm, data = prep_stan_data(dat),
               init    = init_stan_informative(K),
               iter    = STAN_ITER, warmup = STAN_WARM,
               chains  = STAN_CHAIN, seed = sim_seed + 5000L,
               refresh = 0,
               control = list(adapt_delta = 0.99, max_treedepth = 15)),
      error = function(e) {
        cat(sprintf("  [ERROR] Stan: %s\n", conditionMessage(e))); NULL
      }
    )
    if (is.null(fit)) next

    sp  <- get_sampler_params(fit, inc_warmup = FALSE)
    div <- sum(sapply(sp, function(x) sum(x[, "divergent__"])))
    if (div > 0) divergent_count <- divergent_count + 1L

    psi_est <- mean(rstan::extract(fit)$psi_est)
    cat(sprintf("    psi_true=%.2f  psi_est=%.3f  div=%d\n", PSI, psi_est, div))

    res            <- gcomp_hte(dat, fit, T_EVAL, H, M,
                                pop_ates, seed = sim_seed + 9000L)
    res$sim            <- (array_index - 1L) * n_sim_per_job + s
    res$array_index    <- array_index
    res$divergent      <- div
    res$psi_est        <- psi_est
    res$censoring      <- CENSORING
    res$setting        <- setting_sc
    res$probs_scenario <- probs_sc
    sim_results[[s]]   <- res
  }

  cat(sprintf("  Divergent fits: %d/%d\n", divergent_count, n_sim_per_job))
  if (length(sim_results) > 0)
    all_results[[length(all_results) + 1]] <- do.call(rbind, sim_results)
}

## ---------------------------------------------------------
## Summarise and save
## ---------------------------------------------------------
if (length(all_results) > 0) {
  final_df <- do.call(rbind, all_results)
  final_df$method <- factor(final_df$method, levels = c("EMP", "BB", "HBB"))

  summary_df <- final_df %>%
    group_by(censoring, setting, probs_scenario, stratum, method) %>%
    summarize(
      n_sim      = n_distinct(sim),
      n_v_mean   = round(mean(n_v)),
      bias       = mean(estimate - ate_true),
      rmse       = sqrt(mean((estimate - ate_true)^2)),
      var        = var(estimate),
      mean_width = mean(width),
      coverage   = mean(covers),
      div_rate   = mean(divergent > 0),
      psi_est    = mean(psi_est, na.rm = TRUE),
      .groups    = "drop"
    ) %>%
    group_by(censoring, setting, probs_scenario, stratum) %>%
    mutate(
      rel_mse = (bias^2 + var) /
        (bias[method == "HBB"]^2 + var[method == "HBB"])
    ) %>%
    ungroup() %>%
    arrange(censoring, setting, probs_scenario, stratum, method)

  cat("\n=== SUMMARY ===\n")
  print(summary_df, n = Inf)

  saveRDS(final_df,   file.path(out_dir, sprintf("raw_informative_job%03d.rds",     array_index)))
  saveRDS(summary_df, file.path(out_dir, sprintf("summary_informative_job%03d.rds", array_index)))
  write.csv(summary_df, file.path(out_dir, sprintf("summary_informative_job%03d.csv", array_index)),
            row.names = FALSE)
  cat(sprintf("\nResults saved to: %s\n", out_dir))
} else {
  cat("No results to save (all fits failed).\n")
}

cat("Done.\n")
