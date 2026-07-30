
## Informative-censoring simulation
## Subgroup survival risk differences estimated using EMP, BB, HBB, and AFT-BART-NP.
## Event and censoring times share an unmeasured latent variable U.
## Designed for a 100-task array with 10 simulation replicates per task.

suppressPackageStartupMessages({
  library(rstan)
  library(AFTrees)
  library(dplyr)
})

rstan_options(auto_write = TRUE)
options(mc.cores = 1L)

args <- commandArgs(trailingOnly = TRUE)
array_index <- as.integer(args[1])
if (is.na(array_index)) array_index <- 1L
n_sim_per_job <- 10L

CENSORING   <- "informative"
N           <- 300L
K           <- 4L
T_EVAL      <- 2
M           <- 15L
STAN_ITER   <- 2000L
STAN_WARM   <- 1000L
STAN_CHAIN  <- 2L
BART_NDPOST <- 1000L
BART_NSKIP  <- 100L
PSI_TRUE    <- c(-0.5, -0.75, -1.0, -1.5)
BASE_SEED   <- 77777L
job_seed    <- BASE_SEED + (array_index - 1L) * 100000L
out_dir     <- "./results_informative_apr02"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

cat(sprintf("Job %d | %d sims | Output: %s\n", array_index, n_sim_per_job, out_dir))

TAU_TRUE         <- c(0.38, 0.36, 0.34, 0.32)
GAMMA_V          <- c(0.00, 0.10, -0.10, 0.20)
BETA_T           <- c(0.20, 0.15, 0.10)
ALPHA_T          <- 1.5
SHAPE_T_TRUE     <- 1.5
L3_MEANS_GAUSS   <- c(0, 0, 0, 0)
L3_SHAPES_GAMMA  <- c(8, 5.67, 3.33, 1)

BETA_U_OUTCOME   <- 0.15
BETA_U_CENSOR    <- 0.80

scenarios <- expand.grid(
  setting        = c("gaussian", "gamma"),
  probs_scenario = c("decreasing", "equal", "front_heavy"),
  stringsAsFactors = FALSE
)

get_stratum_probs <- function(probs_scenario, K = 4) {
  probs <- switch(
    probs_scenario,
    "decreasing"  = c(0.35, 0.30, 0.20, 0.15),
    "equal"       = c(0.25, 0.25, 0.25, 0.25),
    "front_heavy" = c(0.38, 0.38, 0.12, 0.12),
    stop(paste("Unknown probs_scenario:", probs_scenario))
  )
  probs[1:K] / sum(probs[1:K])
}

simulate_informative <- function(n = 300, K = 4, seed = 123,
                                 setting = "gaussian",
                                 probs_scenario = "decreasing",
                                 shape_T = 1.5, shape_C = 1.2) {
  set.seed(seed)

  probs <- get_stratum_probs(probs_scenario, K)
  V <- sample(1:K, n, replace = TRUE, prob = probs)

  L1 <- rnorm(n, 0, 1)
  L2 <- rnorm(n, 0, 1)
  L3 <- if (setting == "gaussian") {
    rnorm(n, mean = L3_MEANS_GAUSS[V], sd = 1)
  } else {
    rgamma(n, shape = L3_SHAPES_GAMMA[V], rate = 1)
  }

  U <- rnorm(n, 0, 1)

  A <- rbinom(
    n, 1,
    plogis(c(0, -0.2, 0.2, 0.3)[V] + 0.1 * L1 + 0.1 * L2 + 0.15 * L3)
  )

  eta_T0 <- ALPHA_T + GAMMA_V[V] + BETA_T[1] * L1 + BETA_T[2] * L2 + BETA_T[3] * L3 + BETA_U_OUTCOME * U
  eta_T1 <- eta_T0 + TAU_TRUE[V]

  T0 <- rweibull(n, shape_T, exp(eta_T0) / gamma(1 + 1 / shape_T))
  T1 <- rweibull(n, shape_T, exp(eta_T1) / gamma(1 + 1 / shape_T))

  eta_C0 <- 2.5 + 0.3 * L1 + 0.3 * L2 + 0.2 * L3 + BETA_U_CENSOR * U
  eta_C1 <- eta_C0 + PSI_TRUE[V]
  C0 <- rweibull(n, shape_C, exp(eta_C0) / gamma(1 + 1 / shape_C))
  C1 <- rweibull(n, shape_C, exp(eta_C1) / gamma(1 + 1 / shape_C))

  T_obs <- ifelse(A == 1, T1, T0)
  C_obs <- ifelse(A == 1, C1, C0)
  time  <- pmin(T_obs, C_obs)
  delta <- as.integer(T_obs <= C_obs)

  dat <- data.frame(
    id = 1:n, V = V, L1 = L1, L2 = L2, L3 = L3,
    A = A, time = time, delta = delta, T0 = T0, T1 = T1
  )

  attr(dat, "tau_true") <- TAU_TRUE
  attr(dat, "shape_T")  <- shape_T
  attr(dat, "shape_C")  <- shape_C
  attr(dat, "psi_true") <- PSI_TRUE
  attr(dat, "setting")  <- setting
  attr(dat, "censoring") <- "informative"
  attr(dat, "probs_scenario") <- probs_scenario

  dat
}

weibull_surv <- function(t, eta, kappa) {
  exp(-(t / exp(eta - lgamma(1 + 1 / kappa))) ^ kappa)
}

compute_population_ate <- function(v, t_eval, setting = "gaussian", n_mc = 200000) {
  set.seed(99999)

  L1 <- rnorm(n_mc)
  L2 <- rnorm(n_mc)
  L3 <- if (setting == "gaussian") {
    rnorm(n_mc, mean = L3_MEANS_GAUSS[v], sd = 1)
  } else {
    rgamma(n_mc, shape = L3_SHAPES_GAMMA[v], rate = 1)
  }
  U <- rnorm(n_mc)

  eta_0 <- ALPHA_T + GAMMA_V[v] + BETA_T[1] * L1 + BETA_T[2] * L2 + BETA_T[3] * L3 + BETA_U_OUTCOME * U 

  mean(
    weibull_surv(t_eval, eta_0 + TAU_TRUE[v], SHAPE_T_TRUE) -
      weibull_surv(t_eval, eta_0, SHAPE_T_TRUE)
  )
}

precompute_population_ates <- function(t_eval = 2, setting = "gaussian") {
  sapply(1:4, function(v) compute_population_ate(v, t_eval, setting))
}

draw_emp_weights <- function(V, v, N) {
  w <- rep(0, N)
  idx <- which(V == v)
  if (length(idx) > 0) w[idx] <- 1 / length(idx)
  w
}

draw_bb_weights <- function(V, v, N) {
  w <- rep(0, N)
  idx <- which(V == v)
  if (length(idx) > 0) {
    g <- rgamma(length(idx), 1, 1)
    w[idx] <- g / sum(g)
  }
  w
}

draw_hbb_weights <- function(V, v, N, M = 15) {
  idx <- which(V == v)
  n_v <- length(idx)
  if (n_v == 0) return(rep(1 / N, N))

  alpha_v <- (N * M) / n_v
  pi0 <- rgamma(N, 1, 1)
  pi0 <- pi0 / sum(pi0)

  eta <- alpha_v * pi0
  eta[idx] <- eta[idx] + 1

  w <- rgamma(N, eta, 1)
  w / sum(w)
}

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
  int n_e = sum(delta);
  int n_c = N - n_e;
  array[n_e] int idx_e;
  array[n_c] int idx_c;
  {
    int je = 0;
    int jc = 0;
    for (i in 1:N) {
      if (delta[i] == 1) {
        je += 1;
        idx_e[je] = i;
      } else {
        jc += 1;
        idx_c[jc] = i;
      }
    }
  }
}
parameters {
  real alpha_T;
  real<lower=0.01> sigma_gamma;
  vector[K] gamma_raw;
  real b1;
  real b2;
  real b3;
  real mu_tau;
  real<lower=0.01> sigma_tau;
  vector[K] tau_raw;
  real<lower=0.8,upper=2.5> shape_T;

  real alpha_C;
  real c1;
  real c2;
  real c3;
  vector[K] psi_v;

  real<lower=0.8,upper=2.0> shape_C;
}
transformed parameters {
  vector[K] gamma_v = sigma_gamma * gamma_raw;
  vector[K] tau_v   = mu_tau + sigma_tau * tau_raw;
  vector[N] eta_T0;
  vector[N] eta_T1;
  vector[N] eta_C0;
  vector[N] eta_C1;

  for (i in 1:N) {
    eta_T0[i] = alpha_T + gamma_v[V[i]] + b1*L1c[i] + b2*L2c[i] + b3*L3c[i];
    eta_T1[i] = eta_T0[i] + tau_v[V[i]];
    eta_C0[i] = alpha_C + c1*L1c[i] + c2*L2c[i] + c3*L3c[i];
    eta_C1[i] = eta_C0[i] + psi_v[V[i]];
  }
}
model {
  alpha_T ~ normal(1.5, 1);
  sigma_gamma ~ exponential(5);
  gamma_raw ~ std_normal();

  b1 ~ normal(0, 0.5);
  b2 ~ normal(0, 0.5);
  b3 ~ normal(0, 0.5);

  mu_tau ~ normal(0, 0.5);
  sigma_tau ~ exponential(5);
  tau_raw ~ std_normal();

  shape_T ~ normal(1.5, 0.3);

  alpha_C ~ normal(2.5, 1);
  c1 ~ normal(0, 1);
  c2 ~ normal(0, 1);
  c3 ~ normal(0, 1);
  psi_v ~ normal(0, 1);
  shape_C ~ normal(1.2, 0.3);

  {
    vector[n_e] t_e = time[idx_e];
    vector[n_e] lp_Te;
    vector[n_e] lp_Ce;
    for (j in 1:n_e) {
      int i = idx_e[j];
      lp_Te[j] = A[i] == 1 ? eta_T1[i] : eta_T0[i];
      lp_Ce[j] = A[i] == 1 ? eta_C1[i] : eta_C0[i];
    }
    target += weibull_lpdf(t_e | shape_T, exp(lp_Te - lgamma(1 + 1/shape_T)));
    target += weibull_lccdf(t_e | shape_C, exp(lp_Ce - lgamma(1 + 1/shape_C)));

    vector[n_c] t_c = time[idx_c];
    vector[n_c] lp_Tc;
    vector[n_c] lp_Cc;
    for (j in 1:n_c) {
      int i = idx_c[j];
      lp_Tc[j] = A[i] == 1 ? eta_T1[i] : eta_T0[i];
      lp_Cc[j] = A[i] == 1 ? eta_C1[i] : eta_C0[i];
    }
    target += weibull_lccdf(t_c | shape_T, exp(lp_Tc - lgamma(1 + 1/shape_T)));
    target += weibull_lpdf(t_c | shape_C, exp(lp_Cc - lgamma(1 + 1/shape_C)));
  }
}
generated quantities {
  vector[K] treatment_effects = tau_v;
  vector[N] eta_baseline = eta_T0;
  real kappa = shape_T;
  vector[K] psi_est = psi_v;
}
"

prep_stan_data <- function(dat, K = 4L) {
  list(
    N = nrow(dat),
    K = K,
    time = pmax(dat$time, 1e-8),
    delta = as.integer(dat$delta),
    L1 = dat$L1,
    L2 = dat$L2,
    L3 = dat$L3,
    A = as.integer(dat$A),
    V = as.integer(dat$V)
  )
}

init_stan_informative <- function(K) {
  function() list(
    alpha_T = 1.5,
    sigma_gamma = 0.15,
    gamma_raw = rnorm(K, 0, 0.1),
    b1 = 0.2,
    b2 = 0.15,
    b3 = 0.1,
    mu_tau = 0.10,
    sigma_tau = 0.2,
    tau_raw = rnorm(K, 0, 0.1),
    shape_T = 1.5,
    alpha_C = 2.5,
    c1 = 0.3,
    c2 = 0.3,
    c3 = 0.2,
    psi_v = c(-0.5, -0.75, -1.0, -1.5),
    shape_C = 1.2
  )
}

gcomp_hte <- function(dat, fit, t_eval = 2, M = 15,
                      pop_ates = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  post <- rstan::extract(fit)
  eta0_post  <- post$eta_baseline
  tau_post   <- post$treatment_effects
  kappa_post <- post$kappa
  n_post     <- length(kappa_post)

  N <- nrow(dat)
  K_obs <- length(unique(dat$V))
  tau_true <- attr(dat, "tau_true")
  setting  <- attr(dat, "setting")

  results <- list()

  for (v in 1:K_obs) {
    n_v <- sum(dat$V == v)
    if (n_v == 0) next

    ATE_pop <- if (!is.null(pop_ates)) pop_ates[v] else
      compute_population_ate(v, t_eval, setting)

    ATE_emp <- ATE_bb <- ATE_hbb <- numeric(n_post)

    for (m in 1:n_post) {
      eta0_m <- eta0_post[m, ]
      eta1_m <- eta0_m + tau_post[m, v]

      ITE <- weibull_surv(t_eval, eta1_m, kappa_post[m]) -
        weibull_surv(t_eval, eta0_m, kappa_post[m])

      ATE_emp[m] <- sum(draw_emp_weights(dat$V, v, N) * ITE)

      w_bb  <- draw_bb_weights(dat$V, v, N)
      w_hbb <- draw_hbb_weights(dat$V, v, N, M)

      ATE_bb[m]  <- sum(w_bb * ITE)
      ATE_hbb[m] <- sum(w_hbb * ITE)
    }

    for (method in c("EMP", "BB", "HBB")) {
      draws <- switch(method, EMP = ATE_emp, BB = ATE_bb, HBB = ATE_hbb)
      ci <- quantile(draws, c(0.025, 0.975))

      results[[length(results) + 1]] <- data.frame(
        stratum = v,
        n_v = n_v,
        method = method,
        estimate = mean(draws),
        post_sd = sd(draws),
        ci_lo = ci[1],
        ci_hi = ci[2],
        width = ci[2] - ci[1],
        ate_true = ATE_pop,
        tau_true = tau_true[v],
        covers = (ATE_pop >= ci[1]) & (ATE_pop <= ci[2])
      )
    }
  }

  do.call(rbind, results)
}

compute_surv_at_draw <- function(log_t, mu_m, sigma_m, loc_m, mix_m) {
  z_matrix <- outer(mu_m, loc_m, function(mu, loc) (log_t - mu - loc) / sigma_m)
  surv_matrix <- pnorm(z_matrix, lower.tail = FALSE)
  as.numeric(surv_matrix %*% mix_m)
}

gcomp_bart_np <- function(dat, t_eval = 2, ndpost = 1000L, nskip = 100L,
                          pop_ates = NULL, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)

  K_obs <- length(unique(dat$V))
  tau_true <- attr(dat, "tau_true")
  setting <- attr(dat, "setting")
  X_all <- as.matrix(dat[, c("L1", "L2", "L3", "V")])

  idx0 <- which(dat$A == 0)
  idx1 <- which(dat$A == 1)
  N <- nrow(dat)

  fit1 <- AFTrees(
    x.train = X_all[idx1, , drop = FALSE],
    y.train = dat$time[idx1],
    status = dat$delta[idx1],
    x.test  = X_all[idx0, , drop = FALSE],
    nskip = nskip,
    ndpost = ndpost,
    nonparametric = TRUE
  )

  fit0 <- AFTrees(
    x.train = X_all[idx0, , drop = FALSE],
    y.train = dat$time[idx0],
    status = dat$delta[idx0],
    x.test  = X_all[idx1, , drop = FALSE],
    nskip = nskip,
    ndpost = ndpost,
    nonparametric = TRUE
  )

  log_t <- log(t_eval)
  ATE_draws <- matrix(NA, nrow = ndpost, ncol = K_obs)

  for (m in 1:ndpost) {
    S1_trt <- compute_surv_at_draw(log_t, fit1$m.train[m, ], fit1$sigma[m],
                                   fit1$locations[m, ], fit1$mix.prop[m, ])
    S1_ctl <- compute_surv_at_draw(log_t, fit1$m.test[m, ], fit1$sigma[m],
                                   fit1$locations[m, ], fit1$mix.prop[m, ])
    S0_ctl <- compute_surv_at_draw(log_t, fit0$m.train[m, ], fit0$sigma[m],
                                   fit0$locations[m, ], fit0$mix.prop[m, ])
    S0_trt <- compute_surv_at_draw(log_t, fit0$m.test[m, ], fit0$sigma[m],
                                   fit0$locations[m, ], fit0$mix.prop[m, ])

    S1_all <- numeric(N)
    S0_all <- numeric(N)
    S1_all[idx1] <- S1_trt
    S1_all[idx0] <- S1_ctl
    S0_all[idx0] <- S0_ctl
    S0_all[idx1] <- S0_trt

    for (v in 1:K_obs) {
      idx_v <- which(dat$V == v)
      ATE_draws[m, v] <- mean(S1_all[idx_v] - S0_all[idx_v])
    }
  }

  results <- list()
  for (v in 1:K_obs) {
    n_v <- sum(dat$V == v)
    if (n_v == 0) next

    ATE_pop <- if (!is.null(pop_ates)) pop_ates[v] else
      compute_population_ate(v, t_eval, setting)

    draws <- ATE_draws[, v]
    ci <- quantile(draws, c(0.025, 0.975))

    results[[length(results) + 1]] <- data.frame(
      stratum = v,
      n_v = n_v,
      method = "BART_NP",
      estimate = mean(draws),
      post_sd = sd(draws),
      ci_lo = ci[1],
      ci_hi = ci[2],
      width = ci[2] - ci[1],
      ate_true = ATE_pop,
      tau_true = tau_true[v],
      covers = (ATE_pop >= ci[1]) & (ATE_pop <= ci[2])
    )
  }

  do.call(rbind, results)
}

cat("Compiling Stan model (joint likelihood)...\n")
sm <- stan_model(model_code = stan_code_informative)
cat("Done.\n\n")

cat("True population ATEs:\n")
for (s in c("gaussian", "gamma")) {
  ates <- precompute_population_ates(T_EVAL, s)
  cat(sprintf("  %s: %s\n", s, paste(round(ates, 4), collapse = ", ")))
}
cat("\n")

all_results <- list()

for (sc_i in seq_len(nrow(scenarios))) {
  setting_sc <- scenarios$setting[sc_i]
  probs_sc   <- scenarios$probs_scenario[sc_i]

  cat(sprintf("\n--- Scenario %d/%d: setting=%s | probs=%s ---\n",
              sc_i, nrow(scenarios), setting_sc, probs_sc))

  pop_ates <- precompute_population_ates(T_EVAL, setting_sc)
  cat("True ATEs:", round(pop_ates, 4), "\n")

  sim_results <- list()
  divergent_count <- 0L

  for (s in seq_len(n_sim_per_job)) {
    sim_seed <- job_seed + (sc_i - 1L) * 1000L + s
    cat(sprintf("  sim %d/%d (seed=%d)\n", s, n_sim_per_job, sim_seed))

    dat <- simulate_informative(
      n = N, K = K, seed = sim_seed,
      setting = setting_sc, probs_scenario = probs_sc
    )

    fit <- tryCatch(
      sampling(
        sm,
        data = prep_stan_data(dat),
        init = init_stan_informative(K),
        iter = STAN_ITER,
        warmup = STAN_WARM,
        chains = STAN_CHAIN,
        seed = sim_seed + 5000L,
        refresh = 0,
        control = list(adapt_delta = 0.99, max_treedepth = 15)
      ),
      error = function(e) {
        cat(sprintf("  [ERROR] Stan: %s\n", conditionMessage(e)))
        NULL
      }
    )
    if (is.null(fit)) next

    sp <- get_sampler_params(fit, inc_warmup = FALSE)
    div <- sum(sapply(sp, function(x) sum(x[, "divergent__"])))
    if (div > 0) {
      divergent_count <- divergent_count + 1L
      cat(sprintf("  [WARN] %d divergent\n", div))
    }

    psi_est <- colMeans(rstan::extract(fit)$psi_est)
    cat(sprintf("    psi_true=%s  psi_est=%s  div=%d\n", 
                paste(sprintf("%.2f", PSI_TRUE), collapse=","),
                paste(sprintf("%.2f", psi_est), collapse=","),
                div))

    res_hte <- gcomp_hte(
      dat = dat,
      fit = fit,
      t_eval = T_EVAL,
      M = M,
      pop_ates = pop_ates,
      seed = sim_seed + 9000L
    )

    res_bart <- tryCatch(
      gcomp_bart_np(
        dat = dat,
        t_eval = T_EVAL,
        ndpost = BART_NDPOST,
        nskip = BART_NSKIP,
        pop_ates = pop_ates,
        seed = sim_seed + 8000L
      ),
      error = function(e) {
        cat(sprintf("  [ERROR] BART-NP: %s\n", conditionMessage(e)))
        NULL
      }
    )
    if (is.null(res_bart)) next

    res <- rbind(res_hte, res_bart)
    res$sim <- (array_index - 1L) * n_sim_per_job + s
    res$array_index <- array_index
    res$divergent <- div
    res$psi_est <- psi_est[res$stratum]
    res$censoring <- CENSORING
    res$setting <- setting_sc
    res$probs_scenario <- probs_sc

    sim_results[[s]] <- res
  }

  cat(sprintf("  Divergent fits: %d/%d\n", divergent_count, n_sim_per_job))

  if (length(sim_results) > 0) {
    all_results[[length(all_results) + 1]] <- do.call(rbind, sim_results)
  }
}

if (length(all_results) > 0) {
  final_df <- do.call(rbind, all_results)
  final_df$method <- factor(final_df$method, levels = c("EMP", "BB", "HBB", "BART_NP"))

  summary_df <- final_df %>%
    group_by(censoring, setting, probs_scenario, stratum, method) %>%
    summarize(
      n_sim = n_distinct(sim),
      n_v_mean = round(mean(n_v)),
      bias = mean(estimate - ate_true),
      rmse = sqrt(mean((estimate - ate_true)^2)),
      var = var(estimate),
      mean_width = mean(width),
      coverage = mean(covers),
      div_rate = mean(divergent > 0),
      psi_est = mean(psi_est, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    group_by(censoring, setting, probs_scenario, stratum) %>%
    mutate(rel_mse = (bias^2 + var) /
             (bias[method == "HBB"]^2 + var[method == "HBB"])) %>%
    ungroup() %>%
    arrange(censoring, setting, probs_scenario, stratum, method)

  cat("\n=== SUMMARY ===\n")
  print(summary_df, n = Inf)

  saveRDS(final_df, file.path(out_dir, sprintf("raw_informative_job%03d.rds", array_index)))
  saveRDS(summary_df, file.path(out_dir, sprintf("summary_informative_job%03d.rds", array_index)))
  write.csv(summary_df, file.path(out_dir, sprintf("summary_informative_job%03d.csv", array_index)), row.names = FALSE)

  cat("Results saved.\n")
} else {
  cat("No results.\n")
}

cat("Done.\n")
