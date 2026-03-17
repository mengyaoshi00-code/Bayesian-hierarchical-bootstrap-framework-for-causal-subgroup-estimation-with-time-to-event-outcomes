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
## Data generation — non-informative censoring
## C independent of treatment: C1 == C0
## ---------------------------------------------------------
simulate_aft_hbb <- function(n = 300, K = 4, seed = 123,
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
 
  ## Treatment assignment — confounded by V and X
  eta_A_v <- c(0, -0.2, 0.2, 0.3)[1:K]
  beta_A  <- c(0.1, 0.1, 0.15)
  A       <- rbinom(n, 1, plogis(eta_A_v[V] + beta_A[1]*L1 +
                                   beta_A[2]*L2 + beta_A[3]*L3))
 
  ## Event time model
  alpha_T  <- 1.5
  gamma_v  <- c(0, 0.1, -0.1, 0.2)[1:K]
  beta_T   <- c(0.20, 0.15, 0.10)
  tau_true <- c(0.35, 0.15, 0, -0.25)[1:K]
 
  eta_T0 <- alpha_T + gamma_v[V] + beta_T[1]*L1 + beta_T[2]*L2 + beta_T[3]*L3
  eta_T1 <- eta_T0 + tau_true[V]
  T0     <- rweibull(n, shape_T, exp(eta_T0) / gamma(1 + 1/shape_T))
  T1     <- rweibull(n, shape_T, exp(eta_T1) / gamma(1 + 1/shape_T))
 
  ## Non-informative: censoring independent of treatment
  alpha_C <- 2.5
  beta_C  <- c(0.05, 0.05, 0.03)
  eta_C0  <- alpha_C + beta_C[1]*L1 + beta_C[2]*L2 + beta_C[3]*L3
  C0      <- rweibull(n, shape_C, exp(eta_C0) / gamma(1 + 1/shape_C))
 
  T_obs <- ifelse(A == 1, T1, T0)
  time  <- pmin(T_obs, C0)
  delta <- as.integer(T_obs <= C0)
 
  dat <- data.frame(id = 1:n, V = V, L1 = L1, L2 = L2, L3 = L3,
                    A = A, time = time, delta = delta, T0 = T0, T1 = T1)
  attr(dat, "tau_true")       <- tau_true
  attr(dat, "shape_T")        <- shape_T
  attr(dat, "shape_C")        <- shape_C
  attr(dat, "setting")        <- setting
  attr(dat, "censoring")      <- "noninformative"
  attr(dat, "probs_scenario") <- probs_scenario
  dat
}
 
## ---------------------------------------------------------
## Stan model — event process only
## Under non-informative censoring the censoring mechanism is
## ancillary to theta and drops from the likelihood.
## ---------------------------------------------------------
stan_code <- "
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
  { int je = 0; int jc = 0;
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
}
transformed parameters {
  vector[K] gamma_v = sigma_gamma * gamma_raw;
  vector[K] tau_v   = mu_tau + sigma_tau * tau_raw;
  vector[N] eta_T0; vector[N] eta_T1;
  for (i in 1:N) {
    eta_T0[i] = alpha_T + gamma_v[V[i]] + b1*L1c[i] + b2*L2c[i] + b3*L3c[i];
    eta_T1[i] = eta_T0[i] + tau_v[V[i]];
  }
}
model {
  alpha_T ~ normal(1.5,1); sigma_gamma ~ exponential(5);
  gamma_raw ~ std_normal();
  b1 ~ normal(0,0.5); b2 ~ normal(0,0.5); b3 ~ normal(0,0.5);
  mu_tau ~ normal(0,0.5); sigma_tau ~ exponential(5);
  tau_raw ~ std_normal(); shape_T ~ normal(1.5,0.3);
  {
    vector[n_e] t_e = time[idx_e];
    vector[n_e] lp_Te;
    for (j in 1:n_e) { int i = idx_e[j];
      lp_Te[j] = A[i]==1 ? eta_T1[i] : eta_T0[i]; }
    target += weibull_lpdf(t_e | shape_T, exp(lp_Te - lgamma(1+1/shape_T)));
 
    vector[n_c] t_c = time[idx_c];
    vector[n_c] lp_Tc;
    for (j in 1:n_c) { int i = idx_c[j];
      lp_Tc[j] = A[i]==1 ? eta_T1[i] : eta_T0[i]; }
    target += weibull_lccdf(t_c | shape_T, exp(lp_Tc - lgamma(1+1/shape_T)));
  }
}
generated quantities {
  vector[K] treatment_effects = tau_v;
  vector[N] eta_baseline      = eta_T0;
  real kappa                  = shape_T;
}
"
 
## ---------------------------------------------------------
## Weibull survival helper
## ---------------------------------------------------------
weibull_surv <- function(t, eta, kappa) {
  exp(-(t / exp(eta - lgamma(1 + 1/kappa)))^kappa)
}
 
## ---------------------------------------------------------
## Weight functions
## ---------------------------------------------------------
 
## EMP — empirical (within-stratum) weights
draw_emp_weights <- function(V, v, N) {
  w <- rep(0, N); idx <- which(V == v)
  if (length(idx) > 0) w[idx] <- 1 / length(idx)
  w
}
 
## BB — Bayesian bootstrap weights
draw_bb_weights <- function(V, v, N) {
  w <- rep(0, N); idx <- which(V == v)
  if (length(idx) > 0) { g <- rgamma(length(idx), 1, 1); w[idx] <- g / sum(g) }
  w
}
 
## HBB — hierarchical Bayesian bootstrap weights
draw_hbb_weights <- function(V, v, N, M = 30) {
  idx <- which(V == v); n_v <- length(idx)
  if (n_v == 0) return(rep(1/N, N))
  alpha_v <- (N * M) / n_v
  pi0     <- rgamma(N, 1, 1); pi0 <- pi0 / sum(pi0)
  eta     <- alpha_v * pi0; eta[idx] <- eta[idx] + 1
  w       <- rgamma(N, eta, 1); w / sum(w)
}
 
## ---------------------------------------------------------
## G-computation: EMP / BB / HBB  (parametric Stan AFT)
## ---------------------------------------------------------
gcomp_parametric <- function(dat, fit, t_eval = 2, H = 50, M = 30,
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
      ITE     <- weibull_surv(t_eval, eta1_m, kappa_m) -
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
        stratum  = v, n_v = n_v, method = method,
        estimate = mean(draws), post_sd = sd(draws),
        ci_lo = ci[1], ci_hi = ci[2], width = ci[2] - ci[1],
        ate_true = ATE_pop, tau_true = tau_true[v],
        covers = (ATE_pop >= ci[1]) & (ATE_pop <= ci[2])
      )
    }
  }
  do.call(rbind, results)
}
