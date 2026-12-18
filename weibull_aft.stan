// The AFT predictor is the log of the conditional mean time.
// Convert to the Weibull scale used by Stan and R.
functions {
  real log_observation(real y, int observed, real eta, real shape) {
    real scale = exp(eta - lgamma(1 + 1 / shape));
    if (observed == 1)
      return weibull_lpdf(y | shape, scale);
    return weibull_lccdf(y | shape, scale);
  }
}
data {
  int<lower=1> N;
  int<lower=1> K;
  int<lower=1> P;
  matrix[N, P] X;  // centered once over the whole sample
  vector<lower=0>[N] time;
  array[N] int<lower=0, upper=1> event;
  array[N] int<lower=0, upper=1> treatment;
  array[N] int<lower=1, upper=K> group;
  int<lower=0, upper=1> fit_censoring;
}
parameters {
  real alpha_T;
  vector[P] beta;
  real<lower=0.01> sigma_gamma;
  vector[K] gamma_raw;
  real mu_tau;
  real<lower=0.01> sigma_tau;
  vector[K] tau_raw;
  real<lower=0.8, upper=2.5> shape_T;

  // Empty in the primary fit. The sensitivity analysis adds a separate
  // censoring model, with no shared parameters or latent frailty.
  array[fit_censoring] real alpha_C;
  array[fit_censoring] vector[P] beta_C;
  array[fit_censoring] vector[K] psi;
  array[fit_censoring] real<lower=0.8, upper=2.0> shape_C;
}
transformed parameters {
  vector[K] gamma_g = sigma_gamma * gamma_raw;
  vector[K] tau_g = mu_tau + sigma_tau * tau_raw;
}
model {
  alpha_T ~ normal(1.5, 1);
  beta ~ normal(0, 0.5);
  sigma_gamma ~ exponential(5);
  gamma_raw ~ std_normal();
  mu_tau ~ normal(0, 0.5);
  sigma_tau ~ exponential(5);
  tau_raw ~ std_normal();
  shape_T ~ normal(1.5, 0.3);

  for (i in 1:N) {
    real eta_T = alpha_T + gamma_g[group[i]] + X[i] * beta
                 + treatment[i] * tau_g[group[i]];
    target += log_observation(time[i], event[i], eta_T, shape_T);
  }

  if (fit_censoring == 1) {
    alpha_C[1] ~ normal(2.5, 1);
    beta_C[1] ~ normal(0, 1);
    psi[1] ~ normal(0, 1);
    shape_C[1] ~ normal(1.2, 0.3);
    for (i in 1:N) {
      real eta_C = alpha_C[1] + X[i] * beta_C[1] + treatment[i] * psi[1][group[i]];
      // At an observed event, the censoring time is itself right-censored.
      target += log_observation(time[i], 1 - event[i], eta_C, shape_C[1]);
    }
  }
}
