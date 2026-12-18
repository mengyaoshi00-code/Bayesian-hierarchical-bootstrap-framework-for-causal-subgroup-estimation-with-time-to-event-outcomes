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
