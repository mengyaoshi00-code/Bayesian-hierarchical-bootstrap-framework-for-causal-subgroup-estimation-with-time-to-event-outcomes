data {
  int<lower=1> N;
  int<lower=1> K;
  int<lower=1> P;
  matrix[N,P] X;
  array[N] int<lower=1,upper=K> G;
  vector[N] A;
  vector[N] log_years;
  int<lower=1> E;
  int<lower=1> C;
  array[E] int<lower=1,upper=N> events;
  array[C] int<lower=1,upper=N> censored;
  int<lower=0> n_left;
  int<lower=0> n_int;
  array[n_left] int<lower=1,upper=N> left_idx;
  array[n_int] int<lower=1,upper=N> int_idx;
  vector[n_int] log_lower;
}
parameters {
  real alpha;
  real mu_tau;
  real<lower=0> sigma_tau;
  real<lower=0> sigma_gamma;
  real<lower=0> shape;
  vector[P] beta;
  vector[K] gamma_raw;
  vector[K] tau_raw;
}
transformed parameters {
  vector[K] gamma = sigma_gamma * gamma_raw;
  vector[K] tau = mu_tau + sigma_tau * tau_raw;
}
model {
  vector[N] mu = alpha + gamma[G] + tau[G] .* A + X * beta;
  alpha ~ normal(3,2);
  mu_tau ~ normal(0,0.5);
  sigma_tau ~ exponential(8);
  sigma_gamma ~ exponential(5);
  beta ~ normal(0,0.5);
  gamma_raw ~ std_normal();
  tau_raw ~ std_normal();
  shape ~ normal(0,1);
  target += normal_lcdf(log_years[left_idx] | mu[left_idx],shape);
  target += normal_lccdf(log_years[censored] | mu[censored],shape);
  for (k in 1:n_int) {
    int j = int_idx[k];
    real l = log_lower[k];
    real r = log_years[j];
    if (l > mu[j])
      target += log_diff_exp(normal_lccdf(l | mu[j],shape),normal_lccdf(r | mu[j],shape));
    else
      target += log_diff_exp(normal_lcdf(r | mu[j],shape),normal_lcdf(l | mu[j],shape));
  }
}
