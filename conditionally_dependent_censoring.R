CENSORING   <- "conditionally dependent censoring"
STAN_FILE   <- "weibull_aft_with_censoring.stan"
K           <- 4L
T_EVAL      <- 2
M           <- 15L
STAN_ITER   <- 2000L
STAN_WARM   <- 1000L
STAN_CHAIN  <- 2L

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

make_init <- function(K) {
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
