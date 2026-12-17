n_sim_per_job <- 10L

CENSORING   <- "informative"
N           <- 300L
K           <- 4L
T_EVAL      <- 2
M           <- 15L
STAN_ITER   <- 2000L
STAN_WARM   <- 1000L
STAN_CHAIN  <- 2L
PSI_TRUE    <- c(-0.5, -0.75, -1.0, -1.5)
BASE_SEED   <- 77777L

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

generate_data <- function(n = 300, K = 4, seed = 123,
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
