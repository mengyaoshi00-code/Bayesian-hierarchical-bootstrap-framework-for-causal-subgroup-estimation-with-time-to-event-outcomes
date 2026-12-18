# Run from the repository root. Each row represents one observed follow-up time.
source("standardize.R")

prepare_aft <- function(dat, covariates) {
  required <- c("time", "event", "treatment", "group", covariates)
  if (!is.data.frame(dat) || !nrow(dat) || !is.character(covariates) ||
      !length(covariates) || anyDuplicated(required) || anyDuplicated(names(dat)) ||
      !all(required %in% names(dat))) {
    stop("Supply time, event, treatment, group and distinct baseline covariates.")
  }
  binary <- function(x) (is.numeric(x) || is.logical(x)) && all(x %in% 0:1)
  if (!is.numeric(dat$time) || any(!is.finite(dat$time)) || any(dat$time <= 0) ||
      !binary(dat$event) || !binary(dat$treatment)) {
    stop("Times must be finite and positive. Code event and treatment as 0 or 1.")
  }
  group <- dat$group
  if (is.factor(group)) group <- as.character(group)
  if (anyNA(group) || !length(group) || any(!nzchar(trimws(as.character(group))))) {
    stop("Missing subgroup label.")
  }
  labels <- sort(unique(group))
  X <- as.matrix(dat[, covariates, drop = FALSE])
  if (!is.numeric(X) || any(!is.finite(X))) stop("Supply finite numeric covariates.")
  # Store the same centered design for fitting and both treatment predictions.
  X <- sweep(X, 2, colMeans(X), "-")
  list(labels = labels, data = list(
    N = nrow(X), K = length(labels), P = ncol(X), X = X,
    time = dat$time, event = as.integer(dat$event),
    treatment = as.integer(dat$treatment), group = match(group, labels)
  ))
}

fit_aft <- function(dat, covariates, fit_censoring = FALSE, seed = 101L,
                    chains = 2L, iter = 2000L, warmup = floor(iter / 2),
                    cores = 1L, model = NULL, refresh = 0L) {
  x <- prepare_aft(dat, covariates)
  stopifnot(is.logical(fit_censoring), length(fit_censoring) == 1L, !is.na(fit_censoring))
  x$data$fit_censoring <- as.integer(fit_censoring)
  if (is.null(model)) model <- rstan::stan_model("weibull_aft.stan", auto_write = FALSE)
  fit <- rstan::sampling(model, data = x$data, chains = chains, iter = iter,
                         warmup = warmup, cores = cores, seed = seed, refresh = refresh,
                         control = list(adapt_delta = 0.99, max_treedepth = 15))
  list(stanfit = fit, X = x$data$X, group = x$labels[x$data$group], labels = x$labels)
}

# Rows index joint posterior draws. Columns index all observed covariate vectors.
survival_contrasts <- function(post, X, labels, time) {
  stopifnot(length(time) == 1L, is.finite(time), time > 0)
  shape <- as.numeric(post$shape_T)
  B <- length(shape)
  beta <- matrix(post$beta, nrow = B)
  intercept <- matrix(post$gamma_g, nrow = B)
  shift <- matrix(post$tau_g, nrow = B)
  stopifnot(ncol(beta) == ncol(X), ncol(intercept) == length(labels),
            ncol(shift) == length(labels), length(post$alpha_T) == B, all(shape > 0))
  base <- sweep(beta %*% t(X), 1, as.numeric(post$alpha_T), "+")
  # Stan parameterizes log mean time. S(t) = exp(-(t / scale)^shape).
  offset <- log(time) + lgamma(1 + 1 / shape)
  survival <- function(eta) exp(-exp(shape * (offset - eta)))
  function(g) {
    k <- match(g, labels)
    if (is.na(k)) stop("Unknown target subgroup.")
    # Use g's intercept and treatment shift even for covariates from other groups.
    eta0 <- sweep(base, 1, intercept[, k], "+")
    eta1 <- sweep(eta0, 1, shift[, k], "+")
    survival(eta1) - survival(eta0)
  }
}

g_compute <- function(fit, time = 2, M = 15, seed = 101L, keep_draws = FALSE) {
  pars <- c("alpha_T", "beta", "gamma_g", "tau_g", "shape_T")
  post <- rstan::extract(fit$stanfit, pars = pars, permuted = TRUE)
  delta <- survival_contrasts(post, fit$X, fit$labels, time)
  set.seed(seed)
  standardize(fit$group, delta, M, keep_draws)
}
