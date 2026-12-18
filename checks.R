# Run from the repository root with Rscript checks.R. No fitted data needed.
source("conditionally_independent_censoring.R")
source("conditionally_dependent_censoring.R")
close_to <- function(x, y) stopifnot(isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-12)))

# Fixed posterior values let us check the Weibull scale and target subgroup.
X <- matrix(c(-1, 0, 1), ncol = 1)
post <- list(alpha_T = c(1, 1.5), beta = matrix(c(0.1, -0.2), 2),
             gamma_g = rbind(c(-0.3, 0.7), c(0.2, -0.4)),
             tau_g = rbind(c(0.4, -0.1), c(0, 0.2)), shape_T = c(1, 1.5))
delta <- survival_contrasts(post, X, c("a", "b"), time = 2)
for (k in 1:2) {
  h <- delta(c("a", "b")[k])
  for (j in 1:2) {
    ctrl <- post$alpha_T[j] + post$gamma_g[j, k] + post$beta[j, 1] * X[, 1]
    shape <- post$shape_T[j]
    S <- function(eta) pweibull(2, shape, exp(eta) / gamma(1 + 1 / shape),
                                lower.tail = FALSE)
    close_to(h[j, ], S(ctrl + post$tau_g[j, k]) - S(ctrl))
  }
}

# Equal covariate-specific contrasts imply identical standardized draws.
set.seed(42)
groups <- c("a", "b", "b")
flat <- function(g) matrix(c(0.12, -0.08), 2, 3)
same <- standardize(groups, flat, keep_draws = TRUE)
for (z in same$draws) close_to(z, flat(NULL))

# Compare the integrated posterior mean with direct expected observation weights.
set.seed(12)
out <- standardize(groups, delta, M = 2, keep_draws = TRUE)
for (g in unique(groups)) {
  j <- groups == g
  ng <- sum(j)
  a <- length(groups) * 2 / ng
  w <- (a / length(groups) + j) / (a + ng)
  r <- subset(out$summary, group == g & method == "HBB")
  close_to(r$outside_weight, sum(w[!j]))
  close_to(r$integrated_mean, mean(delta(g) %*% w))
  close_to(out$draws[[g]][, "EMP"], rowMeans(delta(g)[, j, drop = FALSE]))
}

# A contrast supported on one observation exposes its weight. A shared pool
# induces positive cross-group covariance even with independent second-level draws.
set.seed(11)
one_column <- function(g) cbind(rep(1, 10000), 0, 0)
paired <- standardize(groups, one_column, M = 15, keep_draws = TRUE)$draws
a <- paired[["a"]][, "HBB"]
b <- paired[["b"]][, "HBB"]
expected_cov <- (45 / 46) * (22.5 / 24.5) * (2 / 36)
stopifnot(abs(cov(a, b) - expected_cov) < 0.004, all(a >= 0 & a <= 1), all(b >= 0 & b <= 1))
message("Prediction and standardization checks passed.")
