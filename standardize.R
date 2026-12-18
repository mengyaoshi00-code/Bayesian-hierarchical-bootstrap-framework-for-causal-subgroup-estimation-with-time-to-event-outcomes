# delta(g) is the draw-by-observation matrix S(t | 1, X, g) - S(t | 0, X, g).
# Weighting the contrast uses exactly the same weights for both treatments.
standardize <- function(group, delta, M = 15, keep_draws = FALSE) {
  n <- length(group)
  stopifnot(n > 0L, !anyNA(group), length(M) == 1L, is.finite(M), M > 0)
  if (is.factor(group)) group <- as.character(group)
  labels <- sort(unique(group))
  first <- delta(labels[1])
  stopifnot(is.matrix(first), nrow(first) > 1L)
  B <- nrow(first)
  normalize <- function(w) w / rowSums(w)

  # Draw the pooled distribution ONCE per posterior draw, shared by all g.
  pool <- normalize(matrix(rgamma(B * n, shape = 1), B, n))
  draws <- vector("list", length(labels))
  names(draws) <- as.character(labels)
  rows <- vector("list", length(labels))
  for (k in seq_along(labels)) {
    g <- labels[k]
    h <- if (k == 1L) first else delta(g)
    stopifnot(is.matrix(h), nrow(h) == B, ncol(h) == n,
              all(is.finite(h)), all(abs(h) <= 1))
    inside <- group == g
    ng <- sum(inside)
    within <- h[, inside, drop = FALSE]

    # Full conditional Dirichlet draws, including uncertainty at both levels.
    alpha <- n * M / ng
    shape <- alpha * pool
    shape[, inside] <- shape[, inside] + 1
    hbb <- normalize(matrix(rgamma(B * n, shape = as.vector(shape)), B, n))
    bb <- normalize(matrix(rexp(B * ng), B, ng))
    z <- cbind(EMP = rowMeans(within), BB = rowSums(bb * within),
               HBB = rowSums(hbb * h))
    stopifnot(all(is.finite(z)))
    if (keep_draws) draws[[k]] <- z

    # Average over bootstrap weights for a mean check only. Intervals use z.
    b_g <- M * (n - ng) / (n * M + ng^2)
    D_g <- if (ng < n) mean(h[, !inside, drop = FALSE]) - mean(within) else NA_real_
    pooled_shift <- if (ng < n) b_g * D_g else 0
    rows[[k]] <- data.frame(
      group = g, size = ng, method = colnames(z),
      outside_weight = c(0, 0, b_g), D_g = D_g,
      estimate = colMeans(z), lower = apply(z, 2, quantile, 0.025),
      upper = apply(z, 2, quantile, 0.975),
      integrated_mean = mean(within) + c(0, 0, pooled_shift), row.names = NULL
    )
  }
  summary <- do.call(rbind, rows)
  if (keep_draws) list(summary = summary, draws = draws) else summary
}
