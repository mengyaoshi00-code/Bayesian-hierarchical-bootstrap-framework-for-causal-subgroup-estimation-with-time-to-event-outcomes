# Illustrative simulation interface for posterior standardization.
# delta(g) returns a draws x observations matrix of survival differences at t.
# Evaluate BOTH potential outcomes at subgroup g, including its intercept.
standardize <- function(group, delta, M = 15) {
  n <- length(group)
  levels <- sort(unique(group))
  stopifnot(n > 1, !anyNA(group), length(M)==1, is.finite(M), M>0)
  normalize <- function(w) w / rowSums(w)
  first <- delta(levels[1])
  B <- nrow(first)
  stopifnot(B > 1)
  pooled <- normalize(matrix(rexp(B*n), B, n))
  rows <- lapply(seq_along(levels), function(k) {
    g <- levels[k]
    d <- if (k==1) first else delta(g)
    stopifnot(is.matrix(d), nrow(d)==B, ncol(d)==n, all(is.finite(d)), all(abs(d)<=1))
    j <- group == g
    ng <- sum(j)
    alpha <- n*M/ng
    a <- alpha*pooled
    a[,j] <- a[,j] + 1
    w <- normalize(matrix(rgamma(B*n, as.vector(a)), B, n))
    bb <- normalize(matrix(rexp(B*ng), B, ng))
    within <- d[,j,drop=FALSE]
    z <- cbind(EMP=rowMeans(within), BB=rowSums(bb*within), HBB=rowSums(w*d))
    data.frame(group=g, size=ng, method=colnames(z),
               outside_weight=c(0,0,M*(n-ng)/(n*M+ng^2)),
               estimate=colMeans(z), lower=apply(z,2,quantile,.025),
               upper=apply(z,2,quantile,.975), row.names=NULL)
  })
  do.call(rbind,rows)
}
