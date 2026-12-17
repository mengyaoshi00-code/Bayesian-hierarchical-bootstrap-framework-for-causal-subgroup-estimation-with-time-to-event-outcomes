# Simulation contrast: survival under 1 minus survival under 0 at t=2.
standardize <- function(dat, p, truth, seed, M=15, t=2, sensitivity=FALSE, bb_draws=NULL) {
  G <- dat$V; ng <- tabulate(G,4L); N <- length(G); B <- length(p$kappa)
  stopifnot(sum(ng)==N,all(ng>0),all(p$kappa>0),M>0,length(truth)==4)
  x <- scale(as.matrix(dat[c("L1","L2","L3")]),center=TRUE,scale=FALSE)
  base <- cbind(p$b1,p$b2,p$b3)%*%t(x)+as.numeric(p$alpha_T)
  k <- as.numeric(p$kappa)
  S <- function(eta) exp(-(t/exp(eta-lgamma(1+1/k)))^k)
  norm <- function(w) w/rowSums(w)
  if(sensitivity) {
    set.seed(seed+10000L)
    a <- SeBR::concen_hbb(groups=G,nsave=B,ngrid=500)
    stopifnot(identical(colnames(a),as.character(1:4)))
  }
  set.seed(seed+9000L)
  # The same pooled weights apply to all subgroups at a given posterior draw.
  pool <- norm(matrix(rgamma(B*N,1),B,N))
  out <- list()
  for(g in 1:4) {
    j <- G==g
    eta <- base+as.numeric(p$gamma_v[,g])
    h <- S(eta+as.numeric(p$treatment_effects[,g]))-S(eta)
    inside <- h[,j,drop=FALSE]
    emp <- rowMeans(inside)
    # Preserve the fixed-M stream independently of sensitivity and BB draws.
    draw <- function(alpha) {
      shape <- pool*alpha
      shape[,j] <- shape[,j]+1
      w <- norm(matrix(rgamma(B*N,as.vector(shape)),B,N))
      stopifnot(max(abs(rowSums(w)-1))<1e-12)
      rowSums(w*h)
    }
    fixed <- N*M/ng[g]
    z <- list(EMP=emp,HBB=draw(fixed))
    stream <- .Random.seed
    set.seed(seed+11000L+g)
    z$BB <- if(is.null(bb_draws)) rowSums(norm(matrix(rexp(B*ng[g]),B))*inside) else bb_draws[[g]]
    if(sensitivity) z$SeBR <- draw(a[,g])
    assign(".Random.seed",stream,envir=.GlobalEnv)
    for(method in names(z)) {
      v <- z[[method]]
      stopifnot(length(v)==B,all(is.finite(v)),all(abs(v)<=1))
      alpha <- switch(method,HBB=fixed,SeBR=a[,g],0)
      b <- mean(alpha/(alpha+ng[g]))*(1-ng[g]/N)
      ci <- unname(quantile(v,c(.025,.975)))
      out[[length(out)+1]] <- data.frame(g,n_g=ng[g],method,b,truth=truth[g],
         estimate=mean(v),integrated=mean(emp)+b*(mean(h[,!j])-mean(emp)),
         lower=ci[1],upper=ci[2],covers=ci[1]<=truth[g] && truth[g]<=ci[2])
    }
  }
  do.call(rbind,out)
}
