# Run from revised/. No individual data are included.
# cohort.rds: list with X, G (integer 1:K), labels (ordered by G)
# interval_fit.rds: list with posterior draws in $draws from interval.stan.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L,requireNamespace("SeBR"),requireNamespace("posterior"))
dir.create(args[2],recursive=TRUE,showWarnings=FALSE)
e <- readRDS(file.path(args[1],"cohort.rds"))
p <- unclass(posterior::as_draws_matrix(readRDS(file.path(args[1],"interval_fit.rds"))$draws))
B <- nrow(p); N <- nrow(e$X); G <- as.integer(e$G); K <- max(G)
ng <- tabulate(G); inner <- 24L; M <- 30
stopifnot(all(ng>0),length(G)==N,all(p[,"shape"]>0),all(is.finite(e$X)),sum(ng)==N)
normalize <- function(w) {
  w <- w/rowSums(w)
  stopifnot(all(w>=0),max(abs(rowSums(w)-1))<1e-12)
  w
}
# Batch version of the concentration update in SeBR 1.1.0 hbb(sample_alphas=TRUE).
# Only the group counts enter the update. Do not resample weights for each covariate.
set.seed(17012026)
a <- SeBR::concen_hbb(groups=G,nsave=B,shape_alphas=30*K,rate_alphas=1,ngrid=500)
stopifnot(identical(colnames(a),as.character(seq_len(K))), all(a>0))
set.seed(3217217)
pool <- normalize(matrix(rexp(B*N),nrow=B))
xb <- p[,sprintf("beta[%d]",seq_len(ncol(e$X))),drop=FALSE]%*%t(e$X)
rows <- list()
for(method in c("BB","HBB","SeBR")) {
  # Reuse the same pooled draw across all groups and methods.
  set.seed(20261216)
  for(g in seq_len(K)) {
    j <- G==g
    alpha <- switch(method, BB=rep(0,B), HBB=rep(M*N/ng[g],B), SeBR=a[,g])
    lambda <- alpha/(alpha+ng[g])
    shape <- pool*alpha
    shape[,j] <- shape[,j]+1
    eta <- xb+p[,"alpha"]+p[,sprintf("gamma[%d]",g)]
    tau <- p[,sprintf("tau[%d]",g)]
    pred <- lapply(c(6,9),function(h) {
      u <- log(h/12)-eta
      100*(pnorm((u-tau)/p[,"shape"])-pnorm(u/p[,"shape"]))
    })
    draws <- lapply(seq_len(if(method=="BB") 1L else inner),function(k) {
      w <- if(method=="BB") normalize(pool[,j,drop=FALSE]) else
        normalize(matrix(rgamma(B*N,as.vector(shape)),nrow=B))
      vapply(pred,function(d) rowSums(w*(if(method=="BB") d[,j,drop=FALSE] else d)),numeric(B))
    })
    for(h in 1:2) {
      z <- vapply(draws,function(x)x[,h],numeric(B))
      stopifnot(all(sign(z)==-sign(tau)),all(abs(z)<=100))
      d <- pred[[h]]
      integrated <- mean((1-lambda)*rowMeans(d[,j,drop=FALSE])+lambda*rowMeans(d))
      ci <- unname(quantile(z,c(.025,.975)))
      rows[[length(rows)+1]] <- data.frame(g,subgroup=e$labels[g],n_g=ng[g],month=c(6,9)[h],
        method,alpha_mean=mean(alpha),b_g=mean(lambda)*(1-ng[g]/N),rd=mean(z),
        lower=ci[1],upper=ci[2],width=diff(ci),sd=sd(c(z)),pr_positive=mean(z>0),
        integrated_mean=integrated)
    }
    message(method," ",g)
  }
}
r <- do.call(rbind,rows)
write.csv(r,file.path(args[2],"estimates.csv"),row.names=FALSE)
writeLines(c(paste("SeBR",packageVersion("SeBR")),capture.output(sessionInfo())),file.path(args[2],"session.txt"))
