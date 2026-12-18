# Section 3. Input is an existing simulated data set.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L, args[1] %in% c("conditionally_independent_censoring",
                                         "conditionally_dependent_censoring"),
          file.exists(args[2]), !file.exists(args[4]))
source(paste0(args[1],".R"))
source("standardize.R")
library(rstan)

fit_one <- function(sm, dat, seed) {
  stopifnot(all(tabulate(dat$V,K)>0))
  fit <- sampling(sm, data=prep_stan_data(dat), init=make_init(K),
                  iter=STAN_ITER, warmup=STAN_WARM, chains=STAN_CHAIN,
                  seed=seed+5000L, refresh=0, cores=1L,
                  control=list(adapt_delta=0.99,max_treedepth=15))
  # Retain joint draws of all model parameters, including transformed subgroup effects.
  # Per-observation Stan predictors can be reconstructed from dat and these draws.
  pars <- c("alpha_T","b1","b2","b3","gamma_v","treatment_effects","kappa",
            "sigma_gamma","gamma_raw","mu_tau","sigma_tau","tau_raw","lp__")
  if (CENSORING=="conditionally dependent censoring") pars <- c(pars,"alpha_C","c1","c2","c3","shape_C","psi_v")
  post <- rstan::extract(fit, pars=c(pars,"eta_baseline"), permuted=TRUE)
  x <- scale(as.matrix(dat[c("L1","L2","L3")]),center=TRUE,scale=FALSE)
  baseline <- cbind(post$b1,post$b2,post$b3)%*%t(x)+as.numeric(post$alpha_T)
  stopifnot(nrow(baseline)==STAN_CHAIN*(STAN_ITER-STAN_WARM),
            max(abs(baseline+post$gamma_v[,dat$V]-post$eta_baseline))<1e-9)
  post$eta_baseline <- NULL
  sp <- get_sampler_params(fit,inc_warmup=FALSE)
  # RStan stores a separate within-chain permutation for the permuted draws.
  indices <- do.call(rbind,lapply(seq_len(STAN_CHAIN), function(i) {
    j <- fit@sim$permutation[[i]]
    data.frame(chain=i, iteration=STAN_WARM+j, divergent=sp[[i]][j,"divergent__"],
               treedepth=sp[[i]][j,"treedepth__"],row.names=NULL)
  }))
  unordered <- rstan::extract(fit,pars="alpha_T",permuted=FALSE,inc_warmup=FALSE)
  stopifnot(nrow(indices)==nrow(baseline), all(as.numeric(post$alpha_T)==
    unordered[,,1][cbind(indices$iteration-STAN_WARM,indices$chain)]))
  diag <- summary(fit,pars=setdiff(pars,"lp__"))$summary
  qc <- c(divergent=sum(indices$divergent),depth_hits=sum(indices$treedepth>=15),
          max_rhat=max(diag[,"Rhat"]),min_neff=min(diag[,"n_eff"]))
  list(dat=dat,post=post,draw_index=indices,qc=qc,seed=seed)
}

dat <- read.csv(args[2])
seed <- as.integer(args[3])
stopifnot(is.finite(seed),seed>=0,all(c("V","A","time","delta","L1","L2","L3") %in% names(dat)),
          all(dat$V %in% 1:K),all(dat$A %in% 0:1),all(dat$delta %in% 0:1),
          all(is.finite(dat$time)), all(dat$time>0))
set.seed(seed)
sm <- stan_model(file=STAN_FILE,auto_write=FALSE)
r <- fit_one(sm,dat,seed)
z <- standardize(r$dat,r$post,seed=r$seed,M=M,t=T_EVAL)
write.csv(data.frame(censoring=CENSORING,seed=r$seed,as.list(r$qc),
                     z[c("g","n_g","method","b","estimate","integrated","lower","upper")]),
          args[4],row.names=FALSE)
