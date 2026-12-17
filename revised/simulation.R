# Run from revised/. Scenario 1:6, replicate 1:1000.
args <- commandArgs(TRUE)
stopifnot(length(args)==4L, args[1] %in% c("independent","dependent"))
sc <- as.integer(args[2]); rep_id <- as.integer(args[3])
stopifnot(sc %in% 1:6,rep_id %in% 1:1000,!file.exists(args[4]))
source(paste0(args[1],".R"))
source("standardize.R")
library(rstan)
seed_for <- function(job, sc, s) BASE_SEED+(job-1L)*100000L+(sc-1L)*1000L+s

fit_one <- function(sm, job, sc, s) {
  seed <- seed_for(job,sc,s)
  setting <- scenarios$setting[sc]
  alloc <- scenarios$probs_scenario[sc]
  dat <- generate_data(n=N,K=K,seed=seed,setting=setting,probs_scenario=alloc)
  stopifnot(all(tabulate(dat$V,K)>0))
  fit <- sampling(sm, data=prep_stan_data(dat), init=make_init(K),
                  iter=STAN_ITER, warmup=STAN_WARM, chains=STAN_CHAIN,
                  seed=seed+5000L, refresh=0, cores=1L,
                  control=list(adapt_delta=0.99,max_treedepth=15))
  # Retain joint draws of all model parameters, including transformed subgroup effects.
  # Per-observation Stan predictors can be reconstructed from dat and these draws.
  pars <- c("alpha_T","b1","b2","b3","gamma_v","treatment_effects","kappa",
            "sigma_gamma","gamma_raw","mu_tau","sigma_tau","tau_raw","lp__")
  if (CENSORING=="informative") pars <- c(pars,"alpha_C","c1","c2","c3","shape_C","psi_v")
  post <- rstan::extract(fit, pars=c(pars,"eta_baseline"), permuted=TRUE)
  baseline <- base_predictor(dat,post)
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
  list(dat=dat,post=post,draw_index=indices,qc=qc,seed=seed,stan_seed=seed+5000L,
       weight_seed=seed+9000L,sc=sc,array_index=job,sim=(job-1L)*n_sim_per_job+s,
       setting=setting,probs_scenario=alloc,censoring=CENSORING)
}
sm <- stan_model(file=paste0(args[1],".stan"),auto_write=FALSE)
r <- fit_one(sm, (rep_id-1L)%/%10L+1L, sc, (rep_id-1L)%%10L+1L)
truth <- precompute_population_ates(T_EVAL,r$setting)
z <- standardize(r$dat,r$post,truth,r$seed,M=M,t=T_EVAL,
                 sensitivity=requireNamespace("SeBR",quietly=TRUE))
write.csv(data.frame(censoring=args[1],scenario=sc,setting=r$setting,
    allocation=r$probs_scenario,replicate=rep_id,seed=r$seed,as.list(r$qc),z),
    args[4],row.names=FALSE)
