# Run from revised/. Input directory must contain the authorized cohort.rds.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L)
out <- args[1]
D <- readRDS(file.path(out,"cohort.rds"))$D
suppressPackageStartupMessages(library(cmdstanr))
dest<-file.path(out,'interval_fit.rds')
stopifnot(!file.exists(dest))
mod <- cmdstan_model("interval.stan")
pars <- c("alpha","mu_tau","sigma_tau","sigma_gamma","shape","beta","gamma","tau")
for(k in 1:2){
  seed <- 20261202L
  ad <- c(.95,.99)[k]
  fit <- mod$sample(data=D,chains=4,parallel_chains=4,iter_warmup=1000,iter_sampling=1000,
        seed=seed,adapt_delta=ad,max_treedepth=12,refresh=500,show_messages=FALSE)
  stopifnot(all(fit$return_codes()==0))
  ds <- fit$draws(variables=pars)
  qc <- fit$summary(variables=c(pars,"gamma_raw","tau_raw"))
  diag <- fit$diagnostic_summary(quiet=TRUE)
  q <- data.frame(n=D$N,events=D$E,censored=D$C,seed,adapt_delta=ad,max_rhat=max(qc$rhat),
    min_bulk_ess=min(qc$ess_bulk),min_tail_ess=min(qc$ess_tail),divergences=sum(diag$num_divergent),
    depth_hits=sum(diag$num_max_treedepth),min_ebfmi=min(diag$ebfmi))
  print(q)
  write.csv(q,file.path(out,paste0("fit_attempt_",k,".csv")),row.names=FALSE)
  ok<-with(q,divergences==0 && max_rhat<1.01 && depth_hits==0 && min(min_bulk_ess,min_tail_ess)>400 && min_ebfmi>.3)
  if(ok) break
}
stopifnot(ok)
saveRDS(list(draws=ds,q=q,detail=qc),dest)
write.csv(qc,file.path(out,'diagnostics.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
