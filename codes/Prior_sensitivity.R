#!/usr/bin/env Rscript
# Optional sensitivity to observation-variance priors. Main results are read-only.
# Rscript codes/Prior_sensitivity.R [all|report] [output-directory] [test-iterations]
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE)[1])
root <- dirname(dirname(normalizePath(script))); setwd(root)
args <- commandArgs(trailingOnly=TRUE)
stage <- if(length(args)) args[1] else 'all'
stopifnot(stage %in% c('all','report'))
out <- if(length(args)>1) args[2] else 'results/prior_sensitivity'
# This optional analysis never writes into the publication inputs.
if(any(strsplit(gsub('\\\\','/',out),'/',fixed=TRUE)[[1]]=='..')) stop("Do not use '..' in output paths")
dir.create(out,recursive=TRUE,showWarnings=FALSE); out<-normalizePath(out)
protected<-c(root,file.path(root,'results'),file.path(root,c('codes','data','figure','results/main','results/figure_data','results/verification')))
stopifnot(!any(out==protected),!any(vapply(protected[-c(1,2)],function(x)startsWith(out,paste0(x,'/')),logical(1))))
source('codes/Model_functions.R'); source('codes/Posterior_functions.R'); compile_model()
main<-readRDS('results/main/analysis.rds'); init<-readRDS('data/estimation_starting_states.rds')
d<-subset(main$data,use_for_fit); objective<-make_objective(d); b<-main$fit$bounds
plan<-data.frame(scenario=c('IG_2_0.5','IG_2_0.05','IG_2_5','IG_1_0.5'),
 shape=c(2,2,2,1),scale=c(.5,.05,5,.5),seed_base=c(2026121000L,2026122000L,2026123000L,2026124000L),
 iterations=c(1280000L,320000L,1280000L,320000L))
if(length(args)>2) {
 n<-as.integer(args[3]);stopifnot(n>=2000L);plan$iterations[-1]<-n
 warning('Test iteration override: do not use these short runs as scientific results')
}
write.csv(plan,file.path(out,'prior_plan.csv'),row.names=FALSE)
parameters<-diagnostics<-contributions<-list()
for(i in seq_len(nrow(plan))) {
 id<-plan$scenario[i];prior<-c(shape=plan$shape[i],scale=plan$scale[i]); niter<-plan$iterations[i]
 folder<-file.path(out,id);dir.create(folder,showWarnings=FALSE);path<-file.path(folder,'analysis.rds')
 if(i==1) obj<-main else if(file.exists(path)) {
  obj<-readRDS(path)
  stopifnot(identical(obj$mcmc$prior,prior),obj$mcmc$niter==niter,identical(obj$data,main$data),identical(obj$fit$bounds,b))
 } else {
  if(stage=='report')stop('Missing posterior: ',path)
  starts<-lapply(init$posterior_starts,function(x)pmin(pmax(x,b$lower+1e-5),b$upper-1e-5));starts[[1]]<-main$fit$par
  one<-function(ch) {
   con<-file(file.path(folder,paste0('chain_',ch,'.log')),'wt');sink(con,type='message');on.exit({sink(type='message');close(con)})
   set.seed(plan$seed_base[i]+ch)
   run_mcmc(objective,d,b,main$fit$par,niter,niter/2,nchains=1,
    initial_states=list(starts[[ch]]),global_r_probability=.1,variance_prior=prior)
  }
  message('Sampling ',id)
  chains<-parallel::mclapply(1:4,one,mc.cores=if(.Platform$OS.type=='windows')1L else 4L,mc.set.seed=FALSE)
  stopifnot(!any(vapply(chains,inherits,logical(1),'try-error')))
  m<-chains[[1]];m$chains<-lapply(chains,function(x)x$chains[[1]])
  m$acceptance<-vapply(chains,function(x)x$acceptance,numeric(1));m$initial_states<-lapply(chains,function(x)x$initial_states[[1]])
  obj<-list(fit=main$fit,data=main$data,mcmc=m,settings=list(chain_seeds=plan$seed_base[i]+1:4))
  saveRDS(obj,path)
 }
 dg<-mcmc_diagnostics(obj$mcmc);diagnostics[[id]]<-cbind(scenario=id,dg)
 if(!all(dg$convergence_screen_pass))stop('Convergence screen failed: ',id,'; extend or diagnose this run')
 s<-do.call(rbind,obj$mcmc$chains)
 values<-cbind(s,cccDNA_half_life=log(2)/s[,'dx'],HBV_DNA_half_life=log(2)/s[,'rho'])
 q<-t(apply(values,2,quantile,c(.025,.5,.975)))
 parameters[[id]]<-data.frame(scenario=id,parameter=colnames(values),mean=colMeans(values),median=q[,2],lower=q[,1],upper=q[,3],row.names=NULL)
 # Evaluate the Fig.3 fraction for every joint draw, with its own alpha.
 fraction<-vapply(seq_len(nrow(s)),function(j) {
  p<-s[j,parameter_names];C<-simulate_model(p,50,1L)[1,'ccc1']
  a<-p['alpha']*C; a/(a+p['lambda']*(-expm1(-p['rr']*50)))
 },numeric(1))
 q<-quantile(fraction,c(.025,.5,.975))
 contributions[[id]]<-data.frame(scenario=id,n=length(fraction),mean=mean(fraction),sd=sd(fraction),lower=q[1],median=q[2],upper=q[3],row.names=NULL)
 rm(s,values,obj);invisible(gc())
}
write.csv(do.call(rbind,parameters),file.path(out,'parameter_comparison.csv'),row.names=FALSE)
write.csv(do.call(rbind,diagnostics),file.path(out,'mcmc_diagnostics.csv'),row.names=FALSE)
z<-do.call(rbind,contributions)
z$mean_change_percentage_points<-100*(z$mean-z$mean[1])
write.csv(z,file.path(out,'Fig3_day50_comparison.csv'),row.names=FALSE)
message('Completed prior sensitivity: ',out)
