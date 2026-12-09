#!/usr/bin/env Rscript
# Optional one-sided bound sensitivity and response figure reproduction.
# Rscript codes/Range_sensitivity.R figures [output-directory]
# Rscript codes/Range_sensitivity.R posterior [existing-grid-directory] [iterations]
# Rscript codes/Range_sensitivity.R all [output-directory] [iterations]
# "figures" uses archived summaries. "posterior" fills missing MCMC runs
# from a saved RSS_grid_fits.rds. "all" repeats all 36 refits and MCMC.
# Main publication results are never overwritten.
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(),value=TRUE)[1]))
archive<-normalizePath(file.path(dirname(script),'..'));setwd(archive)
args<-commandArgs(trailingOnly=TRUE);stage<-if(length(args))args[1] else 'figures'
stopifnot(stage %in% c('figures','posterior','all'))
out<-if(length(args)>1)args[2] else 'results/range_sensitivity'
dir.create(out,recursive=TRUE,showWarnings=FALSE);out<-normalizePath(out)
protected<-vapply(c('codes','data','figure','results/main','results/figure_data','results/verification'),function(p)
 identical(out,file.path(archive,p))||startsWith(out,paste0(file.path(archive,p),'/')),logical(1))
stopifnot(out!=archive,out!=file.path(archive,'results'),!any(protected))
work<-out;niter<-if(length(args)>2)as.integer(args[3]) else 320000L;stopifnot(niter>=2000L)
source('codes/Model_functions.R')
Sys.setenv(XDG_CACHE_HOME=file.path(tempdir(),'font-cache'))
dir.create(Sys.getenv('XDG_CACHE_HOME'),recursive=TRUE,showWarnings=FALSE)
if(stage %in% c('posterior','all')) {
build <- file.path(work, 'build')
dir.create(build, recursive=TRUE, showWarnings=FALSE)
file.copy('codes/Model_equations.c', file.path(build, 'final.c'), overwrite=TRUE)
setwd(build)
stopifnot(system2(file.path(R.home('bin'), 'R'), c('CMD','SHLIB','final.c'),
                  stdout='compile.log', stderr='compile.log') == 0)
dyn.load(normalizePath(paste0('final', .Platform$dynlib.ext)))
setwd(archive)
}
if(stage=='all') {
obj <- readRDS('results/main/analysis.rds')
adopted <- obj$fit
archived_data <- obj$data
rm(obj); invisible(gc())
inp <- read_data(file.path(work, 'data'))
dat <- subset(inp$data, use_for_fit)
stopifnot(nrow(dat)==86L, sum(inp$data$use_for_validation)==68L,
          !anyDuplicated(dat$observation_id))
key <- function(d) paste(d$condition,d$marker,d$time)
old <- subset(archived_data,use_for_fit)
stopifnot(identical(sort(key(dat)),sort(key(old))),
          max(abs(dat$value-old$value[match(key(dat),key(old))]))<1e-7)
objective <- make_objective(dat)
base <- make_bounds(initial)
bounds_for <- function(i,j) {
  b <- base
  b$lower['lambda'] <- b$lower['lambda']-i*log(10)
  b$upper['rr'] <- b$upper['rr']+j*log(10)
  b
}
clip <- function(th,b) setNames(pmin(pmax(th,b$lower+1e-9),b$upper-1e-9),parameter_names)
fit_one <- function(th,b,label,coord='q') {
  th <- clip(th,b)
  encode <- if(coord=='q') to_q else identity
  decode <- if(coord=='q') from_q else identity
  qb <- if(coord=='q') q_bounds(b) else b
  fun <- function(q) {
    z <- decode(q)
    if(any(!is.finite(z))) return(1e100)
    if(any(z<b$lower-1e-10 | z>b$upper+1e-10))
      return(1e50+sum(pmax(b$lower-z,0)^2+pmax(z-b$upper,0)^2))
    objective(z)
  }
  z <- tryCatch(nlminb(encode(th),fun,lower=qb$lower,upper=qb$upper,
    control=list(iter.max=5000,eval.max=16000,rel.tol=1e-11,x.tol=1e-9)),
    error=function(e) list(par=encode(th),convergence=99L,message=conditionMessage(e)))
  z$par <- setNames(decode(z$par),parameter_names)
  valid <- all(is.finite(z$par)) && all(z$par>=b$lower-1e-8 & z$par<=b$upper+1e-8)
  z$rss <- if(valid) objective(z$par) else 1e100
  z$label <- label; z$coordinates <- coord
  if(z$convergence != 0L && valid) {
    zz <- tryCatch(optim(clip(z$par,b),objective,method='L-BFGS-B',
      lower=b$lower,upper=b$upper,control=list(maxit=6000,factr=1e4,pgtol=1e-8)),error=function(e)NULL)
    if(!is.null(zz) && zz$convergence==0L && zz$value<=z$rss+1e-7) {
      zz$rss<-objective(zz$par);zz$label<-label;zz$coordinates<-'theta_LBFGSB';z<-zz
    }
  }
  z
}
best_of <- function(fs) {
  v <- vapply(fs,function(x)x$rss,numeric(1))
  ix <- which(vapply(fs,function(x)x$convergence==0L,logical(1)) & v<=min(v)+1e-7)
  fs[[if(length(ix)) ix[which.min(v[ix])] else which.min(v)]]
}
grid <- expand.grid(lambda_lower_decades=0:5,r_upper_decades=0:5)
grid <- grid[order(rowSums(grid),grid$lambda_lower_decades),]
id_for <- function(i,j) paste(i,j,sep='_')
checkpoint <- file.path(work,'grid_fits.rds')
fits <- if(file.exists(checkpoint)) readRDS(checkpoint) else list()
for(k in seq_len(nrow(grid))) {
  i <- grid$lambda_lower_decades[k]; j <- grid$r_upper_decades[k]; id <- id_for(i,j)
  if(!is.null(fits[[id]])) next
  b <- bounds_for(i,j)
  set.seed(2026120600L+10*i+j)
  starts <- list(adopted=adopted$par,reference=log(initial))
  for(nb in c(id_for(max(0,i-1),j),id_for(i,max(0,j-1))))
    if(!is.null(fits[[nb]])) starts[[paste0('neighbor_',nb)]] <- fits[[nb]]$best$par
  for(s in 1:8) starts[[paste0('local_',s)]] <- clip(adopted$par+rnorm(9,0,if(s<=4)1 else 3),b)
  attempts <- 0L; accepted <- 0L
  while(accepted<8L && attempts<1000L) {
    attempts <- attempts+1L
    th <- setNames(runif(9,b$lower,b$upper),parameter_names)
    if(objective(th)<1e6) {accepted<-accepted+1L; starts[[paste0('broad_',accepted)]]<-th}
  }
  fs <- parallel::mclapply(seq_along(starts),function(s)
    fit_one(starts[[s]],b,names(starts)[s],if(s%%4==0)'theta' else 'q'),
    mc.cores=if(.Platform$OS.type == "windows") 1L else 4L,mc.set.seed=FALSE)
  for(coord in c('theta','q')) fs[[length(fs)+1L]] <- fit_one(best_of(fs)$par,b,paste0('polish_',coord),coord)
  fits[[id]] <- list(bounds=b,best=best_of(fs),candidates=fs)
  saveRDS(fits,checkpoint)
  message(sprintf('lambda lower -%d, r upper +%d: RSS %.10f',i,j,fits[[id]]$best$rss))
}
# Project wider optima into each narrower domain as an additional check.
for(k in rev(seq_len(nrow(grid)))) {
  i<-grid$lambda_lower_decades[k]; j<-grid$r_upper_decades[k]; id<-id_for(i,j)
  for(nb in c(id_for(min(5,i+1),j),id_for(i,min(5,j+1)))) {
    z<-fit_one(fits[[nb]]$best$par,fits[[id]]$bounds,paste0('reverse_',nb),'theta')
    fits[[id]]$candidates[[length(fits[[id]]$candidates)+1L]]<-z
  }
  fits[[id]]$best<-best_of(fits[[id]]$candidates)
  # At an active box constraint, nlminb can report singular convergence.
  # Refine the remaining coordinates with the active bounds exact, then check
  # that moving each active coordinate back into the feasible domain does not
  # lower RSS. Retain this diagnostic explicitly in the optimization audit.
  z<-fits[[id]]$best;b<-fits[[id]]$bounds
  if(z$convergence!=0L) {
    th<-z$par;atlo<-abs(th-b$lower)<1e-4;athi<-abs(th-b$upper)<1e-4
    th[atlo]<-b$lower[atlo];th[athi]<-b$upper[athi];free<-which(!(atlo|athi))
    q0<-to_q(th);qb<-q_bounds(b)
    decode_free<-function(v){q<-q0;q[free]<-v;p<-from_q(q);p[atlo|athi]<-th[atlo|athi];p}
    fun<-function(v)objective(decode_free(v))
    zz<-nlminb(q0[free],fun,lower=qb$lower[free],upper=qb$upper[free],
      control=list(iter.max=6000,eval.max=18000,rel.tol=1e-10))
    th<-decode_free(zz$par);zz$par<-th;zz$rss<-objective(th)
    release<-vapply(which(atlo|athi),function(a){p<-th;p[a]<-p[a]+if(atlo[a])1e-4 else -1e-4;objective(p)-zz$rss},numeric(1))
    if(zz$convergence==0L && zz$rss<=z$rss+1e-6 && all(release>=-1e-7)) {
      zz$label<-'active_bound_refinement';zz$coordinates<-'q_free_with_feasible_release_check'
      zz$boundary_release_RSS_change<-release
      fits[[id]]$candidates[[length(fits[[id]]$candidates)+1L]]<-zz
      fits[[id]]$best<-zz
    }
  }
}
saveRDS(fits,checkpoint)
summaries<-audits<-checks<-domains<-list()
for(k in seq_len(nrow(grid))) {
  i<-grid$lambda_lower_decades[k];j<-grid$r_upper_decades[k];f<-fits[[id_for(i,j)]]
  th<-f$best$par;b<-f$bounds;p<-exp(th)
  exact<-simulate_model(p,sort(unique(dat$time)),1:4)
  numerical<-simulate_model(p,sort(unique(dat$time)),1:4,reference=TRUE,rtol=1e-10)
  delta<-max(abs(log(exact[,-1])-log(numerical[,-1])))
  stopifnot(delta<1e-5,f$best$convergence==0L)
  summaries[[k]]<-data.frame(lambda_lower_decades=i,r_upper_decades=j,
    lambda_lower=exp(b$lower['lambda']),r_upper=exp(b$upper['rr']),RSS=f$best$rss,
    lower_boundary=paste(parameter_names[abs(th-b$lower)<1e-4],collapse=';'),
    upper_boundary=paste(parameter_names[abs(th-b$upper)<1e-4],collapse=';'),
    cccDNA_half_life_at_RSS_fit=log(2)/p['dx'],t(p),row.names=NULL)
  checks[[k]]<-data.frame(lambda_lower_decades=i,r_upper_decades=j,max_log_trajectory_difference=delta)
  domains[[k]]<-data.frame(lambda_lower_decades=i,r_upper_decades=j,parameter=parameter_names,
    lower=exp(b$lower),upper=exp(b$upper),row.names=NULL)
  audits[[k]]<-do.call(rbind,lapply(f$candidates,function(z)data.frame(lambda_lower_decades=i,
    r_upper_decades=j,start=z$label,coordinates=z$coordinates,RSS=z$rss,convergence=z$convergence)))
}
tab<-do.call(rbind,summaries)
for(i in 0:5) stopifnot(all(diff(tab$RSS[tab$lambda_lower_decades==i][order(tab$r_upper_decades[tab$lambda_lower_decades==i])])<1e-5))
for(j in 0:5) stopifnot(all(diff(tab$RSS[tab$r_upper_decades==j][order(tab$lambda_lower_decades[tab$r_upper_decades==j])])<1e-5))
write.csv(tab,file.path(out,'RSS_grid.csv'),row.names=FALSE)
write.csv(do.call(rbind,domains),file.path(out,'parameter_domains.csv'),row.names=FALSE)
write.csv(do.call(rbind,audits),file.path(out,'optimization_starts.csv'),row.names=FALSE)
write.csv(do.call(rbind,checks),file.path(out,'solver_verification.csv'),row.names=FALSE)
saveRDS(list(fits=fits,data=inp$data,adopted=adopted,session=sessionInfo()),file.path(out,'RSS_grid_fits.rds'))
}

if(stage %in% c('posterior','all')) {
x<-readRDS(file.path(out,'RSS_grid_fits.rds'))
stopifnot(identical(x$data, readRDS('results/main/analysis.rds')$data))
tab<-read.csv(file.path(out,'RSS_grid.csv'))
dat<-subset(x$data,use_for_fit);objective<-make_objective(dat)
initialization<-readRDS('data/estimation_starting_states.rds')
domains <- 0:5
for(k in domains) {
  id<-paste(k,k,sep='_');folder<-file.path(out,paste0('posterior_',id));dir.create(folder,showWarnings=FALSE)
  target<-file.path(folder,paste0('analysis_',niter,'.rds'))
  f<-x$fits[[id]];fit<-f$best;fit$bounds<-f$bounds;b<-f$bounds
  stopifnot(abs(objective(fit$par)-fit$rss)<1e-5)
  prior <- c(shape=2,scale=.5)
  if(file.exists(target)) {
    cached <- readRDS(target)
    stopifnot(identical(cached$mcmc$prior,prior),is.null(cached$mcmc$fixed_variance),
      identical(cached$fit$bounds,b),identical(cached$data,x$data),
      all(mcmc_diagnostics(cached$mcmc)$convergence_screen_pass))
    next
  }
  if(k == 4L) {
    main <- readRDS("results/main/analysis.rds")
    stopifnot(identical(main$mcmc$prior,prior),identical(main$fit$bounds,b),identical(main$data,x$data))
    saveRDS(main,target)
    next
  }
  f<-x$fits[[id]];fit<-f$best;fit$bounds<-f$bounds;b<-f$bounds
  starts<-lapply(initialization$posterior_starts,function(s)pmin(pmax(s,b$lower+1e-6),b$upper-1e-6))
  starts[[1]]<-pmin(pmax(fit$par,b$lower+1e-6),b$upper-1e-6)
  # Four dispersed starts; use the same priors and transition kernel as main.
  one<-function(ch) {
    set.seed(2026120500L+100*k+ch)
    log<-file.path(folder,paste0('chain_',ch,'_',niter,'.log'))
    con<-file(log,'wt');sink(con,type='message');on.exit({sink(type='message');close(con)})
    run_mcmc(objective,dat,b,fit$par,niter,floor(niter/2),nchains=1,
      initial_states=list(starts[[ch]]),global_r_probability=.1,
      variance_prior=prior)
  }
  message('Starting domain ',id,': four chains, ',niter,' iterations each')
  cs<-parallel::mclapply(1:4,one,mc.cores=if(.Platform$OS.type == "windows") 1L else 4L,mc.set.seed=FALSE)
  stopifnot(!any(vapply(cs,inherits,logical(1),'try-error')))
  m<-cs[[1]];m$chains<-lapply(cs,function(y)y$chains[[1]])
  m$acceptance<-vapply(cs,function(y)y$acceptance,numeric(1))
  m$initial_states<-lapply(cs,function(y)y$initial_states[[1]])
  diag<-mcmc_diagnostics(m)
  saveRDS(list(fit=fit,data=x$data,mcmc=m,settings=list(lambda_lower_decades=k,r_upper_decades=k,
    iterations=niter,variance_prior=prior,exploratory=TRUE)),target)
  write.csv(diag,file.path(folder,paste0('diagnostics_',niter,'.csv')),row.names=FALSE)
  message('Completed ',id,': max Rhat=',max(diag$rank_split_Rhat),'; min ESS=',min(diag$ESS_coda))
  if (!all(diag$convergence_screen_pass))
    stop('Posterior fails the convergence screen; extend or diagnose the chains: ',id)
}
summaries<-diagnostics<-list()
for(k in domains) {
  id<-paste(k,k,sep='_');folder<-file.path(out,paste0('posterior_',id))
  obj<-readRDS(file.path(folder,paste0('analysis_',niter,'.rds')))
  s<-do.call(rbind,obj$mcmc$chains);diag<-mcmc_diagnostics(obj$mcmc)
  diagnostics[[id]]<-cbind(domain=id,diag)
  s<-cbind(s,cccDNA_half_life=log(2)/s[,'dx'])
  q<-t(apply(s,2,quantile,c(.025,.5,.975)))
  summaries[[id]]<-data.frame(domain=id,quantity=colnames(s),lower=q[,1],median=q[,2],upper=q[,3],mean=colMeans(s),
    convergence_pass=all(diag$convergence_screen_pass),row.names=NULL)
  # Joint-draw source contributions, exactly the Condition 1 definition in Fig.3.
  set.seed(2026120500L+k);ids<-sample.int(nrow(s),10000L)
  frac<-numeric(length(ids))
  for(i in seq_along(ids)) {
    p<-s[ids[i],parameter_names];C<-simulate_model(p,50,1L)[1,'ccc1']
    a<-p['alpha']*C;v<-p['lambda']*(-expm1(-p['rr']*50));frac[i]<-a/(a+v)
  }
  q<-quantile(frac,c(.025,.5,.975))
  summaries[[id]]<-rbind(summaries[[id]],data.frame(domain=id,quantity='cccDNA_fraction_day50',
    lower=q[1],median=q[2],upper=q[3],mean=mean(frac),convergence_pass=all(diag$convergence_screen_pass),row.names=NULL))
  write.csv(data.frame(draw=ids,fraction=frac),file.path(folder,'Fig3_day50_draws.csv'),row.names=FALSE)
}
write.csv(do.call(rbind,summaries),file.path(out,'posterior_comparison.csv'),row.names=FALSE)
write.csv(do.call(rbind,diagnostics),file.path(out,'posterior_diagnostics.csv'),row.names=FALSE)

 rss_rows<-data.frame(type='RSS',domain=paste(tab$lambda_lower_decades,tab$r_upper_decades,sep='_'),parameter=NA_character_,lower=NA_real_,median=NA_real_,upper=NA_real_,mean=NA_real_,RSS=tab$RSS)
 q<-do.call(rbind,summaries)
 range_table<-rbind(rss_rows,data.frame(type='posterior',domain=q$domain,parameter=q$quantity,lower=q$lower,median=q$median,upper=q$upper,mean=q$mean,RSS=NA_real_))
 write.csv(range_table,file.path(out,'range_sensitivity.csv'),row.names=FALSE)
} else {
 cached<-'results/figure_data/range_sensitivity.csv'
 range_table<-read.csv(cached)
}
# Panel a follows the diagonal of the full grid. Panel b shows all nine
# parameters at every step k=0,...,5. Lambda and r span many orders of
# magnitude, so their vertical axes are logarithmic. Other axes are linear.
rss<-subset(range_table,type=='RSS');dec<-do.call(rbind,strsplit(rss$domain,'_',fixed=TRUE))
i<-as.integer(dec[,1]);j<-as.integer(dec[,2]);z<-rss[i==j,];z$k<-i[i==j];z<-z[order(z$k),]
pars<-c('x0','y0','dx','epsilon','lambda','f','alpha','rho','rr')
labs<-expression(C(0),D(0),d,epsilon,lambda,f,alpha,rho,r)
posterior_steps<-0:5
posterior_domains<-paste(posterior_steps,posterior_steps,sep='_')
posterior_colors<-ifelse(posterior_steps==4L,'#3366CC','black')
plot_rss<-function(){
 par(mar=c(3.2,4.4,1.2,1),mgp=c(2.1,.55,0),las=1,bty='l')
 plot(z$k,z$RSS,type='b',pch=16,lwd=1.2,cex=.8,xlim=c(-.1,5.1),ylim=c(64,80),xaxt='n',xlab='Additional one-sided expansion (orders of magnitude)',ylab='Minimum RSS')
 axis(1,at=0:5);abline(h=min(z$RSS),lty=2,col='#AAAAAA',lwd=.7)
 points(4,z$RSS[z$k==4],pch=16,col='#3366CC',cex=1.2);text(4,68,'Selected',col='#3366CC',cex=.8)
 mtext('a',side=3,adj=-.10,line=.05,font=2,cex=1.3)
}
plot_all<-function(){
 layout(rbind(c(1,1,1),c(2,3,4),c(5,6,7),c(8,9,10)),heights=c(.95,1,1,1))
 par(family='Arial',cex=.9,oma=c(2.7,.4,.4,.2));plot_rss()
 for(ii in seq_along(pars)){
  q<-subset(range_table,type=='posterior' & parameter==pars[ii] & domain %in% posterior_domains)
  q<-q[match(posterior_domains,q$domain),]
  stopifnot(nrow(q)==length(posterior_steps),all(is.finite(q$median)),all(q$lower>0),
            all(q$lower<=q$median),all(q$median<=q$upper))
  is_log<-pars[ii] %in% c('lambda','rr')
  yr<-range(q$lower,q$upper)
  if(is_log){ly<-log10(yr);pad<-diff(ly)*.08;yr<-10^(ly+c(-pad,pad))}
  else {pad<-diff(yr)*.08;yr<-yr+c(-pad,pad)}
  par(mar=c(2.4,4.4,2.1,1),mgp=c(2.7,.6,0),las=1,bty='l')
  plot(posterior_steps,q$median,type='n',xlim=c(-.35,5.35),ylim=yr,
       log=if(is_log)'y' else '',xaxt='n',yaxt=if(is_log)'n' else 's',
       xlab='',ylab='',main=labs[[ii]])
  axis(1,at=0:5)
  if(is_log){
   powers<-pretty(log10(yr),n=4);powers<-powers[10^powers>=yr[1] & 10^powers<=yr[2]]
   axis(2,at=10^powers,labels=as.expression(lapply(powers,function(v)bquote(10^.(v)))))
  }
  segments(posterior_steps,q$lower,posterior_steps,q$upper,col=posterior_colors,lwd=.8)
  points(posterior_steps,q$median,pch=16,col=posterior_colors,cex=.7)
  if(ii==1)mtext('b',side=3,adj=-.23,line=.5,font=2,cex=1.3)
 }
 mtext('Additional one-sided expansion (orders of magnitude)',side=1,outer=TRUE,line=1.0,cex=.9)
}
for(name in c('Response_Fig1','Response_Fig1a')){
 size<-if(name=='Response_Fig1')c(8.4,9.6) else c(6.6,4.2);fun<-if(name=='Response_Fig1')plot_all else plot_rss
 for(ext in c('pdf','png','svg')){
  target<-file.path(out,paste0(name,'.',ext))
  if(ext=='pdf')cairo_pdf(target,width=size[1],height=size[2],family='Arial')
  if(ext=='png')ragg::agg_png(target,width=size[1],height=size[2],units='in',res=300)
  if(ext=='svg')svg(target,width=size[1],height=size[2],family='Arial')
  par(family='Arial');fun();dev.off()
 }
}
message('Created response figures in ',out)
