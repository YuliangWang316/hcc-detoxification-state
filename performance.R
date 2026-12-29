# Frozen predictions. Kaplan-Meier with failures before censoring at a tied time.
risk24=function(x,params){
 stopifnot(all(x$advanced%in%0:1))
 preds=lapply(c("B","G3"),function(m){
    a=params[params$model==m,]
    z=scale(as.matrix(x[,a$term]),center=a$center,scale=a$spread)
    H=ifelse(x$advanced==0,a$H24_early[1],a$H24_late[1])
    -expm1(-H*exp(drop(z%*%a$beta)))
 })
 data.frame(t=x$t,e=x$e,B=preds[[1]],G3=preds[[2]])
}
perf=function(d,tau=24){
 t=d$t;e=d$e;n=length(t);k=sort(unique(t));j=match(t,k)
 counts=tabulate(j,nbins=length(k));dead=tabulate(j[e==1],nbins=length(k))
 cens=counts-dead;at=rev(cumsum(rev(counts)))
 Gh=cumprod(1-cens/pmax(1,at-dead))
 SF=cumprod(1-dead/at)
 ob=1-tail(c(1,SF[k<=tau]),1)
 gt=tail(c(1,Gh[k<=tau]),1)
 cases=which(t<=tau & e==1);controls=which(t>tau)
 stopifnot(gt>0,length(cases)>0,length(controls)>0)
 w=numeric(n); w[cases]=1/c(1,Gh)[j[cases]]; w[controls]=1/gt
 stopifnot(abs(sum(w)/n-1)<1e-7,abs(sum(w[cases])/n-ob)<1e-7)
 pair=(outer(t[cases],t,"<") | (outer(t[cases],t,"==") & rep(e==0,each=length(cases))))
 val=function(x){
    # At a tied event and censoring time, a death precedes a censoring. Pairs of tied deaths are omitted.
    cmp=outer(x[cases],x,">")+.5*outer(x[cases],x,"==")
    C=sum(cmp[pair])/sum(pair)
    AUC=sum(w[cases]*rowMeans(cmp[,controls,drop=FALSE]))/sum(w[cases])
    Brier=sum(w*(as.numeric(t<=tau&e==1)-x)^2)/n
    c(C24=C,AUC24=AUC,Brier24=Brier,mean_risk24=mean(x),observed_minus_predicted=ob-mean(x))
 }
 b=val(d$B);f=val(d$G3)
 c(observed24=ob,G24=gt,setNames(b,paste0("B.",names(b))),setNames(f,paste0("G3.",names(b))),setNames(f-b,paste0("Delta.",names(b))))
}

# Refit the paired models in resampled development cases. Enter times in months.
suppressPackageStartupMessages(library(survival))
enz=c("CYP2C8","CYP3A5","FMO4")

fit_both=function(a){
 mu=c(0,0,colMeans(a[c('hep',enz[1:3])]))
 ss=c(1,1,sapply(a[c('hep',enz[1:3])],sd))
 xx=c('age','male','hep',enz[1:3]);d=a
 d[,xx]=scale(d[,xx],center=mu,scale=ss)
 getfit=function(terms){
   ff=as.formula(paste("Surv(t,e)~",paste(terms,collapse="+"),"+strata(advanced)"))
   b=coxph(ff,d,ties="efron",x=TRUE)
   hh=basehaz(b,centered=FALSE)
   base=sapply(c('advanced=0','advanced=1'),function(g)max(0,hh$hazard[hh$time<=24 & hh$strata==g]))
   stopifnot(all(is.finite(coef(b))),all(base>0))
   c(coef(b),base)
 }
 unname(c(getfit(xx[1:3]),getfit(xx),mu,ss))
}

transport=function(development,test,nsim=2000L,seed=20261228L){
  set.seed(seed)
  first=fit_both(development)
  fr=rbind(first,t(replicate(nsim,fit_both(development[sample.int(nrow(development),replace=TRUE),]))))
  results=list()
  for(k in seq_along(test)){
    set.seed(seed+k)
    d=test[[k]];n=nrow(d)
    xx=as.matrix(d[c('age','male','hep',enz[1:3])])
    score=function(i){
      t0=fr[i,]
      x=scale(xx,center=t0[14:19],scale=t0[20:25])
      riskB=-expm1(-t0[4+d$advanced]*exp(drop(x[,1:3]%*%t0[1:3])))
      riskG=-expm1(-t0[12+d$advanced]*exp(drop(x%*%t0[6:11])))
      dat=data.frame(t=d$t,e=d$e,B=riskB,G3=riskG)
      perf(if(i==1)dat else dat[sample.int(n,replace=TRUE),])
    }
    val=t(vapply(1:nrow(fr),score,numeric(17)))
    colnames(val)=names(score(1L))
    lim=apply(val[-1,,drop=FALSE],2,quantile,c(.025,.975))
    results[[k]]=data.frame(Cohort=names(test)[k],Metric=colnames(val),Estimate=val[1,],Refit_L=lim[1,],Refit_U=lim[2,],row.names=NULL)
  }
  do.call(rbind,results)
}
