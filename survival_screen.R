# Optional patient-level survival analyses. No input files or rows are downloaded.
# Inputs are already restricted to the endpoint and eligible analysis set.
suppressPackageStartupMessages(library(survival))
fit_marker=function(t,e,age,male,x){
    u=data.frame(t,e,age,male,x)
    stopifnot(!anyNA(u),all(t>=0),all(e%in%0:1),all(male%in%0:1))
    stopifnot(length(unique(male[e==1]))==2L,length(unique(x))>1)
    if(length(unique(x))==2L)stopifnot(length(unique(x[e==1]))==2L)
    fit=coxph(Surv(t,e)~x+age+male,u,ties="efron",x=TRUE,na.action=na.fail)
    stopifnot(all(is.finite(coef(fit))))
    ci=summary(fit)$conf.int
    ph=cox.zph(fit,transform="km")$table[,"p"]
    c(HR=ci['x',1],lo=ci['x',3],hi=ci['x',4],
      p=summary(fit)$coefficients['x',5],PHmin=min(ph),EPV=sum(e)/3)
}
# Evaluate four candidates jointly within cohort. Use the same permutation order for all cuts.
# Supply all 70/65 eligible expression columns when assessing the entire screen.
search_adjust=function(t,e,x,B=199999L,seed=NULL){
    if(!is.null(seed))set.seed(seed)
    x=as.matrix(x)
    if(!requireNamespace("survminer",quietly=TRUE)||!requireNamespace("exactRankTests",quietly=TRUE))
        stop("For a new search install survminer and exactRankTests")
    n=length(t);features=colnames(x);K=ncol(x)
    stopifnot(K>=1,nrow(x)==n,!is.null(features),!anyDuplicated(features),all(is.finite(x)),!anyNA(t),all(e%in%0:1))
    sr=exactRankTests::cscores(Surv(t,e),type="LogRank",int=FALSE)
    dat=data.frame(time=t,event=e,x,check.names=FALSE)
    cuts=survminer::surv_cutpoint(dat,time="time",event="event",variables=features,minprop=.34,progressbar=FALSE)
    ix=lapply(seq_len(K),function(j)order(x[,j]))
    kpos=lapply(seq_len(K),function(j)findInterval(cuts[[features[j]]]$cuts,sort(x[,j])))
    denom=lapply(kpos,function(ii)sqrt(ii*(n-ii)/n)*sd(sr))
    means=lapply(kpos,function(ii)ii*mean(sr))
    maximum=function(r)vapply(seq_len(K),function(j)
       max(abs(cumsum(r[ix[[j]]])[kpos[[j]]]-means[[j]])/denom[[j]]),numeric(1))
    obs=maximum(sr)
    stopifnot(max(abs(obs-cuts$cutpoint$statistic))<1e-9)
    hit=integer(K)
    for(i in seq_len(B))hit=hit+(maximum(sr[sample.int(n)])>=obs-1e-11)
    low=vapply(seq_len(K),function(j)sum(x[,j]<=cuts$cutpoint$cutpoint[j]),integer(1))
    data.frame(gene=features,cuts=lengths(kpos),low=low,high=n-low,balanced=pmax(low,n-low)<2*pmin(low,n-low),
               statistic=obs,hits=hit,B=B,p_search=(hit+1)/(B+1))
}
# Always retain untested slots when applying multiplicity correction to the prespecified family.
correct_search=function(p,planned=70L)p.adjust(p,method="BH",n=planned)
# Use a fixed percentile obtained in development. Cases include all eligible tumors for percentile assignment.
transfer=function(x,p){
    stopifnot(is.numeric(x),p>0,p<1)
    as.integer(x>quantile(x,p,na.rm=TRUE,type=7))
}
# Three separate RNA coefficients. Expanded and smaller models use identical people.
additional_information=function(v,genes=c("CYP2C8","CYP3A5","FMO4")){
    base="Surv(t,e)~age+male+strata(advanced)"
    stopifnot(all(genes%in%names(v)))
    out=list()
    for(terms in c("hep","S3","hep+S3")){
        small=paste(base,terms,sep="+")
        large=paste(c(small,genes),collapse="+")
        fits=lapply(c(small,large),function(f)coxph(as.formula(f),v,ties="efron",x=TRUE,na.action=na.fail))
        lr=2*diff(sapply(fits,function(f)f$loglik[2]))
        ph=min(sapply(fits,function(f)min(cox.zph(f)$table[,'p'])))
        vif=max(sapply(fits,function(f)max(diag(solve(cor(model.matrix(f)))))))
        out[[terms]]=data.frame(n=nrow(v),events=sum(v$e),df=length(genes),LR=lr,p=pchisq(lr,length(genes),lower.tail=FALSE),
                   minPH=ph,maxVIF=vif,EPV=sum(v$e)/length(coef(fits[[2]])))
    }
    do.call(rbind,out)
}
