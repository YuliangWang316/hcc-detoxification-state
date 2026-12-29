# Use after phase_models.R and matched_proteins.R.
# Return study averages for comparisons made in the same individuals.
paired_contrast=function(name,cohort,n,fit,seed,draws=5000L){
  if(n<20L)return(NULL)
  set.seed(seed)
  run=function(ix){
    z=fit(ix)
    stopifnot(ncol(z)==4L,nrow(z)==length(ix))
    a=as.numeric(crossprod(z[,1],z[,-1,drop=FALSE]))
    c(a,a[1]-a[2:3])
  }
  full=run(seq_len(n))
  v=replicate(draws,tryCatch(run(sample.int(n,n,replace=TRUE)),error=function(e)rep(NA_real_,5L)))
  v=v[4:5,apply(v,2,function(x)all(is.finite(x))),drop=FALSE]
  stopifnot(ncol(v)>=draws*.99)
  ci=t(apply(v,1,quantile,probs=c(.025,.975)))
  se=apply(v,1,sd)
  return(data.frame(type=name,cohort=cohort,n=n,I=full[1],II=full[2],III=full[3],contrast=c("I_minus_II","I_minus_III"),delta=full[4:5],low=ci[,1],high=ci[,2],se=se,P=2*pnorm(-abs(full[4:5]/se)),valid=ncol(v),seed=seed))
}
delta_phase=function(k,obs,phases,broad,seed) {
  v=obs$v; xx=obs$X
  f=function(ix){
   z=phase_set(xx[ix,,drop=FALSE],phases,broad)[,c('S3','I','II','III')]
   resid_ranks(z,nuisance(v[ix,,drop=FALSE],FALSE))
  }
  paired_contrast("RNA",k,nrow(xx),f,seed)
}
delta_protein=function(k,v,x,protein,p,broad,seed){
    ok=protein_eligibility(protein,p); pp=lapply(p,intersect,y=ok$symbol[ok$keep])
    P=lapply(pp,function(a)protein[,a,drop=FALSE])
    keep=sapply(P,function(w)rowMeans(is.finite(w))>=.8)
    use=which(apply(keep,1,all))
    project=function(ix){
        xx=x[ix,,drop=FALSE];wc=v[ix,]
        rn=score_set(xx,p$I)
        s=score_set(xx,broad)
        prot=sapply(P,function(wa)rowMeans(scale(wa[ix,,drop=FALSE]),na.rm=TRUE))
        y=cbind(rn,prot)
        cc=cbind(1,rank(wc$age),wc$male,if(length(unique(wc$advanced))>1)wc$advanced else NULL,rank(wc$content),rank(s))
        resid_ranks(y,qr(cc))
    }
    paired_contrast("Protein",k,length(use),function(i)project(use[i]),seed)
}
equal=function(data,phases,broad,draws=5000L,seed=29122026L){
 x=data$X;v=data$v
 stopifnot(nrow(x)==nrow(v),length(phases)==3,all(lengths(phases)>=7),length(broad)==225)
 z=scale(x[,unlist(phases),drop=FALSE])
 q=nuisance(v,FALSE)
 ref=as.numeric(qr.resid(q,rank(score_set(x,broad))))
 ref=ref/sqrt(sum(ref^2))
 bycol=function(z){
   b=qr.resid(q,apply(z,2,rank))
   as.numeric(crossprod(ref,b))/sqrt(colSums(b*b))
 }
 set.seed(seed)
 rho=sapply(phases,function(g){
  if(length(g)==7)return(rep(bycol(matrix(rowMeans(z[,g]),ncol=1)),draws))
  sets=replicate(draws,sample.int(length(g),7L))
  a=matrix(0,nrow=length(g),ncol=draws)
  a[cbind(as.vector(sets),rep(seq_len(draws),each=7))]=1/7
  bycol(z[,g]%*%a)
 })
 delta=rho[,1]-rho[,2:3]
 stat=as.data.frame(t(apply(cbind(rho,delta),2,quantile,c(.5,.025,.975))))
 colnames(stat)=c('median','lower_quantile','upper_quantile')
 data.frame(scenario=c('I','II','III','I-II','I-III'),n=nrow(x),draws=draws,seed=seed,stat,
  I_above=c(rep(NA_real_,3),colMeans(delta>0)),row.names=NULL)
}
