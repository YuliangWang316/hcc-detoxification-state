# Patient-level analyses of transcript abundance in hepatocellular carcinoma.
# Inputs and outputs are described in INPUTS.md.
suppressPackageStartupMessages(library(survival))
marker6=c("ALB","ASGR1","TAT","ARG1","CPS1","APOB")
os4=c('CYP2C8','CYP3A5','FMO4','UGT2B15')
coverage=function(x,genes){
    stopifnot(is.matrix(x),all(is.finite(x)),!anyDuplicated(colnames(x)),all(x>=0))
    k=intersect(genes,colnames(x))
    ss=apply(x[,k,drop=FALSE],2,sd)
    frac=colMeans(x[,k,drop=FALSE]>=1)
    data.frame(gene=genes,n=nrow(x),variable=genes%in%k[ss>0],fraction_ge1=unname(frac[genes]))
}

# Fixed, unweighted, within-study z scores. Values have no activity units.
standardize=function(m){
    z=scale(m)
    if(any(!is.finite(z))) stop("Cannot standardize constant or non-finite values")
    z
}
score_set=function(x,gset){
    if(length(gset)<3 || !all(gset%in%colnames(x))) stop("Invalid score definition")
    as.numeric(standardize(rowMeans(standardize(x[,gset,drop=FALSE]))))
}
phase_set=function(x,phase_map,broad){
    stopifnot(all(c(marker6,unlist(phase_map),broad)%in%colnames(x)),
              !anyDuplicated(c(marker6,unlist(phase_map),broad)))
    a=sapply(phase_map,function(g)score_set(x,g))
    cbind(a,Identity=rowMeans(x[,marker6,drop=FALSE]),S3=score_set(x,broad))
}
nuisance=function(v,with_content){
    a=cbind(intercept=1,age=rank(v$age),male=v$male,advanced=v$advanced)
    if(with_content)a=cbind(a,content=rank(v$content))
    qr(a)
}
resid_ranks=function(y,q){
    e=qr.resid(q,apply(y,2,rank))
    sweep(e,2,sqrt(colSums(e*e)),"/")
}
# Test a partial rank association with permutations of residualized targets.
# Projection away from the nuisance subspace is repeated in each permutation.
phase_corr=function(v,x,phase_maps,broad,reference,with_content=FALSE,
                    permutations=99999L,nboot=2000L,seed=20261229L){
    set.seed(seed)
    keep=rep(TRUE,nrow(v))
    if(with_content)keep=is.finite(v$content)
    if(reference=="Histology")keep=keep & is.finite(v$morph)
    v=v[keep,,drop=FALSE]; x=x[keep,,drop=FALSE]; n=nrow(x)
    nm=unlist(lapply(names(phase_maps),function(k)paste(k,names(phase_maps[[k]]),sep=".")),use.names=FALSE)
    stopifnot(n==nrow(v),n>12,all(is.finite(x)))
    make_vars=function(idx){
        xx=x[idx,,drop=FALSE]
        yy=if(reference=="Identity")rowMeans(xx[,marker6,drop=FALSE]) else if(reference=="S3")score_set(xx,broad) else v$morph[idx]
        xx2=do.call(cbind,lapply(phase_maps,function(m)sapply(m,function(g)score_set(xx,g))))
        colnames(xx2)=nm
        cbind(xx2,reference=yy)
    }
    y=make_vars(seq_len(n)); nsc=ncol(y)-1L
    q=nuisance(v,with_content)
    stopifnot(q$rank==ncol(q$qr))
    z=resid_ranks(y,q); Q=qr.Q(q)
    pred=z[,seq_len(nsc),drop=FALSE]; response=z[,nsc+1L]; rho=as.numeric(crossprod(pred,response))
    exc=numeric(nsc)
    for(start in seq.int(1L,permutations,by=1000L)){
        nr=min(1000L,permutations-start+1L)
        s=matrix(response[replicate(nr,sample.int(n))],n,nr)
        len=sqrt(pmax(0,1-colSums(crossprod(Q,s)^2)))
        stopifnot(min(len)>0)
        val=sweep(crossprod(pred,s),2,len,FUN="/")
        exc=exc+rowSums(abs(val)>=abs(rho)-1e-12)
    }
    # Resample entire people with all their fields. Recalculate scaling and ranks.
    set.seed(seed+7919L)
    boot=replicate(nboot,{
      ix=sample.int(n,n,replace=TRUE)
      tryCatch({
        zr=resid_ranks(make_vars(ix),nuisance(v[ix,],with_content))
        as.numeric(crossprod(zr[,seq_len(nsc),drop=FALSE],zr[,nsc+1]))
      },error=function(e)rep(NA_real_,nsc))
    })
    valid=rowSums(is.finite(boot))
    stopifnot(min(valid)>=nboot*.99)
    ci=t(apply(boot,1,quantile,probs=c(.025,.975),na.rm=TRUE))
    data.frame(spec=sub("\\..*","",nm),phase=sub("^[^.]+\\.","",nm),n=n,
            reference=reference,content_adjusted=with_content,
            raw=as.numeric(cor(y,method="spearman")[1:nsc,nsc+1]),
            rho=rho,low=ci[,1],high=ci[,2],valid=valid,exceed=exc,
            P=(1+exc)/(1+permutations),B=permutations,seed=seed,row.names=NULL)
}
# Each Cox comparison uses a separate model, with baseline hazards stratified by stage.
phase_os=function(v,x,phases,broad) {
    z=phase_set(x,phases,broad)
    v$Identity=as.numeric(scale(z[,'Identity']))
    v$S3=z[,'S3']
    tab=list()
    for(k in names(phases))for(add in c("Clinical","Identity","S3")){
        v$score=z[,k]
        f=paste('Surv(t,e)~score+age+male+strata(advanced)',if(add=="Clinical") "" else paste("+",add))
        b=coxph(as.formula(f),data=v,x=TRUE,ties='efron',na.action=na.fail)
        u=summary(b); ph=cox.zph(b,transform="km")$table[,'p']
        vif=max(diag(solve(cor(model.matrix(b)))))
        epv=b$nevent/length(coef(b))
        tab[[length(tab)+1L]]=data.frame(phase=k,model=add,n=b$n,deaths=b$nevent,
            HR=u$conf.int['score',1],low=u$conf.int['score',3],high=u$conf.int['score',4],
            beta=coef(b)[['score']],se=u$coefficients['score',3],P=u$coefficients['score',5],
            PHterm=unname(ph['score']),PHglobal=unname(ph['GLOBAL']),minPH=min(ph),
            maxVIF=vif,EPV=epv,ok=all(ph>=.05)&vif<5&epv>=5)
    }
    do.call(rbind,tab)
}
analyze_series=function(k,ob,phase_map,broad,seed,permutations=99999L,nboot=2000L){
    v=ob$v; x=ob$X
    stopifnot(nrow(v)==nrow(x),all(v$male%in%0:1),all(v$advanced%in%0:1),all(v$e%in%0:1),
              all(is.finite(v$age)),all(is.finite(v$t)),all(v$t>=0),
              all(vapply(phase_map,length,integer(1))>=3),!anyDuplicated(colnames(x)))
    maps=list(Core=phase_map,Omit4=lapply(phase_map,setdiff,y=os4))
    refs=c("Identity","S3",if("morph"%in%names(v)) "Histology")
    raw=phase_set(x,phase_map,broad)
    if("hep"%in%names(v)) stopifnot(max(abs(v$hep-raw[,"Identity"]))<1e-6)
    val=cor(raw,method="spearman"); ii=which(upper.tri(val),arr.ind=TRUE)
    pair=data.frame(cohort=k,n=nrow(x),first=rownames(val)[ii[,1]],second=colnames(val)[ii[,2]],r=val[ii])
    sets=list()
    for(content in if("content"%in%names(v)) c(FALSE,TRUE) else FALSE)for(ref in refs){
        key=seed+100L*as.integer(content)+match(ref,refs)
        sets[[length(sets)+1]]=phase_corr(v,x,maps,broad,ref,content,permutations,nboot,key)
    }
    cases=list(corr=cbind(cohort=k,do.call(rbind,sets)),os=cbind(cohort=k,phase_os(v,x,phase_map,broad)),pairs=pair)
    if("morph"%in%names(v)){
        stats=list()
        for(g in sort(unique(v$morph))){
            idx=which(v$morph==g)
            for(ph in names(phase_map)){
              z=raw[idx,ph]
              stats[[length(stats)+1L]]=data.frame(cohort=k,level=g,n=length(idx),phase=ph,
                         med=median(z),L=unname(quantile(z,.25)),U=unname(quantile(z,.75)))
            }
        }
        cases$grade=do.call(rbind,stats)
    }
    cases
}
