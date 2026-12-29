# Requires phase_models.R. Analyses start from matching tumor protein and RNA tables.
protein_eligibility=function(protein,phases){
    allg=unlist(phases,use.names=FALSE)
    stopifnot(!anyDuplicated(colnames(protein)),!anyDuplicated(allg))
    rows=intersect(allg,colnames(protein))
    present=colMeans(is.finite(protein[,rows,drop=FALSE]))
    sdv=apply(protein[,rows,drop=FALSE],2,sd,na.rm=TRUE)
    res=data.frame(phase=rep(names(phases),lengths(phases)),symbol=allg,observed=unname(present[allg]),keep=allg%in%rows[which(present>=.8 & is.finite(sdv) & sdv>0)])
    res
}
protein_test=function(v,x,protein,phases,broad,seed=20261229L,B=99999L,nboot=2000L) {
    stopifnot(nrow(v)==nrow(x),nrow(x)==nrow(protein),all(is.finite(v$content)))
    eligibility=protein_eligibility(protein,phases)
    results=list()
    for(spec in c('Core','Omit4')) for(phase in names(phases)) {
        g=phases[[phase]]
        if(spec=='Omit4')g=setdiff(g,os4)
        pp=intersect(g,eligibility$symbol[eligibility$keep])
        if(length(pp)<3)next
        P=protein[,pp,drop=FALSE];P[!is.finite(P)]=NA_real_
        use=rowMeans(is.finite(P))>=.8
        n=sum(use)
        if(n<20)next
        xx=x[use,,drop=FALSE]; pv=P[use,,drop=FALSE]; w=v[use,]
        combine=function(ix){
            prot=rowMeans(scale(pv[ix,,drop=FALSE]),na.rm=TRUE)
            cbind(prot=prot,RNA=score_set(xx[ix,,drop=FALSE],g),
                  Identity=rowMeans(xx[ix,marker6,drop=FALSE]),S3=score_set(xx[ix,,drop=FALSE],broad))
        }
        project=function(ix){
            yy=combine(ix)
            if(any(!is.finite(yy)))stop("Unusable protein score")
            wc=w[ix,]
            cc=cbind(1,rank(wc$age),wc$male,if(length(unique(wc$advanced))>1)wc$advanced else NULL,rank(wc$content))
            q1=qr(cc); q2=qr(cbind(cc,rank(yy[,'S3'])))
            rr=resid_ranks(yy,q1); rs=resid_ranks(yy[,c("prot","RNA")],q2)
            rho=c(as.numeric(crossprod(rr[,1],rr[,2:4])),sum(rs[,1]*rs[,2]))
            list(rho=rho,y=list(rr,rs),q=list(q1,q2))
        }
        fit=project(seq_len(n)); r=fit$rho
        kk=seed+1000L*as.integer(spec=='Omit4')+match(phase,names(phases))
        set.seed(kk)
        counts=numeric(4)
        for(start in seq.int(1L,B,by=1000L)){
            b=min(1000L,B-start+1L)
            perm=replicate(b,sample.int(n))
            for(s in 1:2){
                z=fit$y[[s]]
                A=qr.Q(fit$q[[s]])[,seq_len(fit$q[[s]]$rank),drop=FALSE]
                ix=if(s==1)1:3 else 4
                mat=matrix(z[,1][perm],n,b)
                len=sqrt(pmax(0,1-colSums(crossprod(A,mat)^2)))
                stopifnot(min(len)>0)
                val=sweep(crossprod(z[,-1,drop=FALSE],mat),2,len,FUN='/')
                counts[ix]=counts[ix]+rowSums(abs(val)>=abs(r[ix])-1e-12)
            }
        }
        set.seed(kk+10000L)
        draws=replicate(nboot,tryCatch(project(sample.int(n,n,replace=TRUE))$rho,error=function(e)rep(NA_real_,4)))
        valid=rowSums(is.finite(draws));stopifnot(min(valid)>=nboot*.99)
        ci=t(apply(draws,1,quantile,probs=c(.025,.975),na.rm=TRUE))
        results[[length(results)+1L]]=data.frame(spec=spec,phase=phase,n=n,transcripts=length(g),proteins=length(pp),
            predictor=c("RNA","Identity","S3","RNA_given_S3"),rho=r,low=ci[,1],high=ci[,2],valid=valid,
            P=(1+counts)/(B+1),B=B,seed=kk)
    }
    res=do.call(rbind,results)
    if(!is.null(res))res$q=ave(res$P,res$spec,FUN=function(p)p.adjust(p,method="BH",n=12L))
    list(coverage=eligibility,matched=res)
}
