# ob is a named list for CHCC_HBV and LIRI_JP with X and v as in run_paired.R.
# Include every available transcript from data_transcripts.tsv and the requested three focal genes.
external_coexpression=function(ob,s3kept){
 series=c("CHCC_HBV","LIRI_JP")
 panel29=read.delim("data_transcripts.tsv")$gene
 enz=c("CYP2C8","CYP3A5","FMO4","UGT2B15")
 id=c("ALB","ASGR1","TAT","ARG1","CPS1","APOB")
 for(k in series){
    ob[[k]]$v$hep=rowMeans(ob[[k]]$X[,id])
    ob[[k]]$v[enz]=ob[[k]]$X[,enz]
 }
both=Reduce(intersect,lapply(ob,function(b)colnames(b$X)))
program=intersect(setdiff(panel29,c(id,enz)),both)
s3clean=setdiff(s3kept,panel29)
focal=c("CYP7A1","CYP8B1","SLC10A1")
stopifnot(length(s3clean)==221,all(s3clean%in%both),length(program)==20)
cat("#program",paste(program,collapse=","),"\n")
cat("#missing",paste(setdiff(setdiff(panel29,c(id,enz)),program),collapse=","),"\n")
set.seed(20261228)
B=99999L
u=list()
for(k in series){
  ori=ob[[k]]
  ori$v$purity=ori$v$content
  for(with_purity in c(FALSE,TRUE)){
    live=if(with_purity)is.finite(ori$v$purity) else rep(TRUE,nrow(ori$v))
    x=ori$X[live,,drop=FALSE];v=ori$v[live,]; n=nrow(v)
    genes_used=intersect(focal,colnames(x))
    genes_used=genes_used[apply(x[,genes_used,drop=FALSE],2,sd)>0]
    stopifnot(length(genes_used)>0)
    gn=scale(v[enz[1:3]])
    y=cbind(gn,G3=rowMeans(gn),Program=rowMeans(scale(x[,program])),x[,genes_used,drop=FALSE])
    cn=cbind(intercept=1,age=rank(v$age),sex=v$male,stage=v$advanced,identity=rank(v$hep),S3=rank(rowMeans(scale(x[,s3clean]))))
    if(with_purity)cn=cbind(cn,purity=rank(v$purity))
    Q=qr(cn);stopifnot(Q$rank==ncol(cn))
    res=qr.resid(Q,apply(y,2,rank))
    A=qr.Q(Q)
    ix=c(1:4,rep(4,length(genes_used)));iy=c(rep(5L,4),6:ncol(y))
    normalize=function(M)sweep(M,2,sqrt(colSums(M*M)),FUN="/")
    unit=normalize(res); r=colSums(unit[,ix]*unit[,iy])
    # Freedman-Lane residual permutations, using the same shuffle for all targets. Remove nuisance effects again.
    counts=numeric(length(ix))
    for(start in seq(1L,B,by=1000L)){
        b=min(1000L,B-start+1L); p=replicate(b,sample.int(n))
        for(l in 5:ncol(y)){
            kk=which(iy==l)
            temp=matrix(unit[,l][p],n,b)
            den=sqrt(pmax(0,1-colSums(crossprod(A,temp)^2)))
            val=sweep(crossprod(unit[,ix[kk],drop=FALSE],temp),2,den,FUN="/")
            counts[kk]=counts[kk]+rowSums(abs(val)>=abs(r[kk])-1e-12)
        }
    }
    # A paired, unadjusted correlation is shown as a comparator. No additional unadjusted test.
    runadj=cor(y,method='spearman')[cbind(ix,iy)]
    u[[length(u)+1]]=data.frame(cohort=k,purity=with_purity,n=n,predictor=colnames(y)[ix],response=colnames(y)[iy],
           gene_count=length(program),raw_spearman=runadj,partial_spearman=r,p=(counts+1)/(B+1),perms=B,
           max_vif=unname(max(diag(solve(cor(cn[,-1]))))))
  }
}
h=do.call(rbind,u);h$q28=p.adjust(h$p,'BH',n=28)
return(h)


}
