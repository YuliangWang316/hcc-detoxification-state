# Rscript --vanilla run_paired.R INPUT_DIR NEW_OUTPUT_DIR
# See INPUTS.md. Source files stay local. Output is restricted to study-level estimates.
args=commandArgs(trailingOnly=TRUE)
if(length(args)!=2)stop("Supply an input directory followed by a new output directory")
source('phase_models.R')
source('matched_proteins.R')
load_tsv=function(p)read.delim(p,check.names=FALSE,na.strings=c("","NA"),stringsAsFactors=FALSE)
root=args[1]; dest=args[2]
stopifnot(dir.exists(root),!file.exists(dest))
readx=function(f)load_tsv(file.path(root,f))
panel=load_tsv("data_phase_coverage.tsv")
labs=c("Resection","TCGA","CHCC_HBV","LIRI_JP")
s3=scan(file.path(root,'S3.txt'),what='',quiet=TRUE)
stopifnot(length(s3)==225,!anyDuplicated(s3),!any(s3%in%c(marker6,panel$gene)))
mat=function(file,keys){
  m=readx(file)
  stopifnot("id"%in%names(m),!anyDuplicated(m$id),!anyDuplicated(names(m)),all(keys%in%m$id))
  z=as.matrix(m[match(keys,m$id),names(m)!="id",drop=FALSE])
  stopifnot(is.numeric(z))
  z
}
read_cohort=function(k){
  a=readx(paste0(k,"_clinical.tsv"))
  stopifnot(!anyDuplicated(a$id),!anyNA(a$id),all(c("t","e","male","age","advanced")%in%names(a)))
  if(k=="TCGA"||k=="Resection")stopifnot("morph"%in%names(a))
  if(k!="TCGA")stopifnot("content"%in%names(a))
  x=mat(paste0(k,"_RNA.tsv"),a$id)
  stopifnot(all(c(marker6,s3)%in%colnames(x)))
  list(X=x,v=a)
}
ob=setNames(lapply(labs,read_cohort),labs)
cov=lapply(ob,function(y)coverage(y$X,panel$gene))
pick=Reduce(intersect,lapply(cov,function(m)with(m,gene[variable & is.finite(fraction_ge1) & fraction_ge1>=.5])))
if(!setequal(pick,panel$gene[panel$core==1]))stop("Coverage mismatch. Verify data versions, symbols and inclusion.")
ph=split(panel$gene[panel$core==1],sub("Phase ","",panel$phase[panel$core==1]))
stopifnot(identical(unname(lengths(ph)),c(36L,15L,7L)))
final=list()
for(i in seq_along(labs)){
  k=labs[i]
  message("Estimating cohort ",k)
  out=analyze_series(k,ob[[k]],ph,s3,20261229L+1000L*i)
  for(n in names(out))final[[n]]=rbind(final[[n]],out[[n]])
}
s=final$corr
group=interaction(s$spec,s$content_adjusted,drop=TRUE)
s$q=ave(s$P,group,FUN=function(x)p.adjust(x,'BH'))
s$family=ave(s$P,group,FUN=length)
final$corr=s
final$os$q=p.adjust(final$os$P,"BH")
stopifnot(nrow(s)==102,nrow(final$os)==36)
u=ob[["CHCC_HBV"]]
p=mat("CHCC_HBV_protein.tsv",u$v$id)
pt=protein_test(u$v,u$X,p,ph,s3)
results=list(CHCC_HBV=pt)
if(file.exists(file.path(root,"Jiang_clinical.tsv"))){
    a=readx("Jiang_clinical.tsv")
    stopifnot(!anyDuplicated(a$id),!anyNA(a$id),nrow(a)==29,all(a$advanced==0))
    results$Jiang=protein_test(a,mat("Jiang_RNA.tsv",a$id),mat("Jiang_protein.tsv",a$id),ph,s3,seed=20270117L)
}
if(length(results)==2){
    pt=lapply(c("coverage","matched"),function(s)do.call(rbind,lapply(names(results),function(k)cbind(results[[k]][[s]],cohort=k))))
    names(pt)=c("map","paired")
    pt$paired$q24=ave(pt$paired$P,pt$paired$spec,FUN=function(p)p.adjust(p,"BH",n=24))
}
dir.create(dest,recursive=TRUE,mode="0700")
save_tsv=function(d,nm)write.table(d,file.path(dest,paste0(nm,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
for(n in names(final))save_tsv(final[[n]],paste0('phase_',n))
for(n in names(pt))save_tsv(pt[[n]],paste0('protein_',n))
message("Finished. Grade-stratum summaries are for local checks only.")
