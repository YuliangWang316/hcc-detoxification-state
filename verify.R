# Run from the release folder. The aggregate checks need no contributed R packages or network.
options(warn=2,digits=10)
read_tab=function(id)read.delim(paste0("data_",id,".tsv"),check.names=FALSE,na.strings=c("","NA"))
agree=function(x,y,tol=1e-7){
  if(!isTRUE(all.equal(as.numeric(x),as.numeric(y),tolerance=tol,check.attributes=FALSE)))
     stop("Results differ: ",deparse(substitute(x))," vs ",deparse(substitute(y)))
}
bh=function(p,n=length(p))p.adjust(p,"BH",n=n)
flag=function(x)as.character(x)%in%c("1","true","True","TRUE")
panel=read_tab('phase_coverage')
spec=c("Resection","TCGA","CHCC_HBV","LIRI_JP")
stopifnot(length(unique(panel$gene))==70)
agree(unname(table(panel$phase)),c(42,17,11))
agree(as.numeric(apply(panel[spec],1,function(r)all(is.finite(r) & r>=.5))),panel$core)
agree(table(panel$phase[panel$core==1]),c(36,15,7))
agree(table(panel$phase[panel$without4==1]),c(33,14,7))
tissue=read_tab('tissue')
stopifnot(nrow(tissue)==420L,!anyDuplicated(tissue[c('assay','gene','stratum')]))
tst=tissue[tissue$tested=='Yes',]
tst$adj=ave(tst$P,tst$assay,tst$stratum,FUN=bh)
agree(tst$adj,tst$BH_q)
tst$pass=tst$adj<.05 & abs(tst$log2FC_T_minus_N)>1
stopifnot(all(tst$pass==(tst$pass_DE=="Yes")))
q=tst[tst$stratum=="Overall" & tst$pass,]
agree(table(q$assay),c(4,40))
shared=merge(subset(q,assay=="SC"),subset(q,assay=="TCGA"),by="gene")
stopifnot(setequal(shared$gene,c("AKR1C3","CYP1A2","CYP26A1")),all(shared$log2FC_T_minus_N.x*shared$log2FC_T_minus_N.y>0))
cat("Tissue tests and expression coverage verified.\n")
d=read_tab("phase_corr")
stopifnot(nrow(d)==102,all(d$valid==2000),all(d$rho>=-1&d$rho<=1),all(d$B==99999))
agree(d$P,(d$exceed+1)/(d$B+1))
agree(d$q,ave(d$P,d$spec,d$content_adjusted,FUN=bh))
agree(d$family,ave(d$P,d$spec,d$content_adjusted,FUN=length))
a=read_tab("protein_paired")
b=read_tab("protein_map")
stopifnot(nrow(a)==48, nrow(b)==116, !anyDuplicated(a[c("cohort","spec","phase","predictor")]))
agree(a$q,ave(a$P,a$spec,a$cohort,FUN=bh))
agree(a$q24,ave(a$P,a$spec,FUN=bh))
agree(table(b$phase[b$cohort=="Jiang"&flag(b$keep)]),c(26,11,5))
p=a[a$cohort=="CHCC_HBV",]
m=b[b$cohort=="CHCC_HBV",]
agree(table(m$phase[flag(m$keep)]),c(32,14,7))
agree(p$q,ave(p$P,p$spec,FUN=function(a)bh(a,12)))
stopifnot(all(p$n==157),all(p$valid==2000))
z=read_tab("phase_os")
stopifnot(nrow(z)==36,!anyDuplicated(z[c('cohort','phase','model')]))
agree(z$HR,exp(z$beta));agree(z$low,exp(z$beta-qnorm(.975)*z$se))
agree(z$high,exp(z$beta+qnorm(.975)*z$se))
agree(z$P,2*pnorm(-abs(z$beta/z$se)));agree(z$q,bh(z$P))
stopifnot(all(flag(z$ok)==(z$minPH>=.05 & z$maxVIF<5 & z$EPV>=5)))
cat("Phase correlations, matched proteins and survival estimates verified.\n")
g=read_tab('search')
stopifnot(nrow(g)==140,!anyDuplicated(g[c('cohort','gene')]))
for(h in split(g,g$cohort)){
    i=is.finite(h$p_search);j=is.finite(h$p)
    agree(h$p_search[i],(h$hits[i]+1)/(h$B[i]+1))
    agree(h$q_search70[i],bh(h$p_search[i],70))
    agree(h$q70[j],bh(h$p[j],70))
}
u=read_tab('candidates')
agree((1+u$Permuted_at_least_observed)/(1+u$Permutations),u$Cutpoint_search_P)
stopifnot(nrow(u)==8,all(u$Binary_HR<1),all(u$Binary_Wald_P<.05),all(u$Logrank_nominal_P<.05),
          all(u$Low_n+u$High_n==u$Patients),all(pmax(u$Low_n,u$High_n)<2*pmin(u$Low_n,u$High_n)),
          min(as.matrix(u[grep("^Binary_PH",names(u))]))>=.05,
          !any(g$q_search70[g$gene%in%u$Gene]<.05,na.rm=TRUE))
e=read_tab('external')
stopifnot(nrow(e)==40,!anyDuplicated(e[c('cohort','gene','design')]))
agree(e$q,ave(e$p,e$design,FUN=bh))
sub=e[e$gene!="UGT2B15",]
agree(sub$q15,ave(sub$p,sub$design,FUN=bh))
good=flag(e$ph)&e$epv>=5&e$HR<1&(e$design=="continuous"|(e$logrank<.05&e$ratio<2))
stopifnot(all((good & e$q<.05)==flag(e$qualified)))
e$v=ifelse(good,e$p,1)
e$gate15=good & !is.na(e$q15)&e$q15<.05
e$gate20=good & e$q<.05
j=merge(subset(e,design=="binary"),subset(e,design=="continuous"),by=c("cohort","gene"))
j$both=pmax(j$v.x,j$v.y)
a=j$gate15.x & j$gate15.y
b=j$gate20.x & j$gate20.y
stopifnot(sum(a)==7,sum(b)==7,sum(a&b)==6)
rep=read_tab("replication")
p2=mapply(function(k,level){
    v=if(level=="both")j$both else j$v.y
    sort(v[j$gene==k])[2]
},rep$gene,rep$level)
agree(rep$partial_conjunction,pmin(1,4*p2))
agree(rep$Holm8_sensitivity,p.adjust(pmin(1,4*p2),'holm'))
cat("Cutpoint penalties, external replication and family changes verified.\n")
s=read_tab("differentiation")
agree(s$p,pchisq(s$LR,3,lower.tail=FALSE))
agree(s$q,ave(s$p,s$adjustment=="hep",FUN=bh))
h=read_tab("coexpression")
meas=is.finite(h$p)&is.finite(h$partial_spearman)
agree(h$q28[meas],bh(h$p[meas],28))
members=read_tab("transcripts")
stopifnot(nrow(members)==29,sum(members$use=="included")==20)
cc=read_tab('cellular');agree(cc$q12,bh(cc$p,12))
reg=read_tab('regional')
agree(reg$q16,bh(reg$p,16));agree(reg$q8,ave(reg$p,reg$design,FUN=bh))
a=read_tab("metabolite");agree(a$q16,bh(a$p,16))
p=read_tab("prediction")
for(z in split(p,p$Cohort)){
  est=setNames(z$Estimate,z$Metric)
  for(i in c("AUC24","C24","Brier24","mean_risk24","observed_minus_predicted"))
    agree(est[paste0("Delta.",i)],est[paste0("G3.",i)]-est[paste0("B.",i)])
  agree(est["G3.observed_minus_predicted"],est["observed24"]-est["G3.mean_risk24"])
}
cat("Differentiation, cellular and regional analyses and transport contrasts verified.\n")
pc=read_tab("phase_differences")
stopifnot(nrow(pc)==12,all(pc$valid==5000))
agree(pc$delta,pc$I-ifelse(pc$contrast=="I_minus_II",pc$II,pc$III))
agree(pc$P,2*pnorm(-abs(pc$delta/pc$se)))
for(g in split(pc,pc$type))agree(g$q,bh(g$P))
es=read_tab("phase_subsets")
stopifnot(nrow(es)==40,all(es$draws==5000),all(es$lower_quantile<=es$median),all(es$upper_quantile>=es$median))
for(g in split(es,interaction(es$cohort,es$spec))){
 stopifnot(nrow(g)==5)
 v=g[g$scenario=="III",]
 agree(v$lower_quantile,v$upper_quantile)
 a=read_tab("phase_corr")
 b=subset(a,a$cohort==v$cohort & a$spec==v$spec & a$phase=="III" & a$reference=="S3" & !flag(a$content_adjusted))
 agree(b$rho,v$median)
}
cat("Paired contrasts and matched set-size summaries verified.\n")
cat("PASS. Aggregate checks cannot verify source identity or recreate patient-level records.\n")
