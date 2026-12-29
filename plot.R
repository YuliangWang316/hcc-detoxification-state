# Portable statistical plots from the aggregate tables. Uses only R's graphics device.
# Run from this directory. Supply a new output directory as the optional argument.
args=commandArgs(trailingOnly=TRUE)
dest=if(length(args))args[1] else "diagnostic_plots"
if(file.exists(dest))stop("Please choose a new directory")
dir.create(dest,recursive=TRUE)
tab=function(k)read.delim(paste0("data_",k,".tsv"),check.names=FALSE)
flag=function(x)as.character(x)%in%c("True","TRUE","1")
series=c(Resection="Resection",TCGA="TCGA",CHCC_HBV="CHCC-HBV",LIRI_JP="LIRI-JP",LICA_FR="LICA-FR",Jiang="Jiang",Mongolia="Mongolia",Gulou="Gulou")
palette=c("#1A6781","#B45734","#76629D")
num=function(x)formatC(x,digits=2,format="f")
qfmt=function(q)ifelse(is.na(q),"",ifelse(q<.001,"<0.001",sprintf("%.3f",q)))
# The units and endpoints of each row are defined in the title and header.
forest=function(stem,d,title,note,lab,ticks,logratio=FALSE,qtitle="BH q"){
  n=nrow(d)
  stopifnot(all(c("group","label","est","lo","hi","q","col")%in%names(d)))
  st=c(TRUE,d$group[-1]!=d$group[-n])
  en=c(st[-1],TRUE)
  top=n+sum(st)*.48
  ypos=top-seq_len(n)-cumsum(st)*.48+1
  pdf(file.path(dest,paste0(stem,".pdf")),width=7,height=1.06+top*.173,
      family="Helvetica",pointsize=8,useDingbats=FALSE,title=title)
  par(mar=c(0,0,0,0),xaxs="i",yaxs="i",fg="black",col="black")
  plot.new();plot.window(xlim=c(0,100),ylim=c(-2.35,top+3.3))
  tf=if(logratio)log else identity
  left=36;right=64
  bound=tf(range(c(ticks,d$lo,d$hi),na.rm=TRUE))
  coord=function(x)left+(right-left)*(tf(x)-bound[1])/diff(bound)
  text(1.3,top+2.2,title,adj=0,font=2,cex=1.23)
  text(c(1.3,18.6),top+.7,c("Series","Measure"),adj=0,font=2)
  text(c(50,78,94),top+.7,c(lab,"Estimate (95% CI)",qtitle),font=2)
  segments(1.3,top+.12,98,top+.12,lwd=.72)
  for(t in ticks)segments(coord(t),.36,coord(t),top+.1,col=if(t==as.numeric(logratio))"#858A92" else "#DEE2E7",
                          lty=if(t==as.numeric(logratio))2 else 1,lwd=.62)
  for(i in seq_len(n)){
    y=ypos[i]
    if(st[i])text(1.3,y,d$group[i],adj=0,font=2)
    text(18.6,y,d$label[i],adj=0)
    segments(coord(d$lo[i]),y,coord(d$hi[i]),y,col=d$col[i],lwd=1.12)
    points(coord(d$est[i]),y,pch=21,col=d$col[i],bg=ifelse(d$q[i]<.05,d$col[i],"white"),cex=.83,lwd=1.1)
    text(78,y,paste0(num(d$est[i])," (",num(d$lo[i]),", ",num(d$hi[i]),")"))
    text(94,y,qfmt(d$q[i]))
    if(en[i])segments(1.3,y-.71,98,y-.71,col="#C5CED4",lwd=.5)
  }
  text(coord(ticks),-.31,as.character(ticks))
  text(1.3,-1.33,note,adj=0)
  dev.off()
  invisible(NULL)
}
a=tab("phase_corr")
a=a[a$reference=="S3"&!flag(a$content_adjusted),]
a=a[order(match(a$cohort,names(series)),a$phase,a$spec),]
f=data.frame(group=series[a$cohort],label=paste(a$phase,ifelse(a$spec=="Core","core","omit four")),est=a$rho,lo=a$low,hi=a$high,q=a$q,col=palette[match(a$phase,c("I","II","III"))],row.names=NULL)
forest("phase_differentiation",f,"Phase expression and the 225-gene differentiation reference",
       "Adjusted for age, sex and stage. Each specification uses 30 tests. Filled points have q < 0.05.",
       "Partial Spearman r",seq(0,1,.25))
p=tab("protein_paired")
p=p[p$spec=="Core"&p$predictor%in%c("RNA","RNA_given_S3"),]
f=data.frame(group=series[p$cohort],label=paste(p$phase,ifelse(p$predictor=="RNA","base","+ S3")),est=p$rho,lo=p$low,hi=p$high,q=p$q24,col=palette[match(p$phase,c("I","II","III"))],row.names=NULL)
forest("paired_protein",f,"Tumor RNA and protein abundance in the same patients",
       "Base adjusts for age, sex, tumor content and stage where variable. Filled points have q < 0.05 across 24 tests.",
       "Partial Spearman r",seq(-.5,1,.25))
s=tab("phase_os")
f=data.frame(group=series[s$cohort],label=paste(s$phase,s$model,ifelse(flag(s$ok),"","*")),est=s$HR,lo=s$low,hi=s$high,q=s$q,col=palette[match(s$phase,c("I","II","III"))],row.names=NULL)
forest("phase_survival",f,"Overall survival per standard deviation of phase expression",
       "* A diagnostic or event-count criterion failed. Estimates are exploratory. Filled points have q < 0.05 across 36 tests.",
       "Hazard ratio",c(.125,.25,.5,1,2,4),TRUE)
x=tab("external")
for(scale in c("binary","continuous")){
 d=x[x$design==scale,]
 f=data.frame(group=series[d$cohort],label=d$gene,est=d$HR,lo=d$lo,hi=d$hi,q=d$q,col=ifelse(flag(d$qualified),palette[1],"#606C7B"),row.names=NULL)
 forest(paste0("external_",scale),f,paste("External overall survival",if(scale=="binary")"by transferred percentile" else "per SD of tumor RNA"),
       "Filled points have q < 0.05 across 20 tests. Blue also passes the remaining survival checks.",
       "Hazard ratio",c(.05,.1,.25,.5,1,2,4),TRUE)
}
cat("Plots written to ",dest,"\n",sep="")
