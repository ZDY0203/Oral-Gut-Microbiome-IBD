source("code/core.R")
suppressPackageStartupMessages(library(pROC))
# Published Figure 6 plotting function, called on the original out-of-fold and external scores.
draw_roc_manual=eval(original("roc.R","draw_roc_manual"))
source("summary/read_curves.R")
cohorts <- fread("summary/cohort_areas.tsv")
curves <- read_curves("cohort")
stopifnot(nrow(cohorts) == 36L, setequal(cohorts$curve,names(curves)))
mods <- c("OES_probability","oral_species_probability","G_probability","GO_probability")
mn <- c("OES","Oral elastic net","Gut forest","Joint forest")
e=Tsv("13a")
models=c('OES','EN','Gut_RF','Joint_RF')
m=c('OES','Oral EN','Gut RF','Joint RF')
cols=c('#DB8C09','#9962AC','#197CA0','#C33E3F')
lin=c(1,1,1,1)
areas=list(); compare=Tsv('32a')
for(k in 1:2){
 devset=k==1
 subset <- cohorts[evaluation == if(devset) "LOCO" else "External"]
 ids <- unique(subset$cohort)
 dlist <- list()
 res <- list()
 for(id in ids) {
   d <- subset[cohort==id]
   stopifnot(identical(d$model, if(devset) mods else models))
   rs <- curves[d$curve]
   checked <- if(devset) compare[project==id][match(mn,model),AUROC] else e[block==id][match(models,model),AUROC]
   score <- d$AUROC
   n <- d$cases[1] + d$controls[1]
   stopifnot(length(checked)==4,all(abs(score-checked)<1e-10))
   for(j in seq_along(rs)) check_area(rs[[j]],score[j])
   res[[id]] <- d
   dlist[[id]] <- list(rs=rs,score=score,title=paste(d$country[1],d$stage[1],sep="  |  "),
                       counts=sprintf("%s: %d IBD, %d controls",
                                      if(id=="Knoll_Germany_siblings") "PRJEB76677" else id,
                                      d$cases[1],d$controls[1]))
   areas[[id]] <- data.table(evaluation=d$evaluation[1],study=id,model=m,AUROC=score,reference=checked,n=n)
 }
 for(fmt in c('pdf','svg')){
  f=paste0('panels/S',19+k,'.',fmt)
  wh=if(devset)c(180,214)else c(180,179)
  if(fmt=='pdf')cairo_pdf(f,width=wh[1]/25.4,height=wh[2]/25.4,family="Arial") else svglite::svglite(f,width=wh[1]/25.4,height=wh[2]/25.4)
  par(mfrow=c(if(devset)3 else 2,2),mar=c(6.4,3.6,3.7,1.1),oma=c(.3,.2,.2,.2),mgp=c(1.95,.50,0),cex=.94,ps=10,family='Arial',las=1,tcl=-.25)
  for(i in seq_along(ids)){
   a=dlist[[i]]
   for(j in 1:4){
    draw_roc_manual(a$rs[[j]],cols[j],lwd=1.65,xlab="1 - specificity",ylab="Sensitivity",main="",add=j>1)
    if(j==1)abline(0,1,col="grey60",lty=3,lwd=1)
   }
   title(main=paste(LETTERS[i]," ",a$title),line=1.78,adj=0,cex.main=1.16)
   mtext(a$counts,side=3,adj=0,line=.44,cex=.87)
   legend(.5,par("usr")[3]-4.87*par("csi")*par("cex")/par("pin")[2]*diff(par("usr")[3:4]),xjust=.5,yjust=.5,legend=sprintf("%s  %.3f",m,a$score),col=cols,lwd=1.75,bty="n",cex=.96,y.intersp=1.08,seg.len=1.5,ncol=2,xpd=NA)
  }
  if(devset){
   score=Reduce("+",lapply(res,function(z) z$AUROC))/5
   stopifnot(max(abs(score-Tsv("32b")[match(mods,model),AUROC]))<1e-10)
   plot.new();title(main="Mean AUROC across five cohorts",adj=0,line=1.78,cex.main=1.1)
   legend("topleft",legend=sprintf("%s    %.3f",m,score),col=cols,lwd=2.2,bty="n",cex=1.05,y.intersp=1.21,xpd=NA)
   mtext("745 profiles across five cohorts",side=3,adj=0,line=.44,cex=.87)
   mtext("Each cohort receives equal weight",side=1,adj=0,line=3.6,cex=.84)
  }
  dev.off()
 }
}
fwrite(rbindlist(areas),'qa/roc_check.csv')
cat("All 36 AUROCs checked against T32a and T13a.\n")
