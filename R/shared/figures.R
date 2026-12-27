body(v)=parse(text=sub("trim = FALSE","trim = TRUE",deparse(body(v)),fixed=TRUE))[[1]]
# End block 0
p14=list(); z14=list()
for(s in c("oral","gut")){
 o=readRDS(file.path(F,paste0("analysis/figure1_16s/cache/final_",s,"_ordination.rds")))
 stopifnot(identical(rownames(o$scores),o$metadata$canonical_id))
 j=which(o$metadata$disease_group %in% c("UC","CD"))
 stopifnot(length(j)==ifelse(s=="oral",442,799))
 a=as.data.table(o$metadata[j,c("stage","disease_group"),drop=FALSE])
 a[,c("mds1","mds2","mds3"):=as.list(as.data.frame(o$scores[j,]))]
 a[,site:=s];a[,distance:={
   mat=cbind(mds1,mds2,mds3)
   fit=optim(colMeans(mat),function(x)sum(sqrt(rowSums(sweep(mat,2,x)^2))),method="BFGS",control=list(reltol=1e-12))
   stopifnot(fit$convergence==0);sqrt(rowSums(sweep(mat,2,fit$par)^2))
 },by=stage]
 points.annotated=as.data.frame(a)
 points.annotated$stage=as.character(points.annotated$stage)
 z14[[s]]=a[,.(records=.N,CD=sum(disease_group=="CD"),UC=sum(disease_group=="UC"),
     median_PC1=median(mds1),median_PC2=median(mds2),mean_distance=mean(distance),median_distance=median(distance),
     Q1=quantile(distance,.25),Q3=quantile(distance,.75)),by=.(site,stage)][order(stage)]
 nmds=list(eigen=o$variance_percent);eigen_total=1
 xlims=scales::expand_range(range(o$scores[,1]),mul=.04);ylims=scales::expand_range(range(o$scores[,2]),mul=.04)
 p=eval(zz)
 p$layers[[1]]$aes_params$size=.72;p$layers[[1]]$aes_params$alpha=.58
 nm=ifelse(s=="oral","Oral","Intestinal")
 p14[[length(p14)+1]]=p+labs(title=sprintf("%s | %d IBD profiles",nm,nrow(a)),x=sprintf("PCoA1 (%.1f%%)",o$variance_percent[1]),y=sprintf("PCoA2 (%.1f%%)",o$variance_percent[2]))+sty+theme(legend.position="bottom",legend.text=element_text(size=8),legend.title=element_blank())+guides(colour=guide_legend(override.aes=list(size=2,alpha=1)))
 p14[[length(p14)+1]]=v(points.annotated,"distance","Distance to stage median",TRUE)+labs(title=paste(nm,"| Within-stage dispersion"),y=NULL)+sty+scale_y_discrete(labels=setNames(paste0(z14[[s]]$stage,"\n(n = ",z14[[s]]$records,")"),z14[[s]]$stage))
}
# End block 1
forest=function(d,lbl,title,unit,sm=FALSE){
 data=as.data.frame(d);data$feature=factor(lbl,levels=rev(lbl));data$ci_lb=data$ci_low;data$ci_ub=data$ci_high
 data$enriched=ifelse(data$estimate>0,"IBD","HC")
 p=eval(parse(m,encoding="UTF-8"))
 p$layers[[2]]$aes_params$size=2.25
 p+coord_flip()+labs(title=title,x=NULL,y=unit)+sty+theme(aspect.ratio=NULL,axis.text.x=element_text(angle=0,hjust=.5),axis.text.y=element_text(size=ifelse(sm,7,8)),plot.title=element_text(size=9,face="bold"),panel.border=element_rect(colour="grey45",linewidth=.35,fill=NA),plot.margin=margin(6,6,6,6))
}
p15=list()
for(met in unique(b$metric))for(s in c("oral","gut")){
 d=b[metric==met & site==s]
 lab=paste0(sub("Stage ","S",d$stage),"  ",d$project)
 nm=switch(met,shannon="Shannon",simpson="Simpson",observed_genera_rarefied_5000="Genera at 5,000 reads")
 p15[[length(p15)+1]]=forest(d,lab,paste(ifelse(s=="oral","Oral","Intestinal"),"|",nm),"Standardized mean difference (95% CI)",TRUE)
}
# End block 2
p16=list()
for(taxon in unique(sp$exact_name)){
 d=sp[exact_name==taxon]
 lab=sprintf("%s (k = %d)",d$stage,d$k)
 p16[[length(p16)+1]]=forest(d,lab,gsub("_"," ",sub("s__","",taxon)),"IBD minus control (95% CI)")+theme(plot.title=element_text(face="italic"))
}
# End block 3
