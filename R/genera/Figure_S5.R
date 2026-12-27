# Run from Results_v10_7. Reuse the study S5 adaptation of Zhai et al. Fig. 1G.
# https://github.com/zhai199887/Inflammatory-Bowel-Disease/blob/b52b6561c65a404673962b33b1012bd4f67bc7e2/FIG1A-J.R#L412-L418
# Original S5: manuscript_all_used_2026-12-05/supplement.R:84-94. Only display units and typography change.
suppressPackageStartupMessages({library(ggplot2);library(data.table);library(scales);library(cowplot);library(patchwork)})
options(device=function(...)grDevices::pdf(NULL))
ref="../../../../R/components/diversity.R"
t05="Tables/TSV/Data_S3/T05.tsv"
t19="Tables/TSV/Data_S3/T19a.tsv"
original=as.list(parse(file=ref,encoding="UTF-8"))
e=Filter(function(b)is.call(b)&&identical(b[[1]],as.name("<-"))&&identical(b[[2]],as.name("p_g")),original)
stopifnot(length(e)==1)
a=fread(t05);b=fread(t19)
stopifnot(nrow(a)==24L,nrow(b)==(89+140)*12,!anyDuplicated(b[,.(site,genus,contrast,method)]))
# Reconcile each count to the method-specific coefficient and q, not the four-method intersection.
b[b[method=="LMM"],lmm:=i.estimate,on=.(site,genus,contrast)]
b[,agrees:=is.finite(estimate) & is.finite(lmm) & sign(estimate)==sign(lmm)]
stopifnot(nrow(b[!is.finite(estimate)])==9L,all(b[!is.finite(estimate),method]=="ANCOM-BC2"))
check=b[,.(N=.N,D=sum(agrees),S=sum(agrees & fdr<.05)),by=.(site,contrast,method)]
m=merge(a,check,by=c("site","contrast","method"),sort=FALSE)
stopifnot(nrow(m)==24,all(m$N==m$modeled_taxa),all(m$D==m$direction_concordant_taxa),
          all(m$S==m$significant_and_direction_concordant_taxa),
          max(abs(100*m$D/m$N-m$direction_only_percent))<1e-8,max(abs(100*m$S/m$N-m$sig_dir_percent))<1e-8)
stage_colors=c(LMM="#4C78A8",ALDEx2="#54A896","ANCOM-BC2"="#C47B47",MaAsLin2="#8C72A6")
panels=list();tab=list()
for(ss in c("Oral","Gut")) for(metric in c("S","D")){
 stage_counts=m[site==ss,.(stage=method,region=gsub("Stage | ","",contrast),samples=get(metric),N)]
 stage_counts[,region:=gsub("([123])","S\\1",region)]
 stage_counts[,label:=sprintf("%d (%.0f%%)",samples,100*samples/N)]
 stage_counts[,stage:=factor(stage,levels=c("ALDEx2","ANCOM-BC2","LMM","MaAsLin2"))]
 cap=unique(stage_counts$N)
 stopifnot(length(cap)==1,cap==if(ss=="Oral")89 else 140)
 tag=LETTERS[length(panels)+1]
 title=paste0(tag,"   ",ss,if(metric=="S")": same direction and q < 0.05" else ": same direction at any q value")
 detail=if(metric=="S")"Genera with q < 0.05 for the method shown and\nthe same direction of change as in the LMM." else "Genera with the same direction of change as in\nthe LMM, regardless of statistical significance."
 tab[[tag]]=data.table(panel=tag,site=ss,stage_counts)
 p=eval(e[[1]][[3]])
 stopifnot(inherits(p$layers[[1]]$geom,"GeomCol"))
 p$scales$scales=Filter(function(s)!("x"%in%s$aesthetics),p$scales$scales)
 p$layers[[1]]$geom_params$width=.76
 panels[[tag]]=p+facet_grid(.~region,labeller=as_labeller(c("S1-S2"="Stage 1 vs 2","S1-S3"="Stage 1 vs 3","S2-S3"="Stage 2 vs 3")))+
   scale_x_continuous(limits=c(0,cap),breaks=if(ss=="Oral")c(0,40,80) else c(0,60,120),expand=expansion(mult=c(0,.045)))+
   geom_text(aes(label=label,hjust=ifelse(samples/N>=.535,1.06,-.065)),size=2.12,family="sans",colour="#111111")+
   labs(title=title,subtitle=detail,x="Number of genera",y=NULL)+
   theme(text=element_text(family="sans"),plot.title.position="plot",plot.title=element_text(size=9.6,face="bold",margin=margin(b=3)),
         plot.subtitle=element_text(size=8.1,colour="black",lineheight=1.08,margin=margin(b=6)),
         plot.tag=element_text(size=11,face="bold"),axis.title=element_text(size=8.3),axis.text=element_text(size=7.1,colour="#141414"),
         axis.text.x=element_text(size=6.6),strip.background=element_rect(fill="#E9E9E9",colour="#565656",linewidth=.32),
         panel.border=element_rect(fill=NA,colour="#666666",linewidth=.35),panel.grid.major=element_line(linewidth=.22,colour="#DEDEDE"),
         panel.grid.minor=element_blank(),panel.spacing=grid::unit(3.35,"mm"),strip.text=element_text(size=7,colour="black",face="bold"),
         plot.margin=margin(5,7,6,4))
}
fwrite(rbindlist(tab),"qa/Figure_S5_labels.tsv",sep="\t")
layout=plot_grid(plotlist=panels,ncol=2,align="hv",axis="tblr")
legend=paste(c("Each bar counts genera for one method and one comparison of IBD epidemiological stages. Labels give",
"the count and percentage of all genera evaluated at that site. A and C require a BH-adjusted P value",
"below 0.05 for the method shown. B and D assess direction alone, so the LMM agrees with itself for",
"all genera. Three gut genera with no ANCOM-BC2 estimate remain in the denominator. Agreement",
"with the LMM does not require significance in all four methods (see Table T19b for that criterion)."),collapse="\n")
draw=function(x,y,t,sz=9,align=0,bold=FALSE,va=.5)draw_label(t,x,y,fontfamily="sans",size=sz,fontface=if(bold)"bold" else "plain",hjust=align,vjust=va,lineheight=1.25)
page=ggdraw()+draw(.04,.962,"Figure S5",13,bold=TRUE)+draw(.96,.962,"Related to Figure 3",9,1)+
 draw(.04,.905,"How often do methods agree on the direction of stage differences?",11.8,bold=TRUE)+
 draw(.04,.87,"Reference: linear mixed model (LMM)       |       Oral: 89 genera       |       Gut: 140 genera",9.3)+
 draw_plot(layout,x=.014,y=.197,width=.972,height=.651)+draw(.04,.167,legend,9,va=1)+
 draw(.04,.045,"Data S3: Tables T05, T19a and T19b.",8.6,bold=TRUE)
for(fmt in c("pdf","svg"))ggsave(paste0("Supplemental_information/Figure_S5.",fmt),page,
    device=if(fmt=="pdf")grDevices::cairo_pdf else svglite::svglite,width=185,height=247,units="mm",bg="white")
capture.output(sessionInfo(),file="qa/R_session.txt")
cat("Validated all 48 labels against T05 and T19a.\n")
