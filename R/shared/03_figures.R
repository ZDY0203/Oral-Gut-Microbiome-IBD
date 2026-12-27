suppressPackageStartupMessages({
 library(data.table);library(ggplot2);library(cowplot);library(patchwork);library(grid)
})
setDTthreads(1)
ref=normalizePath("../../../../R/components",winslash="/")
author=function(file,nm){
 expressions=as.list(parse(file.path(ref,file),encoding="UTF-8"))
 expr=Filter(function(x)is.call(x)&&identical(x[[1]],as.name("<-"))&&identical(x[[2]],as.name(nm)),expressions)
 stopifnot(length(expr)==1)
 fn=eval(expr[[1]][[3]],parent.frame())
 stopifnot(is.function(fn))
 fn
}
vio=author("diversity.R","build_stage_violin")
hm=author("genera.R","build_pval_heatmap")
oldtab=function(id,num=3)fread(sprintf("../All_Tables_v10_1/TSV/Data_S%d/%s.tsv",num,id),na.strings="NA")
newtab=function(id)fread(paste0("tables/",id,".tsv"),na.strings="NA")
sea="#176E70";rose="#B43D38";ink="#1B2429"
stage_colors=c(Within=sea,Between=rose,"S1-S1"="#1D8468","S2-S2"="#CA650E","S3-S3"="#7165A5",
               "S1-S2"="#297A90","S1-S3"="#995A85","S2-S3"="#BA782A")
wrap=function(x,n)paste(strwrap(x,width=n),collapse="\n")
page=function(p,num,rel,title,caption,source,top=.84){
 q=ggdraw()+draw_label(paste("Figure",num),.043,.966,hjust=0,fontface="bold",size=13)+
 draw_label(paste("Related to Figure",rel),.957,.966,hjust=1,size=9,colour="#454F57")+
 draw_label(title,.043,.927,hjust=0,fontface="bold",size=11.6)+
 draw_plot(p,x=.024,y=.178,width=.952,height=top-.178)+
 draw_label(wrap(caption,112),.044,.147,hjust=0,vjust=1,size=8.4,lineheight=1.14)+
 draw_label(source,.044,.032,hjust=0,vjust=0,size=8.3,fontface="bold")
 for(ext in c("pdf","svg")){
  path=paste0("figures/Figure_",num,".",ext)
  ggsave(path,q,device=if(ext=="pdf") grDevices::cairo_pdf else svglite::svglite,width=185,height=247,units="mm",bg="white")
 }
}
pan=function(title)theme_minimal(base_size=9)+theme(panel.grid=element_blank(),axis.ticks=element_blank(),
 axis.text=element_text(colour=ink,size=8.3),axis.title=element_blank(),
 axis.text.x=element_text(colour=ink,size=8.1,margin=margin(3,0,3,0)),
 plot.title=element_text(size=10,face="bold",margin=margin(0,0,6,0)),plot.title.position="plot",
 legend.position="none",plot.margin=margin(6,8,6,8))
# Execute the authors' tile function, retaining their tile, row levels and scale geometry.
# Switch only the plotted value, palette and presentation; p.adj is a placeholder for non-p inputs, never rendered.
tiles=function(z,lev,rnames,title,fill,scale){
 obj=hm(as.data.frame(z),data.frame(taxon=rnames),"model",lev,setNames(rep(sea,length(lev)),lev))$plot
 stopifnot(inherits(obj$layers[[1]]$geom,"GeomTile"))
 obj$layers[[1]]$mapping$fill=fill
 obj$layers[[1]]$aes_params$colour="#FFFFFF";obj$layers[[1]]$aes_params$linewidth=.38
 obj$scales$scales=Filter(function(x)!("fill"%in%x$aesthetics),obj$scales$scales)
 obj+scale+pan(title)+labs(title=title)+
 geom_text(aes(x=model,y=factor(taxon,levels=rev(rnames)),label=label,colour=txt),size=2.67,show.legend=FALSE)+scale_colour_identity()
}
# S10: common genera, correction per original input and site.
ds=oldtab("T14b")
ds[,model:=gsub("Stage ","S",contrast)]
ds[,taxon:=fcase(version=="Selected","Final",version=="Local pipeline","Initial",default="All records")]
dv=function(site_name,agr,title){
 z=copy(ds[site==site_name])
 z[,value:=if(agr)100*sign_agree else sig]
 z[,label:=if(agr)sprintf("%.1f%%",value) else sprintf("%d",as.integer(value))]
 z[,txt:=ifelse(value>(if(agr)91 else 7),"white",ink)]
 z[,p.adj:=NA_real_]
 tiles(z,c("S1 - S2","S1 - S3","S2 - S3"),c("Initial","All records","Final"),title,
       aes(fill=value)$fill,scale_fill_gradient(low="#F0F4F3",high=if(agr)sea else "#334C72",limits=if(agr)c(75,100) else c(0,13)))
}
# Agreement and overlap are separate descriptions: counts need not refer to the same genera.
dd=oldtab("T14a")
overlap=function(s,tit){
 vals=rbindlist(lapply(unique(dd$contrast),function(k){
 x=dd[site==s & contrast==k];shared=Reduce(intersect,split(x$genus,x$version))
 xx=x[genus%in%shared & fdr<.05]
 a=xx[version=="Local pipeline",genus];b=xx[version=="Selected",genus]
 data.table(model=gsub("Stage ","S",k),taxon=c("Initial only","Both","Final only"),
 value=c(length(setdiff(a,b)),length(intersect(a,b)),length(setdiff(b,a))))
 }))
 vals[,':='(p.adj=NA_real_,txt=ifelse(value>7,"white",ink),label=as.character(value))]
 fwrite(vals[,.(model,taxon,value)],paste0("checks/S10_",s,"_overlap.tsv"),sep="\t")
 tiles(vals,c("S1 - S2","S1 - S3","S2 - S3"),c("Initial only","Both","Final only"),tit,aes(fill=value)$fill,
       scale_fill_gradient(low="#F8F1EB",high="#90441D",limits=c(0,13)))
}
grid10=plot_grid(dv("oral",FALSE,"A   Oral: significant genera"),dv("gut",FALSE,"B   Intestinal: significant genera"),
 dv("oral",TRUE,"C   Oral: same sign as final"),dv("gut",TRUE,"D   Intestinal: same sign as final"),
 overlap("oral","E   Oral: overlap of significant sets"),overlap("gut","F   Intestinal: overlap of significant sets"),
 ncol=2,align="hv",axis="tblr")
page(grid10,"S10",3,"Stage contrasts across overlapping sets of 16S profiles",
 "A, B: genera with BH q < 0.05 in the initial, all-record and final LMM fits. C, D: percentage of estimated contrasts agreeing in sign with the final fit, irrespective of significance. E, F: genera significant only in the initial fit, in both fits or only in the final fit. Darker tiles indicate higher values within each row of panels. Comparisons use 89 oral and 137 intestinal genera shared across fits; each fit retains its own BH correction. The last two intestinal inputs coincide. S1, S2 and S3 denote epidemiological stages.",
 "Data S3: Tables T14a and T14b.",.895)
# S19: within- and between-stage country pairs. No independence test on overlapping pairs.
pair=newtab("T35a")
sump=newtab("T35b")
viol=function(s,keys,tit,axis=FALSE){
 z=copy(pair[site==s]);z[,stage:=if("Within"%in%keys)comparison else stage_pair]
 z=z[stage%in%keys];z[,stage:=factor(stage,levels=rev(keys))]
 z[,num:=.N,by=stage]
 x=sump[site==s & comparison%in%keys]
 labels=setNames(paste0(x$comparison,"\nn=",x$pairs,", M=",x$median),x$comparison)
 p=vio(as.data.frame(z),"differentially_abundant_genera",if(axis)"Significant genera per country pair" else NULL,TRUE)
 p$layers[[1]]$data=as.data.frame(z[num>=5])
 p$layers[[1]]$stat_params$trim=TRUE
 p$layers[[1]]$aes_params$alpha=.28
 p$layers[[2]]$aes_params$size=.01
 p+geom_point(aes(colour=stage),alpha=.68,size=1.1,position=position_jitter(width=0,height=.125,seed=831))+
 stat_summary(fun=median,geom="point",size=2.3,shape=23,fill=ink,colour="white",stroke=.36)+
 scale_colour_manual(values=stage_colors)+scale_y_discrete(limits=rev(keys),labels=labels)+
 scale_x_continuous(limits=c(0,if(s=="oral")51 else 105),breaks=if(s=="oral")seq(0,50,10) else seq(0,100,20),expand=expansion(mult=c(.035,.025)))+
 labs(title=tit,y=NULL)+theme(plot.title.position="plot",plot.title=element_text(size=10,face="bold"),axis.text.x=element_text(size=8,colour=ink),
 axis.text.y=element_text(size=7.6,colour=ink),axis.title.x=element_text(size=8.5),panel.grid.minor=element_blank(),
 panel.grid.major.y=element_blank(),panel.border=element_rect(colour="#A0ACB0",linewidth=.32),plot.margin=margin(6,7,6,7))
}
grid19=plot_grid(viol("oral",c("Within","Between"),"A   Oral: 22 countries"),viol("gut",c("Within","Between"),"B   Intestinal: 12 countries"),
 viol("oral",c("S1-S1","S2-S2","S3-S3"),"C   Oral: within stages"),viol("gut",c("S1-S1","S2-S2","S3-S3"),"D   Intestinal: within stages"),
 viol("oral",c("S1-S2","S1-S3","S2-S3"),"E   Oral: between stages",TRUE),viol("gut",c("S1-S2","S1-S3","S2-S3"),"F   Intestinal: between stages",TRUE),ncol=2,align="hv",axis="tblr",rel_heights=c(2.35,3,3.35))
page(grid19,"S19",4,"Genus differences between countries within and across IBD stages",
 "Each point is one country pair from Figure 4A or 4B. The horizontal axis counts genera with BH q < 0.05 within that pair (89 oral or 140 intestinal genera tested). Diamonds mark medians (M); n counts pairs. Densities are shown for at least five pairs. A, B pool the within-stage and between-stage pairs displayed separately in C-F. S1, S2 and S3 are epidemiological stages. Pairs share countries, so the distributions are descriptive. Horizontal scales differ by body site.",
 "Data S4: Tables T20a and T20b. Data S9: Tables T35a and T35b.",.895)
# S20: every full-model genus-contrast hit; signs are first minus second.
all=oldtab("T19a")[method=="LMM" & fdr<.05,.(site,genus,contrast,model="Full",estimate,q=fdr)]
alt=newtab("T34a")[,.(site,genus,contrast,model=analysis,estimate,q)]
omit=oldtab("T15a")[,.(site,genus,contrast,model=sensitivity,estimate,q=fdr)]
cons=oldtab("T19b")[four_method_consensus==TRUE,.(site,genus,contrast)]
amat=function(s,title){
 x=all[site==s][order(contrast,genus)]
 x[,flag:=""];x[cons,on=.(site,genus,contrast),flag:="+"]
 x[,taxon:=paste0(fifelse(nchar(flag)>0,"+ ",""),genus,"   ",gsub("Stage ","S",contrast))]
 v=merge(rbindlist(list(x[,.(site,genus,contrast,model,estimate,q)],alt,omit)),x[,.(site,genus,contrast,taxon)],by=c("site","genus","contrast"))
 keys=c(Full="Full",cases="IBD",V4="V4",V3V4="V3-V4",Japan_omitted="-JP",no_CN_project="-CN",no_IL_project="-IL",Adult_category_omitted="-CN/IL")
 if(s=="oral")keys=keys[1:4] else {stopifnot(all(is.na(v[model=="V3V4",q])));v=v[model!="V3V4"];keys=keys[-4]}
 stopifnot(nrow(v)==nrow(x)*length(keys))
 v[,model:=unname(keys[model])]
 v[,p.adj:=q]
 v[,value:=ifelse(is.na(q),NA_real_,estimate)]
 v[,label:=ifelse(is.na(q),"n/a",paste0(sprintf("%.2f",ifelse(abs(estimate)<.005,0,estimate)),ifelse(q<.05,"*","")))]
 v[,txt:=ifelse(!is.na(value)&abs(value)>1.1,"white",ink)]
 fwrite(v,paste0("checks/S20_",s,"_cells.tsv"),sep="\t",na="NA")
 tiles(v,unname(keys),x$taxon,title,aes(fill=value)$fill,
   scale_fill_gradient2(low="#32609C",mid="white",high="#BB3337",limits=c(-1.8,1.8),oob=scales::squish,na.value="#E0E3E5"))+
 theme(axis.text.y=element_text(size=7.7),axis.text.x=element_text(size=7.9))
}
grid20=plot_grid(amat("oral","A   Oral: 15 genus contrasts"),amat("gut","B   Intestinal: 19 genus contrasts"),ncol=1,rel_heights=c(17,21))
page(grid20,"S20",3,"Sensitivity of stage-associated genera to the profiles included",
 "Each row is a significant full-model contrast. Cells give standardized CLR differences (first stage minus second): red, positive; blue, negative. * BH q < 0.05 in that fit; + agreement of all four methods in the full set. IBD: cases only. V4 and V3-V4: one amplicon region. -JP, -CN, -IL: one project omitted in Japan, China or Israel; -CN/IL: both latter projects omitted. Gray: oral stage 3 cases came from one project with a distinct amplicon. Intestinal stage 3 had just five V3-V4 controls; these contrasts are omitted.",
 "Data S3: Tables T15a and T19a-b. Data S9: Tables T34a-d.",.9)
capture.output(sessionInfo(),file="checks/plots_session.txt")
