suppressPackageStartupMessages({library(ggplot2);library(data.table);library(patchwork);library(viridis);library(ggpubr);library(vegan);library(scales)})
set.seed(20261205)
Z='../../R/components'
O='../oral_reference_pair_audit_v1_2026-10-16'
F='../manuscript_local_freeze_2026-12-05'
L='analysis/figure1_16s/'
stage_colors=setNames(c('#1B9E77','#D95F02','#7570B3'),paste('Stage',1:3))
put=function(d,n)fwrite(d,paste0('tables/',n,'.tsv'),sep='\t',na='NA')
save=function(p,n,h=160){
 svglite::svglite(paste0('supplement/',n,'.svg'),width=185/25.4,height=h/25.4)
 print(p);dev.off()
}
group=function(lst,ncol,title,note,widths=NULL){
 wrap_plots(lst,ncol=ncol,widths=widths)+plot_annotation(title=title,caption=note,tag_levels='A',theme=theme(plot.title=element_text(size=12,face='bold'),plot.caption=element_text(size=8,hjust=0))) & theme(plot.tag=element_text(size=10,face='bold'))
}
sty=theme(axis.text=element_text(size=7,colour='black'),axis.title=element_text(size=8),plot.title=element_text(size=9,face='bold'),panel.grid.minor=element_blank(),legend.title=element_text(size=8),legend.text=element_text(size=7))
heatfile=file.path(O,'references/panel_A_Zhai_Fig4J_executed_expression.R')
heat=function(dt,species,regions,title,legend,maxv=100,italic=TRUE){
 counts_sp2=dt;taxa_means_sp2=data.frame(taxon=species);region_levels=regions
 eval(parse(heatfile))+scale_fill_viridis(limits=c(0,maxv),na.value='grey85',name=legend)+
 scale_y_discrete(limits=rev(species),labels=function(y)gsub('_',' ',sub('^s__','',y)),expand=c(0,0))+
 labs(title=title,x=NULL,y=NULL)+sty+theme(axis.text.x=element_text(size=7),axis.text.y=element_text(face=if(italic)'italic' else 'plain',size=8),legend.position='bottom',legend.key.height=unit(2,'mm'))+
 guides(fill=guide_colourbar(title.position='top',barwidth=unit(32,'mm')))
}
z=fread('tables/T06_oral_305.tsv')
z[,region:=factor(source,levels=c('Singapore_HC20','Singapore_CD41','Italy_maternal23','HMP363'),labels=c('S1 SG\nHC 20','S1 SG\nCD 41','S2 IT\nRef 23','S3 US\nRef 363'))]
w=z[F5|F6|F7|F8];species=w[,.(n=sum(detected_gt0,na.rm=T)),by=species][order(-n,species),species]
pp=list()
for(j in 1:2){
 d=w[,.(taxon=species,region,mean=100*(if(j==1)detected_gt0 else detected_gt01pct)/n_records)]
 pp[[j]]=heat(d,species,levels(z$region),if(j==1)'Any detection' else 'Above 0.1% abundance','Oral prevalence (%)')
}
save(group(pp,2,'Oral detection of the candidates in Figures 5-8','447 oral profiles. Italy: maternal tongue; reference only. Grey: not represented. Species list: Table T06.'),'S6_Oral_reference',max(160,min(247,length(species)*4.2+46)))
