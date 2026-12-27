suppressPackageStartupMessages({library(scales);library(viridis);library(magrittr)})
filter=dplyr::filter
lab=short
lab=c(lab,'FASYN-ELONG-PWY'='Saturated fatty acid elongation','GLUTORN-PWY'='L-ornithine biosynthesis','GLYCOCAT-PWY'='Glycogen degradation I','HISTSYN-PWY'='L-histidine biosynthesis','PWY-2942'='L-lysine biosynthesis III','PWY-5097'='L-lysine biosynthesis VI','PWY-5384'='Sucrose degradation IV','PWY-5686'='UMP biosynthesis','PWY-6121'='AIR biosynthesis I','PWY-6282'='Palmitoleate biosynthesis I','PWY-7664'='Oleate biosynthesis IV','AEROBACTINSYN-PWY'='Aerobactin biosynthesis','ARGSYN-PWY'='L-arginine biosynthesis I','DAPLYSINESYN-PWY'='L-lysine biosynthesis I','HOMOSER-METSYN-PWY'='L-methionine biosynthesis I','NAGLIPASYN-PWY'='Lipid IVA biosynthesis','PEPTIDOGLYCANSYN-PWY'='Peptidoglycan biosynthesis I','PWY-5188'='Tetrapyrrole biosynthesis I','PWY-6163'='Chorismate biosynthesis','PWY-6386'='UDP-MurNAc-pentapeptide II','SO4ASSIM-PWY'='Sulfate reduction I')
hits=sel[contribution_q<.05,pathway];shown=sel[pathway%in%c(hits,ord),pathway]
stopifnot(all(shown%in%names(lab)),length(hits)==29)
fwrite(data.table(pathway=shown,label=lab[shown],main=shown%in%ord,significant=shown%in%hits),'source_data/rows.tsv',sep='\t')
saveS=function(g,n,title,description,caption){
 h=ggdraw()+draw_label(paste('Figure S',n,sep=''),x=.005,y=.84,hjust=0,fontface='bold',size=11)+
  draw_label('Related to Figure 7',x=.995,y=.84,hjust=1,size=8)+draw_line(x=c(.005,.995),y=c(.701,.701),size=.32,colour="#888888")+
  draw_label(title,x=.005,y=.54,hjust=0,fontface='bold',size=11)+
  draw_label(description,x=.005,y=.195,hjust=0,size=8.2,lineheight=1.23)
 foot=ggdraw()+draw_line(x=c(.005,.995),y=c(.94,.94),size=.32,colour="#999999")+
  draw_label(caption,x=.005,y=.46,hjust=0,lineheight=1.25,size=7.65)
 page=ggdraw()+draw_plot(plot_grid(h,g,foot,ncol=1,rel_heights=c(73,550,50)),x=.025,y=.012,width=.95,height=.976)
 save2(page,paste0("Supplemental_information/Figure_S",n))
}
# Reuse the two heatmap assignments from Fig. 4J. Only the column levels and
# axis captions are changed; the species map retains the original log colour scale.
heat=function(key,tag){
 raw=paste(deparse(expr4(key),width.cutoff=450L),collapse=' ')
 stopifnot(grepl('c("healthy", "IBD")',raw,fixed=TRUE))
 raw=gsub('c("healthy", "IBD")','levels_x',raw,fixed=TRUE)
 writeLines(raw,paste0('references/used_',key,'.R'))
 eval(parse(text=raw),envir=parent.frame())
}
om=c('none','PRJEB15371','PRJEB1220','PRJNA398089')
ests=gettab('estimates')[panel=='F5F_shared8' & pathway%chin%hits]
grid0=CJ(metric=c("Candidate abundance","Candidate share"),pathway=hits,omitted=om)
lo=merge(grid0,ests,by=c('metric','pathway','omitted'),all.x=TRUE)
lo=merge(lo,gettab("gate_audit")[panel=="F5F_shared8",.(metric,pathway,omitted,gate)],by=c('metric','pathway','omitted'),all.x=TRUE)
stopifnot(nrow(lo)==232,all((lo$gate=="testable")==is.finite(lo$qvalue)))
fwrite(lo,"source_data/omission29.tsv",sep='\t',na='NA')
p15=function(i){
 what=c("Candidate abundance","Candidate share")[i]
 pvals_sp2=as.data.frame(lo[metric==what])
 levels_x=om
 pvals_sp2$Taxon=unname(lab[pvals_sp2$pathway])
 pvals_sp2$region2=pvals_sp2$omitted
 pvals_sp2$AdjP_BH=pvals_sp2$qvalue
 pvals_sp2$txt=ifelse(is.na(pvals_sp2$qvalue),"NT",sprintf("%.3f",pvals_sp2$qvalue))
 taxa_means_sp2=data.frame(taxon=unname(lab[hits]))
 g=heat('pval_hm_sp2')
 suppressMessages(g+geom_text(aes(x=region2,y=Taxon,label=txt,fontface=ifelse(!is.na(qvalue)&qvalue<.05,'bold','plain')),size=2.3)+
  scale_x_discrete(expand=c(0,0),position="top",limits=om,labels=c('All','- CN','- ES','- US'))+
  scale_y_discrete(expand=c(0,0),limits=rev(taxa_means_sp2$taxon))+
  scale_fill_gradient2(low="#e15344",high="white",limits=c(-2.4,0),oob=scales::squish,na.value="#e2e6e8")+
  ggtitle(c('A    Normalized contribution','B    Within-pathway share')[i])+
  theme(plot.title=element_text(face='bold',size=9),legend.position="none",axis.text.x=element_text(size=7.6,angle=0,hjust=.5),
  axis.text.y=if(i==1)element_text(size=7.15,colour='black',margin=margin(r=3))else element_blank(),panel.grid=element_blank(),plot.margin=margin(5,4,4,3)))
}
saveS(plot_grid(p15(1),p15(2),rel_widths=c(1.83,1),align='h',axis='tb'),15,'Sensitivity of candidate contributions to cohort omission',
 'The 29 pathways with higher normalized contributions in IBD are shown in decreasing order of pooled contribution.\nEach column repeats eligibility screening and BH correction after excluding the indicated cohort.',
 'Cells give BH-adjusted P values (bold if < 0.05); darker red indicates smaller values. NT, not testable.\nCN, China; ES, Spain; US, United States. All: 282 adults before pathway-specific exclusions. See Tables T31a and T31d.\nFigure S20 groups these pathways by community abundance. Table T31a reports the effects and denominators.')
d0=gettab('contribution_decomposition')
sp=sort(unique(d0$species))
stopifnot(length(sp)==8)
names0=gsub('^s__(.).*?_','\\1. ',sp,perl=TRUE)
x=merge(CJ(pathway=shown,species=sp),d0,by=c('pathway','species'),all.x=TRUE)
x[,mean:=(case_mean_pp*182+control_mean_pp*100)/282]
x[,region:=species];x[,taxon:=lab[pathway]]
x[,state:=fifelse(is.na(mean),'No shared annotation',fifelse(mean==0,'Measured zero','Nonzero'))]
fwrite(x,"source_data/contributors_shown.tsv",sep='\t',na='NA')
counts_sp2=copy(x);counts_sp2[mean==0,mean:=NA_real_]
levels_x=sp;taxa_means_sp2=data.frame(taxon=unname(lab[shown]))
hm=heat('mean_hm_sp2')
s19=suppressMessages(hm+scale_x_discrete(limits=sp,expand=c(0,0),position='top',labels=names0)+
 scale_y_discrete(limits=rev(taxa_means_sp2$taxon),expand=c(0,0))+
 scale_fill_viridis(na.value="#edf0f2",name="Mean contribution (%)",labels=function(v)format(10^v,scientific=TRUE,digits=1))+
 guides(fill=guide_colorbar(title.position="top",title.hjust=.5,barwidth=unit(76,"mm"),barheight=unit(2.7,'mm')))+
 geom_text(data=x[!is.na(contributors)],aes(x=region,y=taxon,label=contributors,colour=ifelse(state=='Measured zero'|log10(mean)>mean(range(log10(counts_sp2$mean),na.rm=T)),'black','white')),size=2.45)+scale_colour_identity()+
 theme(axis.text.x=element_text(angle=37,hjust=0,face='italic',colour='black',size=7.3),axis.text.y=element_text(size=7.35,colour='black',margin=margin(r=3)),
 legend.position="bottom",legend.title=element_text(size=8),legend.text=element_text(size=7.2),plot.margin=margin(4,17,0,3)))
saveS(s19,19,'Species contributing to the selected gut pathways',
 'Rows include all pathways in Figure 7C and all 29 with higher normalized contribution in IBD, ordered by pooled mean.\nNumbers count adults with a nonzero contribution (of 282). Colour shows the pooled mean on a logarithmic scale.',
 'Blank grey cells lack a shared species-pathway annotation across the three cohorts. Numbers are not additive.\nThe eight species were eligible by annotation, not by a significance test. Counts do not measure transmission.\nFull pathway names, MetaCyc identifiers and group-specific counts: Tables T31b, T31e and T31k.')
# Reuse the right-hand facet and BH labels of Fig. 5C for all three contrasts.
context=sel[match(hits,pathway),context]
ids=hits[order(match(context,c('Higher','Lower','NS')),seq_along(hits))]
q=rbindlist(list(as_author(tot)[pathway%in%ids],as_author(a)[pathway%in%ids],as_author(b)[pathway%in%ids]),idcol='kind')
q[,case_lab:=factor(kind,levels=1:3,labels=c("Community total","Contribution","Share"))]
q[,pathway_label:=factor(lab[pathway],levels=rev(lab[ids]))]
q[,met_func:=sel$context[match(pathway,sel$pathway)]]
met_levels=c('Higher','Lower','NS')
met_cols=c(Higher='#c6513a',Lower='#2d6e99',NS='#898f92')
res_plot_only_CD_UC=q;sig_dt=q[is.finite(fdr)&fdr<.05]
execute(p5,'p_right')
fwrite(q,'source_data/contrasts29.tsv',sep='\t')
s20=suppressMessages(p_right+th+scale_fill_manual(values=met_cols)+
 scale_x_continuous(breaks=scales::breaks_pretty(n=3),expand=expansion(mult=c(.15,.22)))+
 labs(x='IBD minus control (percentage points)',y=NULL)+
 theme(axis.text.y=element_text(size=7.6,colour='black'),axis.text.x=element_text(size=6.8),axis.title.x=element_text(size=8),
 strip.text=element_text(size=8.5,face='bold'),panel.spacing.x=unit(3,'mm'),legend.position='none',plot.margin=margin(4,6,4,4)))
saveS(s20,20,'Community abundance and candidate contributions in the same adults',
 'Each row shows a pathway with higher normalized candidate contribution in IBD. Left, community total; middle,\nnormalized candidate contribution; right, within-pathway share. Axes are scaled separately. Asterisks mark q < 0.05.',
 'Colour follows the community comparison: higher in IBD (red, 8), lower (blue, 13), or not significant (grey, 8).\nDifferences are pooled means. Tests were blocked by project and corrected over 397, 162 and 189 pathways, respectively.\nTotal and contribution: 282 adults. Shares require a positive pathway denominator. See Tables T12 and T31j.')

