source("code/core.R")
suppressPackageStartupMessages({library(magrittr);library(viridis)})
filter=dplyr::filter
s7=file.path(v,'code/03_supp.R')
dir0=file.path(v,"source_data")
expr4=function(key)original('species.R',key)
run(snippet(s7,'^heat=function','^om='))
orderRows=fread(file.path(dir0,"rows.tsv"))
lab=setNames(orderRows$label,orderRows$pathway)
hits=orderRows[significant==TRUE,pathway];shown=orderRows$pathway
stopifnot(length(hits)==29,length(shown)==35,uniqueN(shown)==35)
# S17: Zhai Figure 5C. Keep the ordered community grouping as a separate strip.
q=fread(file.path(dir0,'contrasts29.tsv'))
context=q[kind==1,.(pathway,met_func)]
ctx=setNames(context$met_func,context$pathway)
ids=hits[order(match(ctx[hits],c('Higher','Lower','NS')),seq_along(hits))]
print(table(ctx))
z=Tsv('31e')[match(ids,pathway)]
for(j in 1:3){
 t=q[kind==j][match(ids,pathway)]
 stopifnot(all(t$pathway==z$pathway),all(abs(t$diff*100-z[[c("total282_estimate","combined_abundance_estimate","combined_share_estimate")[j]]])<1e-9),
           all(abs(t$fdr-z[[c("total282_qvalue","combined_abundance_qvalue","combined_share_qvalue")[j]]])<1e-10))
}
stopifnot(sum(q[kind==2,fdr]<.05)==29,all(q[kind==2,diff]>0))
fwrite(q,"source/S17_values.tsv",sep='\t')
q[,case_lab:=factor(kind,levels=1:3,labels=c('A   Community total','B   Contribution','C   Share'))]
q[,pathway_label:=factor(lab[pathway],levels=rev(lab[ids]))]
q[,met_func:=ifelse(diff>0,"Higher","Lower")]
met_levels=c("Higher","Lower","NS")
met_cols=c(Higher='#C3523E',Lower='#246D98',NS='#ADB3B8')
res_plot_only_CD_UC=q;sig_dt=q[fdr<.05]
s17=eval(original('pathways.R','p_right'))
stopifnot(inherits(s17$layers[[2]]$geom,'GeomCol'))
s17=suppressMessages(s17+scale_y_discrete(expand=expansion(add=.5))+
 scale_x_continuous(breaks=scales::breaks_pretty(n=3),expand=expansion(mult=c(.12,.23)))+
 labs(x='IBD minus control (percentage points)',y=NULL)+
 theme(axis.text.y=element_blank(),axis.ticks.y=element_blank(),axis.line=element_blank(),axis.text.x=element_text(size=8.4,angle=0,hjust=.5,colour='black'),
 axis.title.x=element_text(size=9.4,margin=margin(t=6)),strip.text=element_text(size=9.3,face='bold',margin=margin(6,0,6,0)),
 strip.background=element_rect(fill='#ECEEF0',colour='grey55',linewidth=.35),panel.border=element_rect(fill=NA,colour='grey55',linewidth=.35),
 panel.background=element_rect(fill='#f7f8f8'),panel.grid.major=element_line(colour='white',linewidth=.38),panel.spacing.x=unit(3,'mm'),plot.margin=margin(5,7,5,1)))
side=data.frame(taxon=lab[ids],region='Group',mean=1,ctx=ctx[ids])
counts_sp2=side;levels_x='Group';taxa_means_sp2=data.frame(taxon=lab[ids])
strip=heat('mean_hm_sp2')
strip$layers[[1]]$mapping$fill=aes(fill=ctx)$fill
strip=suppressMessages(strip+scale_fill_manual(values=met_cols,guide="none")+guides(fill="none")+scale_y_discrete(limits=rev(unname(lab[ids])),labels=rev(unname(lab[ids])),expand=expansion(add=.5))+
 theme_void()+theme(legend.position='none',axis.text.y=element_text(size=8.25,colour='black',hjust=1,margin=margin(r=5)),plot.margin=margin(5,3,5,1)))
# Share the exact row heights with the original three-panel graph.
gt=ggplotGrob(s17);sl=ggplotGrob(strip)
stopifnot(sum(grepl('^panel',gt$layout$name))==3)
i=which(sl$layout$name=='axis-l');j=which(sl$layout$name=='panel')
ii=gt$layout[grep('^panel',gt$layout$name)[1],]
gt=gtable::gtable_add_cols(gt,unit(3,'mm'),ii$l-1)
gt=gtable::gtable_add_cols(gt,unit(2.5,'mm'),ii$l-1)
gt=gtable::gtable_add_cols(gt,sl$widths[sl$layout$l[i]],ii$l-1)
gt=gtable::gtable_add_grob(gt,sl$grobs[[i]],t=ii$t,l=ii$l,name='pathway_names')
gt=gtable::gtable_add_grob(gt,sl$grobs[[j]],t=ii$t,l=ii$l+1,name='total_status')
key=data.frame(status=factor(c("Higher in IBD","Lower in IBD","Not significant"),levels=c("Higher in IBD","Lower in IBD","Not significant")),x=1)
status=cowplot::get_legend(ggplot(key,aes(x,x,fill=status))+geom_tile()+scale_fill_manual(values=unname(met_cols))+
 labs(fill="Community total:")+theme_void()+theme(legend.position='bottom',legend.title=element_text(face='bold',size=9),legend.text=element_text(size=9),legend.key.size=unit(3.8,'mm')))
save_panel(plot_grid(gt,status,ncol=1,rel_heights=c(20,1.2)),17,198)
# S18: exact 8 x 35 matrix with nonzero counts and the original log scale.
x=fread(file.path(dir0,'contributors_shown.tsv'));sp=sort(unique(x$species))
stopifnot(nrow(x)==280,length(sp)==8,uniqueN(x[,.(species,pathway)])==280)
names0=gsub('^s__(.).*?_','\\1. ',sp,perl=TRUE)
counts_sp2=copy(x);counts_sp2[mean==0,mean:=NA_real_]
levels_x=sp;taxa_means_sp2=data.frame(taxon=unname(lab[shown]))
run(snippet(s7,'^hm=heat','^saveS\\(s19'))
s19=s19+theme(axis.text.y=element_text(size=8.5),axis.text.x=element_text(size=8.45,angle=39,face="italic",hjust=0),legend.text=element_text(size=8.5),legend.title=element_text(size=9.3),plot.margin=margin(7,25,2,3))
s19$layers[[2]]$aes_params$size=2.95
save_panel(s19,18,210)
# S19: fixed 29 pathways. Each omission uses its own family of adjusted P values.
lo=fread(file.path(dir0,'omission29.tsv'));om=c("none","PRJEB15371","PRJEB1220","PRJNA398089")
stopifnot(nrow(lo)==232,all((lo$gate=="testable")==is.finite(lo$qvalue)))
run(snippet(s7,"^p15=function","^saveS\\(plot_grid\\(p15"))
adapt=function(i){
 g=p15(i);g$layers[[2]]$aes_params$size=2.9
 suppressMessages(g+scale_fill_gradient(low="#DF7465",high="#FFFAF8",limits=c(-2.3,0),breaks=log10(c(.01,.05,.1,.5,1)),labels=c('0.01','0.05','0.10','0.50','1.00'),oob=scales::squish,na.value="#DBE2E6")+
 guides(fill=guide_colorbar(title="BH-adjusted P",barheight=unit(3,'mm'),barwidth=unit(67,'mm'),title.position="left",title.vjust=.5))+
 theme(axis.text.y=if(i==1)element_text(size=8.35,colour="black",margin=margin(r=4))else element_blank(),
 axis.text.x=element_text(size=9,colour="black"),plot.title=element_text(size=10,face='bold'),legend.text=element_text(size=8.5),legend.title=element_text(size=9),plot.margin=margin(5,4,5,3)))
}
u=adapt(1);w=adapt(2)
leg=cowplot::get_legend(u+theme(legend.position="bottom"))
stopifnot(!is.null(leg))
left=ggplotGrob(u);right=ggplotGrob(w)
k=left$layout$l[left$layout$name=='panel']
a=convertWidth(sum(left$widths[-k]),"mm",valueOnly=TRUE)
rw=(180-a-3)/2
save_panel(plot_grid(plot_grid(u,w,rel_widths=c(a+rw,rw+3),align='h',axis='tb'),leg,ncol=1,rel_heights=c(18,1.3)),19,205)
capture.output(sessionInfo(),file='qa/session_functions.txt')
