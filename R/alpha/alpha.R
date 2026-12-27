source("code/core.R")
suppressPackageStartupMessages({library(vegan);library(viridis);library(ggpubr);library(magrittr);library(dplyr)})
set.seed(20261205)
F=file.path(ana,'manuscript_all_used_2026-12-05')
f=file.path(F,'supplement.R')
stage_colors=setNames(c('#1B9E77','#D95F02','#7570B3'),paste('Stage',1:3))
L=paste0(F,'/analysis/figure1_16s/')
expr=function(name)original('diversity.R',name)
sty=theme(axis.text=element_text(size=8.5,colour="black"),axis.title=element_text(size=9),plot.title=element_text(size=10,face="bold"),panel.grid.minor=element_blank(),legend.position="none",plot.margin=margin(6,6,6,5))
group=function(lst,nc)wrap_plots(lst,ncol=nc)+plot_annotation(tag_levels="A") & theme(plot.tag=element_text(size=11,face="bold"))
key=cowplot::get_legend(ggplot(data.frame(x=1:3,g=names(stage_colors)),aes(x,x,colour=g))+geom_point(size=3)+scale_colour_manual(values=stage_colors)+theme_void()+theme(legend.position="bottom",legend.title=element_blank(),legend.text=element_text(size=9)))
withkey=function(g)cowplot::plot_grid(g,key,ncol=1,rel_heights=c(20,1.3))
f7=file.path(ana,'manuscript_results_complete_2026-12-12_v7/code/figures.R')
x=snippet(f,'^a=fread\\(paste0\\(L','^put\\(rbindlist\\(out')
x=x[!grepl('^ *small',x)]
x=sub("x='PCoA 1',y='PCoA 2'","x=sprintf('PCoA1 (%.1f%%)',obj$variance_percent[1]),y=sprintf('PCoA2 (%.1f%%)',obj$variance_percent[2])",x,fixed=TRUE)
x=sub("pc=eval(expr('p_i_scatter'))","pc=eval(expr('p_i_scatter'));pc$layers[[1]]$aes_params$size=.63;pc$layers[[1]]$aes_params$alpha=.48",x,fixed=TRUE)
x=sub("v=eval(expr('build_stage_violin'))","v=eval(expr('build_stage_violin'));run(snippet(f7,'^body','^# End block 0'))",x,fixed=TRUE)
x=sub("if(j!=1)tmp=","tmp$layers[[1]]$stat_params$trim=TRUE;tmp$layers[[1]]$stat_params$scale='width';tmp$layers[[1]]$aes_params$linewidth=.24;tmp$layers[[2]]$aes_params$size=.78;if(j!=1)tmp=",x,fixed=TRUE)
run(x)
check=function(a1,a2,cols){
 a2[,site:=tolower(site)]
 z=merge(a1,a2,by=cols)
 stopifnot(nrow(z)==nrow(a1),nrow(z)==nrow(a2),max(abs(z$median.x-z$median.y))<1e-7)
}
check(rbindlist(out),Tsv("03"),c("site","stage","depth","metric","n"))
check(rbindlist(disp),Tsv("04"),c("site","stage","n"))
save_panel(withkey(group(pp,3)),2,211)
save_panel(group(rr,3),3,152)
save_panel(group(qq,3),4,203)
save_panel(withkey(group(dd,2)),7,177)
w0=Tsv("16")
p=list();build_stage_violin=v
for(ss in c('oral','gut'))for(j in 1:3){
 w=w0[tolower(site)==ss & metric==unique(w0$metric)[j]]
 n=unique(w$n_per_stage);stopifnot(nrow(w)==3)
 run(lines(file.path(F, 'extra.R')))
 p[[length(p)]]=p[[length(p)]]+sty
}
save_panel(group(p,3),5,148)
zz=expr("p_i_scatter")
run(gsub('Intestinal','Gut',snippet(f7,'^p14=list','^# End block 1')))
p14=lapply(p14,function(g)g+theme(legend.position="none"))
save_panel(withkey(group(p14,2)),8,184)
b=Tsv("29");b[,site:=tolower(site)]
m="code/forest.R"
file.copy(m,"refs/Meng_Fig6b.R",overwrite=TRUE)
run(gsub('Intestinal','Gut',gsub("ifelse(sm,7,8)","ifelse(sm,8.15,9)",snippet(f7,'^forest=function','^# End block 2'),fixed=TRUE)))
save_panel(group(p15,2),6,212)
sp=Tsv("30")
run(snippet(f7,'^p16=list','^# End block 3'))
save_panel(group(p16,2),16,150)
source('code/oes.R')
capture.output(sessionInfo(),file='qa/session_alpha.txt')
