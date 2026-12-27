options(stringsAsFactors=FALSE)
.libPaths(unique(c('@PROJECT@/tools/R_library','@PROJECT@/tools/R_library_r441','@PROJECT@/tools/R_legacy','@PROJECT@/tools/R_cmd3',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(dplyr);library(forcats);library(cowplot);library(pROC);library(jsonlite);library(digest)})
root<-'@PROJECT@/analysis/figures1_8_extension_v2_2026-10-16/f8';setwd(root)
source('summary/read_curves.R')
W <- fread("summary/weights.tsv")
z <- list(macro_rc=read_curves('macro'), macro=fread("summary/macro_metrics.tsv"))
components <- "@PROJECT@/R/components"
source(file.path(components, "weights.R"))
model_names<-c(OES_probability='OES',oral_species_probability='Oral EN',RF_probability='Oral RF',G_probability='Gut RF',GO_probability='Joint RF')
colors<-c(OES_probability='#fd9200',oral_species_probability='#7570B3',RF_probability='#1B9E77',G_probability='#1576ae',GO_probability='#d33524')
source(file.path(components, "roc.R"))
source(file.path(components, "macro_roc.R"))
ad<-copy(W);ad[,selection_pct:=100*selected_fits/5]
feature_values<-ad[,.(protein=label,value=selection_pct)]
pA<-eval(weight_bars)+pt+scale_y_continuous(limits=c(0,105),breaks=c(0,20,40,60,80,100),expand=expansion(mult=c(0,0)))+labs(y='Selected training folds (%)',x=NULL)+theme(axis.text.y=element_text(size=7.5,face='italic'),axis.title.x=element_text(size=8))
pA<-title_wrap(pA,'A','Oral EN: training-fold selection')
fwrite(ad,'source_data/A_EN17_training_selection.tsv',sep='\t')
b<-roc_panel(c('OES_probability','oral_species_probability'),z$macro_rc,z$macro,'Oral EN versus OES','B')
c<-roc_panel(c('OES_probability','G_probability'),z$macro_rc,z$macro,'Gut RF versus OES','C')
d<-roc_panel(c('OES_probability','G_probability','GO_probability'),z$macro_rc,z$macro,'Joint RF versus OES','D')
sorted_importance1<-setNames(W$coefficient_per_training_SD,W$label)
pE<-eval(signed_bars)+pt+geom_vline(xintercept=0,colour='#666666',linewidth=.35)+labs(x='EN coefficient per training SD (log-odds)',y=NULL)+theme(axis.text.y=element_text(size=9,face='italic'))
pE<-title_wrap(pE,'E','Frozen oral EN: all 17 signed weights')
savepdf<-function(p,stem,w,h){pdf(paste0('figures/',stem,'.pdf'),width=w/25.4,height=h/25.4,useDingbats=FALSE);print(p);dev.off()}
savepdf(pA,'Figure8_A',104,94);savepdf(pE,'Figure8_E',214,112)
for(n in c('B','C','D')){
 ff<-switch(n,B=b$fun,C=c$fun,D=d$fun)
 pdf(paste0('figures/Figure8_',n,'.pdf'),width=104/25.4,height=if(n=='D')112/25.4 else 94/25.4,useDingbats=FALSE);ff();dev.off()
}
