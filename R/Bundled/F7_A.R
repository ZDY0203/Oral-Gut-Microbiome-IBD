options(stringsAsFactors=FALSE,digits=7)
.libPaths(unique(c('@PROJECT@/tools/R_library','@PROJECT@/tools/R_library_r441','@PROJECT@/tools/R_legacy',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(dplyr);library(forcats);library(cowplot);library(pROC);library(jsonlite);library(digest)})
root<-'@PROJECT@/analysis/figure1_8_display_audit_v3_2026-10-16'
setwd(root)
W <- fread("summary/weights.tsv")
stopifnot(nrow(W)==17L,!anyDuplicated(W$species))
components <- "@PROJECT@/R/components"
source(file.path(components, "weights.R"))
feature_values<-W[,.(protein=label,value=abs(coefficient_per_training_SD))]
pA<-eval(weight_bars)+pt+
 scale_y_continuous(limits=c(0,max(feature_values$value)*1.06),breaks=seq(0,.6,.1),expand=expansion(mult=c(0,0)))+
 labs(x=NULL,y='Absolute standardized EN coefficient')+
 theme(axis.text.y=element_text(size=7.5,face='italic'),axis.title.x=element_text(size=8))
pA<-title_wrap(pA,'A','Oral EN: feature weights')
pdf('figures/Figure8_A.pdf',width=104/25.4,height=94/25.4,useDingbats=FALSE);print(pA);dev.off()
fwrite(W[,.(feature_id,species,label,coefficient_per_training_SD,absolute_standardized_weight=abs(coefficient_per_training_SD))], 'source_data/A_E_same17_weights.tsv',sep='\t')
