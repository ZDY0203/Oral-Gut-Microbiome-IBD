options(stringsAsFactors=FALSE,digits=17)
B<-'@PROJECT@';ROOT<-file.path(B,'analysis/figure8_fourmodel_stage_v6_2026-10-29');setwd(ROOT)
.libPaths(c(file.path(B,'tools/R_library'),file.path(B,'tools/R_library_r441'),'@PROJECT@/tools/R_legacy',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(pROC);library(jsonlite);library(digest)})
components <- file.path(B, "R/components")
source(file.path(components, "roc.R"))
source(file.path(components, "stage_roc.R"))
source("summary/read_curves.R")
M <- fread("summary/stage_metrics.tsv")
C <- fread("summary/stage_differences.tsv")
R <- read_curves("stage")
for (i in seq_len(nrow(M))) {
  key <- paste(M$stage[i], M$model[i], sep = "::")
  check_area(R[[key]], M$AUROC[i])
}
colors<-c(OES='#fd9200',EN='#7570B3',Gut_RF='#1576ae',Joint_RF='#d33524')
line_types<-c(OES=2,EN=3,Gut_RF=1,Joint_RF=4)
labs<-c(OES='OES',EN='Oral EN',Gut_RF='Gut RF',Joint_RF='Oral + gut RF')
for(i in 1:3){
 st<-paste('Stage',i);met<-M[stage==st][match(names(colors),model)];delta<-C[stage==st&contrast=='Joint_RF - Gut_RF']
 ee<-new.env(parent=environment());ee$roc_full<-R[[paste(st,'Gut_RF',sep='::')]];ee$roc_micro19<-R[[paste(st,'Joint_RF',sep='::')]]
 ee$roc_age_country<-R[[paste(st,'OES',sep='::')]];ee$roc_oral<-R[[paste(st,'EN',sep='::')]]
 ee$legend_text<-sprintf('%s: %.3f (%.3f-%.3f)',labs[met$model],met$AUROC,met$CI_low,met$CI_high)
 draw <- draw_stage
 environment(draw) <- ee
 pdf(paste0('figures/stage_fourmodel_panel',i,'.pdf'),width=4.3,height=4.8,useDingbats=FALSE)
 par(mar=c(8.6,4,4.4,.8),mgp=c(2.4,.7,0),las=1,tcl=-.2,xaxs='i',yaxs='i',family='sans',cex=.94)
 draw()
 mtext(sprintf('%s | %d %s',st,met$countries[1],if(met$countries[1]==1)'country'else'countries'),side=3,line=2.7,adj=0,cex=1.05,font=2)
 mtext(c('China','Japan','US + Germany')[i],side=3,line=1.35,adj=0,cex=.75)
 mtext(sprintf('N = %d | Controls %d, IBD %d',met$N[1],met$controls[1],met$IBD[1]),side=3,line=.15,adj=0,cex=.73)
 mtext(sprintf('Joint - gut: %.3f [%.3f, %.3f]',delta$delta_AUC,delta$CI_low,delta$CI_high),side=1,line=6.9,adj=0,cex=.70)
 mtext('Same samples for all four models',side=1,line=7.55,adj=0,cex=.66)
 dev.off()
}
write_json(list(reference='Zhai2026 Figure6D',doi='10.1016/j.xcrm.2026.102974',commit='b52b6561c65a404673962b33b1012bd4f67bc7e2',
 executed=c('Adapted draw_fig_d expression','Unchanged draw_roc_manual'),
 component_sha256=digest(file=file.path(components,"stage_roc.R"),algo='sha256'),
 function_sha256=digest(file=file.path(components,"roc.R"),algo='sha256'),
 adaptations=c('Frozen four-model common-sample predictions; added fourth model','Fixed direction and no smoothing','Outside legend, confidence intervals and line types'),
 new_models=0,N=275,not_the_full_2027=TRUE),'references/CODE_PROVENANCE.json',pretty=TRUE,auto_unbox=TRUE)
