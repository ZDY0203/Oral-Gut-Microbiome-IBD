options(stringsAsFactors=FALSE,digits=17)
B<-'@PROJECT@';ROOT<-file.path(B,'analysis/figure8_fourmodel_stage_v6_2026-10-29');setwd(ROOT)
for(d in c('source_data','statistics','figures','references','audit','logs','tmp'))dir.create(d,showWarnings=FALSE)
.libPaths(c(file.path(B,'tools/R_library'),file.path(B,'tools/R_library_r441'),'@PROJECT@/tools/R_legacy',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(pROC);library(jsonlite);library(digest)})
src<-file.path(B,'analysis/figure8_stage12_allages_v5_2026-10-29/source_data/all_transfer_predictions2027.tsv')
P<-fread(src);models<-c('OES','EN','Gut_RF','Joint_RF')
keep<-complete.cases(P[,..models]);Q<-copy(P[keep])
stopifnot(nrow(P)==2027,nrow(Q)==275,uniqueN(Q$record_id)==275,sum(Q$y==1)==220,sum(Q$y==0)==55)
stopifnot(identical(as.integer(Q[,.N,by=stage][order(stage)]$N),c(81L,37L,157L)))
fwrite(Q,'source_data/four_model_matched275.tsv',sep='\t',na='NA')
fwrite(P[,.(record_id,stage,country,block,eligible_four_models=keep,reason=ifelse(keep,'All four frozen predictions available','RF inputs not fully supported; retained in full EN/OES evaluation'))],
 'audit/ELIGIBILITY_2027.tsv',sep='\t')
fwrite(Q[,.(N=.N,controls=sum(y==0),IBD=sum(y==1)),by=.(stage,country,block)],'audit/COUNTS.tsv',sep='\t')
fwrite(data.table(path=c(src,'PROTOCOL_ZH.md'),sha256=vapply(c(src,'PROTOCOL_ZH.md'),function(f)digest(file=f,algo='sha256'),character(1))),
 'audit/INPUT_HASHES.tsv',sep='\t')
rank_auc<-function(y,x){n1<-sum(y==1);n0<-sum(y==0);if(!n1||!n0)return(NA_real_)
 (sum(rank(x,ties.method='average')[y==1])-n1*(n1+1)/2)/(n1*n0)}
R<-list();M<-list();C<-list();boots<-list();sub<-list();coords<-list();set.seed(2026102902L)
for(st in paste('Stage',1:3)){
 x<-Q[stage==st];point<-setNames(numeric(4),models)
 for(md in models){
  r<-pROC::roc(x$y,x[[md]],levels=c(0,1),direction='<',quiet=TRUE)
  key<-paste(st,md,sep='::');R[[key]]<-r;point[md]<-as.numeric(auc(r))
  stopifnot(abs(point[md]-rank_auc(x$y,x[[md]]))<1e-12)
  coords[[key]]<-data.table(stage=st,model=md,threshold=r$thresholds,FPR=1-r$specificities,TPR=r$sensitivities)
 }
 groups<-lapply(split(seq_len(nrow(x)),x$block),function(ii)split(ii,x$cluster_id[ii]))
 boot<-matrix(NA_real_,2000,4,dimnames=list(NULL,models));retries<-0L
 for(b in 1:2000){
  repeat{
   ii<-unlist(lapply(groups,function(g)unlist(g[sample.int(length(g),length(g),replace=TRUE)],use.names=FALSE)),use.names=FALSE)
   if(length(unique(x$y[ii]))==2)break
   retries<-retries+1L
  }
  for(md in models)boot[b,md]<-rank_auc(x$y[ii],x[[md]][ii])
 }
 ci<-apply(boot,2,quantile,c(.025,.975))
 M[[st]]<-data.table(stage=st,model=models,N=nrow(x),controls=sum(x$y==0),IBD=sum(x$y==1),countries=uniqueN(x$country),
   AUROC=point,CI_low=ci[1,],CI_high=ci[2,],bootstrap_oneclass_redraws=retries)
 for(pair in list(c('Joint_RF','Gut_RF'),c('EN','OES'))){
  delta<-boot[,pair[1]]-boot[,pair[2]];dc<-quantile(delta,c(.025,.975))
  C[[paste(st,pair[1])]]<-data.table(stage=st,contrast=paste(pair,collapse=' - '),N=nrow(x),
   delta_AUC=point[pair[1]]-point[pair[2]],CI_low=dc[1],CI_high=dc[2],CI_role='Exploratory pointwise 95% CI; not FDR')
 }
 boots[[st]]<-data.table(stage=st,replicate=seq_len(2000),boot,check.names=FALSE)
 for(bl in unique(x$block))for(md in models){a<-x[block==bl];sub[[length(sub)+1]]<-data.table(stage=st,block=bl,country=a$country[1],model=md,N=nrow(a),controls=sum(a$y==0),IBD=sum(a$y==1),AUROC=rank_auc(a$y,a[[md]]))}
}
M<-rbindlist(M);C<-rbindlist(C)
fwrite(M,'statistics/stage_fourmodel_AUC_CI.tsv',sep='\t')
fwrite(C,'statistics/stage_paired_delta_CI.tsv',sep='\t')
fwrite(rbindlist(sub),'statistics/cohort_fourmodel_AUC.tsv',sep='\t')
fwrite(rbindlist(boots),'statistics/cluster_bootstrap_replicates.tsv.gz',sep='\t',compress='gzip')
fwrite(rbindlist(coords),'source_data/stage_fourmodel_ROC_coordinates.tsv',sep='\t')
saveRDS(list(P=Q,metrics=M,comparisons=C,ROCs=R),'statistics/plot_objects.rds')
capture.output(sessionInfo(),file='logs/sessionInfo.txt')
print(M);print(C)
