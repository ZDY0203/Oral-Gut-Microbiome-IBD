options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c(.libPaths(),'@PROJECT@/tools/R_library')))
suppressPackageStartupMessages({library(data.table);library(glmnet);library(randomForest);library(digest);library(jsonlite)})
root<-'@PROJECT@/analysis/oral_IBD_score_external_Mills_v4_2026-10-15';setwd(root)
v1<-'@PROJECT@/analysis/oral_IBD_score_2026-10-15'
v2<-'@PROJECT@/analysis/oral_IBD_score_metadata_v2_2026-10-15'
v3<-'@PROJECT@/analysis/oral_IBD_score_HMP_v3_2026-10-15'
for(path in c(file.path(v1,'02_validate_score.R'),file.path(v2,'04_validate_mpa41.R'))){
  for(e in parse(path))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&is.call(e[[3]])&&
    identical(e[[3]][[1]],as.name('function')))eval(e,envir=.GlobalEnv)
}
z<-readRDS('source_data/frozen_transfer_inputs.rds');m<-z$training$meta;X<-z$training$X_pct
em<-z$external_meta;EX<-z$external_X_pct;y<-as.integer(m$diagnosis=='IBD')
stopifnot(nrow(m)==745L,nrow(em)==133L,identical(colnames(X),colnames(EX)),!length(intersect(m$record_id,em$record_id)))
grid<-10^seq(0,-3,length.out=30)
tt<-tune_model(X,m)
f<-fit_species(X,y,m$cohort,grid);b<-fit_baseline(m$oes_recomputed,y,m$cohort)
P<-em[,.(record_id,person_key,project_id,stage,phenotype)]
P[,`:=`(y=as.integer(em$diagnosis=='IBD'),
          oral_species_probability=as.numeric(predict_species(f,EX,tt$lambda)),
          OES_probability=predict_baseline(b,em$oes_recomputed))]
saveRDS(list(model=f,baseline=b,lambda=tt$lambda,training_ids=m$record_id,external_ids=em$record_id),
        'models/full745_training_fit.rds',compress='gzip')
fwrite(tt$tuning,'statistics/training_only_LOCO_lambda_tuning.tsv',sep='\t')
fwrite(tt$membership,'statistics/training_only_tuning_person_splits.tsv',sep='\t')
fwrite(tt$filters,'statistics/training_only_tuning_feature_filters.tsv',sep='\t')
cc<-as.matrix(coef(f$fit,s=tt$lambda))
fwrite(data.table(species=rownames(cc),coefficient=cc[,1],lambda=tt$lambda),'statistics/frozen_full_training_coefficients.tsv',sep='\t')
seed_predictions<-list();seedmat<-matrix(NA_real_,nrow(em),3)
train_full<-data.frame(disease=factor(ifelse(y==1,'IBD','healthy'),levels=c('healthy','IBD')),
                       asin(sqrt(X[,f$species,drop=FALSE]/100)),check.names=FALSE)
test_full<-data.frame(asin(sqrt(EX[,f$species,drop=FALSE]/100)),check.names=FALSE)
training_case_weights<-weights(y,m$cohort)
expr<-parse(file.path(v3,'source_data/executed_author_RF_call.R'));stopifnot(length(expr)==1L)
for(j in seq_along(20261015:20261017)){
  seed<-(20261015:20261017)[j];set.seed(seed);eval(expr[[1]],envir=environment())
  seedmat[,j]<-predict(rf_full,newdata=test_full,type='prob')[,'IBD']
  saveRDS(list(model=rf_full,species=f$species,seed=seed,training_ids=m$record_id,external_ids=em$record_id),
          file.path('models',paste0('RF_full745_',seed,'.rds')),compress='gzip')
  seed_predictions[[j]]<-data.table(record_id=em$record_id,seed=seed,y=P$y,p=sprintf('%.17g',seedmat[,j]))
}
P[,RF_probability:=rowMeans(seedmat)]
mods<-c('OES_probability','oral_species_probability','RF_probability')
met<-rbindlist(lapply(c('IBD','CD','UC'),function(contrast_name){
  d<-if(contrast_name=='IBD')P else P[phenotype%chin%c('Control',contrast_name)]
  rbindlist(lapply(mods,function(model_name)metrics(d$y,d[[model_name]])[,`:=`(contrast=contrast_name,model=model_name)]))
}))
fwrite(met,'statistics/external_cohort_metrics.tsv',sep='\t',na='NA')
fwrite(P,'statistics/external133_predictions.tsv',sep='\t')
saveRDS(P,'source_data/full_precision_external_predictions.rds')
for(nm in mods)P[,(nm):=sprintf('%.17g',get(nm))]
fwrite(P,'source_data/full_precision_external_predictions.tsv',sep='\t')
fwrite(rbindlist(seed_predictions),'source_data/full_precision_RF_seed_predictions.tsv',sep='\t')
P<-readRDS('source_data/full_precision_external_predictions.rds')
cis<-deltas<-list();set.seed(20261015)
for(cn in c('IBD','CD','UC')){
  d<-if(cn=='IBD')P else P[phenotype%chin%c('Control',cn)]
  pos<-which(d$y==1);neg<-which(d$y==0)
  B<-replicate(1000,{ii<-c(sample(pos,length(pos),TRUE),sample(neg,length(neg),TRUE));vapply(mods,function(nm)auc(d$y[ii],d[[nm]][ii]),numeric(1))})
  q<-t(apply(B,1,quantile,c(.025,.975)));cis[[cn]]<-data.table(contrast=cn,model=mods,low=q[,1],high=q[,2])
  for(pa in list(c(2,1),c(3,1),c(3,2))){
    q<-quantile(B[pa[1],]-B[pa[2],],c(.025,.975))
    deltas[[paste(cn,paste(pa,collapse='_'))]]<-data.table(contrast=cn,comparison=paste(mods[pa],collapse=' minus '),
      delta_AUROC=auc(d$y,d[[mods[pa[1]]]])-auc(d$y,d[[mods[pa[2]]]]),low=q[1],high=q[2])
  }
}
fwrite(rbindlist(cis),'statistics/external_AUROC_CI.tsv',sep='\t')
fwrite(rbindlist(deltas),'statistics/external_paired_AUROC_differences.tsv',sep='\t')
write_json(list(training_people=745,external_people=133,lambda=tt$lambda,training_filtered_species=length(f$species),
                nonzero_coefficients=sum(cc[rownames(cc)!='(Intercept)',1]!=0),
                protocol_sha256=digest(file='VALIDATION_PROTOCOL_V4_ZH.md',algo='sha256'),
                source_author_RF_call_sha256=digest(file=file.path(v3,'source_data/executed_author_RF_call.R'),algo='sha256'),
                status='fixed_training_to_new_adult_cohort_transfer_complete_not_clinical_risk'),
           'statistics/model_integrity.json',pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),'logs/model_sessionInfo.txt');print(met)
