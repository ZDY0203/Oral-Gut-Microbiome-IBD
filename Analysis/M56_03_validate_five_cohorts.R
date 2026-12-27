options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c(.libPaths(),'@PROJECT@/tools/R_library')))
suppressPackageStartupMessages({library(data.table);library(glmnet);library(randomForest);library(jsonlite);library(digest)})
root<-'@PROJECT@/analysis/oral_IBD_score_HMP_v3_2026-10-15';setwd(root)
v1<-'@PROJECT@/analysis/oral_IBD_score_2026-10-15'
v2<-'@PROJECT@/analysis/oral_IBD_score_metadata_v2_2026-10-15'
z<-readRDS('source_data/mpa41_745_inputs.rds');m<-z$meta;X<-z$X_pct
stopifnot(nrow(m)==745L,ncol(X)==172L,identical(m$record_id,rownames(X)))
import_functions<-function(path,names){
  loaded<-character()
  for(e in parse(path))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%chin%names){
    stopifnot(is.call(e[[3]])&&identical(e[[3]][[1]],as.name('function')))
    eval(e,envir=.GlobalEnv);loaded<-c(loaded,as.character(e[[2]]))
  }
  stopifnot(setequal(loaded,names))
}
import_functions(file.path(v1,'02_validate_score.R'),c('auc','average_precision','clip','metrics','weights','fit_species','predict_species','fit_baseline','predict_baseline'))
import_functions(file.path(v2,'04_validate_mpa41.R'),c('fit_augmented','predict_augmented','fit_clinical','predict_clinical','tune_model','run_validation'))
# Reuse the validated v2 workflow; change only the explicit cohort-count
# assertion in that function's parsed body from four to five.
replaced<-0L
replace_count<-function(e){
  if(identical(e,quote(uniqueN(meta$cohort)==4L))){replaced<<-replaced+1L;return(quote(uniqueN(meta$cohort)==5L))}
  if(is.call(e))e<-as.call(lapply(as.list(e),replace_count))
  e
}
body(run_validation)<-replace_count(body(run_validation));stopifnot(replaced==1L)
writeLines(deparse(run_validation,width.cutoff=120L),'source_data/executed_v3_validation_function.R')
grid<-10^seq(0,-3,length.out=30)
wr<-function(x,n)fwrite(as.data.table(x),file.path('statistics',paste0(n,'.tsv')),sep='\t',na='NA')
protocol_hash<-digest(file='VALIDATION_PROTOCOL_V3_ZH.md',algo='sha256')
write_json(list(protocol_sha256=protocol_hash,alpha=.5,lambda=grid,
                v1_helper_sha256=digest(file=file.path(v1,'02_validate_score.R'),algo='sha256'),
                v2_helper_sha256=digest(file=file.path(v2,'04_validate_mpa41.R'),algo='sha256'),
                RF_ntree=1000,RF_seeds=20261015:20261017,cohort_assertion_only_changes=replaced),
           'models/frozen_configuration.json',pretty=TRUE,auto_unbox=TRUE)
analyses<-list()
analyses$main_mpa41<-run_validation(m,X,'main_mpa41')
mc<-m[complete_age_sex==TRUE];analyses$age_sex_complete<-run_validation(mc,X[mc$record_id,,drop=FALSE],'age_sex_complete',clinical=TRUE)
mp<-m[is.na(author_cohort)|author_cohort=='PRISM'];analyses$PRISM_only<-run_validation(mp,X[mp$record_id,,drop=FALSE],'PRISM_only')
# Training only: the study's weighted model call.

adapted <- quote(rf_full <- randomForest::randomForest(disease ~ ., data = train_full, ntree = 1000, 
    importance = TRUE, na.action = na.omit, weights = training_case_weights))
writeLines(deparse(adapted,width.cutoff=120L),'source_data/executed_author_RF_call.R')
P<-copy(analyses$main_mpa41$predictions);P[,RF_probability:=NA_real_]
seedrows<-list();improws<-list();fit_audit<-list()
for(h in sort(unique(m$cohort))){
  tr<-m$cohort!=h;te<-!tr;y<-as.integer(m$diagnosis=='IBD')
  keep<-colMeans(X[tr,,drop=FALSE]>0)>=.01 & colMeans(X[tr,,drop=FALSE])>=.001 & apply(X[tr,,drop=FALSE],2,sd)>0
  species<-colnames(X)[keep];stopifnot(length(species)>=2L)
  train_full<-data.frame(disease=factor(ifelse(y[tr]==1,'IBD','healthy'),levels=c('healthy','IBD')),asin(sqrt(X[tr,species,drop=FALSE]/100)),check.names=FALSE)
  test_full<-data.frame(asin(sqrt(X[te,species,drop=FALSE]/100)),check.names=FALSE)
  training_case_weights<-weights(y[tr],m$cohort[tr])
  pp<-matrix(NA_real_,sum(te),3)
  for(s in seq_along(20261015:20261017)){
    seed<-(20261015:20261017)[s];set.seed(seed)
    eval(adapted,envir=environment())
    pp[,s]<-predict(rf_full,newdata=test_full,type='prob')[,'IBD']
    seedrows[[paste(h,seed)]]<-data.table(heldout=h,seed=seed,AUROC=auc(y[te],pp[,s]),ntree=rf_full$ntree,mtry=rf_full$mtry)
    imp<-importance(rf_full,type=1,scale=FALSE)
    improws[[paste(h,seed)]]<-data.table(heldout=h,seed=seed,species=rownames(imp),MeanDecreaseAccuracy=as.numeric(imp[,1]))
    saveRDS(list(model=rf_full,train_ids=m$record_id[tr],test_ids=m$record_id[te],species=species,seed=seed),
            file.path('models',paste0('RF_',h,'_',seed,'.rds')),compress='gzip')
  }
  d<-data.table(record_id=m$record_id[te],RF_probability=rowMeans(pp))
  P[d,on='record_id',RF_probability:=i.RF_probability]
  fit_audit[[h]]<-data.table(heldout=h,training=sum(tr),validation=sum(te),passed_filter=length(species))
  cat('Completed three fixed-seed random forests for',h,'\n');flush.console()
}
stopifnot(all(is.finite(P$RF_probability)))
modelnames<-c('oral_species_probability','OES_probability','RF_probability')
met<-rbindlist(lapply(unique(P$project_id),function(h)rbindlist(lapply(modelnames,function(model_name){
  d<-P[project_id==h];metrics(d$y,d[[model_name]])[,`:=`(project_id=h,model=model_name,stage=first(d$stage),analysis='main_mpa41')]
}))))
wr(P,'main_mpa41_predictions');wr(met,'main_mpa41_cohort_metrics')
mac<-met[,.(macro_AUROC=mean(AUROC),macro_AUPRC=mean(AUPRC_average_precision),macro_Brier=mean(Brier),cohorts=.N),by=.(analysis,model)]
wr(mac,'main_mpa41_macro_metrics');wr(rbindlist(seedrows),'RF_all_seed_metrics');wr(rbindlist(improws),'RF_training_importance_all_seeds');wr(rbindlist(fit_audit),'RF_outer_fit_audit')
wr(rbindlist(c(list(mac),lapply(analyses[-1],function(a)a$macro))),'all_prespecified_macro_metrics')
cis<-list();deltas<-list();set.seed(20261015)
for(h in unique(P$project_id)){
  d<-P[project_id==h];pos<-which(d$y==1);neg<-which(d$y==0)
  B<-replicate(1000,{ii<-c(sample(pos,length(pos),TRUE),sample(neg,length(neg),TRUE));vapply(modelnames,function(nm)auc(d$y[ii],d[[nm]][ii]),numeric(1))})
  ci<-t(apply(B,1,quantile,c(.025,.975)));cis[[h]]<-data.table(project_id=h,model=modelnames,low=ci[,1],high=ci[,2])
  for(pa in list(c(1,2),c(3,2),c(3,1))){
    q<-quantile(B[pa[1],]-B[pa[2],],c(.025,.975))
    deltas[[paste(h,paste(pa,collapse='_'))]]<-data.table(project_id=h,comparison=paste(modelnames[pa],collapse=' minus '),
      delta_AUROC=auc(d$y,d[[modelnames[pa[1]]]])-auc(d$y,d[[modelnames[pa[2]]]]),low=q[1],high=q[2])
  }
}
wr(rbindlist(cis),'heldout_AUROC_CI');wr(rbindlist(deltas),'paired_AUROC_difference_CI')
saveRDS(analyses,'statistics/analysis_objects.rds',compress='xz')
write_json(list(people=nrow(m),cohorts=5,complete_age_sex=nrow(mc),PRISM_only=nrow(mp),
                protocol_sha256=protocol_hash,RF_author_source_sha256='be651f0f220740adbad1e718a8c461e855a47561da265614c79a1f48a114dea6',
                status='retrospective_v3_validation_complete_not_clinical_risk'),
           'statistics/model_integrity.json',pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),'logs/03_sessionInfo.txt');print(mac)
