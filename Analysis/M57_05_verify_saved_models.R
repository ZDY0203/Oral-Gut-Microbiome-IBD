options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c(.libPaths(),'@PROJECT@/tools/R_library')))
suppressPackageStartupMessages({library(data.table);library(glmnet);library(randomForest);library(jsonlite);library(digest);library(readxl)})
root<-'@PROJECT@/analysis/oral_IBD_score_HMP_v3_2026-10-15';setwd(root)
v1<-'@PROJECT@/analysis/oral_IBD_score_2026-10-15'
v2<-'@PROJECT@/analysis/oral_IBD_score_metadata_v2_2026-10-15'
z<-readRDS('source_data/mpa41_745_inputs.rds');m<-z$meta;X<-z$X_pct
for(path in c(file.path(v1,'02_validate_score.R'),file.path(v2,'04_validate_mpa41.R'))){
  for(e in parse(path))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&
    is.call(e[[3]])&&identical(e[[3]][[1]],as.name('function')))eval(e,envir=.GlobalEnv)
}
rows<-list();rf_predictions<-list();n<-0L
for(tag in c('main_mpa41','age_sex_complete','PRISM_only')){
  pred<-fread(file.path('statistics',paste0(tag,'_predictions.tsv')))
  exact_parts<-list()
  for(h in unique(pred$project_id)){
    saved<-readRDS(file.path('models',paste0(tag,'_',h,'.rds')))
    d<-pred[project_id==h];idx<-match(d$record_id,m$record_id)
    stopifnot(!anyNA(idx),setequal(d$record_id,saved$validation),!length(intersect(saved$training,saved$validation)))
    tr<-match(saved$training,m$record_id)
    stopifnot(!anyNA(tr),!any(m$cohort[tr]==h),!anyDuplicated(m$person_key[c(idx,tr)]))
    eligible<-colnames(X)[colMeans(X[tr,,drop=FALSE]>0)>=.01 & colMeans(X[tr,,drop=FALSE])>=.001 & apply(X[tr,,drop=FALSE],2,sd)>0]
    stopifnot(setequal(eligible,saved$model$species))
    pp<-list(oral_species_probability=as.numeric(predict_species(saved$model,X[idx,,drop=FALSE],saved$lambda)),
             OES_probability=predict_baseline(saved$baseline,m$oes_recomputed[idx]))
    if(tag=='age_sex_complete'){
      stopifnot(all(m$complete_age_sex[idx]),!is.null(saved$clinical))
      pp$clinical_probability<-predict_clinical(saved$clinical$clinical_only,m[idx],NULL)
      pp$clinical_OES_probability<-predict_clinical(saved$clinical$clinical_OES,m[idx],m$oes_recomputed[idx])
      pp$clinical_species_probability<-as.numeric(predict_augmented(saved$clinical$clinical_species,X[idx,,drop=FALSE],m[idx],saved$clinical$lambda))
    }
    for(nm in names(pp)){
      err<-max(abs(pp[[nm]]-d[[nm]]));stopifnot(err<1e-12)
      n<-n+1L;rows[[n]]<-data.table(analysis=tag,heldout=h,model=nm,max_prediction_error=err)
    }
    if(tag=='main_mpa41'){
      seedp<-matrix(NA_real_,nrow(d),3)
      for(j in seq_along(20261015:20261017)){
        seed<-(20261015:20261017)[j];r<-readRDS(file.path('models',paste0('RF_',h,'_',seed,'.rds')))
        stopifnot(setequal(r$test_ids,d$record_id),setequal(r$train_ids,saved$training),setequal(r$species,eligible),r$model$ntree==1000L)
        stopifnot(identical(attr(r$model$terms,'term.labels'),r$species))
        xx<-data.frame(asin(sqrt(X[idx,r$species,drop=FALSE]/100)),check.names=FALSE)
        seedp[,j]<-predict(r$model,newdata=xx,type='prob')[,'IBD']
        rf_predictions[[paste(h,seed)]]<-data.table(record_id=d$record_id,project_id=h,seed=seed,y=d$y,p=seedp[,j])
      }
      pp$RF_probability<-rowMeans(seedp)
      err<-max(abs(pp$RF_probability-d$RF_probability));stopifnot(err<1e-12)
      n<-n+1L;rows[[n]]<-data.table(analysis=tag,heldout=h,model='RF_probability',max_prediction_error=err)
    }
    exact<-copy(d)
    for(nm in names(pp))set(exact,j=nm,value=sprintf('%.17g',pp[[nm]]))
    exact_parts[[h]]<-exact
  }
  fwrite(rbindlist(exact_parts),file.path('source_data',paste0('full_precision_predictions_',tag,'.tsv')),sep='\t')
}
fwrite(rbindlist(rows),'statistics/saved_model_prediction_QA.tsv',sep='\t')
fwrite(rbindlist(rf_predictions),'statistics/RF_saved_model_seed_predictions.tsv',sep='\t')

# Recalculate every inner filter from that fold's training subjects.
filter_checks<-0L
for(tag in c('main_mpa41','age_sex_complete','PRISM_only')){
  s<-fread(file.path('statistics',paste0(tag,'_split_membership.tsv')))
  ff<-fread(file.path('statistics',paste0(tag,'_inner_filter_species.tsv')))
  for(o in unique(s$outer_heldout))for(i in unique(s[outer_heldout==o & level=='inner',inner_heldout])){
    ids<-s[outer_heldout==o & inner_heldout==i & level=='inner' & role=='training',record_id]
    xx<-X[ids,,drop=FALSE]
    eligible<-colnames(xx)[colMeans(xx>0)>=.01 & colMeans(xx)>=.001 & apply(xx,2,sd)>0]
    for(model_name in unique(ff$model)){
      found<-ff[outer_heldout==o & inner_heldout==i & model==model_name,species]
      stopifnot(setequal(eligible,found));filter_checks<-filter_checks+1L
    }
  }
}

s4<-'@PROJECT@/reference_data/Zhai_2026_CellReportsMedicine/Data_S4_shotgun_taxonomy_and_metadata.xlsx'
ss<-as.data.table(read_excel(s4,sheet='Table_S41'))
fwrite(ss[,.(records=.N),by=study_name],'source_data/sister_DataS4_study_inventory.tsv',sep='\t')
write_json(list(status='PASS',prediction_comparisons=n,maximum_prediction_error=max(rbindlist(rows)$max_prediction_error),
                inner_filter_checks=filter_checks,RF_forests_checked=15,
                RF_predictors_are_training_filtered_species_only=TRUE,
                sister_DataS4_sha256=digest(file=s4,algo='sha256'),
                sister_DataS4_note='Cross-check source, not automatically an independent additional cohort'),
           'statistics/saved_model_QA.json',pretty=TRUE,auto_unbox=TRUE)
inputs<-c('VALIDATION_PROTOCOL_V3_ZH.md','source_data/mpa41_745_inputs.rds',
          'source_data/primary745_manifest.tsv','source_data/primary745_oral_abundance_pct.tsv',
          file.path(v1,'02_validate_score.R'),file.path(v2,'04_validate_mpa41.R'),
          s4)
inputs<-normalizePath(inputs,winslash='/',mustWork=TRUE)
input_hashes <- data.table(path=inputs,sha256=vapply(inputs,function(p)digest(file=p,algo='sha256'),character(1)))
# Keep the historical upstream fingerprint separate from the local training inputs.
input_hashes <- rbind(input_hashes, data.table(path="upstream:Zhai/FIG6A-I.R",sha256="be651f0f220740adbad1e718a8c461e855a47561da265614c79a1f48a114dea6"))
fwrite(input_hashes,
       'source_data/input_sha256.tsv',sep='\t')
print(rbindlist(rows));cat('Inner training-only filter checks:',filter_checks,'\n')
