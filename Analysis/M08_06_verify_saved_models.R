options(stringsAsFactors=FALSE)
.libPaths(unique(c('@PROJECT@/tools/R_library','@PROJECT@/tools/R_library_r441','@PROJECT@/tools/R_legacy','@PROJECT@/tools/R_cmd3',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(randomForest);library(jsonlite);library(digest)})
setwd('@PROJECT@/analysis/figure8_joint_score_v2_2026-10-16')
z<-readRDS('source_data/joint_inputs.rds');seedp<-fread('statistics/all_seed_predictions.tsv');cfg<-fromJSON('models/FROZEN_CONFIGURATION.json')
stopifnot(identical(cfg$protocol_sha256,digest(file='PROTOCOL_ZH.md',algo='sha256')))
checks<-list()
for(f in list.files('models',pattern='^(G|GO)_.*rds$',full.names=TRUE)){
 a<-readRDS(f);xx<-as.data.frame(asin(sqrt(z$X_pct[a$test_ids,a$species,drop=FALSE]/100)),check.names=FALSE)
 names(xx)<-unname(a$feature_names)
 pred<-predict(a$model,newdata=xx,type='prob')[,'IBD']
 nm<-strsplit(basename(f),'_',fixed=TRUE)[[1]][1];h<-unique(z$meta[record_id%chin%a$test_ids]$project_id)
 expected<-seedp[model==nm & heldout==h & seed==a$seed];err<-max(abs(pred-expected$prediction[match(a$test_ids,expected$record_id)]))
 stopifnot(err<1e-12,!length(intersect(a$test_ids,a$train_ids)),identical(a$protocol,cfg$protocol_sha256))
 checks[[f]]<-data.table(file=f,prediction_error=err,n_test=length(pred),mtry=a$model$mtry,ntree=a$model$ntree)
}
stopifnot(length(checks)==36)
fwrite(rbindlist(checks),'statistics/SAVED_MODEL_QA.tsv',sep='\t')
cat('All 36 saved models independently reloaded and predicted correctly.\n')
