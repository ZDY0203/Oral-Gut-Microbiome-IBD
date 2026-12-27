options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c('@PROJECT@/tools/R_library','@PROJECT@/tools/R_library_r441','@PROJECT@/tools/R_legacy','@PROJECT@/tools/R_cmd3',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(randomForest);library(jsonlite);library(digest)})
setwd('@PROJECT@/analysis/figure8_joint_score_v2_2026-10-16')
z<-readRDS('source_data/joint_inputs.rds');m<-z$meta;X<-z$X_pct
v1<-'@PROJECT@/analysis/oral_IBD_score_2026-10-15'
oldfig<-'@PROJECT@/analysis/figure8_oral_score_v1_2026-10-16'
helpers<-c('auc','average_precision','clip','metrics','weights')
for(e in parse(file.path(v1,'02_validate_score.R')))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%chin%helpers)eval(e)
# Training only: the study's weighted model call.

adapted <- quote(rf_full <- randomForest::randomForest(disease ~ ., data = train_full, ntree = 1000, 
    importance = TRUE, na.action = na.omit, weights = training_case_weights))
writeLines(deparse(adapted,width.cutoff=120),'references/RF_executed_expression.R')
freeze<-list(protocol_sha256=digest(file='PROTOCOL_ZH.md',algo='sha256'),author_sha256='be651f0f220740adbad1e718a8c461e855a47561da265614c79a1f48a114dea6',author_commit='b52b6561c65a404673962b33b1012bd4f67bc7e2',algorithm='author RF expression actual eval',ntree=1000,seeds=20261015:20261017,refit_old_models=FALSE,new_external_validation=FALSE)
write_json(freeze,'models/FROZEN_CONFIGURATION.json',pretty=TRUE,auto_unbox=TRUE)
P<-fread(file.path(oldfig,'source_data/all878_heldout_or_transfer_predictions.tsv'))
P[,`:=`(G_probability=NA_real_,GO_probability=NA_real_)]
P[project_id=='PRJEB42155',role:='reused_transfer']
yr<-as.integer(m$diagnosis=='IBD');stopifnot(all(P$y==yr[match(P$record_id,m$record_id)]))
specs<-list(G=setdiff(colnames(X),z$O),GO=colnames(X))
splits<-list();filters<-list();fits<-list();seeds<-list();imps<-list()
wr<-function(x,name){d<-as.data.table(copy(x));for(n in names(d))if(is.double(d[[n]]))set(d,j=n,value=sprintf('%.17g',d[[n]]));fwrite(d,file.path('statistics',paste0(name,'.tsv')),sep='\t',na='NA')}
for(h in c(sort(unique(m[record_id%chin%z$train_ids]$cohort)),'PRJEB42155')){
 tr<-m$record_id%chin%z$train_ids & m$cohort!=h;te<-m$cohort==h
 stopifnot(!any(m$person_key[tr]%chin%m$person_key[te]),length(unique(yr[tr]))==2,length(unique(yr[te]))==2)
 splits[[h]]<-data.table(heldout=h,record_id=m$record_id,person_key=m$person_key,role=ifelse(tr,'train',ifelse(te,'test','unused')))
 for(nm in names(specs)){
  x<-X[,specs[[nm]],drop=FALSE]
  keep<-colMeans(x[tr,,drop=FALSE]>0)>=.01 & colMeans(x[tr,,drop=FALSE])>=.001 & apply(x[tr,,drop=FALSE],2,sd)>0
  sp<-colnames(x)[keep];stopifnot(length(sp)>=2)
  filters[[paste(h,nm)]]<-data.table(heldout=h,model=nm,species=sp,module=ifelse(sp%chin%z$O,'O','G'))
  train_full<-data.frame(disease=factor(ifelse(yr[tr]==1,'IBD','healthy'),levels=c('healthy','IBD')),asin(sqrt(x[tr,sp,drop=FALSE]/100)),check.names=FALSE)
  test_full<-data.frame(asin(sqrt(x[te,sp,drop=FALSE]/100)),check.names=FALSE)
  safe_names<-setNames(sprintf('taxon_%05d',seq_along(sp)),sp)
  names(train_full)<-c('disease',unname(safe_names));names(test_full)<-unname(safe_names)
  training_case_weights<-weights(yr[tr],m$cohort[tr]);pp<-matrix(NA_real_,sum(te),3)
  for(s in seq_along(20261015:20261017)){
   seed<-(20261015:20261017)[s];set.seed(seed)
   eval(adapted,envir=environment())
   pp[,s]<-predict(rf_full,newdata=test_full,type='prob')[,'IBD']
   saveRDS(list(model=rf_full,species=sp,feature_names=safe_names,train_ids=m$record_id[tr],test_ids=m$record_id[te],seed=seed,protocol=freeze$protocol_sha256),file.path('models',paste0(nm,'_',h,'_',seed,'.rds')),compress='gzip')
   seeds[[paste(h,nm,seed)]]<-data.table(heldout=h,model=nm,seed=seed,record_id=m$record_id[te],prediction=pp[,s])
   im<-importance(rf_full,type=1,scale=FALSE)
   imps[[paste(h,nm,seed)]]<-data.table(heldout=h,model=nm,seed=seed,species=names(safe_names)[match(rownames(im),safe_names)],MeanDecreaseAccuracy=im[,1])
   cat('Finished',h,nm,seed,'p=',length(sp),'\n');flush.console()
  }
  P[match(m$record_id[te],P$record_id),(paste0(nm,'_probability')):=rowMeans(pp)]
  fits[[paste(h,nm)]]<-data.table(heldout=h,model=nm,train=sum(tr),test=sum(te),features=length(sp),oral_features=sum(sp%chin%z$O),mtry=rf_full$mtry)
 }
}
stopifnot(all(is.finite(P$G_probability)),all(is.finite(P$GO_probability)))
mods<-c('OES_probability','oral_species_probability','RF_probability','G_probability','GO_probability')
met<-rbindlist(lapply(unique(P$project_id),function(h)rbindlist(lapply(mods,function(nm){d<-P[project_id==h];metrics(d$y,d[[nm]])[,`:=`(project_id=h,model=nm,prevalence=mean(d$y),role=first(d$role))]}))))
boot<-list();delta<-list();cis<-list();set.seed(20261016)
for(h in unique(P$project_id)){
 d<-P[project_id==h];pos<-which(d$y==1);neg<-which(d$y==0)
 B<-replicate(1000,{ii<-c(sample(pos,length(pos),TRUE),sample(neg,length(neg),TRUE));vapply(mods,function(nm)auc(d$y[ii],d[[nm]][ii]),numeric(1))})
 rownames(B)<-mods;boot[[h]]<-B
 ci<-t(apply(B,1,quantile,c(.025,.975)))
 cis[[h]]<-data.table(project_id=h,model=mods,low=ci[,1],high=ci[,2])
 for(other in mods[-5]){
  v<-B['GO_probability',]-B[other,];q<-quantile(v,c(.025,.975))
  delta[[paste(h,other)]]<-data.table(project_id=h,comparison=paste0('GO minus ',other),delta=auc(d$y,d$GO_probability)-auc(d$y,d[[other]]),low=q[1],high=q[2])
 }
}
trainco<-unique(m[record_id%chin%z$train_ids]$cohort)
macro<-met[project_id%chin%trainco,.(AUROC=mean(AUROC),AUPRC=mean(AUPRC_average_precision),Brier=mean(Brier)),by=model]
macB<-Reduce('+',boot[trainco])/length(trainco)
macro[,`:=`(low=apply(macB,1,quantile,.025)[match(model,mods)],high=apply(macB,1,quantile,.975)[match(model,mods)])]
for(other in mods[-5]){
 v<-macB['GO_probability',]-macB[other,];q<-quantile(v,c(.025,.975))
 delta[[paste('MACRO',other)]]<-data.table(project_id='LOCO_macro',comparison=paste0('GO minus ',other),delta=macro[model=='GO_probability',AUROC]-macro[model==other,AUROC],low=q[1],high=q[2])
}
met<-merge(met,rbindlist(cis),by=c('project_id','model'))
sub<-rbindlist(lapply(c('CD','UC'),function(st)rbindlist(lapply(unique(P$project_id),function(h){d<-P[project_id==h & phenotype%chin%c('Control',st)];if(uniqueN(d$y)<2)return(NULL);rbindlist(lapply(mods,function(nm)metrics(d$y,d[[nm]])[,`:=`(project_id=h,model=nm,subtype=st,N=nrow(d))]))}))))
cal<-rbindlist(lapply(unique(P$project_id),function(h){
 d<-copy(P[project_id==h]);u<-sort(unique(d$GO_probability));br<-unique(quantile(u,seq(0,1,length.out=6)))
 d[,bin:=if(length(br)>1)cut(GO_probability,breaks=br,include.lowest=TRUE,labels=FALSE) else 1L]
 d[,{
  nn<-.N;k<-sum(y);ph<-k/nn;den<-1+1.96^2/nn;ct<-(ph+1.96^2/(2*nn))/den;hw<-1.96*sqrt(ph*(1-ph)/nn+1.96^2/(4*nn^2))/den
  .(n=nn,predicted=mean(GO_probability),observed=ph,lower=ct-hw,upper=ct+hw)
 },by=bin][,project_id:=h]
}))
wr(P,'all_predictions');wr(met,'cohort_metrics');wr(macro,'LOCO_macro_metrics');wr(rbindlist(delta),'paired_deltas');wr(sub,'subtype_metrics');wr(cal,'calibration_bins')
wr(rbindlist(splits),'split_membership');wr(rbindlist(filters),'training_filters');wr(rbindlist(fits),'fit_configuration');wr(rbindlist(seeds),'all_seed_predictions');wr(rbindlist(imps),'training_importance')
saveRDS(list(predictions=P,metrics=met,macro=macro,deltas=rbindlist(delta),calibration=cal,bootstrap=boot),'statistics/analysis_objects.rds')
writeLines(capture.output(sessionInfo()),'logs/03_sessionInfo.txt');print(macro);print(rbindlist(delta)[comparison=='GO minus G_probability'])
