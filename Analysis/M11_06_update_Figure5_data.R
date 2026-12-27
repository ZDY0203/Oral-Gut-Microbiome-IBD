options(stringsAsFactors=FALSE)
B<-'@PROJECT@';ROOT<-file.path(B,'analysis/final_figures1_5_2026-10-16');R0<-file.path(B,'analysis/figure_release_v1_2026-10-16')
.libPaths(c(file.path(B,'tools/R_library'),file.path(B,'tools/R_library_r441'),'@PROJECT@/tools/R_legacy',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(metafor);library(Maaslin2);library(coin);library(lmerTest);library(jsonlite)})
setDTthreads(4);set.seed(20261016)
objs<-readRDS(file.path(R0,'analysis_ready/formal_species_objects.rds'));lists<-readRDS(file.path(R0,'analysis_ready/frozen_original_threshold_lists.rds'))
NL<-file.path(B,'analysis/cohort_expansion_UC_audit_v1_2026-10-15/source_data')
m<-fread(file.path(NL,'NLD1490_population_support_manifest.tsv'));nn<-fread(file.path(NL,'NLD_species_common_source_proportions.tsv.gz'))
mat<-as.matrix(nn[,-1]);rownames(mat)<-nn$species;mat<-mat[,m$person_key,drop=FALSE]*100
stopifnot(identical(colnames(mat),m$person_key),all(is.finite(mat)),all(mat>=0))
m[,`:=`(cohort_label_v3='Vila/LifeLines',analysis_species_version_v3='MetaPhlAn3_common_source_percent')]
objs[['NLD_Vila_LifeLines_comparison']]<-list(metadata=m,raw=mat,features=data.table(exact_name=rownames(mat)),source_path=file.path(NL,'NLD_species_common_source_proportions.tsv.gz'))
scores<-fread(file.path(R0,'source_data/formal1149_OES_all_thresholds.tsv.gz'))
nl_scores<-rbindlist(lapply(names(lists),function(th){
 ii<-rownames(mat)%chin%lists[[th]]
 data.table(person_key=m$person_key,project=m$project,stage=m$stage,country=m$country,cohort=m$cohort_label_v3,group=m$primary_group_v3,subtype=m$subtype_v3,age=m$age,sex=m$sex,version=m$analysis_species_version_v3,threshold=as.integer(th),reference_species=length(lists[[th]]),export_matched_names=sum(ii),oes_pct=colSums(mat[ii,,drop=FALSE]))
}))
scores<-rbindlist(list(scores,nl_scores),fill=TRUE)
scores[,role:=fifelse(grepl('^NLD_',project),'population_comparator_support','formal_case_control')]
stopifnot(scores[threshold==1,.N]==2639L,scores[threshold==1,uniqueN(person_key)]==2639L)
fwrite(scores,file.path(ROOT,'source_data/Figure5_final_scores.tsv.gz'),sep='\t',na='NA')

# Reuse validated nine-cohort models; only the newly added comparison is fit.
eff<-fread(file.path(R0,'statistics/Figure5CDE_formal_cohort_effects.tsv'))
members<-fread(file.path(R0,'source_data/Figure5CDE_model_members.tsv'))
fit_author<-getFromNamespace('fit.data','Maaslin2')
for(cmp in c('IBD','CD','UC')){
 z<-copy(nl_scores[threshold==1]);z[,comparison_group:=if(cmp=='IBD')group else fifelse(subtype=='HC','HC',fifelse(subtype==cmp,cmp,NA_character_))]
 z<-z[!is.na(comparison_group)];z[,comparison_group:=factor(comparison_group,levels=c('HC',cmp))];z[,sex_model:=factor(sex)]
 z<-z[!is.na(sex_model)];d<-as.data.frame(z[,.(comparison_group,sex_model)]);rownames(d)<-z$person_key
 y<-log10(z$oes_pct+1e-4);f<-fit_author(features=data.frame(log10_OES=y,row.names=z$person_key),metadata=d,model='LM',correction='BH',save_models=FALSE,cores=1)
 a<-as.data.table(f$results)[metadata=='comparison_group'&value==cmp];stopifnot(nrow(a)==1)
 X<-model.matrix(~comparison_group+sex_model,d);bread<-solve(crossprod(X));beta<-bread%*%crossprod(X,y);res<-y-as.numeric(X%*%beta);h<-rowSums((X%*%bread)*X);j<-2L;df<-nrow(X)-ncol(X)
 se3<-sqrt(sum((res/(1-h))^2*as.numeric(X%*%bread[,j])^2))
 add<-data.table(project=z$project[1],cohort='Vila/LifeLines',stage='Stage 3',country='NLD',version=z$version[1],comparison=cmp,N=nrow(z),HC=sum(z$comparison_group=='HC'),case_n=sum(z$comparison_group==cmp),estimate=a$coef,stderr=a$stderr,pvalue=a$pval,ci_low=a$coef-qt(.975,df)*a$stderr,ci_high=a$coef+qt(.975,df)*a$stderr,HC3_stderr=se3,HC3_pvalue=2*pt(-abs(a$coef/se3),df),covariates='sex_model',pseudocount_pct=1e-4,df=df)
 eff<-rbindlist(list(eff,add),fill=TRUE)
 members<-rbindlist(list(members,z[,.(project,comparison=cmp,person_key,comparison_group,age,sex,oes_pct)]),fill=TRUE)
}
eff[,qvalue:=p.adjust(pvalue,'BH')];eff[,HC3_qvalue:=p.adjust(HC3_pvalue,'BH')]
fwrite(eff,file.path(ROOT,'statistics/Figure5_final_cohort_effects.tsv'),sep='\t',na='NA')
fwrite(members,file.path(ROOT,'source_data/Figure5_final_model_members.tsv'),sep='\t',na='NA')
pool<-function(a,cmp,scope){
 sc<-1/median(a$stderr);y<-a$estimate*sc;se<-a$stderr*sc
 loss<-function(tau){v<-se^2+tau;w<-1/v;mu<-sum(w*y)/sum(w);.5*(sum(log(v))+log(sum(w))+sum(w*(y-mu)^2))}
 up<-max(var(y),max(se^2),1)*25;gr<-c(0,exp(seq(log(1e-12),log(up),length.out=1500)));ll<-vapply(gr,loss,0.0)
 ix<-which(ll[2:(length(ll)-1)]<=ll[1:(length(ll)-2)]&ll[2:(length(ll)-1)]<=ll[3:length(ll)])+1L
 cand<-c(0,up);for(j in ix)cand<-c(cand,optimize(loss,c(gr[j-1],gr[j+1]),tol=1e-12)$minimum)
 tau<-cand[which.min(vapply(cand,loss,0.0))];f<-rma.uni(yi=y,sei=se,tau2=tau,method='REML',test='knha')
 data.table(comparison=cmp,scope=scope,k=nrow(a),N=sum(a$N),HC=sum(a$HC),case_n=sum(a$case_n),estimate=as.numeric(f$b)/sc,stderr=f$se/sc,ci_low=f$ci.lb/sc,ci_high=f$ci.ub/sc,pvalue=f$pval,I2=f$I2,tau2=tau/sc^2)
}
meta<-rbindlist(lapply(c('IBD','CD','UC'),function(cmp)pool(eff[comparison==cmp],cmp,'10_comparison_blocks_with_NLD_population_support')))
meta[,qvalue:=p.adjust(pvalue,'BH')]
formalmeta<-fread(file.path(R0,'statistics/Figure5E_REML_support.tsv'));formalmeta[,scope:='9_formal_blocks_sensitivity_reused']
fwrite(rbindlist(list(meta,formalmeta),fill=TRUE),file.path(ROOT,'statistics/Figure5_final_meta_and_formal_sensitivity.tsv'),sep='\t',na='NA')
for(n in c('prepare_blocked_data','blocked_wilcox_p','analyze_pathways_blocked'))source(file.path(R0,'references',paste0('executed_',n,'.R')))
bd<-scores[,.(pathway=as.character(threshold),sample=person_key,project,disease=group,abund=oes_pct/100)]
bt<-analyze_pathways_blocked(bd,'disease','HC','IBD','project')
bt[,`:=`(pvalue_author=pval,pval=(round(pval*10000)+1)/10001)];bt[,fdr:=p.adjust(pval,'BH')]
fwrite(bt,file.path(ROOT,'statistics/Figure5B_final_blocked_tests.tsv'),sep='\t')

# Keep the historical common-represented-name screen and display rule.
# Counts of matched names are evidence coverage, not proof of identical SGBs.
common<-Reduce(intersect,c(list(lists[['1']]),lapply(objs,function(o)o$features$exact_name)))
long<-rbindlist(lapply(names(objs),function(pr){
 o<-objs[[pr]];mm<-o$metadata;ii<-match(common,o$features$exact_name);stopifnot(!anyNA(ii),!anyDuplicated(o$features$exact_name[ii]))
 z<-data.table(person_key=rep(mm$person_key,each=length(common)),species=rep(common,nrow(mm)),relative_abundance=as.numeric(o$raw[ii,,drop=FALSE]))
 merge(z,mm[,.(person_key,cohort=project,stage,phenotype=fifelse(subtype_v3=='HC','Control',subtype_v3),age,sex)],by='person_key',sort=FALSE)
}))
long[,transformed_abundance:=asin(sqrt(pmin(pmax(relative_abundance/100,0),1)))]
qc<-long[,.(stool_prevalence_pct=100*mean(relative_abundance>0),overall_mean_ra_pct=mean(relative_abundance)),by=species]
qc[,tested:=stool_prevalence_pct>=1 & overall_mean_ra_pct>=.001]
taxa<-qc[tested==TRUE,species];results<-list();elig<-list();fitmembers<-list()
for(st in paste0('Stage ',1:3))for(cmp in c('CD','UC')){
 key<-paste0(sub('Stage ','S',st),'-',cmp)
 cc<-unique(long[stage==st&phenotype%chin%c('Control',cmp),.(person_key,cohort,phenotype)])[,.N,by=.(cohort,phenotype)]
 cw<-dcast(cc,cohort~phenotype,value.var='N',fill=0)
 if(!'Control'%in%names(cw))cw[,Control:=0L];if(!cmp%in%names(cw))cw[,(cmp):=0L]
 cw[,`:=`(stage=st,subtype=cmp,eligible=Control>=5 & get(cmp)>=5,n_control=Control,n_case=get(cmp))]
 elig[[key]]<-cw[,.(stage,subtype,cohort,n_control,n_case,eligible)]
 if(!any(cw$eligible))next
 zz<-long[stage==st&cohort%chin%cw[eligible==TRUE,cohort]&phenotype%chin%c('Control',cmp)&species%chin%taxa]
 zz[,case:=factor(fifelse(phenotype=='Control','Control','Case'),levels=c('Control','Case'))]
 zz[,sex_model:=factor(sex,levels=c('female','male'))]
 unique_m<-unique(zz[,.(person_key,case,age,sex_model)])
 cover<-unique_m[,.(age_ok=mean(is.finite(age)),sex_ok=mean(!is.na(sex_model))),by=case]
 cov<-character();if(all(cover$age_ok>=.8)&&uniqueN(na.omit(unique_m$age))>1)cov<-c(cov,'age')
 if(all(cover$sex_ok>=.8)&&uniqueN(na.omit(unique_m$sex_model))>1)cov<-c(cov,'sex_model')
 if(length(cov))zz<-zz[complete.cases(zz[,..cov])]
 fitmembers[[key]]<-unique(zz[,.(contrast_key=key,person_key,cohort,phenotype,age,sex)])
 for(sp in taxa){
  z<-droplevels(as.data.frame(zz[species==sp]));s<-sd(z$transformed_abundance)
  if(!is.finite(s)||s<=0)next
  z$z_abundance<-as.numeric(scale(z$transformed_abundance));k<-length(unique(z$cohort))
  form<-paste('z_abundance ~',paste(c('case',cov,if(k>=2)'(1|cohort)'),collapse=' + '))
  fit<-tryCatch(if(k>=2)suppressMessages(lmerTest::lmer(as.formula(form),data=z,REML=FALSE,control=lme4::lmerControl(optimizer='bobyqa',check.conv.singular='ignore')))else lm(as.formula(form),data=z),error=function(e)NULL)
  if(is.null(fit)){results[[length(results)+1L]]<-data.table(species=sp,stage=st,subtype=cmp,contrast_key=key,beta_sd=NA_real_,se=NA_real_,p_raw=NA_real_,n=nrow(z),n_control=sum(z$case=='Control'),n_case=sum(z$case=='Case'),n_cohorts=k,model=form,status='fit_failed');next}
  cf<-summary(fit)$coefficients;pc<-grep('Pr\\(',colnames(cf),value=TRUE)[1]
  results[[length(results)+1L]]<-data.table(species=sp,stage=st,subtype=cmp,contrast_key=key,beta_sd=cf['caseCase','Estimate'],se=cf['caseCase','Std. Error'],p_raw=cf['caseCase',pc],n=nrow(z),n_control=sum(z$case=='Control'),n_case=sum(z$case=='Case'),n_cohorts=k,model=form,status=if(k>=2&&lme4::isSingular(fit))'estimable_singular'else'ok')
 }
}
spres<-rbindlist(results,fill=TRUE);spres[,fdr:=p.adjust(p_raw,'BH',n=length(taxa)),by=contrast_key]
fwrite(spres,file.path(ROOT,'statistics/Figure5F_final_all_species_effects.tsv'),sep='\t',na='NA')
fwrite(qc,file.path(ROOT,'source_data/Figure5F_final_species_qc.tsv'),sep='\t')
fwrite(rbindlist(elig),file.path(ROOT,'source_data/Figure5F_final_cohort_eligibility.tsv'),sep='\t')
fwrite(rbindlist(fitmembers),file.path(ROOT,'source_data/Figure5F_final_model_members.tsv'),sep='\t',na='NA')
fwrite(long,file.path(ROOT,'source_data/Figure5F_final_species_abundance.tsv.gz'),sep='\t',na='NA')
saveRDS(list(scores=scores,effects=eff,meta=meta,blocked=bt,species_long=long,species_qc=qc,species_effects=spres,eligibility=rbindlist(elig)),file.path(ROOT,'inputs/Figure5_final_data.rds'))
write_json(list(status='completed',profiles=2639,formal=1149,NLD_population_support=1490,comparison_blocks=10,common_oral_names=length(common),species_tested=length(taxa),meta=meta,stage1_UC='not_available_not_imputed',F_scope='stage-specific pooled AST LMM, available age/sex, cohort random intercept; same historical filter and top14 display ranking; not independent validation'),file.path(ROOT,'statistics/FIGURE5_DATA_COMPLETE.json'),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(ROOT,'logs/Figure5_data_sessionInfo.txt'))
