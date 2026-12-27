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
