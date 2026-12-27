options(stringsAsFactors=FALSE)
.libPaths(unique(c(.libPaths(),'@PROJECT@/tools/R_library')))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
root<-'@PROJECT@'
out<-file.path(root,'analysis/oral_IBD_score_HMP_v3_2026-10-15')
for(dir in c('source_data','statistics','models','logs','tmp','figures'))dir.create(file.path(out,dir),recursive=TRUE,showWarnings=FALSE)
setwd(out)
g<-fread(file.path(root,'analysis/oral_IBD_score_metadata_v2_2026-10-15/source_data/HMP_GMrepo_run_metadata.tsv'))
e<-fread(file.path(root,'analysis/figure6_evidence_chain_2026-09-30/references/PRJNA398089_ENA_aliases.tsv'))
c<-fread(file.path(root,'analysis_ready/cMD3_Figure5_IBD/cMD3_IBD_metadata.tsv'))[study_name=='HMP_2019_ibdmdb']
stopifnot(nrow(g)==1324L,all(g$tool_used=='metaphlan ver4.1'),all(g$results_version=='4.1.0'),!anyDuplicated(g$run_id))
e<-e[library_strategy=='WGS' & grepl('_MGX$',experiment_alias)]
e[,library_stem:=sub('_MGX$','',experiment_alias)]
e<-unique(e[,.(run_id=run_accession,biosample=sample_accession,sample_alias,experiment_alias,library_stem)],by='run_id')
c[,library_stem:=sub('_P$','',sample_id)]
c[,curated_phenotype:=ifelse(tolower(study_condition)=='control','Control',ifelse(disease_subtype%chin%c('CD','UC'),disease_subtype,NA_character_))]
cm<-c[,.(cm_candidates=.N,cm_subjects=uniqueN(subject_id),cm_diagnoses=uniqueN(curated_phenotype),
          subject_id=first(subject_id),curated_phenotype=first(curated_phenotype),curated_sample_id=paste(sort(unique(sample_id)),collapse=';'),
          age=suppressWarnings(median(as.numeric(age),na.rm=TRUE)),age_category=first(age_category),gender=first(gender),
          days=suppressWarnings(min(as.numeric(days_from_first_collection),na.rm=TRUE)),
          visit=suppressWarnings(min(as.numeric(visit_number),na.rm=TRUE))),by=library_stem]
cm[!is.finite(age),age:=NA_real_];cm[!is.finite(days),days:=NA_real_];cm[!is.finite(visit),visit:=NA_real_]
eg<-merge(e,cm,by='library_stem',all.x=TRUE)
q<-merge(g,eg,by='run_id',all.x=TRUE)
q[,gm_phenotype:=ifelse(grepl('health|control',phenotype,ignore.case=TRUE),'Control',ifelse(grepl('ulcerative',phenotype,ignore.case=TRUE),'UC',ifelse(grepl('crohn',phenotype,ignore.case=TRUE),'CD',NA_character_)))]
q[,exclusion_reason:='']
q[is.na(subject_id),exclusion_reason:='no_exact_public_library_to_curated_metadata_link']
q[exclusion_reason=='' & (cm_subjects!=1 | cm_diagnoses!=1),exclusion_reason:='ambiguous_curated_library_mapping']
q[,person_prefix_check:=mapply(function(a,b)!is.na(a)&&!is.na(b)&&startsWith(a,b),sample_alias,subject_id)]
q[exclusion_reason=='' & !person_prefix_check,exclusion_reason:='ENA_person_prefix_mismatch']
q[exclusion_reason=='' & (is.na(curated_phenotype)|is.na(gm_phenotype)|curated_phenotype!=gm_phenotype),exclusion_reason:='diagnosis_mismatch']
q[exclusion_reason=='' & is.finite(age)&age<18,exclusion_reason:='numeric_age_under18']
q[exclusion_reason=='' & !is.finite(age)&!age_category%chin%c('adult','senior'),exclusion_reason:='adult_eligibility_unverified']
q[,person_key:=paste0('PRJNA398089::',subject_id)]
conf<-q[exclusion_reason=='',.(n=uniqueN(curated_phenotype)),by=person_key][n>1]
q[person_key%chin%conf$person_key,exclusion_reason:='within_person_diagnosis_conflict']
q[,`:=`(sample_order=paste(sample_id,run_id,sep='::'),days_order=ifelse(is.finite(days),days,Inf),visit_order=ifelse(is.finite(visit),visit,Inf))]
setorder(q,person_key,days_order,visit_order,sample_order)
q[,representative:=FALSE]
q[exclusion_reason=='',representative:=seq_len(.N)==1L,by=person_key]
q[exclusion_reason=='' & !representative,exclusion_reason:='additional_specimen_same_person']
fwrite(q,'source_data/HMP1324_run_to_person_audit.tsv',sep='\t',na='NA')
p<-q[exclusion_reason=='']
fwrite(p,'source_data/HMP_representatives_before_profile_extraction.tsv',sep='\t',na='NA')
summary<-list(profile_runs=nrow(q),matching_runs=sum(!is.na(q$subject_id)),
              people=nrow(p),HC=sum(p$curated_phenotype=='Control'),CD=sum(p$curated_phenotype=='CD'),UC=sum(p$curated_phenotype=='UC'),
              excluded=q[,.N,by=exclusion_reason],status='identity_audit_only_profiles_not_yet_extracted')
write_json(summary,'source_data/HMP_link_summary.json',pretty=TRUE,auto_unbox=TRUE)
print(summary)
