options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c(.libPaths(),'@PROJECT@/tools/R_library')))
suppressPackageStartupMessages({library(data.table);library(digest);library(jsonlite)})
root<-'@PROJECT@/analysis/oral_IBD_score_external_Mills_v4_2026-10-15';setwd(root)
audit<-'@PROJECT@/analysis/cohort_extension_audit_2026-10-15'
bulk<-'@PROJECT@/analysis_ready/GMrepo_bulk_2026-09-14'
training_path<-'@PROJECT@/analysis/oral_IBD_score_HMP_v3_2026-10-15/source_data/mpa41_745_inputs.rds'
train<-readRDS(training_path)
a<-fread(file.path(audit,'Mills_adult_representatives.tsv'),na.strings=c('','NA'))
stopifnot(nrow(a)==133L,!anyDuplicated(a$person_key),all(grepl('^USA:',a$country_author)))
a[,analysis_id:=paste0(project_id,'_',sample_id)]
original<-fread(file.path(bulk,'GMrepo_Figure5_sample_scores.tsv'))[project_id=='PRJEB42155' & threshold==1]
ii<-match(a$analysis_id,original$sample_id);stopifnot(!anyNA(ii))
m<-copy(original[ii]);stopifnot(all(m$phenotype==a$phenotype),all(m$tool_used=='metaphlan ver4.1'),all(m$results_version=='4.1.0'))
m[,`:=`(record_id=paste(source,sample_id,sep='::'),subject_id=a$subject_id,person_key=a$person_key,
          age=as.numeric(a$numeric_age),gender=a$gender,age_evidence=a$age_evidence,
          identity_evidence='exact_author_sample_alias_host_subject_id_with_ENA_resolution_for_duplicate_aliases',
          author_sample=a$author_sample,gm_run=a$run_id,biosample=a$biosample,cohort=project_id,
          profile_version='MetaPhlAn4.1',diagnosis_verified=TRUE,
          complete_age_sex=is.finite(as.numeric(a$numeric_age)) & a$gender%chin%c('female','male'))]
gl<-fread(file.path(bulk,'GMrepo_Figure5_oral_species_abundance.tsv.gz'))[project_id=='PRJEB42155']
stopifnot(!anyDuplicated(gl[,.(sample_id,species)]))
w<-dcast(gl,sample_id~species,value.var='relative_abundance')
X<-as.matrix(w[,-1]);rownames(X)<-w$sample_id
stopifnot(all(train$mapped_species%chin%colnames(X)))
X<-X[m$sample_id,train$mapped_species,drop=FALSE];rownames(X)<-m$record_id
stopifnot(all(is.finite(X)),min(X)>=0,max(X)<=100,!anyDuplicated(m$person_key),
          sum(m$phenotype=='Control')==15L,sum(m$phenotype=='CD')==83L,sum(m$phenotype=='UC')==35L,
          !length(intersect(m$person_key,train$meta$person_key)))
m[,oes_recomputed:=rowSums(X)]
stopifnot(max(abs(m$oes_recomputed-m$oes))<1e-7)
saveRDS(list(training=train,external_meta=m,external_X_pct=X),'source_data/frozen_transfer_inputs.rds',compress='xz')
fwrite(m,'source_data/Mills133_manifest.tsv',sep='\t',na='NA')
fwrite(data.table(record_id=rownames(X),X,check.names=FALSE),'source_data/Mills133_abundance_pct.tsv',sep='\t')
paths<-c(training_path,file.path(audit,'Mills_adult_representatives.tsv'),file.path(audit,'Mills197_sample_linkage_audit.tsv'),
         file.path(audit,'raw_metadata/Mills_Combined_Metadata_Allomics_MP_V1.txt'),
         file.path(bulk,'GMrepo_Figure5_oral_species_abundance.tsv.gz'),'VALIDATION_PROTOCOL_V4_ZH.md')
paths<-normalizePath(paths,winslash='/',mustWork=TRUE)
fwrite(data.table(path=paths,sha256=vapply(paths,function(p)digest(file=p,algo='sha256'),character(1))),
       'source_data/input_sha256.tsv',sep='\t')
write_json(list(training_people=745,training_projects=5,external_people=133,HC=15,CD=83,UC=35,
                numeric_age_known=sum(is.finite(m$age)),complete_age_sex=sum(m$complete_age_sex),
                complete_age_sex_HC=sum(m$complete_age_sex & m$phenotype=='Control'),
                mapped_species=ncol(X),phase='inputs_frozen_before_external_predictions'),
           'source_data/input_summary.json',pretty=TRUE,auto_unbox=TRUE)
print(m[,.(people=.N,numeric_age=sum(is.finite(age)),complete_age_sex=sum(complete_age_sex)),by=phenotype])
