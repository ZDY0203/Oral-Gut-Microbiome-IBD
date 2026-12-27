options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c('@PROJECT@/tools/R_library',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
setDTthreads(2)
base<-'@PROJECT@';root<-file.path(base,'analysis/oral_reference_pair_audit_v1_2026-10-16')
old<-file.path(base,'analysis/oral_gut_validation_2026-09-30')
prior<-file.path(base,'analysis/cohort_expansion_UC_audit_v1_2026-10-15')
harm<-file.path(base,'analysis/harmonized_IBD_DA_v1_2026-10-15')
out<-function(x,n)fwrite(x,file.path(root,'source_data',n),sep='\t',na='NA')
ref_path<-file.path(base,'analysis/oral_IBD_score_2026-10-15/source_data/frozen_oral_reference_305.tsv')
ref<-fread(ref_path);stopifnot(nrow(ref)==305L,!anyDuplicated(ref$species))
pp<-readRDS(file.path(old,'source_data/analysis_objects.rds'))
meta<-fread(file.path(old,'source_data/paired_subjects.tsv'))
ps<-fread(file.path(old,'source_data/paired_samples.tsv'))
ids<-as.character(pp$primary$subject_id)
stopifnot(length(ids)==61L,!anyDuplicated(ids),all(ids%chin%meta$subject_id))
pm<-meta[match(ids,subject_id)]
stopifnot(all(pm$primary_eligible),all(as.numeric(pm$age)>=18),sum(pm$phenotype=='CD')==41L)
stopifnot(!anyDuplicated(ps$run_accession),all(ps[, .N,by=.(subject_id,body_site)]$N==1L))
ps[,`:=`(file_exists=file.exists(local_bam),fresh_bytes=as.double(file.info(local_bam)$size))]
stopifnot(all(ps$file_exists),all(ps$fresh_bytes==as.double(ps$local_bytes)))
ps[,in_primary61:=subject_id%chin%ids]
out(ps,'paired132_file_and_clinical_audit.tsv');out(pm,'paired61_clinical_manifest.tsv')
legacy<-fread(file.path(old,'source_data/legacy_database_species.tsv'))$species
represented<-ref$species%chin%legacy
O<-G<-matrix(NA_real_,61,305,dimnames=list(ids,ref$species))
for(sp in ref$species[represented]){
 O[,sp]<-if(sp%chin%colnames(pp$O))pp$O[ids,sp]else 0
 G[,sp]<-if(sp%chin%colnames(pp$G))pp$G[ids,sp]else 0
}
hpath<-file.path(harm,'analysis_ready/HMP363_external_oral_author_reanalysis_species_wide.tsv.gz')
h<-fread(hpath);stopifnot(nrow(h)==363L,!anyDuplicated(h$sample_id))
hm<-as.matrix(h[,setdiff(names(h),c('sample_id','source_group')),with=FALSE]);storage.mode(hm)<-'double'
hsums<-rowSums(hm);stopifnot(all(abs(hsums-100)<.02),all(hm>=0))
H<-matrix(NA_real_,363,305,dimnames=list(h$sample_id,ref$species))
for(sp in intersect(ref$species,colnames(hm)))H[,sp]<-hm[,sp]
counts<-rbindlist(lapply(seq_len(305),function(i){
 sp<-ref$species[i]
 rbindlist(lapply(c('HMP363','Singapore_HC20','Singapore_CD41'),function(source){
  v<-if(source=='HMP363')H[,sp]else O[pm$phenotype==if(source=='Singapore_HC20')'healthy_control'else'CD',sp]
  available<-all(is.finite(v))
  data.table(species=sp,source=source,n_records=length(v),represented=available,
   detected_gt0=if(available)sum(v>0)else NA_integer_,detected_gt01pct=if(available)sum(v>.1)else NA_integer_,
   prevalence_gt01pct=if(available)mean(v>.1)else NA_real_,mean_RA_pct=if(available)mean(v)else NA_real_,
   profile_version=if(source=='HMP363')'MetaPhlAn3_author_reanalysis'else'MetaPhlAn2_mpa_v20_m200',
   unit='percent_original_full_profile_denominator',identity_scope='exact_reported_name_not_SGB_equivalence')
 }))
}))
out(counts,'oral_reference305_source_detection_long.tsv')
for(z in list(list(x=O,n='paired61_oral_reference305_pct.tsv.gz'),list(x=G,n='paired61_gut_reference305_pct.tsv.gz'),list(x=H,n='HMP363_oral_reference305_pct.tsv.gz'))){
 fwrite(data.table(record_id=rownames(z$x),as.data.table(z$x)),file.path(root,'source_data',z$n),sep='\t',na='NA',compress='gzip')
}
ledger<-fread(file.path(prior,'source_data/oral_reference305_evidence_ledger.tsv'))
stopifnot(setequal(ledger$exact_name,ref$species))
cov<-dcast(counts,species~source,value.var=c('represented','detected_gt0','detected_gt01pct','prevalence_gt01pct','mean_RA_pct'))
ledger<-merge(ledger,cov,by.x='exact_name',by.y='species',all.x=TRUE,sort=FALSE)
sharing<-rbindlist(lapply(seq_len(305),function(i){
 ok<-represented[i];sp<-ref$species[i]
 data.table(exact_name=sp,legacy_represented=ok,paired_n=61L,
  oral_detected=if(ok)sum(O[,i]>.1)else NA_integer_,gut_detected=if(ok)sum(G[,i]>.1)else NA_integer_,
  shared=if(ok)sum(O[,i]>.1&G[,i]>.1)else NA_integer_)
}))
ledger<-merge(ledger,sharing,by='exact_name',all.x=TRUE,sort=FALSE)
ledger[,oral_any_source_gt0:=rowSums(cbind(detected_gt0_HMP363,detected_gt0_Singapore_HC20,detected_gt0_Singapore_CD41)>0,na.rm=TRUE)>0]
ledger[,oral_any_source_gt01pct:=rowSums(cbind(detected_gt01pct_HMP363,detected_gt01pct_Singapore_HC20,detected_gt01pct_Singapore_CD41)>0,na.rm=TRUE)>0]
functional<-fread(file.path(prior,'source_data/shared_exact_oral_pathway_species_pairs.tsv'))
fc<-functional[,.(shared_reported_function_pairs=.N),by=species]
ledger<-merge(ledger,fc,by.x='exact_name',by.y='species',all.x=TRUE,sort=FALSE)
ledger[,has_shared_functional_representation:=exact_name%chin%fc$species]
ledger[,evidence_tier:=fcase(!represented_HMP363 & !legacy_represented,'not_represented_in_these_sources',
 oral_any_source_gt0,'oral_sample_detection_support_only',
 default='represented_but_not_detected_in_these_oral_samples')]
ledger[,`:=`(disease_feature_reselection=FALSE,strain_transmission_proven=FALSE)]
out(ledger,'oral_reference305_identity_function_disease_ledger.tsv')
select<-counts[source=='HMP363'];setorder(select,-prevalence_gt01pct,-mean_RA_pct,species,na.last=TRUE)
out(head(select,30),'panel_A_label_blind_top30.tsv')
meta_all<-fread(file.path(prior,'statistics/species_REML_meta_full.tsv'))
mm<-meta_all[block=='cross_version_taxid_support'&oral_reference_exact==TRUE]
stopifnot(nrow(mm)==17L,all(mm$qvalue>=.05))
setorder(mm,estimate,exact_name);out(mm,'panel_B_all17_reused_meta.tsv')
for(n in c('primary_case_control_tests.tsv','pair_specificity_permutation_tests.tsv','covariate_adjusted_tests.tsv','primary_group_descriptives.tsv')){
 file.copy(file.path(old,'statistics',n),file.path(root,'statistics',paste0('reused_',n)),overwrite=FALSE)
}
for(n in c('individual_metrics_primary61.tsv','correct_vs_mismatched_pairs.tsv')){
 file.copy(file.path(old,'source_data',n),file.path(root,'source_data',paste0('reused_',n)),overwrite=FALSE)
}
resources<-counts[,.(species=uniqueN(species),represented=sum(represented),detected_any=sum(detected_gt0>0,na.rm=TRUE),
 detected_above01pct=sum(detected_gt01pct>0,na.rm=TRUE)),by=source]
out(resources,'oral_resource_coverage_summary.tsv')
paths<-c(ref_path,hpath,file.path(old,'source_data/analysis_objects.rds'),file.path(old,'source_data/paired_subjects.tsv'),
 file.path(old,'statistics/primary_case_control_tests.tsv'),file.path(old,'statistics/pair_specificity_permutation_tests.tsv'),
 file.path(prior,'statistics/species_REML_meta_full.tsv'),file.path(prior,'source_data/oral_reference305_evidence_ledger.tsv'))
out(data.table(path=paths,sha256=vapply(paths,function(p)digest(file=p,algo='sha256'),'')),'READONLY_INPUT_SHA256.tsv')
summary<-list(status='identity_and_pairing_audit_completed_no_disease_refit',reference_species=305L,
 HMP_oral_records=363L,HMP_independent_people_unresolved=TRUE,registered_pairs=66L,primary_pairs=61L,
 primary_HC=20L,primary_CD=41L,minimum_primary_age=min(as.numeric(pm$age)),maximum_primary_age=max(as.numeric(pm$age)),
 raw_marker_bam_files_checked=nrow(ps),fresh_md5_not_repeated=TRUE,source_coverage=resources,
 detected_in_any_oral_source_gt0=sum(ledger$oral_any_source_gt0),
 detected_in_any_oral_source_gt01pct=sum(ledger$oral_any_source_gt01pct),
 shared_function_represented_species=nrow(fc),specific_function_tested_species=sum(ledger$tested_function_pairs>0,na.rm=TRUE),
 oral_meta_tested=17L,oral_meta_FDR_significant=0L,new_formal_cohorts=0L,
 original_paired_tests_reused_not_rerun=TRUE,independent_validation_not_claimed=TRUE,
 limitations=c('Species-level co-detection is not a strain identity or transmission measurement',
 'Collection year does not establish same-day pairing','Singapore marker BAM cannot provide whole-metagenome HUMAnN',
 'HMP sample records include multiple oral niches and unresolved repeated people; no 363-person claim',
 'Exact report names do not establish version-independent biological identity'))
write_json(summary,file.path(root,'statistics/IDENTITY_PAIR_SUMMARY.json'),pretty=TRUE,auto_unbox=TRUE)
saveRDS(list(H=H,O=O,G=G,pm=pm,counts=counts,ledger=ledger,meta=mm),file.path(root,'source_data/audit_objects.rds'))
print(resources);print(summary[c('primary_pairs','minimum_primary_age','oral_meta_tested','oral_meta_FDR_significant')])
capture.output(sessionInfo(),file=file.path(root,'statistics/audit_sessionInfo.txt'))
