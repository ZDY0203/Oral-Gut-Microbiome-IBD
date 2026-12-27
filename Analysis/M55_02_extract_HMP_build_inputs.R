options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c(.libPaths(),'@PROJECT@/tools/R_library')))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
root<-'@PROJECT@';out<-file.path(root,'analysis/oral_IBD_score_HMP_v3_2026-10-15');setwd(out)
bulk<-file.path(root,'analysis_ready/GMrepo_bulk_2026-09-14')
old<-readRDS(file.path(root,'analysis/oral_IBD_score_metadata_v2_2026-10-15/source_data/mpa41_audited_inputs.rds'))
p<-fread('source_data/HMP_representatives_before_profile_extraction.tsv');stopifnot(nrow(p)==55L,!anyDuplicated(p$person_key))
tax<-fread(file.path(bulk,'superkingdom2descendents.txt.gz'))[node_rank=='species' & ncbi_taxon_id>0]
tax[,species:=paste0('s__',gsub(' ','_',trimws(scientific_name),fixed=TRUE))]
tax<-unique(tax[species%chin%old$mapped_species,.(ncbi_taxon_id,species)],by='ncbi_taxon_id')
stopifnot(uniqueN(tax$species)==172L)
con<-gzfile(file.path(bulk,'species_abundance.txt.gz'),'rt');header<-readLines(con,n=1,warn=FALSE)
columns<-gsub('^"|"$','',strsplit(header,'\t',fixed=TRUE)[[1]])
stopifnot(identical(columns,c('id','loaded_uid','ncbi_taxon_id','taxon_rank_level','relative_abundance','accession_id')))
pieces<-list();j<-0L
repeat{
  lines<-readLines(con,n=250000L,warn=FALSE);if(!length(lines))break;j<-j+1L
  a<-fread(text=paste(lines,collapse='\n'),header=FALSE,col.names=columns,showProgress=FALSE)
  a<-a[accession_id%chin%p$run_id & taxon_rank_level=='species' & ncbi_taxon_id%in%tax$ncbi_taxon_id]
  if(nrow(a))pieces[[length(pieces)+1L]]<-a[,.(accession_id,ncbi_taxon_id,relative_abundance)]
  if(j%%5L==0L){cat('HMP extraction streamed',j*250000L,'rows\n');flush.console()}
}
close(con)
a<-merge(rbindlist(pieces),tax,by='ncbi_taxon_id');a<-a[,.(relative_abundance=sum(relative_abundance)),by=.(accession_id,species)]
g<-CJ(accession_id=p$run_id,species=old$mapped_species);a<-merge(g,a,by=c('accession_id','species'),all.x=TRUE)
a[is.na(relative_abundance),relative_abundance:=0]
fwrite(a,'source_data/HMP55_oral_species172.tsv.gz',sep='\t',compress='gzip')
w<-dcast(a,accession_id~species,value.var='relative_abundance');H<-as.matrix(w[,-1]);rownames(H)<-w$accession_id
H<-H[p$run_id,old$mapped_species,drop=FALSE]
hm<-data.table(project_id='PRJNA398089',sample_id=paste0('PRJNA398089_',p$sample_id),
              study_name='GMrepo_PRJNA398089',phenotype=p$curated_phenotype,country='USA',stage='Stage 3',body_site='stool',
              subject_id=p$subject_id,age=p$age,gender=p$gender,source='GMrepo MetaPhlAn4.1',
              person_key=p$person_key,profile_version='MetaPhlAn4.1',cohort='PRJNA398089',
              tool_used=p$tool_used,results_version=p$results_version,author_cohort=NA_character_,
              public_sample_alias=p$sample_alias,identity_evidence='ENA_exact_MGX_library_curated_subject_and_person_prefix_check',
              diagnosis_verified=TRUE,age_evidence=ifelse(is.finite(p$age),'exact_linked_curated_numeric_age','exact_linked_curated_adult_category'),
              representative_rule='earliest_known_adult_collection_day_then_visit_then_sample_id',
              gm_run=p$run_id,curated_sample_id=p$curated_sample_id)
hm[,`:=`(record_id=paste(source,sample_id,sep='::'),diagnosis=ifelse(phenotype=='Control','Control','IBD'),
          oes_recomputed=rowSums(H),complete_age_sex=is.finite(age)&gender%chin%c('female','male'))]
rownames(H)<-hm$record_id
mm<-rbindlist(list(old$meta,hm),fill=TRUE)
xx<-rbind(old$X_pct,H)
stopifnot(nrow(mm)==745L,nrow(xx)==745L,ncol(xx)==172L,!anyDuplicated(mm$person_key),!anyDuplicated(mm$record_id),
          identical(mm$record_id,rownames(xx)),all(is.finite(xx)),all(mm$tool_used=='metaphlan ver4.1'))
counts<-mm[,.(people=.N,HC=sum(phenotype=='Control'),CD=sum(phenotype=='CD'),UC=sum(phenotype=='UC'),complete_age_sex=sum(complete_age_sex)),by=.(project_id,country,stage)]
fwrite(mm,'source_data/primary745_manifest.tsv',sep='\t',na='NA');fwrite(data.table(record_id=rownames(xx),xx,check.names=FALSE),'source_data/primary745_oral_abundance_pct.tsv',sep='\t',na='NA')
fwrite(counts,'source_data/primary745_cohort_counts.tsv',sep='\t')
saveRDS(list(meta=mm,X_pct=xx,mapped_species=old$mapped_species,reference=old$reference),
        'source_data/mpa41_745_inputs.rds',compress='xz')
write_json(list(people=nrow(mm),HC=sum(mm$phenotype=='Control'),CD=sum(mm$phenotype=='CD'),UC=sum(mm$phenotype=='UC'),
                studies=uniqueN(mm$project_id),countries=uniqueN(mm$country),complete_age_sex=sum(mm$complete_age_sex),
                new_HMP_people=nrow(hm),phase='input_audit_before_v3_model_fitting',counts=counts),
           'source_data/input_summary.json',pretty=TRUE,auto_unbox=TRUE)
print(counts)
