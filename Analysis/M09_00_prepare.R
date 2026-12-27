options(stringsAsFactors=FALSE,digits=17)
B <- '@PROJECT@'
ROOT <- file.path(B,'analysis/figures1_8_extension_v2_2026-10-16')
.libPaths(unique(c(file.path(B,'tools/R_library'),file.path(B,'tools/R_library_r441'),'@PROJECT@/tools/R_legacy',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
setwd(ROOT);setDTthreads(4)
for(d in c('source_data','statistics','references','logs','inputs','adapted_scripts','figures','tmp','f15/source_data','f15/statistics','f15/inputs','f15/references','f15/adapted_scripts','f15/logs','f6/source_data','f6/statistics','f6/references','f6/figures','f6/logs','f8/source_data','f8/statistics','f8/references','f8/figures','f8/logs'))dir.create(d,recursive=TRUE,showWarnings=FALSE)
old15<-file.path(B,'analysis/final_figures1_5_2026-10-16')
wroot<-file.path(B,'analysis/Weng_inclusion_extension_v1_2026-10-16')
rroot<-file.path(B,'analysis/stage12_processed_cohort_search_v1_2026-10-16/candidate_tables')
w<-fread(file.path(wroot,'source_data/Weng81_extension_manifest.tsv'))
r<-fread(file.path(rroot,'MEDIC_Russia_sample_manifest.tsv'))
wm<-w[,.(record_id=paste0('Weng|',run_id),person_key=paste0('Weng_specimen|',run_id),run=run_id,project,country='China',stage,diagnosis,age=NA_real_,sex=NA_character_,cohort_label_v3='Weng 2019',analysis_role,source_identity=original_sample_description)]
rm<-r[,.(record_id=paste0('MEDIC|',run),person_key=paste0('MEDIC_specimen|',run),run,project,country='Russia',stage,diagnosis,age=NA_real_,sex=NA_character_,cohort_label_v3='Kazan MEDIC',analysis_role='adult_specimen_cross_profiler_extension',source_identity=source_library_id)]
md<-rbindlist(list(wm,rm));md[,`:=`(primary_group_v3=fifelse(diagnosis=='HC','HC','IBD'),subtype_v3=diagnosis)]
stopifnot(nrow(md)==186,!anyDuplicated(md$run),!anyDuplicated(md$record_id),!anyDuplicated(md[,.(project,source_identity)]))
inv<-fread(file.path(old15,'source_data/FINAL_profile_inventory_with_analysis_roles.tsv.gz'))
stopifnot(nrow(inv)==7993, !any(md$record_id%chin%inv$record_id),!any(md$project%chin%inv$project))
add<-md[,.(record_id,person_key,project,country,stage,site='gut',assay='shotgun',phenotype=fifelse(diagnosis=='HC','Control',diagnosis),modality='Gut shotgun',n_unit='one observed specimen; no confirmed person crosswalk',source_role=analysis_role,map_country=country,readiness='analysis_ready_extension',data_layer=analysis_role)]
fullinv<-rbindlist(list(inv,add),fill=TRUE)
fwrite(fullinv,'source_data/extended_profile_inventory.tsv.gz',sep='\t',na='NA')
fwrite(md,'source_data/extension186_sample_manifest.tsv',sep='\t',na='NA')
fwrite(md[,.N,by=.(project,country,stage,diagnosis,analysis_role)],'source_data/extension_group_counts.tsv',sep='\t')

# Same GMrepo sparse export: add only known species in the existing 4.1 export universe.
oldobjs<-readRDS(file.path(B,'analysis/figure_release_v1_2026-10-16/analysis_ready/formal_species_objects.rds'))
wl<-fread(file.path(wroot,'source_data/Weng81_full_reported_species_long.tsv.gz'))
wf<-unique(wl[,.(ncbi_taxon_id,exact_name=paste0('s__',gsub(' ','_',scientific_name,fixed=TRUE)))])
oldids<-fread(file.path(B,'analysis/harmonized_IBD_DA_v1_2026-10-15/statistics/primary_IBD_effects.tsv'))[layer=='species'&grepl('4.1',source_version),.(ncbi_taxon_id,exact_name)]
oldids<-unique(oldids[is.finite(ncbi_taxon_id)])
# The frozen oral universe is taken from a genuinely same-pipeline prior export.
oral<-fread(file.path(B,'analysis/oral_IBD_score_metadata_v2_2026-10-15/source_data/Weng81_MetaPhlAn41_oral_species172.tsv.gz'))
cat('ORAL TABLE COLS',names(oral),'\n');print(head(oral,2));print(lapply(head(oldobjs,1),function(o)list(names=names(o),features=head(o$features),metadata=head(o$metadata,1))))
saveRDS(list(metadata=md,oldobjs=oldobjs,wl=wl,wf=wf,oldids=oldids,oral=oral),'inputs/inspection.rds')
rp<-fread(file.path(rroot,'MEDIC_Russia_percent_of_species_resolved_bacterial_counts.tsv.gz'))
cat('RUSSIA TABLE COLS',head(names(rp),8),'\n');print(rp[1:2,1:5])
write_json(list(old_inventory=nrow(inv),new_inventory=nrow(fullinv),global_countries_before=uniqueN(inv$country),global_countries_after=uniqueN(fullinv$country),extension_counts=md[,.N,by=.(stage,diagnosis)],functions_unchanged=TRUE), 'statistics/PREPARE_SUMMARY.json',pretty=TRUE,auto_unbox=TRUE)
fwrite(data.table(path=c(file.path(wroot,'source_data/Weng81_full_reported_species_long.tsv.gz'),file.path(rroot,'MEDIC_Russia_percent_of_species_resolved_bacterial_counts.tsv.gz'),file.path(old15,'inputs/Figure5_final_data.rds'),'PROTOCOL_ZH.md'))[,sha256:=vapply(path,function(f)digest(file=f,algo='sha256'),'')],'references/INPUT_SHA256.tsv',sep='\t')
