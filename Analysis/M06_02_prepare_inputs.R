options(stringsAsFactors=FALSE,scipen=999)
.libPaths(unique(c('@PROJECT@/tools/R_library','@PROJECT@/tools/R_library_r441','@PROJECT@/tools/R_legacy','@PROJECT@/tools/R_cmd3',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest)})
root<-'@PROJECT@/analysis/figure8_joint_score_v2_2026-10-16';setwd(root)
v3<-'@PROJECT@/analysis/oral_IBD_score_HMP_v3_2026-10-15'
v4<-'@PROJECT@/analysis/oral_IBD_score_external_Mills_v4_2026-10-15'
bulk<-'@PROJECT@/analysis_ready/GMrepo_bulk_2026-09-14'
z<-readRDS(file.path(v3,'source_data/mpa41_745_inputs.rds'))
ex<-readRDS(file.path(v4,'source_data/frozen_transfer_inputs.rds'))
m<-rbindlist(list(z$meta,ex$external_meta),fill=TRUE)
stopifnot(nrow(m)==878,!anyDuplicated(m$person_key),!anyDuplicated(m$record_id))
runs<-fread(file.path(bulk,'sample_to_run_info.txt.gz'))
loaded<-fread(file.path(bulk,'samples_loaded.txt.gz'))
cat('Run fields:',names(runs),'\nLoaded fields:',names(loaded),'\n')
links<-rbindlist(lapply(seq_len(nrow(m)),function(i){
 d<-m[i]; rr<-if(!is.na(d$gm_run)&&nzchar(d$gm_run))runs[run_id==d$gm_run] else runs[project_id==d$project_id & sample_id==d$analysis_sample_id]
 rr<-merge(rr,loaded[,.(run_id=accession_id,loaded_uid=uid,tool_used,results_version)],by='run_id')
 rr<-unique(rr[tool_used=='metaphlan ver4.1' & results_version=='4.1.0',.(run_id,loaded_uid)])
 if(!nrow(rr))stop('No compatible run: ',d$record_id)
 rr[,record_id:=d$record_id];rr
}))
stopifnot(uniqueN(links$record_id)==878,!anyDuplicated(links$run_id))
fwrite(links,'source_data/record_run_link.tsv',sep='\t')
tax<-fread(file.path(bulk,'superkingdom2descendents.txt.gz'))[node_rank=='species' & ncbi_taxon_id>0]
tax[,species:=paste0('s__',gsub(' ','_',trimws(scientific_name),fixed=TRUE))]
tax<-unique(tax[,.(ncbi_taxon_id,species)],by='ncbi_taxon_id')
stopifnot(all(z$mapped_species%chin%tax$species))
con<-gzfile(file.path(bulk,'species_abundance.txt.gz'),'rt');head<-readLines(con,n=1)
cols<-gsub('^"|"$','',strsplit(head,'\t',fixed=TRUE)[[1]])
parts<-list();j<-0L
repeat{
 lines<-readLines(con,n=250000L,warn=FALSE);if(!length(lines))break;j<-j+1L
 a<-fread(text=paste(lines,collapse='\n'),col.names=cols,header=FALSE,showProgress=FALSE)
 a<-a[accession_id%chin%links$run_id & loaded_uid%in%links$loaded_uid & taxon_rank_level=='species' & ncbi_taxon_id%in%tax$ncbi_taxon_id]
 if(nrow(a))parts[[length(parts)+1L]]<-a[,.(run_id=accession_id,loaded_uid,ncbi_taxon_id,relative_abundance)]
 if(j%%10==0)cat('Streamed',j*250000,'rows\n')
}
close(con)
a<-merge(rbindlist(parts),tax,by='ncbi_taxon_id');a<-merge(a,links,by=c('run_id','loaded_uid'))
stopifnot(uniqueN(a$record_id)==878,all(a$relative_abundance>=0),all(a$relative_abundance<=100))
# Missing rows are zero only inside the same verified profiler reference universe.
sp<-sort(unique(tax$species));X<-matrix(0,nrow(m),length(sp),dimnames=list(m$record_id,sp))
nr<-links[,.(n_runs=.N),by=record_id]
a<-a[,.(value=sum(relative_abundance)),by=.(record_id,species)]
a<-merge(a,nr,by='record_id');a[,value:=value/n_runs]
X[cbind(match(a$record_id,rownames(X)),match(a$species,colnames(X)))]<-a$value
old<-rbind(z$X_pct,ex$external_X_pct)
err<-max(abs(X[,colnames(old),drop=FALSE]-old))
cat('Maximum original oral matrix difference:',err,'\n')
stopifnot(err<1e-7,all(rowSums(X)>0),all(rowSums(X)<100.1))
mods<-data.table(species=sp,module=ifelse(sp%chin%z$mapped_species,'O','G'))
fwrite(mods,'source_data/feature_universe.tsv',sep='\t')
fwrite(m,'source_data/manifest878.tsv',sep='\t',na='NA')
fwrite(data.table(record_id=rownames(X),X,check.names=FALSE),'source_data/full_species878_pct.tsv.gz',sep='\t',compress='gzip')
saveRDS(list(meta=m,X_pct=X,O=z$mapped_species,reference=z$reference,train_ids=z$meta$record_id,external_ids=ex$external_meta$record_id),'source_data/joint_inputs.rds',compress='xz')
fwrite(m[,.(N=.N,HC=sum(phenotype=='Control'),CD=sum(phenotype=='CD'),UC=sum(phenotype=='UC')),by=.(project_id,country,stage)],'source_data/cohort_counts.tsv',sep='\t')
write_json(list(people=nrow(m),development=745,reused_transfer=133,total_taxonomic_universe=ncol(X),oral_features=length(z$mapped_species),oral_matrix_max_error=err,range_total_abundance=range(rowSums(X)),protocol_sha256=digest(file='PROTOCOL_ZH.md',algo='sha256'),bulk_sha256=digest(file=file.path(bulk,'species_abundance.txt.gz'),algo='sha256')),'statistics/INPUT_QA.json',pretty=TRUE,auto_unbox=TRUE)
writeLines(capture.output(sessionInfo()),'logs/02_sessionInfo.txt')
