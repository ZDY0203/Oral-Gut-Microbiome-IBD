suppressPackageStartupMessages({library(data.table);library(metafor)})
setDTthreads(1)
list2env(readRDS("tmp/models.rds"),.GlobalEnv)
f=normalizePath("../../../manuscript_local_freeze_2026-12-05",winslash="/")
tab=function(x)fread(paste0('../Results_v10_8/Tables/TSV/Data_S5/',x,'.tsv'))
out=function(z,t)fwrite(z,paste0('Results/',t,'.tsv'),sep='\t',na='NA')
counts=tab("T06")[,.(oral_detections=sum(detected_gt0,na.rm=TRUE),oral_gt_01pct=sum(detected_gt01pct,na.rm=TRUE)),by=species]
truth=merge(tab("T33"),counts,by='species')
stopifnot(nrow(truth)==305L,setequal(counts$species,tax),all(truth$oral_detections.x==truth$oral_detections.y),all(truth$oral_gt_01pct.x==truth$oral_gt_01pct.y))
sets=list(fixed305=tax,detected267=counts[oral_detections>0,species],above205=counts[oral_gt_01pct>0,species])
stopifnot(all(lengths(sets)==c(305,267,205)))
z=merge(counts,qc,by='species',all.x=TRUE)
for (k in names(objs))set(z,j=k,value=as.integer(z$species%chin%objs[[k]]$features$exact_name))
z[,n_cohorts:=rowSums(.SD),.SDcols=names(objs)]
z[,panel_F:=!is.na(tested)&tested]
z[,tested:=NULL]
setcolorder(z,c("species","oral_detections","oral_gt_01pct","n_cohorts","stool_prevalence_pct","overall_mean_ra_pct","panel_F",names(objs)))
setorder(z,-n_cohorts,species)
out(z,'T08k')
print(z[panel_F==TRUE,1:4])
scores=rbindlist(lapply(names(objs),function(k){
 o=objs[[k]]
 pp=o$metadata$person_key
 nm=o$features$exact_name
 stopifnot(!anyDuplicated(nm[nm%chin%tax]),ncol(o$raw)==length(pp))
 if(!is.null(colnames(o$raw)))stopifnot(identical(as.character(colnames(o$raw)),as.character(pp)))
 r=data.table(person_key=pp,project=k)
 for(j in names(sets))set(r,j=j,value=colSums(o$raw[nm%chin%sets[[j]],,drop=FALSE]))
 r
}))
scores=merge(m,scores,by=c("person_key","project"))
print(names(m));print(range(scores$fixed305-scores$oes_pct))
stopifnot(nrow(scores)==1147,all(abs(scores$fixed305-scores$oes_pct)<1e-8),all(scores$fixed305>=scores$detected267-1e-12),all(scores$detected267>=scores$above205-1e-12))
mem=fread(file.path(f,'source_data/figure5_model_members.tsv'))[comparison=="IBD"&project%chin%names(objs)]
mem=merge(mem,scores[,.(project,person_key,fixed305,detected267,above205)],by=c("project","person_key"))
stopifnot(nrow(mem)==1132L,!anyDuplicated(mem$person_key),sum(mem$comparison_group=='HC')==332,all(abs(mem$fixed305-mem$oes_pct)<1e-8))
file.copy(file.path(f,'references/pool_executed.R'),'code/03a_original_pool.R',overwrite=TRUE)
source('code/03a_original_pool.R')
ef=tab('T08f')[project%chin%names(objs)]
res=list();rows=list()
for(j in names(sets)){
  fits=rbindlist(lapply(seq_len(nrow(ef)),function(i){
    spec=ef[i];mm=mem[project==spec$project]
    mm[,comparison_group:=factor(comparison_group,levels=c("HC","IBD"))]
    mm[,sex_model:=factor(sex)]
    mm[,oes_pct:=get(j)]
    cv=if(is.na(spec$covariates)||spec$covariates=="") character() else strsplit(spec$covariates,';',fixed=TRUE)[[1]]
    form=reformulate(c('comparison_group',cv),response='log10(oes_pct+1e-4)')
    mod=lm(form,mm);cf=summary(mod)$coefficients[2,]
    stopifnot(nobs(mod)==spec$N)
    data.table(set_name=j,project=spec$project,stage=spec$stage,N=spec$N,HC=spec$Control,case_n=spec$case_n,estimate=as.numeric(cf[1]),stderr=as.numeric(cf[2]),pvalue=as.numeric(cf[4]),covariates=spec$covariates)
  }))
  if(j=="fixed305"){
    print(fits[,.(project,deviation=estimate-ef$estimate)])
    stopifnot(max(abs(fits$estimate-ef$estimate))<1e-8,max(abs(fits$stderr-ef$stderr))<1e-8)
  }
  rows[[j]]=fits
  y=pool(fits,'IBD',j)
  y[,n_reference:=length(sets[[j]])]
  y[,positive_stools:=sum(scores[[j]]>0)]
  y[,total_stools:=nrow(scores)]
  y[,role:=if(j=='fixed305')'Primary' else 'Post hoc sensitivity']
  res[[j]]=y
}
r=rbindlist(res)
r[,q_two_posthoc:=NA_real_]
r[role!='Primary',q_two_posthoc:=p.adjust(pvalue,method='BH')]
r[role=='Primary',q_primary_three_diagnoses:=tab("T08")[scope=='Adult core' & stage=='Overall' & comparison=='IBD',qvalue]]
stopifnot(abs(r[1,estimate]-0.69038510314)<1e-6)
setnames(r,"HC","n_control")
out(r,"T08l")
rr=rbindlist(rows);setnames(rr,"HC","n_control")
out(rr,"T08m")
print(r)
print(rbindlist(lapply(names(sets),function(j)z[species%in%sets[[j]],.(set=j,min_available=min(n_cohorts),max_available=max(n_cohorts),any_coverage=sum(n_cohorts>0),all9=sum(n_cohorts==9))])))

