options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(data.table);library(coin)})
setDTthreads(2)
a=normalizePath('../../..',winslash='/')
f=file.path(a,'manuscript_local_freeze_2026-12-05')
nld=file.path(a,'figure6_integrated_NLD_v1_2026-10-16')
sourcefile=file.path(f,'03_function.R')
L=readLines(sourcefile,warn=FALSE)
src=L[grep("^draws <-",L)[1]:(grep("^stages <-",L)[1]-1)]
writeLines(src,"code/02a_frozen_inference.txt")
eval(parse(text=src))
for (nm in c("analyze_pathways_blocked","prepare_blocked_data","blocked_wilcox_p")){
  orig=file.path(nld,"references",paste0("executed_",nm,".R"))
  stopifnot(tools::md5sum(orig)==tools::md5sum(file.path(f,'references',basename(orig))))
  file.copy(orig,'code',overwrite=TRUE)
  source(orig)
}
print(formals(coin::approximate))
x=readRDS('tmp/checked.rds')
fit_manifest=x$roster
obs=x$stat[shared>0]
stopifnot(nrow(obs)==8,all(obs$F6))
fn='s__Fusobacterium_nucleatum'
sel=list(F5F_shared8=x$pm,oral_detected7=x$pm[species%chin%obs[oral_detections>0,species]],oral_above5=x$pm[species%chin%obs[oral_gt_01pct>0,species]],Fn_only=x$pm[species==fn])
sel$observed_each=x$pm[pair%chin%x$dat[num>0,.(k=uniqueN(project)),by=pair][k==3,pair]]
out=function(z,n)fwrite(z,paste0("results/",n,".tsv"),sep='\t',na='NA')
old=fread(file.path(nld,"source_data/expanded1774_candidate_function_long.tsv.gz"))[person_key%chin%fit_manifest$person_key]
oldT=fread('../Results_v10_9/Tables/TSV/Data_S7/T12.tsv')[scope=='Adult core'&stage=='Overall']
mp=x$dat
stopifnot(all(mp[,.(ok=uniqueN(den)==1L&uniqueN(mass)==1L),by=.(pathway,person_key)]$ok))
make=function(s){
 sub=mp[pair%chin%s$pair]
 p=sub[,.(abundance=sum(num)/mass[1L],share=if(den[1L]>0)sum(num)/den[1L]else NA_real_),by=.(person_key,pathway,project,stage,disease)]
 stopifnot(nrow(p)==282*uniqueN(s$pathway),all(p$share<=1+1e-10,na.rm=TRUE))
 setorder(p,pathway,project,person_key)
 p
}
models=lapply(sel,make)
models$historical7=old[,.(person_key,pathway,project,stage,disease,abundance=candidate_normalized_abundance,share=candidate_reported_stratified_share)]
sel$historical7=x$old
out(rbindlist(sel,idcol="panel"),'analysis_sets')
summary=list();est=list();audit=list()
for (model in names(models)){
 p=models[[model]]
 for (omit in if(model=="F5F_shared8") c('none','PRJEB15371','PRJEB1220','PRJNA398089') else "none"){
  for (type in c('abundance','share')){
   met=paste('Candidate',type)
   tt=p[project!=omit,.(person_key,pathway,project,stage,disease,abund=get(type))]
   vr=valid_input(tt)
   g=vr[,.(N=.N,n_nonzero=sum(abund>0),prevalence=mean(abund>0),variance=var(abund),n_IBD=sum(disease=="IBD"),n_HC=sum(disease=="HC"),case_positive=sum(disease=="IBD"&abund>0),control_positive=sum(disease=="HC"&abund>0),k=uniqueN(project),n_projects_with_signal=uniqueN(project[abund>0])),by=pathway]
   g=merge(unique(tt[,.(pathway)]),g,by="pathway",all.x=TRUE)
   g[,gate:=fcase(is.na(N),"no valid block",prevalence<.05,"under 5%",!(variance>0),"no variance",k<2,"one project",n_IBD<2|n_HC<2,"group size",default="testable")]
   g[,panel:=model];g[,omitted:=omit];g[,metric:=met]
   code=paste(model,omit,type,sep='__')
   seed=20261205L+if(type=='abundance')13L else 25L
   set.seed(seed)
   z=calc(tt,'Adult core',met,'Overall')
   if(!is.null(z)){
    stopifnot(setequal(g[gate=="testable",pathway],z[is.finite(qvalue),pathway]))
    z[,panel:=model];z[,omitted:=omit];z[,seed:=seed]
    z=merge(z,g[,.(pathway,n_nonzero,prevalence,n_projects_with_signal,case_positive,control_positive)],by="pathway")
    est[[code]]=z
    if(model=="historical7"){
      u=merge(z,oldT[metric==met],by='pathway')
      print(c(n=nrow(u),delta=max(abs(u$estimate.x-u$estimate.y)),dp=max(abs(u$pvalue.x-u$pvalue.y),na.rm=TRUE),dci=max(abs(u$ci_low.x-u$ci_low.y))))
      stopifnot(nrow(u)==nrow(z),nrow(z)==nrow(oldT[metric==met]),max(abs(u$estimate.x-u$estimate.y))<1e-10)
    }
   }else stopifnot(!any(g$gate=='testable'))
   audit[[code]]=g
   summary[[code]]=data.table(panel=model,omitted=omit,metric=met,taxa=uniqueN(sel[[model]]$species),pairs=nrow(sel[[model]]),pathways=uniqueN(p$pathway),participants=uniqueN(tt$person_key),testable=sum(g$gate=='testable'),significant=if(is.null(z))0L else sum(z$qvalue<.05,na.rm=TRUE))
   cat(code,summary[[code]]$testable,summary[[code]]$significant,'\n');flush.console()
  }
 }
}
allstats=rbindlist(est)
out(rbindlist(summary),'summary')
out(allstats,'estimates')
out(rbindlist(audit),'gate_audit')
out(allstats[is.finite(qvalue)&qvalue<.05],'signals')
out(allstats[pathway%chin%c('FASYN-ELONG-PWY','PWY-5384','PWY-6282','PWY-7664')],'former_four')
saveRDS(models,'tmp/sets.rds')
writeLines(capture.output(sessionInfo()),'qa/fit_sessionInfo.txt')
