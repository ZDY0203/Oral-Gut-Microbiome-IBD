suppressPackageStartupMessages({library(data.table);library(coin)})
setDTthreads(2)
rev='../Figure7_eligibility_v10_10'
read=function(k)fread(file.path(rev,'results',paste0(k,'.tsv')))
out=function(q,k)fwrite(q,file.path('source_data',paste0(k,'.tsv')),sep='\t',na='NA')
r=readRDS(file.path(rev,'tmp/sets.rds'))$F5F_shared8
fit_manifest=readRDS(file.path(rev,'tmp/checked.rds'))$roster
source('code/reanalysis/02a_frozen_inference.txt')
set.seed(20261213L)
by_stage=list()
for(m in c('abundance','share')){
 for(st0 in paste('Stage',1:3)){
  dd=r[stage==st0,.(person_key,pathway,project,stage,disease,abund=get(m))]
  z=calc(dd,'Adult core',paste('Candidate',m),st0)
  stopifnot(all(z$k==1),all(is.na(z$pvalue)))
  by_stage[[paste(m,st0)]]=z
 }
}
out(rbindlist(by_stage),'stage_descriptive')
z=melt(r,measure.vars=c('abundance','share'),variable.name='metric')
z=z[is.finite(value),.(n=.N,nonzero=sum(value>0),mean_pct=100*mean(value)),by=.(pathway,metric,stage,project,disease)]
z[disease=='HC',disease:='Control']
out(z,'T31f')
q=read('precision_abundance')
sh=read('precision_share')
tm=read('community_matched282')
stopifnot(sum(is.finite(q$qvalue))==162,sum(is.finite(sh$qvalue))==189,nrow(tm)==397)
p=q[is.finite(qvalue)&pathway%chin%sh[is.finite(qvalue),pathway],.(pathway,pooled_pct=100*(mean_case*case_n+mean_control*HC)/N,contribution_q=qvalue)]
p[tm,on='pathway',context:=fifelse(i.qvalue<.05,fifelse(i.estimate>0,'Higher','Lower'),'NS')]
setorder(p,-pooled_pct,pathway)
p[,rank:=.I]
p[,selection:=fifelse(rank<=8,'Top 8 pooled',NA_character_)]
p[rank>8&contribution_q<.05,selection:=fifelse(seq_len(.N)<=2L,paste('Additional:',context),NA_character_),by=context]
stopifnot(nrow(p[!is.na(selection)])==14,all(q[qvalue<.05,pathway]%in%p$pathway))
out(p,'display_rank')
print(p[!is.na(selection)])
writeLines(capture.output(sessionInfo()),'qa/R_stages.txt')
