options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(data.table);library(coin)})
setDTthreads(3)
a=normalizePath('../../..',winslash='/')
f=file.path(a,'manuscript_local_freeze_2026-12-05')
x=readRDS(file.path(f,'source_data/locked_analysis_inputs.rds'))
fit_manifest=readRDS("tmp/checked.rds")$roster
y=x$function_overall[person_key%in%fit_manifest$person_key,.(pathway,person_key,project,stage,disease,abund)]
prior=fread('../Results_v10_9/Tables/TSV/Data_S7/T12.tsv')[scope=='Adult core'&stage=='Overall'&metric=='Total abundance']
print(c(original=nrow(prior),full=uniqueN(y$pathway),samp=uniqueN(y$person_key)))
stopifnot(nrow(prior)==397,setequal(y$pathway,prior$pathway),nrow(y)==282*397,all(is.finite(y$abund)))
for(n in c("analyze_pathways_blocked","prepare_blocked_data","blocked_wilcox_p"))source(paste0('code/executed_',n,'.R'))
eval(parse(text=readLines("code/02a_frozen_inference.txt")))
set.seed(2026121303L)
z=calc(y,'Adult core','Total abundance','Overall')
stopifnot(nrow(z)==397,all(z$N==282),all(z$k==3),all(is.finite(z$qvalue)))
fwrite(z,"results/community_matched282.tsv",sep='\t')
for(m in c("abundance","share")){
  eff=fread(paste0("results/precision_",m,".tsv"))
  k=z[pathway%chin%eff[qvalue<.05,pathway]]
  print(k[,.(n=.N,higher=sum(estimate>0&qvalue<.05),lower=sum(estimate<0&qvalue<.05),ns=sum(qvalue>=.05))])
  print(eff[pathway=="PWY-5100",.(N,estimate,pvalue,qvalue,q100)])
}
print(z[pathway=="PWY-5100",.(estimate,pvalue,qvalue)])

