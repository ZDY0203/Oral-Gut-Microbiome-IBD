options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(coin);library(data.table)})
setDTthreads(2)
key=commandArgs(trailingOnly=TRUE)[1]
stopifnot(key%chin%c("abundance","share"))
f='code/executed_analyze_pathways_blocked.R'
L=readLines(f,warn=FALSE)
stopifnot(sum(grepl('distribution = "approximate"',L,fixed=TRUE))==1)
L=sub('distribution = "approximate"','distribution = coin::approximate(nresample=100000L)',L,fixed=TRUE)
eval(parse(text=L))
x=readRDS('tmp/sets.rds')$F5F_shared8
src=readLines('code/02a_frozen_inference.txt')
eval(parse(text=src))
y=valid_input(x[,.(pathway,project,person_key,disease,abund=get(key))])
orig=fread("results/estimates.tsv")[panel=="F5F_shared8"&omitted=="none"&metric==paste("Candidate",key)&is.finite(qvalue)]
y=y[pathway%chin%orig$pathway]
seed=if(key=="abundance") 2026121301L else 2026121302L
set.seed(seed)
z=analyze_pathways_blocked(y,"disease","HC","IBD","project")
stopifnot(nrow(z)==nrow(orig),all(is.finite(z$pval)))
z[,p100:=(round(100000*pval)+1)/100001]
z[,q100:=p.adjust(p100,method='BH')]
z[,seed100:=seed]
w=merge(orig,z[,.(pathway,p100,q100,seed100)],by='pathway')
stopifnot(nrow(w)==nrow(orig))
fwrite(w,file.path('results',paste0("precision_",key,".tsv")),sep='\t')
print(w[,.(n=.N,base=sum(qvalue<.05),precise=sum(q100<.05),both=sum(q100<.05&qvalue<.05))])
