library(data.table)
z=fread('analysis/figure1_16s/statistics/Figure1_EF_sample_alpha_diversity.tsv.gz')[site=='gut']
stopifnot(nrow(z)==1185)
out=list()
for(pr in unique(z$project)){
 d=z[project==pr]
 for(met in c('shannon','simpson','observed_genera_rarefied_5000')){
 for(label in c('IBD','CD','UC')){
  a=d[disease_group %in% (if(label=='IBD') c('UC','CD') else label)][[met]]
  b=d[disease_group=='Control'][[met]]
  if(min(length(a),length(b))<5)next
  t=wilcox.test(a,b,exact=FALSE)
  out[[length(out)+1]]=data.table(stage=d$stage[1],country=d$country[1],project=pr,case=label,metric=met,n_case=length(a),n_control=length(b),case_median=median(a),control_median=median(b),rank_biserial=2*unname(t$statistic)/length(a)/length(b)-1,p=t$p.value)
 }
 }
}
p=rbindlist(out)
p[,q:=p.adjust(p,'BH')]
fwrite(p,'statistics/within_project_alpha.tsv',sep='\t')
