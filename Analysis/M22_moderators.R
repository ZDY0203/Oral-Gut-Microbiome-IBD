library(data.table);library(metafor)
F='../manuscript_local_freeze_2026-12-05'
read=function(n)fread(file.path(F,'statistics',n))
put=function(x,f)fwrite(x,paste0('tables/',f,'.tsv'),sep='\t',na='NA')
e=read('Figure5_cohort_effects.tsv')[comparison=='IBD' & !project%in%c('PRJNA429990','NLD_Vila_LifeLines_comparison')]
test=function(d){
 counts=tabulate(as.integer(sub('Stage ','',d$stage)),3)
 out=data.table(k=nrow(d),countries=uniqueN(d$country),n1=counts[1],n2=counts[2],n3=counts[3],F=NA_real_,p=NA_real_,df2=nrow(d)-3,status='insufficient replication')
 out[,modified_KH_p:=NA_real_]
 if(min(counts)<1 || nrow(d)<5)return(out)
 fit=try(rma.uni(d$estimate,sei=d$stderr,mods=~factor(d$stage),method='REML',test='knha'),silent=TRUE)
 if(inherits(fit,'try-error')){out$status='fit failed';return(out)}
 mfit=try(rma.uni(d$estimate,sei=d$stderr,mods=~factor(d$stage),method='REML',test='adhoc'),silent=TRUE)
 out[,modified_KH_p:=if(inherits(mfit,'try-error'))NA_real_ else mfit$QMp]
 out[,':='(F=fit$QM,p=fit$QMp,status=if(min(counts)<2)'exploratory: single study in stage' else 'exploratory: replicated studies')]
 out
}
t=test(e)
# Stage is a country-level variable: exact relabeling of countries, not individual participants.
ct=unique(e[,.(country,stage)])
perms=as.matrix(expand.grid(rep(list(1:3),nrow(ct))))
orig=sort(as.integer(sub('Stage ','',ct$stage)))
perms=perms[apply(perms,1,function(x)all(sort(x)==orig)),]
null=apply(perms,1,function(x){d=copy(e);d$stage=paste('Stage',x[match(d$country,ct$country)]);test(d)$F})
t[,':='(country_label_allocations=length(null),country_label_p=mean(null>=t$F-1e-9),HC3_p=test(copy(e)[,stderr:=HC3_stderr])$p)]
put(t,'T09_OES_stage_test')
put(rbindlist(lapply(e$project,function(id)cbind(removed=id,test(e[project!=id])))),'T09b_leave_one_project')
b=read('Figure6_cohort_effects.tsv')[project%in%e$project]
b[,estimate:=coef]
keys=read('Figure6_overall_stage.tsv')[scope=='Adult core'&stage=='Overall',identity_key]
z=b[identity_key%in%keys,test(.SD),by=.(identity_key)]
z=merge(z,unique(read('Figure6_overall_stage.tsv')[scope=='Adult core'&stage=='Overall',.(identity_key,exact_name,oral_reference_exact)]))
z[is.finite(p),q:=p.adjust(p,'BH')]
z[is.finite(modified_KH_p),modified_KH_q:=p.adjust(modified_KH_p,'BH')]
z[is.finite(p)&pmin(n1,n2,n3)>=2,q_replicated:=p.adjust(p,'BH')]
put(z,'T10_species_stage_test')
# Within-study contrast only, single-arm studies not used. Not covariate-adjusted.
a=fread('analysis/figure1_16s/statistics/Figure1_EF_sample_alpha_diversity.tsv.gz')
effects=function(d){
 r=list()
 for(metric in c('shannon','simpson','observed_genera_rarefied_5000')){
  x=d[disease_group!='Control'][[metric]];y=d[disease_group=='Control'][[metric]]
  if(min(length(x),length(y))<5 || var(x)+var(y)==0)next
  f=escalc(measure='SMD',m1i=mean(x),sd1i=sd(x),n1i=length(x),m2i=mean(y),sd2i=sd(y),n2i=length(y))
  r[[metric]]=data.table(metric,estimate=as.numeric(f$yi),stderr=sqrt(as.numeric(f$vi)),cases=length(x),controls=length(y))
 }
 rbindlist(r)
}
b=a[,effects(.SD),by=.(site,project,stage,country)]
put(b,'T11a_alpha_within_project')
t=b[,test(.SD),by=.(site,metric)]
t[is.finite(p),q:=p.adjust(p,'BH')]
put(t,'T11b_alpha_stage_test')
put(read('Figure5_overall_stage.tsv'),'T08_OES_effects')
put(read('Figure7_overall_stage.tsv'),'T12_paths_descriptive')
