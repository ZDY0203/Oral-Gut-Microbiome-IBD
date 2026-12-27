ex=parse('adapted_scripts/run_figure3_lmm.R')
for(b in ex){
 if(is.call(b)&&identical(b[[1]],as.name('<-'))&&identical(b[[2]],as.name('outputs')))break
 eval(b)
}
checks=list(Japan_omitted='PRJDB35832',Adult_category_omitted=c('PRJNA431126','PRJNA450540'))
obj=figure3_load_site('gut'); out=list()
for(v in names(checks)){
 z=obj
 i=!obj$metadata$project%in%checks[[v]]
 z$metadata=droplevels(as.data.frame(obj$metadata)[i,,drop=FALSE])
 z$clr_z=obj$clr_z[i,,drop=FALSE]
 fit=fit_site('gut',z)
 t=fit$results;t[,':='(sensitivity=v,N=sum(i))]
 t[,fdr:=p.adjust(p_value,'BH'),by=contrast]
 out[[v]]=t
}
b=rbindlist(out)
fwrite(b,'tables/T15a_gut_sensitivity.tsv',sep='\t')
main=fread('analysis/figure3_multimethod_v2/source_data/Figure3_LMM_results.tsv')[site=='gut',.(contrast,genus,baseline=estimate,q=fdr)]
t=merge(b,main,by=c('contrast','genus'))
s=t[,.(n=N[1],tested=sum(is.finite(p_value)),n_main_sig=sum(q<.05),n_sig=sum(fdr<.05,na.rm=TRUE),
 retained=sum(q<.05&fdr<.05&sign(estimate)==sign(baseline),na.rm=TRUE),
 spearman=cor(estimate,baseline,method='spearman',use='complete.obs')),by=.(contrast,sensitivity)]
fwrite(s,'tables/T15b_gut_sensitivity.tsv',sep='\t')
