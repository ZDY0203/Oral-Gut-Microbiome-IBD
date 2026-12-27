library(data.table);library(ggplot2);library(patchwork)
src='../oral_gut_validation_2026-09-30/03_analyse.R'
for(x in parse(src))if(is.call(x)&&identical(x[[1]],as.name('<-'))&&identical(x[[2]],as.name('compute_metrics')))eval(x)
d=fread('source_data/used_42.tsv')
mat=as.data.frame(fread('source_data/bacterial_profiles.tsv.gz'));rownames(mat)=mat$sample_id
mat=as.matrix(mat[,-1])
p=merge(d[body_site=='oralcavity',.(subject_id,oid=sample_id,ov=visit,age)],d[body_site=='stool',.(subject_id,gid=sample_id,gv=visit)],by='subject_id')
stopifnot(nrow(p)==19,sum(p$ov==p$gv)==18)
source(file.path(Sys.getenv('CHM_CODE_ROOT', '@PROJECT@'), 'Analysis/M23_Zhai_build_stage_violin.R'))
stage_colors=c('Own'='#1B9E77','Other'='#969EAC')
plots=list();result=list();points=list()
set.seed(20261205)
for(sc in c('strict18','t0_19','age_known_strict')){
 v=switch(sc,strict18=p[ov==gv],t0_19=p,age_known_strict=p[ov==gv&!is.na(age)])
 o=mat[v$oid,,drop=FALSE];g=mat[v$gid,,drop=FALSE]
 rownames(g)=rownames(o)=v$subject_id
 n=nrow(v)
 ref=compute_metrics(o,g,.1)
 sim=outer(seq_len(n),seq_len(n),Vectorize(function(i,j)1-sum(abs(o[i,]-g[j,]))/sum(o[i,]+g[j,])))
 mats=list(shared_species_n=(o>.1)%*%t(g>.1),shared_gut_abundance_pct=(o>.1)%*%t(g*(g>.1)),oral_gut_similarity=sim)
 perm=replicate(9999,sample.int(n))
 vals=lapply(names(mats),function(k){
  B=mats[[k]];own=diag(B);wrong=(colSums(B)-own)/(n-1);observed=mean(own)
  stopifnot(max(abs(own-ref[[k]]))<1e-10)
  null=apply(perm,2,function(j)mean(B[cbind(j,1:n)]))
  pv=min(1,2*min((1+sum(null>=observed-1e-12))/10000,(1+sum(null<=observed+1e-12))/10000))
  list(s=data.table(scope=sc,n,metric=k,own_mean=observed,own_median=median(own),nonzero=sum(own>0),other_mean=mean(wrong),delta=mean(own-wrong),p=pv),raw=data.table(scope=sc,subject_id=v$subject_id,metric=k,own,wrong))
 })
 out=rbindlist(lapply(vals,'[[','s'));out[,q:=p.adjust(p,'BH')];result[[sc]]=out
 raw=rbindlist(lapply(vals,'[[','raw'));points[[sc]]=raw
 if(sc!='strict18')next
 for(j in 1:3){
  y=vals[[j]]$raw
  md=rbind(y[,.(id=subject_id,stage='Own',value=own)],y[,.(id=subject_id,stage='Other',value=wrong)])
  xl=c('Species count','Stool abundance (%)','1 - Bray-Curtis')[j]
  pl=build_stage_violin(md,'value',xl,TRUE)
  pl$layers[[1]]$stat_params$trim=TRUE
  plots[[j]]=pl+geom_point(position=position_jitter(height=.1,width=0,seed=61),size=1.1,alpha=.7)+labs(y=NULL,title=c('Shared species','Shared species in stool','Community similarity')[j],subtitle=sprintf('Permutation P = %.3f; BH q = %.3f',out$p[j],out$q[j]))+theme(plot.title=element_text(size=10,face='bold'),plot.subtitle=element_text(size=8))
 }
}
fwrite(rbindlist(result),'tables/T26_pairing.tsv',sep='\t')
fwrite(rbindlist(points),'source_data/paired_values.tsv',sep='\t')
svglite::svglite('supplement/S13_Italy_paired.svg',width=185/25.4,height=155/25.4)
print(wrap_plots(plots,ncol=1)+plot_annotation(title='Stage 2: matched maternal tongue and stool profiles',caption='18 strict pairs. Other: mean across the other 17 mouths for each stool.\nDots: individual values; tests compare the mean under 9,999 random matchings.',tag_levels='A',theme=theme(plot.title=element_text(size=12,face='bold'),plot.caption=element_text(size=8,hjust=0))))
dev.off()
