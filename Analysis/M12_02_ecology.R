options(stringsAsFactors=FALSE)
.libPaths(unique(c('@PROJECT@/tools/R_library','@PROJECT@/tools/R_library_r441','@PROJECT@/tools/R_cmd3',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(vegan);library(jsonlite)})
root<-'@PROJECT@/analysis/manuscript_all_used_2026-12-05'
setwd(root);setDTthreads(2);set.seed(20260812)
hd<-file.path(root,'analysis/figure1_16s/harmonized')
sd<-file.path(root,'analysis/figure1_16s/statistics_control_uc_cd')
m<-fread(file.path(hd,'Figure1_16S_primary_sample_metadata.tsv.gz'))
cc<-fread(file.path(hd,'Figure1_16S_genus_counts_wide.tsv.gz'))
X<-as.matrix(cc[,-1]);rownames(X)<-cc$canonical_id
stopifnot(identical(m$canonical_id,rownames(X)),min(rowSums(X))>=5000)
rel<-X/rowSums(X)
rare<-readRDS('@PROJECT@/analysis/sister_gut_integration_2026-12-05/analysis/figure1_16s/cache/rarefied5000.rds')[rownames(X),colnames(X)]
stopifnot(all(rowSums(rare)==5000),all(rare<=X))
a<-cbind(m,data.table(shannon=diversity(rel,'shannon'),simpson=diversity(rel,'simpson'),
 observed_genera=rowSums(X>0),observed_genera_rarefied_5000=rowSums(rare>0)))
fwrite(a,'analysis/figure1_16s/statistics/Figure1_EF_sample_alpha_diversity.tsv.gz',sep='\t',compress='gzip',na='NA')
saveRDS(rare,'analysis/figure1_16s/cache/rarefied5000.rds')
rm(rare,rel);gc()
# Execute the existing reference-adapted alpha code only, with the frozen inputs.
ex<-parse('adapted_scripts/compute_figure1_control_uc_cd_statistics.R')
en<-new.env(parent=globalenv())
for(e in ex){
 if(is.call(e)&&as.character(e[[1]])=='<-'&&identical(e[[2]],as.name('extract_adonis')))break
 eval(e,envir=en)
}
coords<-list();axes<-list();pair<-list();cond<-list();perms<-list();validation<-list()
spec<-data.table(variable=c('stage','disease_group','country','project','amplicon_region','niche_class'),
 factor_label=c('Epidemiological stage','Phenotype','Country','Study / project','Amplicon region','Oral sampling site'),factor_order=1:6)
for(ss in c('oral','gut')){
 cat('Ecology ',ss,'\n');flush.console()
 mi<-copy(m[site==ss]);XX<-X[mi$canonical_id,,drop=FALSE];XX<-XX[,colSums(XX)>0,drop=FALSE]
 set.seed(20261016+match(ss,c('oral','gut')))
 Z<-decostand(XX,method='rclr')
 stopifnot(all(is.finite(Z)))
 pp<-prcomp(Z,center=TRUE,scale.=FALSE)
 positive<-which(pp$sdev>max(pp$sdev)*1e-10)
 scores<-pp$x[,positive,drop=FALSE]
 # Euclidean PCoA and PCA of centered rclr have the same coordinates, up to signs.
 ii<-seq_len(min(150,nrow(Z)))
 dd<-max(abs(as.matrix(dist(Z[ii,,drop=FALSE]))-as.matrix(dist(scores[ii,,drop=FALSE]))))
 stopifnot(dd<1e-7)
 for(j in seq_len(ncol(scores))){
  ix<-which.max(abs(scores[,j]));if(scores[ix,j]<0)scores[,j]<- -scores[,j]
 }
 coordinate<-as.data.table(scores[,seq_len(min(8,ncol(scores))),drop=FALSE]);setnames(coordinate,paste0('MDS',seq_len(ncol(coordinate))))
 co<-cbind(mi,coordinate);coords[[ss]]<-co
 pct<-100*pp$sdev[positive]^2/sum(pp$sdev[positive]^2)
 axes[[ss]]<-data.table(site=ss,axis=paste0('MDS',seq_along(pct)),percent=pct)
 cond[[ss]]<-cbind(mi,data.table(MDS1_conditioned=residuals(lm(co$MDS1~factor(mi$project))),MDS2_conditioned=residuals(lm(co$MDS2~factor(mi$project))),conditioning_method='linear residualisation of displayed PCoA axis by project'))
 for(groupcol in c('disease_group','stage'))for(ax in c('MDS1','MDS2')){
  gg<-if(groupcol=='stage')paste('Stage',1:3) else c('Control','UC','CD')
  for(g in combn(gg,2,simplify=FALSE)){
   xx<-co[get(groupcol)==g[1],get(ax)];yy<-co[get(groupcol)==g[2],get(ax)]
   tt<-suppressWarnings(wilcox.test(xx,yy,exact=FALSE))
   pair[[length(pair)+1]]<-data.table(site=ss,scope=if(groupcol=='stage')'stage_MDS_axes' else 'disease_MDS_axes',axis=ax,group1=g[1],group2=g[2],n1=length(xx),n2=length(yy),statistic=unname(tt$statistic),p=tt$p.value,median1=median(xx),median2=median(yy))
  }
 }
 totalss<-sum(scores^2)
 for(vv in spec$variable){
  g<-factor(mi[[vv]]);g<-droplevels(g)
  if(nlevels(g)<2){perms[[length(perms)+1]]<-data.table(site=ss,variable=vv,n=nrow(mi),levels=nlevels(g),df=NA_real_,r2=NA_real_,pseudo_f=NA_real_,p_value=NA_real_);next}
  fit<-rda(scores~g)
  set.seed(20261016+match(ss,c('oral','gut'))*100+match(vv,spec$variable))
  an<-anova(fit,permutations=1999,parallel=1)
  # RDA of the complete Euclidean coordinates is algebraically PERMANOVA.
  means<-rowsum(scores,g)/as.numeric(table(g));size<-as.numeric(table(g))
  ssb<-sum(rowSums(means^2)*size)
  rr<-ssb/totalss;ff<-(ssb/(nlevels(g)-1))/((totalss-ssb)/(nrow(mi)-nlevels(g)))
  stopifnot(abs(rr-fit$CCA$tot.chi/fit$tot.chi)<1e-8,abs(ff-an$F[1])<1e-6)
  perms[[length(perms)+1]]<-data.table(site=ss,variable=vv,n=nrow(mi),levels=nlevels(g),df=nlevels(g)-1,r2=rr,pseudo_f=ff,p_value=an$`Pr(>F)`[1])
 }
 saveRDS(list(metadata=mi,rclr=Z,scores=scores,rotation=pp$rotation,variance_percent=pct),file.path('analysis/figure1_16s/cache',paste0('final_',ss,'_ordination.rds')),compress=FALSE)
 validation[[ss]]<-list(n=nrow(mi),rank=ncol(scores),euclidean_distance_error=dd,method='vegan rclr then complete positive-rank PCA; Euclidean RDA permutation test equivalent to PERMANOVA')
 rm(Z,scores,pp,XX);gc()
}
pr<-rbindlist(pair);pr[,p_fdr:=p.adjust(p,'BH'),by=.(site,scope,axis)]
pe<-merge(rbindlist(perms),spec,by='variable',sort=FALSE);pe[,fdr:=p.adjust(p_value,'BH')]
pe[,significance:=fcase(is.na(fdr),'',fdr<.001,'***',fdr<.01,'**',fdr<.05,'*',default='')]
pe[,test_scope:='Unadjusted single-factor association; factors overlap; no causal variance attribution']
fwrite(pe,'statistics/Figure2E_PERMANOVA.tsv',sep='\t',na='NA')
fwrite(rbindlist(coords,fill=TRUE),file.path(sd,'Figure1_GH_Control_UC_CD_MDS_coordinates.tsv.gz'),sep='\t',compress='gzip')
fwrite(rbindlist(cond,fill=TRUE),file.path(sd,'Figure1_GH_Control_UC_CD_conditioned_MDS.tsv.gz'),sep='\t',compress='gzip')
fwrite(rbindlist(axes),file.path(sd,'Figure1_GH_Control_UC_CD_axis_variance.tsv'),sep='\t')
fwrite(pr,file.path(sd,'Figure1_GH_Control_UC_CD_axis_pairwise_tests.tsv'),sep='\t')
fwrite(data.table(site=character(),scope=character(),term=character(),r2=numeric(),p=numeric(),p_fdr=numeric()),file.path(sd,'Figure1_GH_Control_UC_CD_PERMANOVA.tsv'),sep='\t')
fwrite(data.table(site=character(),scope=character(),p=numeric(),p_fdr=numeric()),file.path(sd,'Figure1_GH_Control_UC_CD_PERMDISP.tsv'),sep='\t')
fwrite(data.table(site=character(),scope=character(),group=character(),distance_to_spatial_median=numeric()),file.path(sd,'Figure1_GH_Control_UC_CD_PERMDISP_distances.tsv.gz'),sep='\t',compress='gzip')
fwrite(a[,.(N=.N,median_shannon=median(shannon),median_simpson=median(simpson),median_richness5000=median(observed_genera_rarefied_5000)),by=.(site,stage,disease_group)],'source_data/Figure2_group_descriptives.tsv',sep='\t')
write_json(list(status='complete',validation=validation,seed_alpha=20260812,permutations=1999,positive_results_not_selected=TRUE), 'statistics/ECOLOGY_COMPLETE.json',auto_unbox=TRUE,pretty=TRUE)
capture.output(sessionInfo(),file='logs/ecology_sessionInfo.txt')
