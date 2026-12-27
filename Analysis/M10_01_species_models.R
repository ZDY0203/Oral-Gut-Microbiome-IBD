source('00_prepare.R')
suppressPackageStartupMessages({library(Maaslin2);library(metafor)})
stopifnot(as.character(packageVersion('Maaslin2'))=='1.24.1',packageDescription('Maaslin2')$RemoteSha=='b4535fa4ed9000f1cd4e552f724a5e969d82b857')
lists<-readRDS(file.path(B,'analysis/figure_release_v1_2026-10-16/analysis_ready/frozen_original_threshold_lists.rds'))
wl[,exact_name:=paste0('s__',gsub(' ','_',scientific_name,fixed=TRUE))]
stopifnot(!anyDuplicated(unique(wl[,.(ncbi_taxon_id,exact_name)])$exact_name))
wmat<-matrix(0,nrow=uniqueN(wl$exact_name),ncol=nrow(wm),dimnames=list(sort(unique(wl$exact_name)),wm$person_key))
wmat[cbind(match(wl$exact_name,rownames(wmat)),match(wl$accession_id,wm$run))]<-wl$relative_abundance
wo<-dcast(oral,species~accession_id,value.var='relative_abundance');om<-as.matrix(wo[,wm$run,with=FALSE]);rownames(om)<-wo$species;colnames(om)<-wm$person_key
shared<-intersect(rownames(wmat),rownames(om));stopifnot(max(abs(wmat[shared,]-om[shared,]))<1e-7)
missing<-setdiff(rownames(om),rownames(wmat));stopifnot(all(om[missing,,drop=FALSE]==0))
wmat<-rbind(wmat,om[missing,,drop=FALSE])
fdw<-data.table(exact_name=rownames(wmat));fdw<-merge(fdw,wf,by='exact_name',all.x=TRUE,sort=FALSE);fdw<-fdw[match(rownames(wmat),exact_name)]
rmat<-as.matrix(rp[,rm$run,with=FALSE]);rownames(rmat)<-paste0('s__',gsub(' ','_',rp$species_name,fixed=TRUE));colnames(rmat)<-rm$person_key
stopifnot(!anyDuplicated(rownames(rmat)),!anyDuplicated(rp$tax_id),max(abs(colSums(rmat)-100))<1e-8)
fdr<-data.table(exact_name=rownames(rmat),ncbi_taxon_id=rp$tax_id)
objs<-list(PRJNA429990=list(metadata=md[project=='PRJNA429990'],raw=wmat,features=fdw,version='GMrepo_MetaPhlAn4.1'),PRJNA893901=list(metadata=md[project=='PRJNA893901'],raw=rmat,features=fdr,version='Centrifuge_Recentrifuge_nt20230104_species_resolved_bacterial_percent'))
for(pr in names(objs)){
 o<-objs[[pr]];o$features[,oral_reference_exact:=exact_name%chin%lists[['1']]]
 o$metadata[,analysis_species_version_v3:=o$version];objs[[pr]]<-o
 fwrite(data.table(exact_name=rownames(o$raw),o$raw,check.names=FALSE),file.path('source_data',paste0(pr,'_percent_matrix.tsv.gz')),sep='\t')
}
saveRDS(objs,'inputs/new_species_objects.rds')
fit_author<-getFromNamespace('fit.data','Maaslin2')
allres<-list();filters<-list()
for(pr in names(objs)){
 o<-objs[[pr]];mm<-o$metadata;prop<-o$raw/100
 fil<-copy(o$features);fil[,`:=`(prevalence=rowMeans(prop>0),variance=apply(prop,1,var))];fil[,retained:=prevalence>.1&variance>0]
 filters[[pr]]<-cbind(project=pr,fil)
 pp<-prop[fil$retained,,drop=FALSE];id<-fil[retained==TRUE];id[,safe_id:=sprintf('F%05d',seq_len(.N))]
 mm[,group:=factor(primary_group_v3,levels=c('HC','IBD'))];met<-data.frame(group=mm$group,row.names=mm$person_key)
 xt<-asin(sqrt(t(pp)));colnames(xt)<-id$safe_id
 cat('New species model',pr,'N',nrow(met),'features',ncol(xt),'\n');flush.console()
 fitted<-fit_author(features=as.data.frame(xt),metadata=met,model='LM',correction='BH',save_models=FALSE,cores=1)
 rr<-as.data.table(fitted$results)[metadata=='group'&value=='IBD'];rr<-rr[match(id$safe_id,feature)]
 stopifnot(!anyNA(rr$feature))
 X<-model.matrix(~group,met);bread<-solve(crossprod(X));beta<-bread%*%crossprod(X,xt);res<-xt-X%*%beta;h<-rowSums((X%*%bread)*X);infl<-as.numeric(X%*%bread[,2]);se3<-sqrt(colSums((res/(1-h))^2*infl^2))
 stopifnot(max(abs(rr$coef-beta[2,]))<1e-10)
 out<-cbind(id,rr[,.(coef,stderr,pvalue=pval)])
 out[,`:=`(project=pr,stage=mm$stage[1],country=mm$country[1],source_version=o$version,covariates='none; individual age/sex unavailable',N=nrow(mm),HC=sum(mm$group=='HC'),IBD=sum(mm$group=='IBD'),HC3_stderr=se3,HC3_pvalue=2*pt(-abs(coef/se3),nrow(mm)-2),mean_HC_pct=rowMeans(o$raw[fil$retained,mm$group=='HC',drop=FALSE]),mean_IBD_pct=rowMeans(o$raw[fil$retained,mm$group=='IBD',drop=FALSE]))]
 out[,`:=`(qvalue=p.adjust(pvalue,'BH'),HC3_qvalue=p.adjust(HC3_pvalue,'BH'))]
 allres[[pr]]<-out
 fwrite(out,file.path('statistics',paste0(pr,'_IBD_species_effects.tsv')),sep='\t',na='NA')
 fwrite(data.table(person_key=rownames(xt),xt,check.names=FALSE),file.path('source_data',paste0(pr,'_AST_model_values.tsv.gz')),sep='\t')
}
new<-rbindlist(allres);fwrite(new,'statistics/new186_IBD_species_effects.tsv',sep='\t',na='NA')
fwrite(rbindlist(filters),'source_data/new_feature_filters.tsv',sep='\t',na='NA')
old6<-file.path(B,'analysis/figure6_integrated_NLD_v1_2026-10-16')
old<-fread(file.path(old6,'source_data/expanded10_reused_species_effects.tsv'))
id<-unique(old[,.(ncbi_taxon_id,exact_name)]);stopifnot(!anyDuplicated(id$ncbi_taxon_id))
new[,identity_eligible:=paste(ncbi_taxon_id,exact_name)%chin%paste(id$ncbi_taxon_id,id$exact_name)]
fwrite(new[,.(project,exact_name,ncbi_taxon_id,identity_eligible)],'source_data/new_meta_identity_coverage.tsv',sep='\t')
add<-new[identity_eligible==TRUE];add[,identity_key:=paste0('NCBI:',ncbi_taxon_id)]
ef<-rbindlist(list(old,add),fill=TRUE);stopifnot(!anyDuplicated(ef[,.(project,identity_key)]))
fwrite(ef,'source_data/expanded12_species_effects.tsv',sep='\t',na='NA')
pool_one<-function(a,se_col='stderr'){
 sc<-1/median(a[[se_col]]);y<-a$coef*sc;se<-a[[se_col]]*sc
 loss<-function(t){v<-se^2+t;w<-1/v;mu<-sum(w*y)/sum(w);.5*(sum(log(v))+log(sum(w))+sum(w*(y-mu)^2))}
 up<-max(var(y),max(se^2),1)*25;g<-c(0,exp(seq(log(1e-12),log(up),length.out=1200)));v<-vapply(g,loss,0.0)
 ix<-which(v[2:(length(v)-1)]<=v[1:(length(v)-2)]&v[2:(length(v)-1)]<=v[3:length(v)])+1L
 cand<-c(0,up);for(j in ix)cand<-c(cand,optimize(loss,c(g[j-1],g[j+1]),tol=1e-12)$minimum)
 tau<-cand[which.min(vapply(cand,loss,0.0))];fit<-rma.uni(yi=y,sei=se,tau2=tau,method='REML',test='knha')
 list(estimate=as.numeric(fit$b)/sc,stderr=fit$se/sc,pvalue=fit$pval,ci_low=fit$ci.lb/sc,ci_high=fit$ci.ub/sc,tau2=tau/sc^2,I2=fit$I2,Q_pvalue=fit$QEp)
}
metas<-list()
for(scope in c('expanded12_cross_profiler_support','without_Russia11')){
 e<-copy(ef);if(scope=='without_Russia11')e<-e[project!='PRJNA893901']
 keys<-e[is.finite(coef)&is.finite(stderr)&stderr>0&is.finite(HC3_stderr)&HC3_stderr>0,.(k=.N),by=identity_key][k>=3,identity_key]
 rr<-lapply(keys,function(key){
  a<-e[identity_key==key&is.finite(coef)&is.finite(stderr)&stderr>0&is.finite(HC3_stderr)&HC3_stderr>0]
  f<-pool_one(a);f3<-pool_one(a,'HC3_stderr');names(f3)<-paste0('HC3_',names(f3))
  cbind(data.table(identity_key=key,exact_name=a$exact_name[1],oral_reference_exact=a$oral_reference_exact[1],k=nrow(a),N=sum(a$N),HC=sum(a$HC),IBD=sum(a$IBD)),as.data.table(f),as.data.table(f3),data.table(mean_HC_pct=weighted.mean(a$mean_HC_pct,a$HC),mean_IBD_pct=weighted.mean(a$mean_IBD_pct,a$IBD),mean_all_pct=sum(a$mean_HC_pct*a$HC+a$mean_IBD_pct*a$IBD)/sum(a$N),positive_cohorts=sum(a$coef>0),negative_cohorts=sum(a$coef<0),projects=paste(sort(a$project),collapse=';'),scope=scope))
 })
 z<-rbindlist(rr);z[,`:=`(qvalue=p.adjust(pvalue,'BH'),HC3_qvalue=p.adjust(HC3_pvalue,'BH'))];metas[[scope]]<-z
}
metas$original10_reused<-fread(file.path(old6,'statistics/expanded10_species_REML.tsv'));metas$original10_reused[,scope:='original10_reused']
meta<-rbindlist(metas,fill=TRUE);fwrite(meta,'statistics/species_meta_all_sensitivities.tsv',sep='\t',na='NA')
fwrite(metas[[1]],'f6/statistics/expanded10_species_REML.tsv',sep='\t',na='NA')
fwrite(meta[,.(tests=.N,FDR=sum(qvalue<.05),HC3_FDR=sum(HC3_qvalue<.05),oral_tests=sum(oral_reference_exact),oral_FDR=sum(oral_reference_exact&qvalue<.05)),by=scope],'statistics/species_meta_summary.tsv',sep='\t')
write_json(list(status='completed_extension_species_only',new_samples=186,new_verified_people=0,cross_profiler_support=TRUE,model_package='Maaslin2',version='1.24.1',commit=packageDescription('Maaslin2')$RemoteSha),'f6/statistics/EXPANDED_COMPLETE.json',pretty=TRUE,auto_unbox=TRUE)
saveRDS(list(new_objects=objs,effects=ef,metas=metas),'inputs/species_extension_fits.rds')
capture.output(sessionInfo(),file='logs/01_sessionInfo.txt')
print(fread('statistics/species_meta_summary.tsv'))
