a=fread(paste0(L,'statistics/Figure1_EF_sample_alpha_diversity.tsv'))
a[,species_count:=observed_genera_rarefied_5000]
v=eval(expr('build_stage_violin'))
pp=list();qq=list();rr=list();dd=list();out=list();disp=list()
small=function(p,f,w,h){svglite::svglite(paste0('tmp/',f,'.svg'),width=w,height=h);print(p+theme_void()+theme(legend.position='none',plot.margin=margin(0,0,0,0))+labs(title=NULL));dev.off()}
for(ss in c('oral','gut')){
 d=a[site==ss];lab=if(ss=='oral')'Oral' else 'Gut'
 u=d[,.(n=.N),by=.(country,stage)][order(stage,-n)]
 u[,iso:=paste0(sub('United States of America','USA',country),' (',n,')')]
 expanded_colors=setNames(stage_colors[u$stage],u$iso)
 country_diversity_df=merge(d,u);country_diversity_df$iso=factor(country_diversity_df$iso,levels=rev(u$iso))
 stopifnot(nrow(country_diversity_df)==nrow(d))
 for(j in 1:3){
  val=c('shannon','simpson','species_count')[j];xl=c('Shannon','Simpson','Genera at 5,000 reads')[j]
  tmp=eval(expr(paste0('p_s',22+j)))+coord_cartesian()+labs(x=xl,title=lab)+sty
  if(j!=1)tmp=tmp+theme(axis.text.y=element_blank())
  pp[[length(pp)+1]]=tmp
  r=copy(d);r$depth='Full';r$y=r[[if(j==3)'observed_genera' else val]]
  r2=copy(r);r2$depth='5,000';r2$y=r2[[if(j==3)val else paste0(val,'_5k')]]
  b=rbind(r,r2);b[,y:=as.numeric(y)];b[,depth:=factor(depth,levels=c('Full','5,000'))]
  out[[length(out)+1]]=b[,.(metric=if(j==3)'genera' else val,n=.N,median=median(y),q1=quantile(y,.25),q3=quantile(y,.75)),by=.(site,stage,depth)]
  qq[[length(qq)+1]]=v(b,'y',if(j==3)'Observed genera' else xl,TRUE)+facet_grid(depth~.)+labs(title=lab,y=NULL)+sty
  rr[[length(rr)+1]]=v(d[disease_group!='Control'],val,xl,TRUE)+labs(title=lab,y=NULL)+sty
 }
 small(v(d,'shannon','',TRUE),paste0(ss,'alpha'),1.1,.8)
 obj=readRDS(paste0(L,'cache/final_',ss,'_ordination.rds'))
 points.annotated=data.frame(mds1=obj$scores[,1],mds2=obj$scores[,2],stage=obj$metadata$stage)
 xlims=range(points.annotated$mds1);ylims=range(points.annotated$mds2);nmds=list(eigen=obj$variance_percent);eigen_total=1
 pc=eval(expr('p_i_scatter'))
 small(pc,paste0(ss,'beta'),1.5,.52)
 mat=obj$scores;s=obj$metadata$stage;stopifnot(ncol(mat)==3)
 ds=numeric(nrow(mat))
 for(st in names(stage_colors)){
  idx=which(s==st);y=mat[idx,]
  f=function(z) sum(sqrt(rowSums(sweep(y,2,z)^2)))
  op=optim(colMeans(y),f,method='BFGS',control=list(reltol=1e-12))
  stopifnot(op$convergence==0);ds[idx]=sqrt(rowSums(sweep(y,2,op$par)^2))
 }
 tmp=data.table(stage=s,distance=ds)
 disp[[ss]]=tmp[,.(site=ss,n=.N,mean=mean(distance),median=median(distance)),by=stage]
 dd[[length(dd)+1]]=pc+labs(title=lab,x='PCoA 1',y='PCoA 2')+sty+theme(legend.position='none')
 dd[[length(dd)+1]]=v(tmp,'distance','Distance to spatial median',TRUE)+labs(title=lab,y=NULL)+sty
}
put(rbindlist(out),"T03_depth")
