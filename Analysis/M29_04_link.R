suppressPackageStartupMessages(library(data.table))
setDTthreads(2)
d=readRDS("tmp/checked.rds")
a=normalizePath("../../..",winslash="/")
r=readRDS(file.path(a,"figure_release_v1_2026-10-16/analysis_ready/formal_species_objects.rds"))
f=file.path(a,"manuscript_local_freeze_2026-12-05/source_data")
m=fread(file.path(f,"locked_adult_clinical_roster.tsv"))[final_role=='verified_adult_core']
fm=fread(file.path(a,'oral_gut_IBD_function_v1_2026-10-15/source_data/functional284_IBD_HC_manifest.tsv'))
ix=match(d$roster$person_key,m$person_key)
iy=match(d$roster$person_key,fm$person_key)
stopifnot(!anyNA(ix),!anyNA(iy),!anyDuplicated(fm$person_key),all(m$sample_id[ix]==fm$sample_id[iy]),all(m$project[ix]==fm$project[iy]),all(m$primary_group_v3[ix]==d$roster$disease))
print(table(m$analysis_species_version_v3[ix],fm$version[iy]))
print(table(fm$project[iy],fm$version[iy]))
n6=fread(file.path(f,"Adult_core_Figure6_B_oral_species_display.tsv"))
sig=fread("results/signals.tsv")[panel=="F5F_shared8"&omitted=="none"]
tx=d$stat[shared>0,species]
long=d$dat[pair%chin%d$pm$pair]
lst=list()
for(pr in unique(d$roster$project)){
 o=r[[pr]]
 md=d$roster[project==pr]
 ids=match(md$person_key,o$metadata$person_key)
 stopifnot(!anyNA(ids))
 for(taxon in tx){
  raw=as.numeric(o$raw[match(taxon,o$features$exact_name),ids])
  z=long[project==pr&species==taxon,.(any_function=any(num>0),n_pw=sum(num>0)),by=person_key]
  ok=z$any_function[match(md$person_key,z$person_key)]
  stopifnot(!anyNA(ok),all(is.finite(raw)))
  match_target=taxon;e=n6[match(match_target,exact_name)]
  stopifnot(nrow(e)==1,e$exact_name==taxon)
  in6=pr%chin%strsplit(e$projects,';',fixed=TRUE)[[1]]
  lst[[length(lst)+1L]]=data.table(species=taxon,project=pr,stage=md$stage[1],in_F6_estimate=in6,n=length(ids),stool_species_positive=sum(raw>0),attributed_pathway_positive=sum(ok),both_positive=sum(raw>0&ok),functional_only=sum(ok&raw==0),species_only=sum(!ok&raw>0),neither=sum(!ok&raw==0),F6_q=e$qvalue)
 }
}
s=rbindlist(lst)
fwrite(s,"results/matched_stool_evidence.tsv",sep='\t')
print(s[species=='s__Fusobacterium_nucleatum'])
u=long[,.(contributors=sum(num>0),n_projects_with_signal=uniqueN(project[num>0]),case_positive=sum(num>0&disease=="IBD"),control_positive=sum(num>0&disease=="HC"),case_mean_pp=100*mean(num[disease=="IBD"]/mass[disease=="IBD"]),control_mean_pp=100*mean(num[disease=="HC"]/mass[disease=="HC"])),by=.(species,pathway)]
stopifnot(nrow(sig)>0)
res=fread('results/estimates.tsv')[panel=='F5F_shared8'&omitted=='none']
u[,combined_abundance_q:=res[metric=='Candidate abundance',qvalue][match(pathway,res[metric=='Candidate abundance',pathway])]]
u[,combined_share_q:=res[metric=='Candidate share',qvalue][match(pathway,res[metric=='Candidate share',pathway])]]
u[,difference_pp:=case_mean_pp-control_mean_pp]
fwrite(u,'results/contribution_decomposition.tsv',sep='\t',na='NA')
print(u[species=='s__Fusobacterium_nucleatum'&n_projects_with_signal==3,.(pathway,contributors,case_positive,control_positive,combined_abundance_q,combined_share_q)])
print(u[combined_abundance_q<.05,.(pairs=.N,nonzero=sum(contributors>0),higher=sum(difference_pp>0)),by=species])
print(u[combined_abundance_q<.05&species=='s__Fusobacterium_nucleatum',range(contributors)])
check=u[,.(recomposed=sum(difference_pp)),by=pathway]
j=merge(res[metric=='Candidate abundance'],check,by='pathway')
stopifnot(nrow(j)==162,max(abs(j$estimate-j$recomposed))<1e-9)

