if (Sys.getenv("HROM_REUSE_LOCK")!="1") source("01_lock_inputs.R")
if (Sys.getenv("HROM_REUSE_LOCK")=="1") {
  A <- normalizePath("..",winslash="/")
  B <- dirname(A)
  .libPaths(c(file.path(B,"tools/R_library"),file.path(B,"tools/R_library_r441"),.libPaths()))
  suppressPackageStartupMessages(library(data.table))
  setDTthreads(1)
  W <- file.path(A,"shotgun_final_intake_2026-12-05")
  N <- file.path(A,"figure6_integrated_NLD_v1_2026-10-16")
  hold <- readRDS("source_data/locked_analysis_inputs.rds")$excluded
  write_tsv <- function(x,p) fwrite(x,p,sep="\t",na="NA")
}
suppressPackageStartupMessages(library(coin))
for (f in c("analyze_pathways_blocked","prepare_blocked_data","blocked_wilcox_p")) {
  src <- file.path(N,"references",paste0("executed_",f,".R"))
  if (Sys.getenv("HROM_REUSE_LOCK")!="1") stopifnot(file.copy(src,file.path("references",basename(src)),overwrite=TRUE))
  source(src)
}
x <- readRDS("source_data/locked_analysis_inputs.rds")
fit_manifest <- fread("source_data/figure7_function_members.tsv")
fit_manifest[,cluster_id:=person_key]
fit_manifest[x$ped,on="person_key",cluster_id:=i.cluster_id]
overall <- x$function_overall[,.(pathway,person_key,project,stage,disease,abund)]
candidate <- fread(file.path(N,"source_data/expanded1774_candidate_function_long.tsv.gz"))
candidate <- candidate[!person_key %chin% hold]
stopifnot(uniqueN(overall$person_key)==1814L,uniqueN(candidate$person_key)==1772L)

ped_total <- fread(file.path(W,"Ijaz25_overall_pathways.tsv"))
ped_pairs <- fread(file.path(W,"Ijaz25_species_pathway_pairs.tsv"))
ij <- function(d,pw,value) {
  ans <- data.table(pathway=pw,sample_id=d$sample_id,abund=value)
  merge(ans,x$ped[,.(sample_id,person_key,project,stage,disease)],by="sample_id")[,sample_id:=NULL]
}
it <- ij(ped_total,ped_total$feature,ped_total$relative_fraction)
# Compare case-control function on an identical, label-blind pair dictionary.
pairmap <- fread(file.path(N,"source_data/expanded_candidate_shared_pairmap.tsv"))
pair <- fread(file.path(N,"source_data/expanded1774_candidate_pair_long.tsv.gz"))[!person_key %chin% hold]
stopifnot(setequal(unique(pair$pathway),pairmap$pair))
ip <- ij(ped_pairs,ped_pairs$feature,ped_pairs$fraction_of_sample_overall_pathway_mass)
common <- intersect(pairmap$pair,ip[!is.na(abund),unique(pathway)])
stopifnot(length(common)==373L)
shared <- rbindlist(list(pair[,.(pathway,person_key,project,stage,disease,abund)],ip),use.names=TRUE)[pathway %chin% common]
cand_common <- merge(shared,pairmap[,.(key=pair,pw=pathway)],by.x="pathway",by.y="key")
cand_common <- cand_common[, .(abund=sum(abund)),by=.(pathway=pw,person_key,project,stage,disease)]
adult_den <- candidate[,.(pathway,person_key,den=all_stratified_raw/full_overall_mass)]
ped_den <- merge(ped_pairs[,.(sample_id,pathway=sub("[|].*$","",feature),
  ratio=fraction_of_reported_pathway_strata,normalized=fraction_of_sample_overall_pathway_mass)],
  x$ped[,.(sample_id,person_key)],by="sample_id")
ped_den <- ped_den[is.finite(ratio)&ratio>0,.(den=median(normalized/ratio)),by=.(pathway,person_key)]
ds <- rbindlist(list(adult_den,ped_den))
cand_share <- merge(copy(cand_common),ds,by=c("pathway","person_key"),all.x=TRUE)
cand_share[,abund:=ifelse(is.finite(den)&den>0,abund/den,NA_real_)]
stopifnot(all(cand_share$abund<=1+1e-8,na.rm=TRUE))
scope_list <- list(
  list(scope="Adult core",data=overall[project!="NLD_Vila_LifeLines_comparison"],metric="Total abundance"),
  list(scope="Extended support",data=overall,metric="Total abundance"),
  list(scope="Extended plus pediatric",data=rbindlist(list(overall,it),use.names=TRUE),metric="Total abundance"),
  list(scope="Adult core",data=candidate[project!="NLD_Vila_LifeLines_comparison",
    .(pathway,person_key,project,stage,disease,abund=candidate_normalized_abundance)],metric="Candidate abundance"),
  list(scope="Extended support",data=candidate[,.(pathway,person_key,project,stage,disease,abund=candidate_normalized_abundance)],metric="Candidate abundance"),
  list(scope="Extended plus pediatric",data=cand_common,metric="Candidate abundance, shared pairs"),
  list(scope="Adult core",data=candidate[project!="NLD_Vila_LifeLines_comparison",
    .(pathway,person_key,project,stage,disease,abund=candidate_reported_stratified_share)],metric="Candidate share"),
  list(scope="Extended support",data=candidate[,.(pathway,person_key,project,stage,disease,abund=candidate_reported_stratified_share)],metric="Candidate share"),
  list(scope="Extended plus pediatric",data=cand_share[,.(pathway,person_key,project,stage,disease,abund)],
       metric="Candidate share, shared pairs")
)
if (Sys.getenv("HROM_REUSE_LOCK")!="1") write_tsv(ped_den,"source_data/Ijaz_positive_share_denominator.tsv")

# Bootstrap the same descriptive case-minus-control mean difference shown by
# the published chart; sample weights are generated once per cohort and stage.
draws <- 1000L
boot_weights <- function(md) {
  w <- matrix(0,nrow(md),draws)
  for (ind in split(seq_len(nrow(md)),md$project)) {
    if (md$project[ind[1]]!="PRJEB18780") {
      for (ix in split(ind,md$disease[ind])) w[ix,] <- rmultinom(draws,length(ix),rep(1,length(ix)))
    } else {
      fam <- factor(md$cluster_id[ind])
      counts <- rmultinom(draws,nlevels(fam),rep(1,nlevels(fam)))
      w[ind,] <- counts[as.integer(fam),,drop=FALSE]
    }
  }
  w
}
valid_input <- function(y) {
  y <- y[is.finite(abund)]
  k <- y[,.(classes=uniqueN(disease)),by=.(pathway,project)][classes==2L,.(pathway,project)]
  y[k,on=.(pathway,project),nomatch=0L]
}
calc <- function(d,sc,met,st) {
  y <- valid_input(if(st=="Overall") d else d[stage==st])
  if (met!="Total abundance") {
    gate <- y[,.(prevalence=mean(abund>0),variance=var(abund)),by=pathway]
    y <- y[pathway %chin% gate[prevalence>=.05&is.finite(variance)&variance>0,pathway]]
  }
  counts <- y[, .(N=.N,HC=sum(disease=="HC"),case_n=sum(disease=="IBD"),k=uniqueN(project),
                 mean_case=mean(abund[disease=="IBD"]),mean_control=mean(abund[disease=="HC"])),by=pathway]
  y <- y[pathway %chin% counts[HC>=2L&case_n>=2L,pathway]]
  counts <- counts[pathway %chin% unique(y$pathway)]
  if (!nrow(y)) return(NULL)
  stopifnot(!anyDuplicated(y[,.(person_key,pathway)]))
  md <- unique(y[,.(person_key,project,disease)])
  md <- merge(md,fit_manifest[,.(person_key,cluster_id,country)],by="person_key",all.x=TRUE)
  stopifnot(!anyNA(md$cluster_id),!anyDuplicated(md$person_key))
  z <- matrix(NA_real_,nrow(counts),nrow(md),dimnames=list(counts$pathway,md$person_key))
  z[cbind(match(y$pathway,rownames(z)),match(y$person_key,colnames(z)))] <- y$abund
  w <- boot_weights(md)
  valid <- !is.na(z)
  z[!valid] <- 0
  mean_b <- function(g) {
    ii <- which(md$disease==g)
    num <- z[,ii,drop=FALSE]%*%w[ii,,drop=FALSE]
    den <- (1*valid[,ii,drop=FALSE])%*%w[ii,,drop=FALSE]
    den[den==0] <- NA_real_
    num/den
  }
  delta <- mean_b("IBD")-mean_b("HC")
  ci <- t(apply(delta,1,quantile,c(.025,.975),na.rm=TRUE))
  counts[,estimate:=(mean_case-mean_control)*100]
  counts[,ci_low:=ci[,1]*100]
  counts[,ci_high:=ci[,2]*100]
  counts[,bootstrap_valid:=rowSums(is.finite(delta))]
  counts[,pvalue:=NA_real_]
  # The author's function purposefully does not test contrasts from one block;
  # family-structured pediatric comparisons are displayed with bootstrap CIs only.
  if (sc!="Extended plus pediatric" || !any(y$project=="PRJEB18780")) {
    dy <- copy(y[pathway %chin% counts[k>=2L,pathway]])
    if (nrow(dy)) {
      stats <- analyze_pathways_blocked(dy,"disease","HC","IBD","project")
      if (nrow(stats)) {
        tmp <- merge(stats[,.(pathway,diff)],counts[,.(pathway,estimate)],by="pathway")
        stopifnot(all(abs(tmp$diff*100-tmp$estimate)<1e-10))
        counts[stats,on="pathway",pvalue:=(round(i.pval*10000)+1)/10001]
      }
    }
  }
  counts[,qvalue:=p.adjust(pvalue,"BH")]
  counts[,scope:=sc]
  counts[,stage:=st]
  counts[,metric:=met]
  block_counts <- y[, .(countries=uniqueN(md$country[match(person_key,md$person_key)]),
                        projects=paste(sort(unique(project)),collapse=";")),by=pathway]
  counts[block_counts,on="pathway",c("countries","projects"):=list(i.countries,i.projects)]
  counts[,estimate_role:=ifelse(k==1L,"Single cohort","Pooled descriptive difference")]
  counts
}
stages <- c("Overall",paste("Stage",1:3))
jobs <- list()
for (xv in scope_list) for (st in stages) {
  jobs[[length(jobs)+1L]] <- list(xv$data,xv$scope,xv$metric,st)
}
ped_metrics <- c("Total abundance","Candidate abundance, shared pairs","Candidate share, shared pairs")
di <- 0L
for (d in list(it,cand_common[project=="PRJEB18780"],cand_share[project=="PRJEB18780"])) {
  di <- di+1L
  jobs[[length(jobs)+1L]] <- list(d,"Pediatric support only",ped_metrics[di],"Stage 3")
}
run_task <- function(i) {
  set.seed(20261205L+i)
  do.call(calc,jobs[[i]])
}
ix <- commandArgs(trailingOnly=TRUE)
part_files <- sprintf("statistics/function_parts/job_%02d.rds",seq_along(jobs))
if (length(ix) && ix[1]!="combine") {
  js <- as.integer(ix)
  stopifnot(!anyNA(js),all(js %in% seq_along(jobs)))
  dir.create("statistics/function_parts",showWarnings=FALSE)
  for (i in js) {
    y <- run_task(i)
    out_file <- part_files[i]
    tmp <- paste0(out_file,".writing")
    saveRDS(y,tmp)
    stopifnot(file.rename(tmp,out_file))
    cat("Function job",i,if(is.null(y))0L else nrow(y),"features\n")
  }
  quit(save="no")
}
out <- if(length(ix)) lapply(part_files,readRDS) else lapply(seq_along(jobs),run_task)
z <- rbindlist(out,fill=TRUE)
stopifnot(nrow(z)>0L,!anyDuplicated(z[,.(scope,stage,metric,pathway)]),
          all(z$N==z$HC+z$case_n),all(z$bootstrap_valid<=draws),
          all(is.na(z[k==1L,pvalue])))
write_tsv(z,"statistics/Figure7_overall_stage.tsv")
cat("Functional analyses complete.\n")
