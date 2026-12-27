source("01_lock_inputs.R")
suppressPackageStartupMessages({library(metafor);library(coin)})
load_assignment <- function(path,name) {
  ex <- Filter(function(x) is.call(x) && identical(x[[1]],as.name("<-")) &&
                 identical(x[[2]],as.name(name)),as.list(parse(path)))
  stopifnot(length(ex)==1L)
  eval(ex[[1]],envir=.GlobalEnv)
  writeLines(deparse(ex[[1]],width.cutoff=120),file.path("references",paste0(name,"_executed.R")))
}
ose_src <- source_path("final_figures1_5_2026-10-16/06_update_Figure5_data.R")
sp_src <- file.path(F,"01_species_models.R")
load_assignment(ose_src,"pool")
load_assignment(sp_src,"pool_one")
scopes <- c("Adult core","Extended support")
stages <- c("Overall",paste("Stage",1:3))
e5 <- fread(file.path(F,"f15/statistics/Figure5_final_cohort_effects.tsv"))
target <- "PRJNA398089"
for (cc in c("IBD","CD","UC")) {
  a <- copy(mem[project==target & comparison==cc])
  a[,comparison_group:=factor(comparison_group,levels=c("HC",cc))]
  a[,sex:=factor(sex)]
  fit <- lm(log10(oes_pct+1e-4)~comparison_group+age+sex,data=a)
  stopifnot(nobs(fit)==nrow(a),length(coef(fit))==4L)
  b <- coef(summary(fit))[2,]
  x <- model.matrix(fit)
  v <- solve(crossprod(x))
  se3 <- sqrt(sum(((resid(fit)/(1-hatvalues(fit)))*(x%*%v[,2]))^2))
  e5[project==target & comparison==cc, c("N","HC","case_n","estimate","stderr","ci_low","ci_high",
        "pvalue","HC3_stderr","HC3_pvalue","df") :=
       list(nrow(a),sum(a$comparison_group=="HC"),sum(a$comparison_group==cc),b[1],b[2],
            confint(fit)[2,1],confint(fit)[2,2],b[4],se3,2*pt(-abs(b[1]/se3),df.residual(fit)),df.residual(fit))]
}
e5[, qvalue:=p.adjust(pvalue,"BH")]
e5[, HC3_qvalue:=p.adjust(HC3_pvalue,"BH")]
write_tsv(e5,"statistics/Figure5_cohort_effects.tsv")

res5 <- list()
for (layer in scopes) for (st in stages) for (cc in c("IBD","CD","UC")) {
  x <- e5[comparison==cc]
  if (layer==scopes[1]) x <- x[!project %chin% c("PRJNA429990","NLD_Vila_LifeLines_comparison")]
  if (st!="Overall") x <- x[stage==st]
  if (nrow(x)>=2L) y <- pool(x,cc,layer)
  else if (nrow(x)==1L) y <- x[,.(comparison,scope=layer,k=1L,N,HC,case_n,estimate,stderr,ci_low,ci_high,pvalue, I2=NA_real_,tau2=NA_real_)]
  else y <- data.table(comparison=cc,scope=layer,k=0L,N=0L,HC=0L,case_n=0L,estimate=NA_real_,
                       stderr=NA_real_,ci_low=NA_real_,ci_high=NA_real_,pvalue=NA_real_,I2=NA_real_,tau2=NA_real_)
  y[,c("stage","countries","projects","estimate_role") :=
      list(st,uniqueN(x$country),paste(sort(x$project),collapse=";"),
           if (nrow(x)>=2L) "REML/KH" else if(nrow(x)) "Single cohort" else "Not estimable")]
  res5[[length(res5)+1L]] <- y
}
o5 <- rbindlist(res5)
o5[,qvalue:=p.adjust(pvalue,"BH"),by=.(scope,stage)]
write_tsv(o5,"statistics/Figure5_overall_stage.tsv")

e6 <- fread(file.path(F,"source_data/expanded12_species_effects.tsv"))
hmp <- fread(file.path(P,"Figure6_HMP_species_age_conflict_sensitivity.tsv"))
stopifnot(all(hmp$identity_key %in% e6[project==target,identity_key]),all(hmp$N==64L))
old_hmp <- e6[project==target]
obj <- readRDS(source_path("harmonized_IBD_DA_v1_2026-10-15/analysis_ready/PRJNA398089_species.rds"))
md <- obj$metadata[!person_key %chin% hold & complete.cases(age,sex) &
                    primary_group_v3 %chin% c("HC","IBD")]
stopifnot(nrow(md)==64L,sum(md$primary_group_v3=="HC")==14L,all(md$person_key %chin% colnames(obj$proportion)))
fs <- as.data.table(obj$features)
ix <- match(paste(hmp$ncbi_taxon_id,hmp$exact_name),paste(fs$ncbi_taxon_id,fs$exact_name))
stopifnot(!anyNA(ix),!anyDuplicated(ix),all(fs$feature_id[ix] %chin% rownames(obj$proportion)))
pm <- obj$proportion[fs$feature_id[ix],md$person_key,drop=FALSE]
hmp[,mean_HC_pct:=rowMeans(pm[,md$primary_group_v3=="HC",drop=FALSE])*100]
hmp[,mean_IBD_pct:=rowMeans(pm[,md$primary_group_v3=="IBD",drop=FALSE])*100]
hmp[,HC3_pvalue:=2*pt(-abs(coef/HC3_stderr),64L-4L)]
write_tsv(e6[project==target & !identity_key %chin% hmp$identity_key,.(identity_key,exact_name,
   reason="no_longer_passes_prespecified_cohort_feature_filter_after_age_hold")],
   "statistics/Figure6_removed_hmp_features.tsv")
e6 <- rbindlist(list(e6[project!=target],hmp),use.names=TRUE,fill=TRUE)
e6[country=="China",country:="CHN"]
e6[country=="Russia",country:="RUS"]
e6 <- e6[is.finite(coef)&is.finite(stderr)&stderr>0&is.finite(HC3_stderr)&HC3_stderr>0]
stopifnot(!anyDuplicated(e6[,.(identity_key,project)]))
write_tsv(e6,"statistics/Figure6_cohort_effects.tsv")
res6 <- list()
for (layer in scopes) {
  x <- copy(e6)
  if (layer==scopes[1]) x <- x[!project %chin% c("PRJNA429990","PRJNA893901","NLD_Vila_LifeLines_comparison")]
  # Preserve the existing overall family rule; stages inherit the same candidate identities.
  keys <- x[, .N, by=identity_key][N>=3L,identity_key]
  for (st in stages) {
    g <- if(st=="Overall") x else x[stage==st]
    g <- g[identity_key %chin% keys]
    z <- rbindlist(lapply(split(g,by="identity_key",keep.by=TRUE),function(a) {
      if (nrow(a)>=2L) {
        f <- pool_one(a)
        h <- pool_one(a,"HC3_stderr")
      } else {
        # Source effect file records the fit adjustment, so derive its residual degrees of freedom.
        p <- if (is.na(a$covariates) || !nzchar(a$covariates) || grepl("^none",a$covariates)) 2L else if (grepl("age;sex",a$covariates)) 4L else
          if (grepl("^sex|^age",a$covariates)) 3L else NA_integer_
        if (is.na(p)) stop("Unrecognised adjustment: ",a$covariates)
        df <- a$N-p
        single <- function(se) list(estimate=a$coef,stderr=se,pvalue=2*pt(-abs(a$coef/se),df),
                                     ci_low=a$coef-qt(.975,df)*se,ci_high=a$coef+qt(.975,df)*se)
        f <- single(a$stderr)
        h <- single(a$HC3_stderr)
      }
      names(h) <- paste0("HC3_",names(h))
      cbind(data.table(identity_key=a$identity_key[1], exact_name=a$exact_name[1],
        oral_reference_exact=a$oral_reference_exact[1],k=nrow(a),N=sum(a$N),HC=sum(a$HC),case_n=sum(a$IBD),
        countries=uniqueN(a$country),projects=paste(sort(a$project),collapse=";"),
        mean_HC_pct=weighted.mean(a$mean_HC_pct,a$HC),
        mean_IBD_pct=weighted.mean(a$mean_IBD_pct,a$IBD),
        mean_all_pct=sum(a$mean_HC_pct*a$HC+a$mean_IBD_pct*a$IBD)/sum(a$N),
        estimate_role=if(nrow(a)>=2L) "REML/KH" else "Single cohort"),
        as.data.table(f),as.data.table(h))
    }),fill=TRUE)
    z[, qvalue:=p.adjust(pvalue,"BH")]
    z[, HC3_qvalue:=p.adjust(HC3_pvalue,"BH")]
    z[,c("scope","stage"):=list(layer,st)]
    res6[[length(res6)+1L]] <- z
    cat("Species meta:",layer,st,nrow(z),"species\n");flush.console()
  }
}
write_tsv(rbindlist(res6,fill=TRUE),"statistics/Figure6_overall_stage.tsv")
cat("Association stages complete.\n")
