options(stringsAsFactors=FALSE)
here <- normalizePath(".",winslash="/")
base <- "@PROJECT@"
.libPaths(c(file.path(base,"tools/R_library"),file.path(base,"tools/R_library_r441"),.libPaths()))
suppressPackageStartupMessages({library(data.table);library(coin);library(digest)})
old <- file.path(base,"analysis/final_figures1_5_2026-10-16")
ext <- file.path(base,"analysis/figures1_8_extension_v2_2026-10-16/f15")
stage_dir <- file.path(here,"draw_oes")
for (d in c("inputs","source_data","statistics","adapted_scripts","references","figures","logs")) {
 dir.create(file.path(stage_dir,d),recursive=TRUE,showWarnings=FALSE)
}
x <- readRDS("source_data/locked_analysis_inputs.rds")
scores <- x$oes[project %chin% x$core$project]
effects <- fread("statistics/Figure5_cohort_effects.tsv")[project %chin% x$core$project]
effects[,qvalue:=p.adjust(pvalue,"BH")]
meta <- fread("statistics/Figure5_overall_stage.tsv")[scope=="Adult core" & stage=="Overall"]
z <- scores[,.(pathway=as.character(threshold),sample=person_key,project,disease=group,abund=oes_pct/100)]
source("references/executed_analyze_pathways_blocked.R")
set.seed(2026120507)
bt <- analyze_pathways_blocked(z,"disease","HC","IBD","project")
bt[,pval:=(round(pval*10000)+1)/10001]
bt[,fdr:=p.adjust(pval,"BH")]
long <- fread(file.path(ext,"source_data/Figure5F_final_species_abundance.tsv.gz"))
long <- long[person_key %chin% x$core$person_key]
ROOT <- stage_dir
fn <- file.path(old,"06_update_Figure5_data.R")
body <- readLines(fn,warn=FALSE)
lo <- grep("long[,transformed_abundance",body,fixed=TRUE)
hi <- grep("saveRDS(list(scores=scores",body,fixed=TRUE)
stopifnot(length(lo)==1L,length(hi)==1L,lo<hi)
writeLines(body[lo:(hi-1L)],"references/Figure5F_actual_source_reused.R")
source("references/Figure5F_actual_source_reused.R")
saveRDS(list(scores=scores,effects=effects,meta=meta,blocked=bt,species_long=long,species_qc=qc,
 species_effects=spres,eligibility=rbindlist(elig)),file.path(stage_dir,"inputs/Figure5_final_data.rds"))
plot_path <- file.path(old,"07_render_Figure5.R")
t <- paste(readLines(plot_path,warn=FALSE),collapse="\n")
replace <- function(txt,a,b) {stopifnot(grepl(a,txt,fixed=TRUE));sub(a,b,txt,fixed=TRUE)}
t <- replace(t,"ROOT<-file.path(B,'analysis/final_figures1_5_2026-10-16')",paste0("ROOT<-'",stage_dir,"'"))
t <- replace(t,"for(ext in c('png','pdf','svg'))","for(ext in 'svg')")
t <- replace(t,"export(figure5,'Figure5_final_data',183,315)",paste0(
 "figure5 <- cowplot::plot_grid(cowplot::plot_grid(pA + labs(title=NULL,subtitle=NULL), ",
 "pD + labs(title=NULL,subtitle=NULL), pB + labs(title=NULL,subtitle=NULL),nrow=1,labels=c('A','B','C')),",
 "cowplot::plot_grid(pC_forest + labs(title=NULL,subtitle=NULL),pE + labs(title=NULL,subtitle=NULL),",
 "nrow=1,labels=c('D','E')),pF_composite + patchwork::plot_annotation(title=NULL,subtitle=NULL),",
 "ncol=1, rel_heights=c(1,1.1,1.1),labels=c('','','F'))\nexport(figure5,'Figure5_final_data',185,247)"))
t <- strsplit(t,"writeLines(c('Figure5 A-F historical",fixed=TRUE)[[1]][1]
writeLines(t,"references/Figure5_historical_plot_adapted.R")
source("references/Figure5_historical_plot_adapted.R")
stopifnot(file.copy(file.path(stage_dir,"figures/Figure5/Figure5_final_data.svg"),"figures/Figure5.svg",overwrite=TRUE))
fwrite(data.table(source=c(fn,plot_path,ref),sha256=vapply(c(fn,plot_path,ref),function(p) digest(file=p,algo="sha256"),"")),
       "references/Figure5_actual_sources.tsv",sep="\t")
cat("Figure 5 drew strict adult inputs only. Stage 1 UC is not estimated in the core.\n")
