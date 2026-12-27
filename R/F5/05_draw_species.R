options(stringsAsFactors=FALSE,scipen=999)
here <- normalizePath(".",winslash="/")
base <- "@PROJECT@"
.libPaths(unique(c(file.path(base,"tools/R_library"),file.path(base,"tools/R_library_r441"),.libPaths())))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest);library(ggplot2)
  library(cowplot);library(patchwork);library(dplyr);library(tidyr);library(viridis);library(stringr);library(svglite)})
component_dir <- file.path(base, "R/components")
author <- file.path(component_dir, "species.R")
p4 <- parse(author,encoding="UTF-8")
execute <- function(parsed,n) {
  hits <- Filter(function(e) is.call(e) && length(e)>=3L && is.symbol(e[[2]]) &&
      as.character(e[[1]]) %in% c("<-","=") && as.character(e[[2]])==n,as.list(parsed))
  stopifnot(length(hits)>=1L)
  eval(hits[[1]],envir=.GlobalEnv)
  writeLines(deparse(hits[[1]],width.cutoff=120),file.path("references",paste0("actually_executed_",n,".R")))
}
theme_set(theme_bw(base_family="sans",base_size=7))
source(file.path(component_dir, "panel_theme.R"))
export <- function(p,stem,w,h) {
  svglite(file.path("figures",paste0(stem,".svg")),width=w/25.4,height=h/25.4,bg="white")
  print(p)
  invisible(dev.off())
}
heading <- function(letter,title) ggdraw()+draw_label(letter,x=.008,y=.50,hjust=0,size=11,fontface="bold")
provenance <- list()
source(file.path(component_dir, "plot_species.R"))
z <- fread("statistics/Figure6_overall_stage.tsv")[stage=="Overall"]
stopifnot(all(is.finite(z$mean_all_pct)),all(is.finite(z$mean_HC_pct)),all(is.finite(z$mean_IBD_pct)))
for (scope_fixed in c("Adult core","Extended support")) {
  meta <- z[scope==scope_fixed]
  panels <- list(A=species_panel(FALSE),B=species_panel(TRUE))
  prefix <- if(scope_fixed=="Adult core") "Figure6" else "Supplement_Figure6_extended"
  export(plot_grid(plotlist=panels,ncol=1,rel_heights=c(1.35,1)),prefix,185,247)
  for (f in list.files("source_data","^Figure6_[AB]_.*_display[.]tsv$",full.names=TRUE)) {
    ok <- file.copy(f,file.path("source_data",paste0(gsub(" ","_",scope_fixed),"_",basename(f))),overwrite=TRUE)
    stopifnot(ok)
  }
}
write_json(list(author_original_panel="Zhai Figure 4J",author_commit="b52b6561c65a404673962b33b1012bd4f67bc7e2",
  source=author,component_sha256=digest(file=author,algo="sha256"),
  executed=c("pval_hm_sp2","mean_hm_sp2","mean_bar_sp2"),
  adaptation_sha256=digest(file=file.path(component_dir,"plot_species.R"),algo="sha256"),
  strict_and_extended_rendered_separately=TRUE,data="statistics/Figure6_overall_stage.tsv",
  palette_adapted_via_project_code=TRUE), "references/Figure6_author_provenance.json",
  auto_unbox=TRUE,pretty=TRUE)
