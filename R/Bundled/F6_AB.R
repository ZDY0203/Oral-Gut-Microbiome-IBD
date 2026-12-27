options(stringsAsFactors=FALSE,scipen=999)
base <- "@PROJECT@"
.libPaths(unique(c(file.path(base,"tools/R_library"),file.path(base,"tools/R_library_r441"),.libPaths())))
suppressPackageStartupMessages({library(data.table);library(jsonlite);library(digest);library(ggplot2)
 library(cowplot);library(patchwork);library(stringr);library(svglite)})
arc <- file.path(base,"analysis/figure6_integrated_NLD_v1_2026-10-16")
panels <- file.path(base, "R/components")
author <- file.path(panels, "pathways.R")
p5 <- parse(author,encoding="UTF-8")
execute <- function(parsed,n) {
 es <- Filter(function(e) is.call(e)&&length(e)>=3L&&is.symbol(e[[2]])&&
             as.character(e[[1]]) %in% c("<-","=")&&as.character(e[[2]])==n,as.list(parsed))
 stopifnot(length(es)>=1L)
 eval(es[[1]],envir=.GlobalEnv)
 writeLines(deparse(es[[1]],width.cutoff=120),file.path("references",paste0("actually_executed_",n,".R")))
}
source(file.path(panels, "panel_theme.R"))
source(file.path(panels, "plot_pathways.R"))
theme_set(theme_bw(base_size=7))
letter_map <- c(D="B",E="C",F="D")
heading <- function(letter,title) {
 shown <- if (letter %in% names(letter_map)) unname(letter_map[letter]) else letter
 ggdraw()+draw_label(shown,x=.008,y=.50,hjust=0,size=11,fontface="bold")
}
provenance <- list()
for (n in c("met_levels","met_cols")) execute(p5,n)
met_levels <- c(met_levels,"Other categories")
met_cols <- c(met_cols,"Other categories"="grey65")
dict <- fread("summary/pathway_labels.tsv")
full <- fread("statistics/Figure7_overall_stage.tsv")[stage=="Overall"]
# Source category totals from the published tables, without participant-level data.
plot_4a_subtype <- fread("summary/T31g.tsv")
plot_4a_disease <- fread("summary/T31h.tsv")
plot_4a_subtype[disease_subtype=="Control", disease_subtype:="HC"]
plot_4a_disease[disease=="Control", disease:="HC"]
cs <- dcast(plot_4a_disease, met_func_plot ~ disease, value.var="mean_abund")
setnames(cs, c("met_func_plot","HC","IBD"), c("met_func","mean_HC","mean_IBD"))
keep <- cs[met_func!="Others",met_func]
stopifnot(length(keep)==8L)
bl <- cs[met_func %chin% keep & mean_HC>=mean_IBD][order(mean_HC-mean_IBD),met_func]
rd <- cs[met_func %chin% keep & mean_HC<mean_IBD][order(mean_IBD-mean_HC),met_func]
func_levels <- c(rev(rd),bl,"Others")
pal <- function(n,colors) if(n) colorRampPalette(colors)(n) else character()
cols <- c(setNames(pal(length(bl),c("#dbe9f6","#08306b")),bl),
          setNames(pal(length(rd),c("#fde0dd","#67000d")),rd),Others="grey80")
cols2 <- cols
plot_4a_subtype[,disease_subtype:=factor(disease_subtype,levels=c("HC","CD","UC"))]
plot_4a_disease[,disease:=factor(disease,levels=c("HC","IBD"))]
for (n in c("plot_4a_subtype","plot_4a_disease")) {
 z <- get(n)
 z[,met_func_plot:=factor(met_func_plot,levels=func_levels)]
 fwrite(z,file.path("source_data",paste0("Figure7_",n,".tsv")),sep="\t")
}
stopifnot(all(abs(plot_4a_disease[,sum(mean_abund),by=disease]$V1-1)<1e-8))
execute(p5,"p_a");execute(p5,"p_b")
legend <- get_legend(p_a+th+scale_fill_manual(values=cols,labels=function(x)str_wrap(x,40))+
  guides(fill=guide_legend(title="Metabolic categories",ncol=2))+theme(legend.position="right"))
pa <- p_a+th+scale_x_discrete(labels=c(HC="Control",CD="CD",UC="UC"))+theme(legend.position="none")
pb <- p_b+th+scale_x_discrete(labels=c(HC="Control",IBD="IBD"))+theme(legend.position="none")
panel_a <- plot_grid(heading("A",""),plot_grid(pa,pb,legend,nrow=1,rel_widths=c(1.3,1,3)),
                      ncol=1,rel_heights=c(.16,.84))
as_author <- function(q, label) {
 ans <- q[,.(pathway,mean_case,mean_control,diff=estimate/100,fdr=qvalue,case="IBD",case_lab=label)]
 stopifnot(!anyDuplicated(ans$pathway))
 ans
}
pick <- function(s) unique(fread(file.path(arc,"source_data",paste0("Figure6_",s,"_display.tsv")))$pathway)
core <- full[scope=="Adult core"]
selection <- intersect(pick("D"),core[metric=="Total abundance",pathway])
candidate <- intersect(intersect(pick("E"),pick("F")),
           core[metric=="Candidate abundance",pathway])
candidate <- intersect(candidate,core[metric=="Candidate share",pathway])
stopifnot(length(selection)>0L,length(candidate)>0L)
total <- as_author(core[metric=="Total abundance"],"IBD vs control")
ca <- as_author(core[metric=="Candidate abundance"],"IBD vs control")
cs <- as_author(core[metric=="Candidate share"],"IBD vs control")
ord <- ca[pathway %chin% candidate][order(-mean_case,pathway),pathway]
panel_b <- draw_paths(total,selection,"D","","IBD mean (%)","Difference (pp)")
panel_c <- draw_paths(ca,candidate,"E","","IBD mean (%)","Difference (pp)",TRUE,ord)
panel_d <- draw_paths(cs,candidate,"F","","IBD mean share (%)","Difference (pp)",TRUE,ord)
save <- function(p,stem,w=185,h=247) {
 svglite(file.path("figures",paste0(stem,".svg")),width=w/25.4,height=h/25.4,bg="white")
 print(p)
 invisible(dev.off())
}
save(plot_grid(panel_a,panel_b,plot_grid(panel_c,panel_d,nrow=1),ncol=1,
               rel_heights=c(38,120,82)),"Figure7")
write_json(list(author_original_panels=c("Zhai Figure 5A","Zhai Figure 5B","Zhai Figure 5C"),
 source=author,commit="b52b6561c65a404673962b33b1012bd4f67bc7e2",
 sha256=digest(file=author,algo="sha256"),executed=c("p_a","p_b","p_left","p_right","met_levels","met_cols"),
 display="Archived pathway IDs, restricted to available core contrasts",
 scope="Adult core only; panel B displays pooled IBD vs control, not CD/UC separately",
 data="statistics/Figure7_overall_stage.tsv",main_population_comparator_excluded=TRUE),
 "references/Figure7_author_provenance.json",pretty=TRUE,auto_unbox=TRUE)
