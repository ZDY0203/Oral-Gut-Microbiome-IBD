options(stringsAsFactors=FALSE,digits=17)
B <- '@PROJECT@'
ROOT <- file.path(B,'analysis/figure8_internal_F_multicountry_v2_2026-10-29')
setwd(ROOT)
for(d in c('figures','source_data','statistics','references','audit','logs','tmp','evidence'))dir.create(d,showWarnings=FALSE)
.libPaths(unique(c(file.path(B,'tools/R_library'),file.path(B,'tools/R_library_r441'),'@PROJECT@/tools/R_legacy',.libPaths())))
suppressPackageStartupMessages({library(data.table);library(pROC);library(jsonlite);library(digest)})
source("summary/read_curves.R")
W <- fread("summary/weights.tsv")
M <- fread("summary/internal_areas.tsv")
ROCs <- read_curves("internal")
stopifnot(nrow(W)==17L, nrow(M)==18L, identical(W$species,M$species[1:17]),
          setequal(names(ROCs), M$species))
for (k in names(ROCs)) {
  ROCs[[k]]$area <- M[species == k, AUC]
  check_area(ROCs[[k]], ROCs[[k]]$area)
}
components <- file.path(B, "R/components")
source(file.path(components, "roc.R"))
source(file.path(components, "feature_roc.R"))
ee<-new.env(parent=environment())
ee$by_label <- setNames(ROCs[W$species], W$label)
ee$auc <- function(curve) curve$area
ee$top_feats <- W$label
ee$topN <- nrow(W)
ee$cols<-rep(c('#1B9E77','#D95F02','#7570B3','#E7298A','#66A61E','#A6761D'),3)[1:17]
ee$line_types<-rep(c(1,2,4),each=6)[1:17];ee$roc_combined<-ROCs[['Frozen_17_species_EN']]
ff <- draw_features
environment(ff) <- ee
pdf('figures/Figure8_F_internal.pdf',width=324/25.4,height=154/25.4,useDingbats=FALSE);ff();dev.off()
