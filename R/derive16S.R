# Recover the 16S inputs for Figure 2, sensitivity plots and country ridges.
# Usage: Rscript --vanilla derive16S.R <staged inputs> <empty output directory>
suppressPackageStartupMessages({library(data.table); library(vegan)})
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
input <- function(name) fread(file.path(args[1],name))
target <- function(name) file.path(args[2],name)
setDTthreads(2)
div <- input("diversity.csv")
fixed <- input("fixed_depth.tsv")
meta <- input("metadata.csv")
counts <- input("genus_counts.csv")
stopifnot(!anyDuplicated(meta$record), !anyDuplicated(div$record),
          identical(counts$record,div$record), identical(div$record,fixed$record))
a <- meta[match(div$record,record),.(canonical_id=record,site,country,stage,disease_group=diagnosis)]
stopifnot(nrow(a)==5036L, all(a$disease_group %in% c("Control","UC","CD")))
a <- cbind(a,div[,.(shannon,simpson,observed_genera,observed_genera_rarefied_5000)],
           fixed[,.(shannon_5k,simpson_5k)])
x <- as.matrix(counts[,-1])
rownames(x) <- counts$record
stopifnot(all(rowSums(x)==div$analysis_library_size))
for (metric in c("shannon","simpson")) {
    err <- max(abs(diversity(x,metric)-a[[metric]]))
    stopifnot(is.finite(err), err < 1e-10)
}
fwrite(a,target("alpha.tsv"),sep="\t")
a[,observed_genera_rarefied_5000:=as.numeric(observed_genera_rarefied_5000)]
long <- melt(a, id.vars=c("site","stage","disease_group"),
             measure.vars=c("shannon","simpson","observed_genera_rarefied_5000"),
             variable.name="metric",variable.factor=FALSE)
fwrite(long,target("alpha_long.tsv"),sep="\t")

# The archived M12 workflow fits rCLR separately at each site. Canonicalize
# the arbitrary signs by the record with the largest absolute coordinate.
coords <- list()
for (ss in c("oral","gut")) {
    md <- as.data.frame(a[site==ss,.(canonical_id,site,stage,disease_group)])
    mat <- x[md$canonical_id,,drop=FALSE]
    mat <- mat[,colSums(mat)>0,drop=FALSE]
    set.seed(20261016+match(ss,c("oral","gut")))
    pc <- prcomp(decostand(mat,method="rclr"),center=TRUE,scale.=FALSE)
    positive <- which(pc$sdev > max(pc$sdev)*1e-10)
    stopifnot(length(positive)==3)
    scores <- pc$x[,positive,drop=FALSE]
    for (j in positive) {
        anchor <- which.max(abs(scores[,j]))
        if (scores[anchor,j]<0) scores[,j] <- -scores[,j]
    }
    pct <- 100*pc$sdev[positive]^2/sum(pc$sdev[positive]^2)
    saveRDS(list(metadata=md,scores=scores,variance_percent=pct),
            target(paste0(ss,"_ordination.rds")))
    coords[[ss]] <- cbind(md,data.frame(MDS1=scores[,1],MDS2=scores[,2],MDS3=scores[,3]))
    message(ss,": ", nrow(mat)," profiles, ",ncol(mat)," detected genera")
    # Country densities use within-record fractions, including explicit zeros.
    taxa <- input(paste0("Figure4_",ss,"_ridge_top10_taxa.tsv"))$genus
    countries <- input(paste0("Figure4_",ss,"_country_eligibility.tsv"))
    iso <- countries$iso2[match(a[site==ss,country],countries$country)]
    stopifnot(!anyNA(iso),length(taxa)==10L)
    prop <- mat[,taxa,drop=FALSE]/rowSums(mat)
    ridges <- data.table(genus=rep(taxa,each=nrow(mat)),iso2=rep(iso,length(taxa)),
                         relative_abundance=as.vector(prop))
    saveRDS(ridges,target(paste0(ss,"_country.rds")))
}
fwrite(rbindlist(coords),target("ordination.tsv"),sep="\t")
