.libPaths(unique(c(
  "@PROJECT@/tools/R_library",
  "@PROJECT@/tools/Rlib16s",
  "@PROJECT@/tools/R_cmd3",
  "@PROJECT@/tools/R_legacy",
  .libPaths()
)))

suppressPackageStartupMessages(library(data.table))

root <- "@PROJECT@/analysis/manuscript_all_used_2026-12-05"
variant <- Sys.getenv("FIG3_VARIANT", "")
analysis_name <- if (nzchar(variant)) paste0("figure3_multimethod_v2_", variant) else "figure3_multimethod_v2"
analysis_dir <- file.path(root, "analysis", analysis_name)
input_dir <- file.path(analysis_dir, "inputs")
source_dir <- file.path(analysis_dir, "source_data")
log_dir <- file.path(analysis_dir, "logs")
dir.create(input_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)

harmonized_dir <- Sys.getenv(
  "FIGURE1_HARMONIZED_DIR",
  file.path(root, "analysis", "figure1_16s", "harmonized")
)
meta_path <- file.path(harmonized_dir,
  "Figure1_16S_primary_sample_metadata.tsv.gz")
counts_path <- file.path(harmonized_dir,
  "Figure1_16S_genus_counts_wide.tsv.gz")

prevalence_cut <- 0.05
mean_ra_cut <- 1e-4
library_cut <- 1000L
stage_levels <- c("Stage 1", "Stage 2", "Stage 3")
disease_levels <- c("Control", "UC", "CD")

meta <- fread(meta_path)
counts_dt <- fread(counts_path)
meta <- meta[disease_group %chin% disease_levels & stage %chin% stage_levels]

idx <- match(meta[["canonical_id"]], counts_dt[["canonical_id"]])
if (anyNA(idx)) stop("Counts are missing for ", sum(is.na(idx)), " metadata records")
counts_dt <- counts_dt[idx]
if (!identical(meta[["canonical_id"]], counts_dt[["canonical_id"]])) stop("Sample order mismatch")

count_mat <- as.matrix(counts_dt[, setdiff(names(counts_dt), "canonical_id"), with = FALSE])
storage.mode(count_mat) <- "integer"
rownames(count_mat) <- counts_dt[["canonical_id"]]
library_size <- rowSums(count_mat)
meta[, analysis_library_size := library_size]
keep_depth <- is.finite(library_size) & library_size >= library_cut
meta <- meta[keep_depth]
count_mat <- count_mat[keep_depth, , drop = FALSE]

meta[, stage := factor(stage, levels = stage_levels)]
meta[, disease_group := factor(disease_group, levels = disease_levels)]
meta[, project := factor(project)]
meta[, amplicon_region := factor(amplicon_region)]
meta[, niche_class := factor(niche_class)]

feature_audit <- list()
sample_audit <- list()

for (site_name in c("oral", "gut")) {
  site_idx <- which(meta$site == site_name)
  site_meta <- droplevels(as.data.frame(meta[site_idx]))
  rownames(site_meta) <- site_meta$canonical_id
  site_counts_all <- count_mat[site_idx, , drop = FALSE]
  site_rel_all <- site_counts_all / rowSums(site_counts_all)

  prevalence <- colMeans(site_counts_all > 0)
  mean_ra <- colMeans(site_rel_all)
  keep_feature <- prevalence >= prevalence_cut & mean_ra >= mean_ra_cut
  site_counts <- site_counts_all[, keep_feature, drop = FALSE]
  site_rel <- site_rel_all[, keep_feature, drop = FALSE]

  clr <- log2(site_counts + 1)
  clr <- clr - rowMeans(clr)
  clr_z <- scale(clr)
  if (any(!is.finite(clr_z))) stop("Non-finite standardized CLR values in ", site_name)

  feature_audit[[site_name]] <- data.table(
    site = site_name,
    genus = colnames(site_counts_all),
    prevalence = prevalence,
    mean_relative_abundance = mean_ra,
    retained = keep_feature
  )
  sample_audit[[site_name]] <- as.data.table(site_meta)[, .(
    samples = .N,
    projects = uniqueN(project),
    countries = uniqueN(country),
    median_library_size = median(analysis_library_size)
  ), by = .(site, stage, disease_group)]

  saveRDS(
    list(
      site = site_name,
      counts = site_counts,
      relative_abundance = site_rel,
      clr_z = clr_z,
      metadata = site_meta,
      thresholds = list(
        prevalence = prevalence_cut,
        mean_relative_abundance = mean_ra_cut,
        library_size = library_cut
      )
    ),
    file.path(input_dir, paste0("Figure3_", site_name, "_multimethod_input.rds")),
    compress = "xz"
  )
}

feature_audit_dt <- rbindlist(feature_audit)
sample_audit_dt <- rbindlist(sample_audit)
fwrite(feature_audit_dt, file.path(source_dir, "Figure3_feature_filter_audit.tsv"), sep = "\t")
fwrite(sample_audit_dt, file.path(source_dir, "Figure3_sample_audit.tsv"), sep = "\t")

qa <- c(
  "Figure 3 multimethod input QA",
  paste0("Generated: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("Metadata source: ", meta_path),
  paste0("Count source: ", counts_path),
  paste0("Resolved Control/UC/CD samples after library-size filter: ", nrow(meta)),
  paste0("Oral retained genera: ", feature_audit_dt[site == "oral" & retained == TRUE, .N]),
  paste0("Gut retained genera: ", feature_audit_dt[site == "gut" & retained == TRUE, .N]),
  paste0("Feature thresholds: prevalence >= ", prevalence_cut,
    "; mean relative abundance >= ", mean_ra_cut),
  paste0("Minimum genus-table library size: ", library_cut),
  "No samples were downsampled and no simulated observations were added.",
  "Age is unavailable outside the gut Stage 3 subset and is therefore excluded from the main model.",
  "Sex is unresolved for 4,247/4,249 oral samples and 614/841 gut samples and is therefore excluded from the main model."
)
writeLines(qa, file.path(log_dir, "Figure3_input_QA.txt"))
capture.output(sessionInfo(), file = file.path(log_dir, "Figure3_input_sessionInfo.txt"))

cat("Figure 3 inputs prepared\n")
print(feature_audit_dt[, .(tested_genera = sum(retained)), by = site])
