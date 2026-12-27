.libPaths(unique(c(
  "@PROJECT@/tools/R_library_r441",
  "@PROJECT@/tools/R_library",
  "@PROJECT@/tools/R_legacy",
  "@PROJECT@/tools/R_cmd3",
  "@PROJECT@/tools/Rlib16s",
  .libPaths()
)))

FIG3_ROOT <- "@PROJECT@/analysis/manuscript_all_used_2026-12-05"
FIG3_VARIANT <- Sys.getenv("FIG3_VARIANT", "")
FIG3_ANALYSIS_NAME <- if (nzchar(FIG3_VARIANT)) {
  paste0("figure3_multimethod_v2_", FIG3_VARIANT)
} else {
  "figure3_multimethod_v2"
}
FIG3_ANALYSIS_DIR <- file.path(FIG3_ROOT, "analysis", FIG3_ANALYSIS_NAME)
FIG3_INPUT_DIR <- file.path(FIG3_ANALYSIS_DIR, "inputs")
FIG3_SOURCE_DIR <- file.path(FIG3_ANALYSIS_DIR, "source_data")
FIG3_LOG_DIR <- file.path(FIG3_ANALYSIS_DIR, "logs")

FIG3_STAGE_LEVELS <- c("Stage 1", "Stage 2", "Stage 3")
FIG3_PAIRS <- data.frame(
  first = c("Stage 1", "Stage 1", "Stage 2"),
  second = c("Stage 2", "Stage 3", "Stage 3"),
  contrast = c("Stage 1 - Stage 2", "Stage 1 - Stage 3", "Stage 2 - Stage 3"),
  code = c("S1_vs_S2", "S1_vs_S3", "S2_vs_S3"),
  stringsAsFactors = FALSE
)

figure3_load_site <- function(site_name) {
  readRDS(file.path(FIG3_INPUT_DIR, paste0("Figure3_", site_name, "_multimethod_input.rds")))
}

figure3_varying_terms <- function(metadata, candidates) {
  candidates[vapply(candidates, function(term) {
    values <- metadata[[term]]
    values <- values[!is.na(values)]
    length(unique(values)) > 1L
  }, logical(1))]
}

figure3_full_rank_terms <- function(metadata, base_term = "stage", candidates = character()) {
  retained <- character()
  for (candidate in figure3_varying_terms(metadata, candidates)) {
    proposed <- c(retained, candidate)
    formula <- stats::as.formula(paste("~", paste(c(base_term, proposed), collapse = " + ")))
    design <- stats::model.matrix(formula, metadata)
    if (qr(design)$rank == ncol(design)) retained <- proposed
  }
  retained
}

figure3_random_terms <- function(metadata) {
  figure3_varying_terms(metadata, c("project", "amplicon_region", "niche_class"))
}

figure3_pair_subset <- function(site_object, first_stage, second_stage) {
  keep <- site_object$metadata$stage %in% c(first_stage, second_stage)
  metadata <- droplevels(site_object$metadata[keep, , drop = FALSE])
  metadata$stage <- stats::relevel(metadata$stage, ref = first_stage)
  list(
    metadata = metadata,
    counts = site_object$counts[rownames(metadata), , drop = FALSE],
    relative_abundance = site_object$relative_abundance[rownames(metadata), , drop = FALSE]
  )
}

figure3_format_p <- function(x) {
  ifelse(is.na(x), NA_character_, ifelse(x < 0.001,
    formatC(x, format = "e", digits = 2), formatC(x, format = "f", digits = 4)))
}
