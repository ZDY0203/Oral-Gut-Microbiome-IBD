source("@PROJECT@/analysis/manuscript_all_used_2026-12-05/adapted_scripts/figure3_multimethod_common.R")

suppressPackageStartupMessages({
  library(data.table)
  library(ANCOMBC)
})

set.seed(20260827)

extract_pair <- function(result_table, site_name, contrast, lfc_col, p_col, q_col, diff_col) {
  result_dt <- as.data.table(result_table)
  genus_col <- intersect(c("taxon", "feature", "genus"), names(result_dt))[1]
  if (is.na(genus_col)) genus_col <- names(result_dt)[1]
  out <- result_dt[, .(
    site = site_name,
    genus = as.character(get(genus_col)),
    contrast = contrast,
    estimate = -as.numeric(get(lfc_col)),
    p_value = as.numeric(get(p_col)),
    fdr = as.numeric(get(q_col)),
    primary_significant = as.logical(get(diff_col))
  )]
  out[, significant := is.finite(fdr) & fdr < 0.05 & primary_significant %in% TRUE]
  out[, `:=`(
    method = "ANCOM-BC2",
    model_type = "full-rank fixed-effects fallback after singular random-effects model"
  )]
  out
}

all_results <- list()
formula_audit <- list()
status_rows <- list()

for (site_name in c("oral", "gut")) {
  message("ANCOM-BC2 fixed-effects fallback: ", site_name)
  site_object <- figure3_load_site(site_name)
  metadata <- site_object$metadata
  metadata$stage <- factor(metadata$stage, levels = FIG3_STAGE_LEVELS)
  fixed_terms <- figure3_full_rank_terms(
    metadata,
    "stage",
    c("disease_group","processing_pipeline", "amplicon_region", "niche_class", "project")
  )
  fixed_formula <- paste(c("stage", fixed_terms), collapse = " + ")
  rejected_terms <- setdiff(
    figure3_varying_terms(metadata, c("disease_group","processing_pipeline", "amplicon_region", "niche_class", "project")),
    fixed_terms
  )

  started <- Sys.time()
  fit <- tryCatch(
    ancombc2(
      data = t(site_object$counts),
      taxa_are_rows = TRUE,
      meta_data = metadata,
      fix_formula = fixed_formula,
      rand_formula = NULL,
      p_adj_method = "BH",
      pseudo_sens = FALSE,
      prv_cut = 0,
      lib_cut = 0,
      s0_perc = 0.05,
      group = "stage",
      struc_zero = FALSE,
      neg_lb = FALSE,
      alpha = 0.05,
      n_cl = 1,
      verbose = FALSE,
      global = FALSE,
      pairwise = TRUE,
      dunnet = FALSE,
      trend = FALSE
    ),
    error = function(e) e
  )

  if (inherits(fit, "error")) {
    status_rows[[site_name]] <- data.table(
      site = site_name, status = "failed",
      elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
      message = conditionMessage(fit)
    )
  } else {
    pair_result <- fit$res_pair
    fwrite(
      as.data.table(pair_result),
      file.path(FIG3_SOURCE_DIR, paste0("Figure3_ANCOMBC2_fixed_res_pair_raw_", site_name, ".tsv")),
      sep = "\t"
    )
    mappings <- list(
      list("Stage 1 - Stage 2", "lfc_stageStage 2", "p_stageStage 2", "q_stageStage 2", "diff_stageStage 2"),
      list("Stage 1 - Stage 3", "lfc_stageStage 3", "p_stageStage 3", "q_stageStage 3", "diff_stageStage 3"),
      list("Stage 2 - Stage 3", "lfc_stageStage 3_stageStage 2", "p_stageStage 3_stageStage 2", "q_stageStage 3_stageStage 2", "diff_stageStage 3_stageStage 2")
    )
    all_results[[site_name]] <- rbindlist(lapply(mappings, function(mapping) {
      do.call(extract_pair, c(
        list(result_table = pair_result, site_name = site_name),
        setNames(mapping, c("contrast", "lfc_col", "p_col", "q_col", "diff_col"))
      ))
    }))
    status_rows[[site_name]] <- data.table(
      site = site_name, status = "ok",
      elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
      message = ""
    )
  }

  formula_audit[[site_name]] <- data.table(
    site = site_name,
    fixed_formula = fixed_formula,
    retained_covariates = paste(fixed_terms, collapse = "+"),
    rejected_covariates = paste(rejected_terms, collapse = "+"),
    random_formula = "",
    pseudo_sensitivity = FALSE,
    fallback_reason = paste(
      "Pre-specified computational fallback after the random-effects model",
      "remained in pseudo-count sensitivity analysis without completing;",
      "full-rank study/protocol covariates were retained as fixed effects."
    )
  )
  rm(fit)
  invisible(gc())
}

results <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
setorder(results, site, contrast, fdr)
fwrite(results, file.path(FIG3_SOURCE_DIR, "Figure3_ANCOMBC2_results.tsv"), sep = "\t")
fwrite(rbindlist(formula_audit), file.path(FIG3_LOG_DIR, "Figure3_ANCOMBC2_formula_audit.tsv"), sep = "\t")
fwrite(rbindlist(status_rows), file.path(FIG3_LOG_DIR, "Figure3_ANCOMBC2_status.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(FIG3_LOG_DIR, "Figure3_ANCOMBC2_sessionInfo.txt"))

print(results[, .(
  tested = sum(is.finite(p_value)),
  significant = sum(significant),
  min_p = min(p_value, na.rm = TRUE),
  min_fdr = min(fdr, na.rm = TRUE)
), by = .(site, contrast)])
