source("@PROJECT@/analysis/manuscript_all_used_2026-12-05/adapted_scripts/figure3_multimethod_common.R")

suppressPackageStartupMessages({
  library(data.table)
  library(Maaslin2)
})

set.seed(20260827)

all_results <- list()
formula_audit <- list()
status_rows <- list()
result_index <- 0L

for (site_name in c("oral", "gut")) {
  site_object <- figure3_load_site(site_name)
  feature_name_map <- data.table(
    maaslin_feature = make.names(
      colnames(site_object$relative_abundance),
      unique = TRUE
    ),
    genus = colnames(site_object$relative_abundance)
  )
  for (pair_index in seq_len(nrow(FIG3_PAIRS))) {
    pair <- FIG3_PAIRS[pair_index, ]
    message("MaAsLin2: ", site_name, " ", pair$contrast)
    pair_data <- figure3_pair_subset(site_object, pair$first, pair$second)
    metadata <- pair_data$metadata
    fixed_terms <- figure3_full_rank_terms(
      metadata, "stage", c("disease_group")
    )
    random_terms <- figure3_random_terms(metadata)
    output_dir <- file.path(FIG3_ANALYSIS_DIR, "maaslin2_raw", site_name, pair$code)
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

    started <- Sys.time()
    fit <- tryCatch(
      Maaslin2(
        input_data = as.data.frame(pair_data$counts, check.names = FALSE),
        input_metadata = metadata,
        output = output_dir,
        min_abundance = 0,
        min_prevalence = 0,
        min_variance = 0,
        normalization = "TSS",
        transform = "LOG",
        analysis_method = "LM",
        max_significance = 1,
        random_effects = if (length(random_terms)) random_terms else NULL,
        fixed_effects = c("stage", fixed_terms),
        correction = "BH",
        standardize = FALSE,
        cores = 1,
        plot_heatmap = FALSE,
        plot_scatter = FALSE,
        save_models = FALSE,
        reference = paste("stage", pair$first, sep = ",")
      ),
      error = function(e) e
    )

    used_random_terms <- random_terms
    if (inherits(fit, "error") && length(random_terms)) {
      first_error <- conditionMessage(fit)
      message("MaAsLin2 random-effects model failed; retrying fixed-effects model: ", first_error)
      fallback_dir <- paste0(output_dir, "_fixed_only")
      dir.create(fallback_dir, recursive = TRUE, showWarnings = FALSE)
      fit <- tryCatch(
        Maaslin2(
          input_data = as.data.frame(pair_data$counts, check.names = FALSE),
          input_metadata = metadata,
          output = fallback_dir,
          min_abundance = 0,
          min_prevalence = 0,
          min_variance = 0,
          normalization = "TSS",
          transform = "LOG",
          analysis_method = "LM",
          max_significance = 1,
          random_effects = NULL,
          fixed_effects = c("stage", fixed_terms),
          correction = "BH",
          standardize = FALSE,
          cores = 1,
          plot_heatmap = FALSE,
          plot_scatter = FALSE,
          save_models = FALSE,
          reference = paste("stage", pair$first, sep = ",")
        ),
        error = function(e) e
      )
      output_dir <- fallback_dir
      used_random_terms <- character()
    }

    result_index <- result_index + 1L
    if (inherits(fit, "error")) {
      status_rows[[result_index]] <- data.table(
        site = site_name, contrast = pair$contrast, status = "failed",
        elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
        message = conditionMessage(fit)
      )
    } else {
      raw_result <- fread(file.path(output_dir, "all_results.tsv"))
      stage_result <- raw_result[metadata == "stage" & value == pair$second]
      stage_result <- merge(
        stage_result,
        feature_name_map,
        by.x = "feature",
        by.y = "maaslin_feature",
        all.x = TRUE,
        sort = FALSE
      )
      if (stage_result[is.na(genus), .N]) {
        stop("MaAsLin2 output contains feature names absent from the original input map")
      }
      out <- stage_result[, .(
        site = site_name,
        genus = as.character(genus),
        contrast = pair$contrast,
        estimate = -as.numeric(coef),
        statistic = -as.numeric(coef / stderr),
        p_value = as.numeric(pval),
        fdr = as.numeric(qval)
      )]
      out[, significant := is.finite(fdr) & fdr < 0.05]
      out[, method := "MaAsLin2"]
      all_results[[result_index]] <- out
      status_rows[[result_index]] <- data.table(
        site = site_name, contrast = pair$contrast, status = "ok",
        elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
        message = ""
      )
    }

    formula_audit[[result_index]] <- data.table(
      site = site_name,
      contrast = pair$contrast,
      fixed_effects = paste(c("stage", fixed_terms), collapse = "+"),
      requested_random_effects = paste(random_terms, collapse = "+"),
      used_random_effects = paste(used_random_terms, collapse = "+"),
      reference = pair$first,
      output_dir = output_dir
    )
    rm(fit)
    invisible(gc())
  }
}

results <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
setorder(results, site, contrast, fdr)
fwrite(results, file.path(FIG3_SOURCE_DIR, "Figure3_MaAsLin2_results.tsv"), sep = "\t")
fwrite(rbindlist(formula_audit), file.path(FIG3_LOG_DIR, "Figure3_MaAsLin2_formula_audit.tsv"), sep = "\t")
fwrite(rbindlist(status_rows), file.path(FIG3_LOG_DIR, "Figure3_MaAsLin2_status.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(FIG3_LOG_DIR, "Figure3_MaAsLin2_sessionInfo.txt"))

print(results[, .(tested = sum(is.finite(p_value)), significant = sum(significant)), by = .(site, contrast)])
