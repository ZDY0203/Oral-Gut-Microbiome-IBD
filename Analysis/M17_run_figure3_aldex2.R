source("@PROJECT@/analysis/manuscript_all_used_2026-12-05/adapted_scripts/figure3_multimethod_common.R")

suppressPackageStartupMessages({
  library(data.table)
  library(ALDEx2)
})

mc_samples <- as.integer(Sys.getenv("FIGURE3_ALDEX_MC", "128"))
set.seed(20260827)

all_results <- list()
formula_audit <- list()
status_rows <- list()
result_index <- 0L

for (site_name in c("oral", "gut")) {
  site_object <- figure3_load_site(site_name)
  for (pair_index in seq_len(nrow(FIG3_PAIRS))) {
    pair <- FIG3_PAIRS[pair_index, ]
    message("ALDEx2: ", site_name, " ", pair$contrast)
    pair_data <- figure3_pair_subset(site_object, pair$first, pair$second)
    metadata <- pair_data$metadata
    fixed_terms <- figure3_full_rank_terms(
      metadata, "stage",
      c("disease_group","processing_pipeline", "amplicon_region", "niche_class", "project")
    )
    formula <- as.formula(paste("~", paste(c("stage", fixed_terms), collapse = " + ")))
    design <- model.matrix(formula, metadata)
    counts <- t(pair_data$counts)
    storage.mode(counts) <- "integer"
    testable <- rowSums(counts) > 0
    untestable_genera <- rownames(counts)[!testable]
    counts <- counts[testable, , drop = FALSE]

    started <- Sys.time()
    fit <- tryCatch({
      clr <- aldex.clr(
        counts, design, mc.samples = mc_samples,
        denom = "all", verbose = FALSE, useMC = FALSE
      )
      # The design matrix is stored in the aldex.clr object. Passing it again
      # would be forwarded through `...` and misread by stats::glm as `family`.
      aldex.glm(clr, fdr.method = "BH", verbose = FALSE)
    }, error = function(e) e)

    result_index <- result_index + 1L
    if (inherits(fit, "error")) {
      status_rows[[result_index]] <- data.table(
        site = site_name, contrast = pair$contrast, status = "failed",
        elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
        message = conditionMessage(fit)
      )
      all_results[[result_index]] <- data.table(
        site = site_name, genus = rownames(counts), contrast = pair$contrast,
        estimate = NA_real_, statistic = NA_real_, p_value = NA_real_, fdr = NA_real_,
        significant = FALSE, method = "ALDEx2"
      )
    } else {
      fit_dt <- as.data.table(fit, keep.rownames = "genus")
      coefficient_col <- grep("^stage.*:Est$", names(fit_dt), value = TRUE)
      if (length(coefficient_col) != 1L) {
        stop("Expected one ALDEx2 stage coefficient for ", site_name, " ", pair$contrast,
          "; found: ", paste(coefficient_col, collapse = ", "))
      }
      coefficient_stub <- sub(":Est$", "", coefficient_col)
      statistic_col <- paste0(coefficient_stub, ":t.val")
      p_col <- paste0(coefficient_stub, ":pval")
      fdr_col <- paste0(coefficient_stub, ":pval.padj")
      out <- fit_dt[, .(
        site = site_name,
        genus,
        contrast = pair$contrast,
        estimate = -as.numeric(get(coefficient_col)),
        statistic = -as.numeric(get(statistic_col)),
        p_value = as.numeric(get(p_col)),
        fdr = as.numeric(get(fdr_col))
      )]
      out[, significant := is.finite(fdr) & fdr < 0.05]
      out[, method := "ALDEx2"]
      all_results[[result_index]] <- out
      status_rows[[result_index]] <- data.table(
        site = site_name, contrast = pair$contrast, status = "ok",
        elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")),
        message = ""
      )
    }

    if (length(untestable_genera)) {
      all_results[[result_index]] <- rbind(
        all_results[[result_index]],
        data.table(
          site = site_name, genus = untestable_genera, contrast = pair$contrast,
          estimate = NA_real_, statistic = NA_real_, p_value = NA_real_, fdr = NA_real_,
          significant = FALSE, method = "ALDEx2"
        ), fill = TRUE
      )
    }

    formula_audit[[result_index]] <- data.table(
      site = site_name,
      contrast = pair$contrast,
      formula = paste(deparse(formula), collapse = ""),
      retained_covariates = paste(fixed_terms, collapse = "+"),
      rejected_covariates = paste(setdiff(
        figure3_varying_terms(metadata, c("disease_group","processing_pipeline", "amplicon_region", "niche_class", "project")),
        fixed_terms
      ), collapse = "+"),
      monte_carlo_samples = mc_samples
    )
    rm(fit, counts, design)
    invisible(gc())
  }
}

results <- rbindlist(all_results, use.names = TRUE, fill = TRUE)
setorder(results, site, contrast, fdr)
fwrite(results, file.path(FIG3_SOURCE_DIR, "Figure3_ALDEx2_results.tsv"), sep = "\t")
fwrite(rbindlist(formula_audit), file.path(FIG3_LOG_DIR, "Figure3_ALDEx2_formula_audit.tsv"), sep = "\t")
fwrite(rbindlist(status_rows), file.path(FIG3_LOG_DIR, "Figure3_ALDEx2_status.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(FIG3_LOG_DIR, "Figure3_ALDEx2_sessionInfo.txt"))

print(results[, .(tested = sum(is.finite(p_value)), significant = sum(significant)), by = .(site, contrast)])
