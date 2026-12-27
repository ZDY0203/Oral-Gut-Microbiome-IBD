source("@PROJECT@/analysis/manuscript_all_used_2026-12-05/adapted_scripts/figure3_multimethod_common.R")

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(emmeans)
})
emmeans::emm_options(lmer.df = "asymptotic")

workers <- as.integer(Sys.getenv("FIGURE3_WORKERS", "8"))
workers <- max(1L, min(workers, parallel::detectCores() - 1L))

fit_site <- function(site_name, site_object) {
  metadata <- site_object$metadata
  clr_z <- site_object$clr_z
  genera <- colnames(clr_z)
  fixed_terms <- figure3_full_rank_terms(metadata, "stage", c("disease_group","processing_pipeline"))
  random_terms <- figure3_random_terms(metadata)
  fixed_rhs <- paste(c("stage", fixed_terms), collapse = " + ")

  fit_one <- function(j) {
    df <- metadata
    df$abundance <- as.numeric(clr_z[, j])

    make_lmer_formula <- function(terms) {
      random_rhs <- if (length(terms)) paste0("(1|", terms, ")", collapse = " + ") else character()
      as.formula(paste("abundance ~", paste(c(fixed_rhs, random_rhs), collapse = " + ")))
    }

    model_type <- "lmer_full"
    used_random <- random_terms
    fit <- tryCatch(
      lmer(
        make_lmer_formula(used_random), data = df, REML = FALSE,
        control = lmerControl(
          optimizer = "bobyqa", optCtrl = list(maxfun = 30000),
          check.rankX = "stop.deficient", check.conv.singular = "ignore"
        )
      ), error = function(e) e
    )

    needs_fallback <- inherits(fit, "error") || isSingular(fit, tol = 1e-4)
    if (needs_fallback && "project" %in% random_terms && length(random_terms) > 1L) {
      model_type <- "lmer_project"
      used_random <- "project"
      fit <- tryCatch(
        lmer(
          make_lmer_formula(used_random), data = df, REML = FALSE,
          control = lmerControl(
            optimizer = "bobyqa", optCtrl = list(maxfun = 30000),
            check.rankX = "stop.deficient", check.conv.singular = "ignore"
          )
        ), error = function(e) e
      )
    }

    if (inherits(fit, "error")) {
      model_type <- "lm_fallback"
      used_random <- character()
      fit <- simpleError("Random-effect fits failed; unadjusted LM fallback disabled")
    }

    if (inherits(fit, "error")) {
      return(list(
        result = data.table(
          site = site_name, genus = genera[j], contrast = FIG3_PAIRS$contrast,
          estimate = NA_real_, SE = NA_real_, statistic = NA_real_, p_value = NA_real_
        ),
        status = data.table(
          site = site_name, genus = genera[j], status = "failed", model_type = model_type,
          random_terms = paste(used_random, collapse = "+"), message = conditionMessage(fit)
        )
      ))
    }

    emm <- tryCatch(emmeans(fit, specs = ~ stage, weights = "proportional"), error = function(e) e)
    if (inherits(emm, "error")) {
      return(list(
        result = data.table(
          site = site_name, genus = genera[j], contrast = FIG3_PAIRS$contrast,
          estimate = NA_real_, SE = NA_real_, statistic = NA_real_, p_value = NA_real_
        ),
        status = data.table(
          site = site_name, genus = genera[j], status = "failed_emmeans", model_type = model_type,
          random_terms = paste(used_random, collapse = "+"), message = conditionMessage(emm)
        )
      ))
    }

    ctr <- as.data.table(summary(contrast(emm, method = "pairwise", adjust = "none")))
    stat_col <- intersect(c("z.ratio", "t.ratio"), names(ctr))[1]
    out <- ctr[, .(
      site = site_name,
      genus = genera[j],
      contrast = as.character(contrast),
      estimate = as.numeric(estimate),
      SE = as.numeric(SE),
      statistic = if (!is.na(stat_col)) as.numeric(get(stat_col)) else NA_real_,
      p_value = as.numeric(p.value)
    )]
    status_message <- ""
    if (inherits(fit, "merMod")) {
      msg <- fit@optinfo$conv$lme4$messages
      if (!is.null(msg)) status_message <- paste(msg, collapse = "; ")
    }
    list(
      result = out,
      status = data.table(
        site = site_name, genus = genera[j],
        status = if (nzchar(status_message)) "convergence_warning" else "ok",
        model_type = model_type, random_terms = paste(used_random, collapse = "+"),
        message = status_message
      )
    )
  }

  n_workers <- min(workers, length(genera))
  if (n_workers == 1L) {
    fitted <- lapply(seq_along(genera), fit_one)
  } else {
    cl <- parallel::makeCluster(n_workers, type = "PSOCK")
    worker_libpaths <- .libPaths()
    parallel::clusterCall(cl, function(paths) {
      .libPaths(unique(c(paths, .libPaths())))
      suppressPackageStartupMessages(library(data.table))
      suppressPackageStartupMessages(library(lme4))
      suppressPackageStartupMessages(library(emmeans))
      emmeans::emm_options(lmer.df = "asymptotic")
      invisible(NULL)
    }, worker_libpaths)
    parallel::clusterExport(
      cl,
      c("metadata", "clr_z", "genera", "fixed_rhs", "random_terms", "site_name",
        "FIG3_PAIRS", "fit_one"),
      envir = environment()
    )
    fitted <- parallel::parLapplyLB(cl, seq_along(genera), fit_one)
    parallel::stopCluster(cl)
  }

  list(
    results = rbindlist(lapply(fitted, `[[`, "result"), use.names = TRUE, fill = TRUE),
    status = rbindlist(lapply(fitted, `[[`, "status"), use.names = TRUE, fill = TRUE),
    formula = data.table(
      site = site_name,
      fixed_terms = paste(c("stage", fixed_terms), collapse = "+"),
      candidate_random_terms = paste(random_terms, collapse = "+")
    )
  )
}

outputs <- lapply(c("oral", "gut"), function(site_name) {
  message("LMM: ", site_name)
  fit_site(site_name, figure3_load_site(site_name))
})

results <- rbindlist(lapply(outputs, `[[`, "results"))
status <- rbindlist(lapply(outputs, `[[`, "status"))
formula_audit <- rbindlist(lapply(outputs, `[[`, "formula"))
results[, fdr := p.adjust(p_value, method = "BH"), by = .(site, contrast)]
results[, significant := is.finite(fdr) & fdr < 0.05]
results[, method := "LMM"]
setorder(results, site, contrast, fdr)

fwrite(results, file.path(FIG3_SOURCE_DIR, "Figure3_LMM_results.tsv"), sep = "\t")
fwrite(status, file.path(FIG3_LOG_DIR, "Figure3_LMM_model_status.tsv"), sep = "\t")
fwrite(formula_audit, file.path(FIG3_LOG_DIR, "Figure3_LMM_formula_audit.tsv"), sep = "\t")
capture.output(sessionInfo(), file = file.path(FIG3_LOG_DIR, "Figure3_LMM_sessionInfo.txt"))

print(results[, .(tested = sum(is.finite(p_value)), significant = sum(significant)), by = .(site, contrast)])
