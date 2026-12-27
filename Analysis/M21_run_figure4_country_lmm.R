.libPaths(unique(c(
  "@PROJECT@/tools/R_library_r441",
  "@PROJECT@/tools/R_library",
  "@PROJECT@/tools/R_legacy",
  .libPaths()
)))

suppressPackageStartupMessages({
  library(data.table)
  library(lme4)
  library(emmeans)
})
emmeans::emm_options(lmer.df = "asymptotic")

ROOT <- "@PROJECT@/analysis/manuscript_all_used_2026-12-05"
INPUT_DIR <- Sys.getenv(
  "FIGURE4_INPUT_DIR",
  file.path(ROOT, "analysis", "figure3_multimethod_v2", "inputs")
)
VARIANT <- Sys.getenv("FIGURE4_VARIANT", "strict")
ANALYSIS_NAME <- if (identical(VARIANT, "strict")) {
  "figure4_country_differences"
} else {
  paste0("figure4_country_differences_", VARIANT)
}
ANALYSIS_DIR <- file.path(ROOT, "analysis", ANALYSIS_NAME)
SOURCE_DIR <- file.path(ANALYSIS_DIR, "source_data")
LOG_DIR <- file.path(ANALYSIS_DIR, "logs")
dir.create(SOURCE_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(LOG_DIR, recursive = TRUE, showWarnings = FALSE)

MIN_COUNTRY_N <- as.integer(Sys.getenv("FIGURE4_MIN_COUNTRY_N", "20"))
MIN_COUNTRY_N_ORAL <- as.integer(Sys.getenv("FIGURE4_MIN_COUNTRY_N_ORAL", as.character(MIN_COUNTRY_N)))
MIN_COUNTRY_N_GUT <- as.integer(Sys.getenv("FIGURE4_MIN_COUNTRY_N_GUT", as.character(MIN_COUNTRY_N)))
if (any(!is.finite(c(MIN_COUNTRY_N_ORAL, MIN_COUNTRY_N_GUT))) ||
    any(c(MIN_COUNTRY_N_ORAL, MIN_COUNTRY_N_GUT) < 1L)) {
  stop("Figure 4 country sample-size thresholds must be positive integers")
}
workers <- as.integer(Sys.getenv("FIGURE4_WORKERS", "10"))
workers <- max(1L, min(workers, parallel::detectCores() - 1L))

country_to_iso2 <- c("Israel"="IL",
  "Australia" = "AU", "Austria" = "AT", "Bangladesh" = "BD",
  "Brazil" = "BR", "Canada" = "CA", "China" = "CN",
  "Ethiopia" = "ET", "Germany" = "DE", "India" = "IN",
  "Ireland" = "IE", "Italy" = "IT", "Japan" = "JP",
  "Malaysia" = "MY", "Mexico" = "MX", "Netherlands" = "NL",
  "New Zealand" = "NZ", "Portugal" = "PT", "Russia" = "RU",
  "South Africa" = "ZA", "Spain" = "ES", "Sweden" = "SE",
  "Thailand" = "TH", "United Kingdom" = "GB",
  "United States of America" = "US"
)

load_site <- function(site) {
  readRDS(file.path(INPUT_DIR, sprintf("Figure3_%s_multimethod_input.rds", site)))
}

varying_terms <- function(metadata, candidates) {
  candidates[vapply(candidates, function(term) {
    if (!term %in% names(metadata)) return(FALSE)
    values <- metadata[[term]]
    values <- values[!is.na(values)]
    length(unique(values)) > 1L
  }, logical(1))]
}

full_rank_terms <- function(metadata, base_term, candidates) {
  retained <- character()
  for (candidate in varying_terms(metadata, candidates)) {
    proposed <- c(retained, candidate)
    form <- as.formula(paste("~", paste(c(base_term, proposed), collapse = " + ")))
    design <- model.matrix(form, metadata)
    if (qr(design)$rank == ncol(design)) retained <- proposed
  }
  retained
}

align_metadata <- function(metadata, matrix_rows) {
  metadata <- as.data.frame(metadata, stringsAsFactors = FALSE)
  if (identical(rownames(metadata), matrix_rows)) return(metadata)
  idx <- match(matrix_rows, metadata$sample_id)
  if (anyNA(idx)) stop("Metadata cannot be aligned to abundance matrix")
  metadata <- metadata[idx, , drop = FALSE]
  rownames(metadata) <- metadata$sample_id
  metadata
}

prepare_site <- function(site) {
  obj <- load_site(site)
  metadata <- align_metadata(obj$metadata, rownames(obj$clr_z))
  min_country_n <- if (identical(site, "oral")) MIN_COUNTRY_N_ORAL else MIN_COUNTRY_N_GUT

  summary <- as.data.table(metadata)[, .(
    n = .N,
    projects = uniqueN(project),
    stage = paste(sort(unique(stage)), collapse = ";"),
    control = sum(disease_group == "Control", na.rm = TRUE),
    UC = sum(disease_group == "UC", na.rm = TRUE),
    CD = sum(disease_group == "CD", na.rm = TRUE),
    age_available = sum(is.finite(age_years_numeric)),
    sex_available = sum(!is.na(sex_harmonized) & sex_harmonized != "unresolved")
  ), by = country]
  summary[, eligible := n >= min_country_n]
  summary[, exclusion_reason := fifelse(eligible, "", sprintf("n < %d", min_country_n))]
  summary[, iso2 := unname(country_to_iso2[country])]
  if (summary[eligible == TRUE, anyNA(iso2)]) {
    stop("Missing ISO2 mapping for: ", paste(summary[eligible == TRUE & is.na(iso2), country], collapse = ", "))
  }

  eligible_countries <- summary[eligible == TRUE, country]
  keep <- metadata$country %in% eligible_countries
  metadata <- droplevels(metadata[keep, , drop = FALSE])
  metadata$iso2 <- unname(country_to_iso2[metadata$country])

  stage_order <- c("Stage 1", "Stage 2", "Stage 3")
  order_table <- unique(metadata[, c("iso2", "country", "stage")])
  order_table$stage_rank <- match(order_table$stage, stage_order)
  order_table <- order_table[order(order_table$stage_rank, order_table$iso2), ]
  iso_levels <- order_table$iso2
  metadata$iso2 <- factor(metadata$iso2, levels = iso_levels)
  metadata$disease_group <- factor(metadata$disease_group, levels = c("Control", "UC", "CD"))

  list(
    site = site,
    metadata = metadata,
    clr_z = obj$clr_z[rownames(metadata), , drop = FALSE],
    relative_abundance = obj$relative_abundance[rownames(metadata), , drop = FALSE],
    country_summary = summary,
    iso_levels = iso_levels
  )
}

fit_site <- function(site_data) {
  site <- site_data$site
  metadata <- site_data$metadata
  clr_z <- site_data$clr_z
  genera <- colnames(clr_z)
  fixed_terms <- full_rank_terms(metadata, "iso2", c("disease_group","processing_pipeline"))
  fixed_rhs <- paste(c("iso2", fixed_terms), collapse = " + ")
  random_terms <- varying_terms(metadata, c("project", "amplicon_region", "niche_class"))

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
          optimizer = "bobyqa", optCtrl = list(maxfun = 50000),
          check.rankX = "stop.deficient", check.conv.singular = "ignore"
        )
      ), error = function(e) e
    )

    if (inherits(fit, "error") || isSingular(fit, tol = 1e-4)) {
      if ("project" %in% random_terms && length(random_terms) > 1L) {
        model_type <- "lmer_project"
        used_random <- "project"
        fit <- tryCatch(
          lmer(
            make_lmer_formula(used_random), data = df, REML = FALSE,
            control = lmerControl(
              optimizer = "bobyqa", optCtrl = list(maxfun = 50000),
              check.rankX = "stop.deficient", check.conv.singular = "ignore"
            )
          ), error = function(e) e
        )
      }
    }

    if (inherits(fit, "error")) {
      model_type <- "lm_fallback"
      used_random <- character()
      fit <- simpleError("Random-effect fits failed; unadjusted LM fallback disabled")
    }

    if (inherits(fit, "error")) {
      return(list(
        result = data.table(site = site, genus = genera[j], contrast = NA_character_,
                            estimate = NA_real_, SE = NA_real_, statistic = NA_real_, p_value = NA_real_),
        status = data.table(site = site, genus = genera[j], status = "failed",
                            model_type = model_type, random_terms = paste(used_random, collapse = "+"),
                            message = conditionMessage(fit))
      ))
    }

    emm <- tryCatch(emmeans(fit, specs = ~ iso2, weights = "proportional"), error = function(e) e)
    if (inherits(emm, "error")) {
      return(list(
        result = data.table(site = site, genus = genera[j], contrast = NA_character_,
                            estimate = NA_real_, SE = NA_real_, statistic = NA_real_, p_value = NA_real_),
        status = data.table(site = site, genus = genera[j], status = "failed_emmeans",
                            model_type = model_type, random_terms = paste(used_random, collapse = "+"),
                            message = conditionMessage(emm))
      ))
    }

    ctr <- as.data.table(summary(contrast(emm, method = "pairwise", adjust = "none")))
    stat_col <- intersect(c("z.ratio", "t.ratio"), names(ctr))[1]
    out <- ctr[, .(
      site = site,
      genus = genera[j],
      contrast = as.character(contrast),
      estimate = as.numeric(estimate),
      SE = as.numeric(SE),
      statistic = if (!is.na(stat_col)) as.numeric(get(stat_col)) else NA_real_,
      p_value = as.numeric(p.value)
    )]
    out[, c("country1", "country2") := tstrsplit(contrast, " - ", fixed = TRUE)]

    status_message <- ""
    if (inherits(fit, "merMod")) {
      msg <- fit@optinfo$conv$lme4$messages
      if (!is.null(msg)) status_message <- paste(msg, collapse = "; ")
    }
    list(
      result = out,
      status = data.table(
        site = site, genus = genera[j],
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
      c("metadata", "clr_z", "genera", "fixed_rhs", "random_terms", "site", "fit_one"),
      envir = environment()
    )
    fitted <- parallel::parLapplyLB(cl, seq_along(genera), fit_one)
    parallel::stopCluster(cl)
  }

  results <- rbindlist(lapply(fitted, `[[`, "result"), use.names = TRUE, fill = TRUE)
  status <- rbindlist(lapply(fitted, `[[`, "status"), use.names = TRUE, fill = TRUE)
  results <- results[!is.na(country1) & !is.na(country2)]
  results[, fdr := p.adjust(p_value, method = "BH"), by = .(site, country1, country2)]
  results[, significant := is.finite(fdr) & fdr < 0.05]

  pair_grid <- as.data.table(t(combn(site_data$iso_levels, 2L)))
  setnames(pair_grid, c("country1", "country2"))
  pair_counts <- results[, .(
    differentially_abundant_genera = sum(significant, na.rm = TRUE),
    modeled_genera = sum(is.finite(p_value))
  ), by = .(site, country1, country2)]
  pair_counts <- merge(data.table(site = site, pair_grid), pair_counts,
                       by = c("site", "country1", "country2"), all.x = TRUE)
  pair_counts[is.na(differentially_abundant_genera), differentially_abundant_genera := 0L]

  us_results <- results[country1 == "US" | country2 == "US"]
  us_results[, country := fifelse(country1 == "US", country2, country1)]
  us_results[, estimate_country_vs_us := fifelse(country1 == "US", -estimate, estimate)]

  ra <- as.data.table(site_data$relative_abundance, keep.rownames = "analysis_id")
  ra_long <- melt(ra, id.vars = "analysis_id", variable.name = "genus", value.name = "relative_abundance")
  md_small <- as.data.table(metadata)[, .(
    analysis_id = rownames(metadata), sample_id, country, iso2 = as.character(iso2), stage,
    disease_group, project, amplicon_region, niche_class
  )]
  ra_long <- merge(ra_long, md_small, by = "analysis_id", all.x = TRUE, sort = FALSE)
  ra_long[, site := site]
  country_means <- ra_long[, .(mean_relative_abundance = mean(relative_abundance, na.rm = TRUE)),
                           by = .(site, iso2, country, stage, genus)]
  overall_means <- ra_long[, .(overall_mean_relative_abundance = mean(relative_abundance, na.rm = TRUE)),
                           by = .(site, genus)]

  list(
    results = results,
    pair_counts = pair_counts,
    us_results = us_results,
    country_means = country_means,
    overall_means = overall_means,
    abundance_long = ra_long,
    status = status,
    formula = data.table(
      site = site,
      fixed_terms = paste(c("iso2", fixed_terms), collapse = "+"),
      candidate_random_terms = paste(random_terms, collapse = "+"),
      omitted_terms = "stage (collinear with country); age and sex (insufficient coverage)"
    )
  )
}

message("Preparing country-level datasets (oral minimum n = ", MIN_COUNTRY_N_ORAL,
        "; gut minimum n = ", MIN_COUNTRY_N_GUT, ")")
site_data <- lapply(c("oral", "gut"), prepare_site)
names(site_data) <- c("oral", "gut")

for (site in names(site_data)) {
  fwrite(site_data[[site]]$country_summary,
         file.path(SOURCE_DIR, sprintf("Figure4_%s_country_eligibility.tsv", site)), sep = "\t")
}

outputs <- lapply(names(site_data), function(site) {
  message("Country LMM: ", site, " (", length(site_data[[site]]$iso_levels), " countries)")
  fit_site(site_data[[site]])
})
names(outputs) <- names(site_data)

write_combined <- function(component, filename) {
  x <- rbindlist(lapply(outputs, `[[`, component), use.names = TRUE, fill = TRUE)
  fwrite(x, file.path(SOURCE_DIR, filename), sep = "\t")
  x
}

all_results <- write_combined("results", "Figure4_country_LMM_all_pairwise.tsv")
pair_counts <- write_combined("pair_counts", "Figure4_country_pair_DA_counts.tsv")
us_results <- write_combined("us_results", "Figure4_country_vs_US_LMM.tsv")
country_means <- write_combined("country_means", "Figure4_country_genus_means.tsv")
overall_means <- write_combined("overall_means", "Figure4_genus_overall_means.tsv")
status <- write_combined("status", "Figure4_country_LMM_model_status.tsv")
formula <- write_combined("formula", "Figure4_country_LMM_formula_audit.tsv")

for (site in names(outputs)) {
  saveRDS(outputs[[site]]$abundance_long,
          file.path(SOURCE_DIR, sprintf("Figure4_%s_abundance_long.rds", site)), compress = "xz")
}

notes <- c(
  "Figure 4 country-level differential abundance analysis",
  sprintf("Analysis variant: %s", VARIANT),
  sprintf("Minimum eligible country sample size: oral n >= %d; gut n >= %d analysis-ready samples.",
          MIN_COUNTRY_N_ORAL, MIN_COUNTRY_N_GUT),
  "Oral and gut 16S data were analyzed separately.",
  "Response: genus-wise standardized CLR abundance from the locked Figure 3 inputs.",
  "Primary fixed effect: country (ISO2). Disease group was retained when the design remained full rank.",
  "Candidate random intercepts: project, amplicon region, and niche class when varying.",
  "Fallback hierarchy: full LMM, project-only LMM, then ordinary LM if the mixed model remained singular.",
  "Pairwise country contrasts were estimated with emmeans using proportional weights.",
  "BH-FDR was calculated across all modeled genera separately within each body-site and country pair.",
  "Stage was not included because stage is deterministically assigned by country in the current design.",
  "Age and sex were not included because coverage was insufficient, especially for oral samples.",
  "No simulated observations and no downsampling were used."
)
writeLines(notes, file.path(LOG_DIR, "Figure4_country_analysis_notes.txt"))
capture.output(sessionInfo(), file = file.path(LOG_DIR, "Figure4_country_sessionInfo.txt"))

print(pair_counts[, .(
  countries = uniqueN(c(country1, country2)),
  pairs = .N,
  pairs_with_DA = sum(differentially_abundant_genera > 0),
  max_DA_genera = max(differentially_abundant_genera)
), by = site])
print(status[, .N, by = .(site, model_type, status)][order(site, model_type, status)])
