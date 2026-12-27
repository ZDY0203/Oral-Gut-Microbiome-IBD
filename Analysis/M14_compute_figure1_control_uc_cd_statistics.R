#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE)
.libPaths(c(
  "@PROJECT@/tools/R_library_r441",
  "@PROJECT@/tools/R_library",
  .libPaths()
))

suppressPackageStartupMessages({
  library(data.table)
  library(vegan)
  library(nlme)
})

set.seed(20260812)
parallel_cores <- max(1L, min(8L, parallel::detectCores(logical = TRUE) - 2L))

root <- "@PROJECT@/analysis/manuscript_all_used_2026-12-05"
variant <- Sys.getenv("FIGURE1_VARIANT", "")
harmonized_dir <- Sys.getenv(
  "FIGURE1_HARMONIZED_DIR",
  file.path(root, "analysis", "figure1_16s", "harmonized")
)
legacy_name <- if (nzchar(variant)) paste0("statistics_", variant) else "statistics"
cache_name <- if (nzchar(variant)) paste0("cache_", variant) else "cache"
output_name <- if (nzchar(variant)) paste0("statistics_control_uc_cd_", variant) else "statistics_control_uc_cd"
legacy_statistics_dir <- file.path(root, "analysis", "figure1_16s", legacy_name)
cache_dir <- file.path(root, "analysis", "figure1_16s", cache_name)
output_dir <- file.path(root, "analysis", "figure1_16s", output_name)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

stage_levels <- c("Stage 1", "Stage 2", "Stage 3")
disease_levels <- c("Control", "UC", "CD")
metric_columns <- c("shannon", "simpson", "observed_genera_rarefied_5000")
metric_labels <- c("Shannon", "Simpson", "Observed genera")

meta_all <- fread(
  file.path(harmonized_dir, "Figure1_16S_primary_sample_metadata.tsv.gz"),
  check.names = FALSE
)
alpha_all <- fread(
  file.path(legacy_statistics_dir, "Figure1_EF_sample_alpha_diversity.tsv.gz"),
  check.names = FALSE
)

if (anyDuplicated(meta_all$canonical_id) || anyDuplicated(alpha_all$canonical_id)) {
  stop("Duplicated canonical IDs in Figure 1 inputs")
}
if (!setequal(meta_all$canonical_id, alpha_all$canonical_id)) {
  stop("Metadata and alpha-diversity sample IDs differ")
}

exclusion_ledger <- meta_all[, .(
  samples = .N,
  action = fifelse(
    disease_group %chin% disease_levels,
    "Retained in Control/UC/CD primary analysis",
    "Excluded: IBD subtype unavailable"
  )
), by = .(site, stage, disease_group)]
fwrite(
  exclusion_ledger,
  file.path(output_dir, "Figure1_Control_UC_CD_exclusion_ledger.tsv"),
  sep = "\t"
)

meta <- meta_all[disease_group %chin% disease_levels]
alpha <- alpha_all[disease_group %chin% disease_levels]
meta[, `:=`(
  stage = factor(stage, levels = stage_levels),
  disease_group = factor(disease_group, levels = disease_levels)
)]
alpha[, `:=`(
  stage = factor(stage, levels = stage_levels),
  disease_group = factor(disease_group, levels = disease_levels)
)]

sample_summary <- unique(alpha[, .(
  canonical_id, project, country, stage, site, disease_group
)])[, .(
  samples = .N,
  projects = uniqueN(project),
  countries = uniqueN(country)
), by = .(site, stage, disease_group)]
fwrite(
  sample_summary,
  file.path(output_dir, "Figure1_Control_UC_CD_sample_summary.tsv"),
  sep = "\t"
)

alpha_long <- melt(
  alpha,
  id.vars = c(
    "canonical_id", "sample_id", "project", "country", "stage", "site",
    "disease_group", "amplicon_region", "niche_class",
    "age_years_numeric", "sex_harmonized"
  ),
  measure.vars = metric_columns,
  variable.name = "metric", value.name = "value"
)
alpha_long[, metric := factor(metric, levels = metric_columns, labels = metric_labels)]
fwrite(
  alpha_long,
  file.path(output_dir, "Figure1_EF_Control_UC_CD_alpha_long.tsv.gz"),
  sep = "\t"
)

run_pairwise_wilcox <- function(data, site_value, metric_name, scope, stage_value = NA_character_) {
  groups <- disease_levels[disease_levels %in% as.character(unique(data$disease_group))]
  if (length(groups) < 2L) return(data.table())
  pairs <- combn(groups, 2L, simplify = FALSE)
  rows <- lapply(pairs, function(pair) {
    x <- data[disease_group == pair[1L], get(metric_name)]
    y <- data[disease_group == pair[2L], get(metric_name)]
    test <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
    data.table(
      site = site_value,
      scope = scope,
      stage = stage_value,
      metric = metric_name,
      group1 = pair[1L],
      group2 = pair[2L],
      n1 = length(x),
      n2 = length(y),
      statistic = unname(test$statistic),
      p = test$p.value
    )
  })
  rbindlist(rows, fill = TRUE)
}

overall_rows <- list()
overall_pairwise_rows <- list()
stage_rows <- list()
stage_pairwise_rows <- list()
model_rows <- list()

for (site_value in sort(unique(alpha$site))) {
  for (metric_name in metric_columns) {
    data_site <- alpha[site == site_value]
    groups_present <- disease_levels[disease_levels %in% as.character(unique(data_site$disease_group))]
    omnibus <- kruskal.test(data_site[[metric_name]] ~ data_site$disease_group)
    overall_rows[[paste(site_value, metric_name, sep = "::")]] <- data.table(
      site = site_value,
      scope = "Control_UC_CD_overall",
      metric = metric_name,
      test = "Kruskal-Wallis",
      n = nrow(data_site),
      groups = length(groups_present),
      statistic = unname(omnibus$statistic),
      df = unname(omnibus$parameter),
      p = omnibus$p.value
    )
    overall_pairwise_rows[[paste(site_value, metric_name, sep = "::")]] <-
      run_pairwise_wilcox(
        data_site, site_value, metric_name, "Control_UC_CD_overall"
      )

    for (stage_value in stage_levels) {
      data_stage <- data_site[stage == stage_value]
      groups_stage <- disease_levels[
        disease_levels %in% as.character(unique(data_stage$disease_group))
      ]
      if (length(groups_stage) < 2L) next
      if (length(groups_stage) == 2L) {
        test <- suppressWarnings(wilcox.test(
          data_stage[[metric_name]] ~ droplevels(data_stage$disease_group),
          exact = FALSE
        ))
        test_name <- "Wilcoxon rank-sum"
        statistic <- unname(test$statistic)
        df <- NA_real_
      } else {
        test <- kruskal.test(data_stage[[metric_name]] ~ data_stage$disease_group)
        test_name <- "Kruskal-Wallis"
        statistic <- unname(test$statistic)
        df <- unname(test$parameter)
      }
      stage_rows[[paste(site_value, stage_value, metric_name, sep = "::")]] <- data.table(
        site = site_value,
        scope = "Control_UC_CD_within_stage",
        stage = stage_value,
        metric = metric_name,
        test = test_name,
        n = nrow(data_stage),
        groups = length(groups_stage),
        statistic = statistic,
        df = df,
        p = test$p.value
      )
      stage_pairwise_rows[[paste(site_value, stage_value, metric_name, sep = "::")]] <-
        run_pairwise_wilcox(
          data_stage, site_value, metric_name,
          "Control_UC_CD_within_stage", stage_value
        )
    }

    model_data <- copy(data_site)
    model_data[, response := get(metric_name)]
    if (metric_name == "observed_genera_rarefied_5000") {
      model_data[, response := log1p(response)]
    }
    model_data <- model_data[is.finite(response)]
    model_data[, `:=`(
      project = droplevels(factor(project)),
      stage = droplevels(stage),
      disease_group = droplevels(disease_group),
      amplicon_region = droplevels(factor(amplicon_region))
    )]
    mixed_fit <- try(
      lme(
        response ~ stage + disease_group + amplicon_region,
        random = ~1 | project,
        data = model_data,
        method = "REML",
        na.action = na.omit,
        control = lmeControl(opt = "optim", maxIter = 200, msMaxIter = 200)
      ),
      silent = TRUE
    )
    if (!inherits(mixed_fit, "try-error")) {
      mixed_anova <- as.data.table(
        anova(mixed_fit, type = "marginal"), keep.rownames = "term"
      )
      setnames(
        mixed_anova,
        c("numDF", "denDF", "F-value", "p-value"),
        c("num_df", "den_df", "statistic", "p"),
        skip_absent = TRUE
      )
      mixed_anova[, `:=`(
        site = site_value,
        metric = metric_name,
        model = "lme: stage + disease_group + amplicon_region; random intercept project",
        n = nobs(mixed_fit)
      )]
      model_rows[[paste(site_value, metric_name, sep = "::")]] <- mixed_anova
    }
  }
}

overall_result <- rbindlist(overall_rows, fill = TRUE)
overall_result[, p_fdr := p.adjust(p, method = "BH")]
overall_pairwise_result <- rbindlist(overall_pairwise_rows, fill = TRUE)
overall_pairwise_result[, p_fdr := p.adjust(p, method = "BH"), by = .(site, metric)]
stage_result <- rbindlist(stage_rows, fill = TRUE)
stage_result[, p_fdr := p.adjust(p, method = "BH"), by = .(site, metric)]
stage_pairwise_result <- rbindlist(stage_pairwise_rows, fill = TRUE)
stage_pairwise_result[, p_fdr := p.adjust(p, method = "BH"), by = .(site, metric, stage)]
model_result <- rbindlist(model_rows, fill = TRUE)
if (nrow(model_result)) model_result[, p_fdr := p.adjust(p, method = "BH")]

fwrite(overall_result, file.path(output_dir, "Figure1_E_Control_UC_CD_overall_tests.tsv"), sep = "\t")
fwrite(overall_pairwise_result, file.path(output_dir, "Figure1_E_Control_UC_CD_pairwise_tests.tsv"), sep = "\t")
fwrite(stage_result, file.path(output_dir, "Figure1_F_Control_UC_CD_stage_tests.tsv"), sep = "\t")
fwrite(stage_pairwise_result, file.path(output_dir, "Figure1_F_Control_UC_CD_pairwise_tests.tsv"), sep = "\t")
fwrite(model_result, file.path(output_dir, "Figure1_F_Control_UC_CD_lme_anova.tsv"), sep = "\t")

extract_adonis <- function(result, site_value, scope, n, formula_text) {
  table <- as.data.table(as.data.frame(result), keep.rownames = "term")
  setnames(
    table,
    c("Df", "SumOfSqs", "R2", "F", "Pr(>F)"),
    c("df", "sum_of_squares", "r2", "f", "p"),
    skip_absent = TRUE
  )
  table[, `:=`(
    site = site_value,
    scope = scope,
    n = n,
    permutations = 9999L,
    model = formula_text
  )]
  table
}

extract_permdisp <- function(distance, grouping, site_value, scope, n) {
  dispersion <- betadisper(distance, grouping, type = "median", bias.adjust = FALSE)
  result <- permutest(
    dispersion, permutations = 9999, parallel = parallel_cores
  )
  table <- as.data.table(as.data.frame(result$tab), keep.rownames = "term")
  setnames(
    table,
    c("Df", "Sum Sq", "Mean Sq", "F", "N.Perm", "Pr(>F)"),
    c("df", "sum_of_squares", "mean_square", "f", "permutations", "p"),
    skip_absent = TRUE
  )
  row <- table[term == "Groups"]
  row[, `:=`(site = site_value, scope = scope, n = n)]
  list(
    result = row,
    distances = data.table(
      site = site_value,
      scope = scope,
      unit_id = names(dispersion$distances),
      group = as.character(grouping),
      distance_to_spatial_median = as.numeric(dispersion$distances)
    )
  )
}

pairwise_wilcox_axes <- function(coordinates, site_value, scope, group_column) {
  groups <- if (group_column == "disease_group") disease_levels else stage_levels
  groups <- groups[groups %in% as.character(unique(coordinates[[group_column]]))]
  pairs <- combn(groups, 2L, simplify = FALSE)
  rows <- list()
  for (axis_name in c("MDS1", "MDS2")) {
    for (pair in pairs) {
      x <- coordinates[get(group_column) == pair[1L], get(axis_name)]
      y <- coordinates[get(group_column) == pair[2L], get(axis_name)]
      test <- suppressWarnings(wilcox.test(x, y, exact = FALSE))
      rows[[length(rows) + 1L]] <- data.table(
        site = site_value,
        scope = scope,
        axis = axis_name,
        group1 = pair[1L],
        group2 = pair[2L],
        n1 = length(x),
        n2 = length(y),
        statistic = unname(test$statistic),
        p = test$p.value
      )
    }
  }
  result <- rbindlist(rows, fill = TRUE)
  result[, p_fdr := p.adjust(p, method = "BH"), by = axis]
  result
}

coordinate_rows <- list()
conditioned_rows <- list()
axis_variance_rows <- list()
axis_pairwise_rows <- list()
permanova_rows <- list()
permdisp_rows <- list()
permdisp_distance_rows <- list()

for (site_value in sort(unique(meta$site))) {
  cat("Starting beta-diversity statistics for", site_value, "using", parallel_cores, "cores\n")
  flush.console()
  full_distance <- readRDS(file.path(
    cache_dir, paste0("Figure1_", site_value, "_robust_aitchison_distance.rds")
  ))
  full_labels <- attr(full_distance, "Labels")
  retained_labels <- full_labels[full_labels %chin% meta$canonical_id]
  retained_index <- match(retained_labels, full_labels)
  distance <- as.dist(as.matrix(full_distance)[retained_index, retained_index])
  site_meta <- meta[match(retained_labels, canonical_id)]
  if (anyNA(site_meta$canonical_id)) stop("Distance labels do not match metadata for ", site_value)
  site_meta <- droplevels(site_meta)

  ordination <- wcmdscale(
    distance, k = min(8L, nrow(site_meta) - 1L), eig = TRUE, add = "lingoes"
  )
  coordinates <- as.data.table(ordination$points)
  setnames(coordinates, paste0("MDS", seq_len(ncol(coordinates))))
  coordinates <- cbind(site_meta, coordinates)
  positive_eigen <- ordination$eig[ordination$eig > 0]
  axis_percent <- 100 * positive_eigen / sum(positive_eigen)
  coordinate_rows[[site_value]] <- coordinates
  axis_variance_rows[[site_value]] <- data.table(
    site = site_value,
    axis = paste0("MDS", seq_along(axis_percent)),
    percent = axis_percent
  )
  axis_pairwise_rows[[paste(site_value, "disease", sep = "::")]] <-
    pairwise_wilcox_axes(
      coordinates, site_value, "disease_MDS_axes", "disease_group"
    )
  axis_pairwise_rows[[paste(site_value, "stage", sep = "::")]] <-
    pairwise_wilcox_axes(coordinates, site_value, "stage_MDS_axes", "stage")

  # The main Figure 1 uses the unconditioned robust-Aitchison PCoA.  A full
  # distance-based capscale with thousands of samples is cubic in sample count
  # and was the dominant runtime despite not entering the main panel.  Retain a
  # reproducible project-adjusted diagnostic by residualising each displayed
  # PCoA axis against project; the method is recorded explicitly in the table.
  project_frame <- data.frame(project = site_meta$project)
  conditioned_scores <- data.table(
    MDS1_conditioned = residuals(lm(coordinates$MDS1 ~ project, data = project_frame)),
    MDS2_conditioned = residuals(lm(coordinates$MDS2 ~ project, data = project_frame)),
    conditioning_method = "linear residualisation of displayed PCoA axis by project"
  )
  conditioned_rows[[site_value]] <- cbind(site_meta, conditioned_scores)

  adjusted_formula <- if (site_value == "oral") {
    distance ~ stage + disease_group + amplicon_region + niche_class
  } else {
    distance ~ stage + disease_group + amplicon_region
  }
  adjusted <- adonis2(
    adjusted_formula, data = site_meta, permutations = 9999,
    by = "margin", parallel = parallel_cores
  )
  permanova_rows[[site_value]] <- extract_adonis(
    adjusted,
    site_value,
    "marginal_adjusted_Control_UC_CD",
    nrow(site_meta),
    paste(deparse(adjusted_formula), collapse = " ")
  )

  disease_dispersion <- extract_permdisp(
    distance, site_meta$disease_group, site_value,
    "Control_UC_CD", nrow(site_meta)
  )
  stage_dispersion <- extract_permdisp(
    distance, site_meta$stage, site_value,
    "epidemiological_stage", nrow(site_meta)
  )
  permdisp_rows[[paste(site_value, "disease", sep = "::")]] <- disease_dispersion$result
  permdisp_rows[[paste(site_value, "stage", sep = "::")]] <- stage_dispersion$result
  permdisp_distance_rows[[paste(site_value, "disease", sep = "::")]] <- disease_dispersion$distances
  permdisp_distance_rows[[paste(site_value, "stage", sep = "::")]] <- stage_dispersion$distances
  cat("Completed beta-diversity statistics for", site_value, "\n")
  flush.console()
}

coordinates_result <- rbindlist(coordinate_rows, fill = TRUE)
conditioned_result <- rbindlist(conditioned_rows, fill = TRUE)
axis_variance_result <- rbindlist(axis_variance_rows, fill = TRUE)
axis_pairwise_result <- rbindlist(axis_pairwise_rows, fill = TRUE)
permanova_result <- rbindlist(permanova_rows, fill = TRUE)
permanova_result[, p_fdr := NA_real_]
permanova_result[!is.na(p), p_fdr := p.adjust(p, method = "BH")]
permdisp_result <- rbindlist(permdisp_rows, fill = TRUE)
permdisp_result[, p_fdr := p.adjust(p, method = "BH")]

fwrite(coordinates_result, file.path(output_dir, "Figure1_GH_Control_UC_CD_MDS_coordinates.tsv.gz"), sep = "\t")
fwrite(conditioned_result, file.path(output_dir, "Figure1_GH_Control_UC_CD_conditioned_MDS.tsv.gz"), sep = "\t")
fwrite(axis_variance_result, file.path(output_dir, "Figure1_GH_Control_UC_CD_axis_variance.tsv"), sep = "\t")
fwrite(axis_pairwise_result, file.path(output_dir, "Figure1_GH_Control_UC_CD_axis_pairwise_tests.tsv"), sep = "\t")
fwrite(permanova_result, file.path(output_dir, "Figure1_GH_Control_UC_CD_PERMANOVA.tsv"), sep = "\t")
fwrite(permdisp_result, file.path(output_dir, "Figure1_GH_Control_UC_CD_PERMDISP.tsv"), sep = "\t")
fwrite(
  rbindlist(permdisp_distance_rows, fill = TRUE),
  file.path(output_dir, "Figure1_GH_Control_UC_CD_PERMDISP_distances.tsv.gz"),
  sep = "\t"
)

cat("Control/UC/CD statistics completed\n")
cat("Retained oral samples:", alpha[site == "oral", .N], "\n")
cat("Retained gut samples:", alpha[site == "gut", .N], "\n")
cat("Excluded unclassified IBD samples:", alpha_all[!disease_group %chin% disease_levels, .N], "\n")
cat("Alpha omnibus tests:", nrow(overall_result), "\n")
cat("Stage-specific alpha tests:", nrow(stage_result), "\n")
cat("PERMANOVA rows:", nrow(permanova_result), "\n")
