source("@PROJECT@/analysis/manuscript_all_used_2026-12-05/adapted_scripts/figure3_multimethod_common.R")

suppressPackageStartupMessages(library(data.table))

method_files <- c(
  LMM = "Figure3_LMM_results.tsv",
  ALDEx2 = "Figure3_ALDEx2_results.tsv",
  `ANCOM-BC2` = "Figure3_ANCOMBC2_results.tsv",
  MaAsLin2 = "Figure3_MaAsLin2_results.tsv"
)

missing_files <- names(method_files)[!file.exists(file.path(FIG3_SOURCE_DIR, method_files))]
if (length(missing_files)) {
  stop("Missing completed method results: ", paste(missing_files, collapse = ", "))
}

method_results <- rbindlist(lapply(names(method_files), function(method_name) {
  path <- file.path(FIG3_SOURCE_DIR, method_files[[method_name]])
  result <- fread(path)
  result[, method := method_name]
  result[, .(
    site, genus, contrast, method,
    estimate = as.numeric(estimate),
    p_value = as.numeric(p_value),
    fdr = as.numeric(fdr),
    significant = as.logical(significant)
  )]
}), use.names = TRUE, fill = TRUE)

# run_figure3_maaslin2.R restores MaAsLin2's syntactic feature aliases before
# writing its result table. Validate that contract here instead of sanitising a
# second time, which would corrupt already-restored names such as CAG-196.
for (site_name in c("oral", "gut")) {
  original_names <- colnames(figure3_load_site(site_name)$relative_abundance)
  unmapped <- method_results[
    method == "MaAsLin2" & site == site_name & !genus %chin% original_names,
    unique(genus)
  ]
  if (length(unmapped)) {
    stop(
      "MaAsLin2 result contains genus labels absent from the locked input for ",
      site_name, ": ", paste(unmapped, collapse = ", ")
    )
  }
}

if (method_results[, anyDuplicated(paste(site, genus, contrast, method))]) {
  stop("Duplicate site/genus/contrast/method records detected")
}

lmm_reference <- method_results[method == "LMM", .(
  site, genus, contrast,
  lmm_estimate = estimate,
  lmm_fdr = fdr,
  lmm_significant = significant
)]

concordance <- merge(
  method_results,
  lmm_reference,
  by = c("site", "genus", "contrast"),
  all.x = TRUE,
  sort = FALSE
)
concordance[, direction_concordant :=
  is.finite(estimate) & is.finite(lmm_estimate) &
  sign(estimate) == sign(lmm_estimate)]
concordance[method == "LMM" & is.finite(lmm_estimate), direction_concordant := TRUE]
concordance[, sig_dir := significant %in% TRUE & direction_concordant %in% TRUE]

method_order <- names(method_files)
concordance[, method := factor(method, levels = method_order)]
setorder(concordance, site, contrast, genus, method)

record_summary <- concordance[, .(
  n_methods_tested = sum(is.finite(fdr)),
  n_methods_significant = sum(significant %in% TRUE),
  n_methods_direction = sum(direction_concordant %in% TRUE),
  n_methods_sig_dir = sum(sig_dir %in% TRUE),
  four_method_consensus = sum(sig_dir %in% TRUE) == length(method_order)
), by = .(site, genus, contrast)]

concordance_summary <- concordance[, .(
  modeled_taxa = uniqueN(genus),
  significant_taxa = sum(significant %in% TRUE),
  direction_concordant_taxa = sum(direction_concordant %in% TRUE),
  significant_and_direction_concordant_taxa = sum(sig_dir %in% TRUE),
  sig_dir_percent = 100 * mean(sig_dir %in% TRUE),
  direction_only_percent = 100 * mean(direction_concordant %in% TRUE)
), by = .(site, contrast, method)]

method_intersections <- concordance[, .(
  included = significant %in% TRUE
), by = .(site, genus, contrast, method)]
method_intersections <- dcast(
  method_intersections,
  site + genus + contrast ~ method,
  value.var = "included",
  fill = FALSE
)
for (method_name in method_order) {
  if (!method_name %in% names(method_intersections)) method_intersections[, (method_name) := FALSE]
}
method_intersections[, intersection := apply(.SD, 1, function(values) {
  selected <- method_order[as.logical(values)]
  if (length(selected)) paste(selected, collapse = " + ") else "None"
}), .SDcols = method_order]
intersection_summary <- method_intersections[, .N, by = .(site, contrast, intersection)]

means_by_stage <- list()
means_overall_list <- list()
sample_long <- list()
for (site_name in c("oral", "gut")) {
  site_object <- figure3_load_site(site_name)
  rel <- as.data.table(site_object$relative_abundance, keep.rownames = "canonical_id")
  metadata <- as.data.table(site_object$metadata, keep.rownames = "canonical_id")
  rel_long <- melt(
    rel,
    id.vars = "canonical_id",
    variable.name = "genus",
    value.name = "relative_abundance"
  )
  rel_long <- merge(
    rel_long,
    metadata[, .(canonical_id, stage)],
    by = "canonical_id",
    all.x = TRUE,
    sort = FALSE
  )
  rel_long[, site := site_name]
  means_by_stage[[site_name]] <- rel_long[, .(
    mean_relative_abundance = mean(relative_abundance, na.rm = TRUE),
    median_relative_abundance = median(relative_abundance, na.rm = TRUE),
    prevalence = mean(relative_abundance > 0, na.rm = TRUE)
  ), by = .(site, genus, stage)]
  means_overall_list[[site_name]] <- rel_long[, .(
    mean_relative_abundance = mean(relative_abundance, na.rm = TRUE),
    max_prevalence = mean(relative_abundance > 0, na.rm = TRUE)
  ), by = .(site, genus)]
  sample_long[[site_name]] <- rel_long
}
means_by_stage <- rbindlist(means_by_stage)
means_overall <- rbindlist(means_overall_list)

selection <- record_summary[, .(
  consensus_contrasts = sum(four_method_consensus),
  max_methods_sig_dir = max(n_methods_sig_dir),
  total_methods_sig_dir = sum(n_methods_sig_dir)
), by = .(site, genus)]
best_lmm <- lmm_reference[, .(
  best_lmm_fdr = suppressWarnings(min(lmm_fdr, na.rm = TRUE)),
  any_lmm_significant = any(lmm_significant %in% TRUE)
), by = .(site, genus)]
best_lmm[!is.finite(best_lmm_fdr), best_lmm_fdr := NA_real_]
selection <- merge(selection, best_lmm, by = c("site", "genus"), all.x = TRUE)
selection <- merge(selection, means_overall, by = c("site", "genus"), all.x = TRUE)
setorder(
  selection,
  site,
  -consensus_contrasts,
  -max_methods_sig_dir,
  -total_methods_sig_dir,
  best_lmm_fdr,
  -mean_relative_abundance
)
selection[, site_rank := seq_len(.N), by = site]
selection[, panel_b_selected := site_rank <= 30L]
selection[, panel_c_selected := site_rank <= 10L]

panel_a <- lmm_reference[, .(
  differentially_abundant_taxa = sum(lmm_significant %in% TRUE),
  modeled_taxa = .N
), by = .(site, contrast)]

panel_b_taxa <- selection[panel_b_selected == TRUE, .(site, genus, site_rank)]
panel_b_lmm <- merge(
  lmm_reference[contrast %in% c("Stage 1 - Stage 3", "Stage 2 - Stage 3")],
  panel_b_taxa,
  by = c("site", "genus")
)
panel_b_methods <- merge(record_summary, panel_b_taxa, by = c("site", "genus"))
panel_b_means <- merge(means_by_stage, panel_b_taxa, by = c("site", "genus"))
panel_b_overall <- merge(means_overall, panel_b_taxa, by = c("site", "genus"))

panel_c_taxa <- selection[panel_c_selected == TRUE, .(site, genus, site_rank)]
panel_c <- rbindlist(sample_long, use.names = TRUE, fill = TRUE)
panel_c <- merge(panel_c, panel_c_taxa, by = c("site", "genus"))
panel_c[, abundance_for_plot := log10(pmax(relative_abundance, 1e-6))]

lefse_path <- file.path(FIG3_SOURCE_DIR, "Figure3_LEfSe_results.tsv")
if (!file.exists(lefse_path)) stop("Missing completed LEfSe results")
lefse <- fread(lefse_path)
lefse <- merge(lefse, lmm_reference, by = c("site", "genus", "contrast"), all.x = TRUE)
lefse[, direction_concordant :=
  is.finite(signed_lda) & is.finite(lmm_estimate) &
  sign(signed_lda) == sign(lmm_estimate)]
lefse[, lefse_sig_dir := significant %in% TRUE & direction_concordant %in% TRUE]

five_method <- merge(record_summary, lefse[, .(
  site, genus, contrast,
  lefse_fdr = fdr,
  lefse_direction_concordant = direction_concordant,
  lefse_sig_dir
)], by = c("site", "genus", "contrast"), all.x = TRUE)
five_method[is.na(lefse_sig_dir), lefse_sig_dir := FALSE]
five_method[, five_method_consensus := four_method_consensus & lefse_sig_dir]

panel_def <- lefse[displayed_by_lefse %in% TRUE]
panel_def[, abs_lda := abs(signed_lda)]
setorder(panel_def, site, contrast, enriched_stage, -abs_lda)
panel_def[, group_rank := seq_len(.N), by = .(site, contrast, enriched_stage)]
panel_def <- panel_def[group_rank <= 15L]

fwrite(method_results, file.path(FIG3_SOURCE_DIR, "Figure3_all_four_method_results.tsv"), sep = "\t")
fwrite(concordance, file.path(FIG3_SOURCE_DIR, "Figure3_method_concordance_records.tsv"), sep = "\t")
fwrite(record_summary, file.path(FIG3_SOURCE_DIR, "Figure3_method_support_by_taxon_contrast.tsv"), sep = "\t")
fwrite(concordance_summary, file.path(FIG3_SOURCE_DIR, "Figure3_method_concordance_summary.tsv"), sep = "\t")
fwrite(intersection_summary, file.path(FIG3_SOURCE_DIR, "Figure3_method_intersection_summary.tsv"), sep = "\t")
fwrite(selection, file.path(FIG3_SOURCE_DIR, "Figure3_taxon_selection_audit.tsv"), sep = "\t")
fwrite(five_method, file.path(FIG3_SOURCE_DIR, "Figure3_five_method_consensus.tsv"), sep = "\t")
fwrite(panel_a, file.path(FIG3_SOURCE_DIR, "Figure3A_bubble_counts.tsv"), sep = "\t")
fwrite(panel_b_lmm, file.path(FIG3_SOURCE_DIR, "Figure3B_lmm_fdr.tsv"), sep = "\t")
fwrite(panel_b_methods, file.path(FIG3_SOURCE_DIR, "Figure3B_method_support.tsv"), sep = "\t")
fwrite(panel_b_means, file.path(FIG3_SOURCE_DIR, "Figure3B_stage_means.tsv"), sep = "\t")
fwrite(panel_b_overall, file.path(FIG3_SOURCE_DIR, "Figure3B_overall_means.tsv"), sep = "\t")
fwrite(panel_c, file.path(FIG3_SOURCE_DIR, "Figure3C_ridge_source.tsv.gz"), sep = "\t")
fwrite(panel_def, file.path(FIG3_SOURCE_DIR, "Figure3D-F_LEfSe_display.tsv"), sep = "\t")

audit_lines <- c(
  "Figure 3 multimethod assembly",
  "Primary discovery method for panel A: LMM, BH-FDR < 0.05.",
  "Panel B four-method support: LMM, ALDEx2, ANCOM-BC2, MaAsLin2; BH-FDR < 0.05 and sign concordant with LMM.",
  "Panel B taxa: predeclared rank by number of four-method-consensus contrasts, maximum and total method support, best LMM FDR, then mean abundance; top 30 per site.",
  "Panel C taxa: top 10 per site from the same predeclared ranking.",
  "Panels D-F: LEfSe baseline p < 0.01; up to 15 taxa per site, contrast, and enriched stage (up to 30 total per contrast), ranked by absolute LDA.",
  "Five-method consensus: four-method consensus plus LEfSe BH-FDR < 0.05 and direction concordant with LMM.",
  paste0("Generated: ", format(Sys.time(), tz = "Asia/Shanghai", usetz = TRUE))
)
writeLines(audit_lines, file.path(FIG3_LOG_DIR, "Figure3_assembly_rules.txt"))

print(panel_a)
print(five_method[, .(five_method_consensus = sum(five_method_consensus)), by = .(site, contrast)])
