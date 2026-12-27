options(stringsAsFactors=FALSE)
B <- '@PROJECT@'
ROOT <- normalizePath("tmp/fit", winslash="/")
.libPaths(c(file.path(B,'tools/R_library'),file.path(B,'tools/R_library_r441'),'@PROJECT@/tools/R_legacy',.libPaths()))
suppressPackageStartupMessages({library(data.table);library(ggplot2);library(dplyr);library(tidyr);library(patchwork);library(scales);library(ragg);library(svglite)})
set.seed(20261016)
grDevices::pdfFonts(Arial=grDevices::pdfFonts()$Helvetica)
stage_levels <- paste0("Stage ", 1:3)
threshold_levels <- c(1, 5, 10, 20, 30, 40, 50)
pal_diagnosis <- c(Control = "#5596F0", IBD = "#FFCC00")
pal_stage <- c("Stage 1" = "#1B9E77", "Stage 2" = "#D95F02", "Stage 3" = "#7570B3")

# Use citation-style cohort labels in the figure while preserving the original
# study name and BioProject accession in every exported source-data table.
study_display_map <- c(
  "GMrepo_PRJNA793776" = "Luo_2024",
  "GMrepo_PRJNA813736" = "Stockdale_2022",
  "GMrepo_PRJNA983946" = "Yadav_2024",
  "GMrepo_PRJNA993675" = "Kumbhari_2024",
  "GMrepo_PRJEB42155" = "Mills_2022",
  "HallAB_2017" = "Hall_2017",
  "HeQ_2017" = "He_2017",
  "HMP_2019_ibdmdb" = "Lloyd-Price_2019",
  "NielsenHB_2014" = "Nielsen_2014",
  "WengY_2019" = "Weng_2019"
)
display_study <- function(x) {
  mapped <- unname(study_display_map[as.character(x)])
  ifelse(is.na(mapped), as.character(x), mapped)
}
display_cohort <- function(x) {
  vapply(strsplit(as.character(x), " \\| "), function(parts) {
    paste0(display_study(parts[1]), if (length(parts) > 1) paste0("\n", parts[2]) else "")
  }, character(1))
}
log10_axis_labels <- function(x) {
  exponents <- suppressWarnings(log10(x))
  ifelse(is.finite(exponents), paste0("10^", as.integer(round(exponents))), "")
}

reference_theme <- theme_bw(base_size = 7.2, base_family = "Arial") +
  theme(
    panel.grid.major = element_line(colour = "#D0D0D0", linewidth = 0.28),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(colour = "#222222", linewidth = 0.42),
    axis.line = element_blank(),
    axis.ticks = element_line(colour = "#222222", linewidth = 0.35),
    axis.text = element_text(colour = "#222222", size = 6.5),
    axis.title = element_text(colour = "#222222", size = 7.2),
    strip.background = element_rect(fill = "#E9E9E9", colour = "#777777", linewidth = 0.3),
    strip.text = element_text(face = "bold", size = 6.6),
    plot.title = element_text(face = "bold", size = 8.6, hjust = 0.5, margin = margin(b = 3)),
    plot.subtitle = element_text(size = 6.1, colour = "#5A5A5A", hjust = 0.5, margin = margin(b = 3)),
    legend.title = element_text(face = "bold", size = 6.5),
    legend.text = element_text(size = 6.2),
    plot.margin = margin(3, 4, 3, 4)
  )

fmt_p <- function(x) {
  ifelse(is.na(x), "NA", ifelse(x < 0.001, "<0.001", sprintf("%.3f", x)))
}
sig_star <- function(q) {
  ifelse(is.na(q), "", ifelse(q < 0.001, "***", ifelse(q < 0.01, "**", ifelse(q < 0.05, "*", ""))))
}
safe_auc <- function(case, control) {
  case <- case[is.finite(case)]
  control <- control[is.finite(control)]
  if (!length(case) || !length(control)) return(NA_real_)
  ranks <- rank(c(case, control), ties.method = "average")
  (sum(ranks[seq_along(case)]) - length(case) * (length(case) + 1) / 2) /
    (length(case) * length(control))
}
safe_wilcox <- function(case, control) {
  if (sum(is.finite(case)) < 3 || sum(is.finite(control)) < 3) return(NA_real_)
  tryCatch(wilcox.test(case, control, exact = FALSE)$p.value, error = function(e) NA_real_)
}
canonical_species <- function(x) paste0("s__", gsub(" ", "_", x, fixed = TRUE))
paper_row <- function(dt, label) {
  i <- match(label, as.character(dt[[1]]))
  if (is.na(i)) return(rep(NA_character_, ncol(dt) - 1L))
  as.character(unlist(dt[i, -1, with = FALSE], use.names = FALSE))
}

# Load box statistics on the scale used by the original geom_boxplot.
# A private weight index maps each plotted group to exactly one summary row.
from_boxes <- function(plot, boxes) {
  decode <- function(spec) {
    if (spec == "none") return(numeric())
    pairs <- strsplit(strsplit(spec, ";", fixed=TRUE)[[1]], ":", fixed=TRUE)
    unlist(lapply(pairs, function(x) rep(as.numeric(x[1]), as.integer(x[2]))))
  }
  plot$mapping$weight <- aes(weight = box_index)$weight
  plot$layers[[1]]$stat <- ggproto(NULL, StatBoxplot,
    compute_group = function(data, scales, width=NULL, na.rm=FALSE,
                             coef=1.5, flipped_aes=FALSE, quantile.type=7) {
      stopifnot(nrow(data)==1L, !flipped_aes)
      r <- boxes[data$weight[1],]
      out <- data.frame(ymin=r$ymin, lower=r$lower, middle=r$middle, upper=r$upper,
                        ymax=r$ymax, x=data$x[1], width=width, relvarwidth=sqrt(r$n),
                        flipped_aes=FALSE)
      out$outliers <- list(decode(r$outlier_frequencies))
      out
    }
  )
  plot
}
read_summary <- function(key) fread(file.path("summary",paste0(key,".tsv")))
box_rows <- function(key) {
  x <- read_summary(key)
  x[, box_index := .I]
  x[, oes_plot := 10^middle]
  x
}
cohort_threshold <- read_summary("T08c")
pA <- ggplot(cohort_threshold, aes(factor(threshold), pct_positive)) +
  geom_boxplot(width = 0.78, fill = "#DCE8F0", colour = "#8E8E8E", linewidth = 0.42,
               outlier.shape = NA) +
  geom_jitter(width = 0.13, height = 0, alpha = 0.72, size = 0.95, colour = "#777777") +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = c(0, 0)) +
  labs(title = "Oral enrichment score\nprevalence",
       x = "Prevalence threshold (%)", y = "Samples with score > 0 (%)", colour = NULL) +
  reference_theme +
  theme(
    legend.position = "none",
    axis.title.y = element_text(margin = margin(r = -3))
  )
b_data <- box_rows("threshold_boxes")
b_data[, diagnosis := factor(diagnosis,levels=c("Control","IBD"))]
b_stats <- read_summary("T08e")
stopifnot(all(b_data[,sum(n),by=threshold]$V1 == 1147L))
b_top <- max(b_data$maximum)*1.6
pB <- ggplot(b_data, aes(factor(threshold), oes_plot, fill = diagnosis)) +
  geom_boxplot(position = position_dodge(width = 0.72), width = 0.61, outlier.shape = 18,
               outlier.size = 0.55, outlier.alpha = 0.55, colour = "#202020", linewidth = 0.38) +
  geom_text(data = b_stats, aes(factor(threshold), b_top, label = paste0(sprintf("%.2f", auc), "\n", star)),
            inherit.aes = FALSE, size = 1.72, lineheight = 0.76) +
  scale_fill_manual(values = pal_diagnosis) +
  scale_y_log10(breaks = 10^(-5:2), labels = log10_axis_labels,
                expand = expansion(mult = c(0.03, 0.22))) +
  scale_x_discrete(labels = function(x) paste0(x, "\n", b_stats$n_source_species[match(as.numeric(x), b_stats$threshold)])) +
  labs(title = "Oral enrichment score in\ncontrols and IBD",
       subtitle = NULL,
       x = "Oral prevalence threshold (%) / source species", y = "Cumulative abundance in stool (%)",
       fill = "Diagnosis") +
  reference_theme +
  theme(legend.position = "none")
pB <- from_boxes(pB, b_data)

forest_c <- read_summary("T08f")
forest_c[,row_label:=factor(row_label,levels=rev(row_label))]
pC_forest <- ggplot(forest_c, aes(beta, row_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.5, colour = "#222222") +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = row_label), colour = "#3D7080", linewidth = 0.55) +
  geom_point(data = filter(forest_c, !pooled), aes(fill = stage), shape = 23, size = 2.7, colour = "#222222", stroke = 0.35) +
  geom_point(data = filter(forest_c, pooled), shape = 23, size = 3.7, fill = "#222222", colour = "#D95F02", stroke = 0.65) +
  scale_fill_manual(values = pal_stage, name = NULL) +
  labs(title = "Study-level oral enrichment effect",
       subtitle = "One profile per participant or BioSample; IBD versus control",
       x = NULL, y = NULL) +
  reference_theme +
  theme(axis.text.y = element_text(size = 5.5), legend.position = "bottom",
        plot.margin = margin(3, 5, 3, 5))
pC_forest <- pC_forest + labs(subtitle=NULL)
d_stats <- read_summary("T08d")
d_data <- box_rows("cohort_boxes")
d_data[, comparison:=factor(comparison,levels=c("Control","IBD"))]
cohort_order <- d_stats$cohort_short[match(forest_c[pooled==FALSE,project], d_stats$cohort)]
stopifnot(!anyNA(cohort_order),nrow(d_data)==2*nrow(d_stats))
d_data[,cohort_short:=factor(cohort_short,levels=cohort_order)]
d_stats[,cohort_short:=factor(cohort_short,levels=cohort_order)]
d_top <- max(d_data$maximum)*1.7
pD <- ggplot(d_data, aes(cohort_short, oes_plot, fill = comparison)) +
  geom_boxplot(position = position_dodge(width = 0.72), width = 0.62, outlier.shape = 18,
               outlier.size = 0.42, outlier.alpha = 0.52, colour = "#202020", linewidth = 0.34) +
  geom_text(data = d_stats, aes(cohort_short, d_top, label = paste0(sprintf("%.2f", auc), "\n", star)),
            inherit.aes = FALSE, size = 1.75, lineheight = 0.78) +
  facet_grid(rows = vars(subtype), cols = vars(stage), scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal_diagnosis) +
  scale_y_log10(breaks = 10^(-5:2), labels = log10_axis_labels,
                expand = expansion(mult = c(0.03, 0.22))) +
  labs(title = "Oral enrichment in UC and CD\nacross epidemiological stages",
       subtitle = NULL,
       x = NULL, y = "Cumulative abundance in stool (%)", fill = NULL) +
  reference_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "bottom", legend.direction = "horizontal")
pD <- from_boxes(pD,d_data) + scale_fill_manual(values=pal_diagnosis,labels=c("Control","IBD"),name=NULL)

forest_all <- read_summary("T08g")
forest_order <- c(forest_all[subtype=="UC" & !pooled,row_label],"UC random effect",
                  forest_all[subtype=="CD" & !pooled,row_label],"CD random effect","IBD random effect")
forest_all[,row_label:=factor(row_label,levels=rev(forest_order))]
stopifnot(!anyNA(forest_all$row_label))
pE <- ggplot(forest_all, aes(beta, row_label)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.52, colour = "#111111") +
  geom_segment(aes(x = ci_low, xend = ci_high, yend = row_label, colour = subtype), linewidth = 0.48) +
  geom_point(data = filter(forest_all, !pooled),
             aes(fill = significant), shape = 23, size = 2.45, colour = "#A000A0", stroke = 0.45) +
  geom_point(data = filter(forest_all, pooled), shape = 23, size = 3.45,
             fill = "#4B0082", colour = "#FF8C00", stroke = 0.65) +
  scale_colour_manual(values = c(UC = "#A000A0", CD = "#E76F51", Overall = "#333333"), guide = "none") +
  scale_fill_manual(
    values = c("BH-FDR < 0.05" = "#4B0082", "BH-FDR >= 0.05" = "#8EC5FF"),
    labels = c("< 0.05", ">= 0.05"), name = "BH-FDR"
  ) +
  labs(title = "Covariate-adjusted oral\nenrichment meta-analysis",
       subtitle = NULL,
       x = "Adjusted difference in log10(OES + pseudocount)", y = NULL,
       colour = NULL, fill = "Wald/BH-FDR") +
  reference_theme +
  theme(
    legend.position = "bottom", legend.box = "vertical",
    axis.text.y = element_text(size = 5.5),
    plot.margin = margin(3, 5, 3, 5)
  )
pE<-pE+labs(title='Covariate-adjusted oral\nenrichment meta-analysis',fill='BH-FDR')+
 theme(axis.text.y=element_text(size=4.1),axis.text.x=element_text(size=5.2),axis.title.x=element_text(size=6),plot.title=element_text(size=7.2,margin=margin(b=1)),legend.key.height=grid::unit(1.8,'mm'),legend.key.width=grid::unit(2.2,'mm'),legend.spacing.y=grid::unit(0,'mm'),legend.margin=margin(0,0,0,0),legend.text=element_text(size=5),legend.title=element_text(size=5.5),plot.margin=margin(1,5,1,5))
pE$layers[[3]]$aes_params$size<-1.6;pE$layers[[4]]$aes_params$size<-2.2


species_effects <- as.data.frame(read_summary("T08h"))
species_qc <- as.data.frame(read_summary("species_qc"))
contrast_spec <- tidyr::expand_grid(
  stage = stage_levels,
  subtype = c("CD", "UC")
) %>%
  mutate(
    contrast_key = paste0("S", sub("Stage ", "", stage), "-", subtype),
    contrast_order = row_number()
  )
species_ranking <- species_effects %>%
  group_by(species) %>%
  summarise(
    best_fdr = min(fdr, na.rm = TRUE),
    max_positive_effect = max(beta_sd, na.rm = TRUE),
    significant_positive_cells = sum(fdr < 0.05 & beta_sd > 0, na.rm = TRUE),
    positive_cells = sum(beta_sd > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(species_qc, by = "species") %>%
  filter(tested) %>%
  arrange(
    desc(significant_positive_cells), best_fdr,
    desc(max_positive_effect), desc(overall_mean_ra_pct)
  )

n_display_species <- nrow(species_ranking)
if (n_display_species < 1) stop("No eligible oral-reference species")
selected_species <- head(species_ranking$species, n_display_species)
cohort_group_means <- as.data.frame(read_summary("group_means"))
stopifnot(setequal(cohort_group_means$species,selected_species),length(selected_species)==11L)
overall_species_mean <- cohort_group_means %>%
  group_by(cohort, species) %>%
  summarise(cohort_mean_ra_pct = mean(mean_ra_pct), .groups = "drop") %>%
  group_by(species) %>%
  summarise(overall_mean_ra_pct = mean(cohort_mean_ra_pct), .groups = "drop")
species_order <- overall_species_mean %>%
  arrange(desc(overall_mean_ra_pct)) %>%
  pull(species)
species_levels <- rev(species_order)
overall_species_mean <- overall_species_mean %>%
  mutate(species = factor(species, levels = species_levels)) %>%
  arrange(desc(overall_mean_ra_pct))
species_labels <- setNames(
  gsub("_", " ", sub("^s__", "", species_levels)),
  species_levels
)

effect_plot_data <- tidyr::expand_grid(
  species = species_order,
  contrast_key = contrast_spec$contrast_key
) %>%
  left_join(
    species_effects %>%
      select(species, contrast_key, beta_sd, fdr, n, n_control, n_case, n_cohorts, model),
    by = c("species", "contrast_key")
  ) %>%
  mutate(
    species = factor(species, levels = species_levels),
    contrast_key = factor(contrast_key, levels = contrast_spec$contrast_key),
    log10_fdr = ifelse(is.na(fdr), NA_real_, log10(pmax(fdr, 2.2e-16)))
  )

pF_effect_heat <- ggplot(effect_plot_data, aes(contrast_key, species, fill = log10_fdr)) +
  geom_tile(colour = "white", linewidth = 0.22) +
  geom_text(
    data = filter(effect_plot_data, !is.na(beta_sd)),
    aes(label = ifelse(beta_sd >= 0, "+", "-")),
    size = 1.65, colour = "#222222", fontface = "bold"
  ) +
  scale_fill_gradient2(
    low = "red", mid = "white", high = "white", midpoint = 0,
    limits = c(-6, 0), oob = scales::squish,
    na.value = "#E6E6E6",
    guide = guide_colorbar(
      title = "log10 BH-FDR", title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(23, "mm"), barheight = grid::unit(2.2, "mm")
    )
  ) +
  geom_vline(xintercept = c(2.5, 4.5), colour = "white", linewidth = 0.55) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(labels = species_labels, expand = c(0, 0)) +
  labs(title = "Disease association", x = NULL, y = NULL) +
  reference_theme +
  theme(
    legend.position = "top", axis.text.x = element_blank(), axis.ticks = element_blank(),
    axis.text.y = element_text(size = 4.7, face = "italic"),
    panel.grid = element_blank(), panel.border = element_blank(),
    plot.title = element_text(size = 6.5, hjust = 0.5, margin = margin(b = 1)),
    plot.margin = margin(0, 1, 0, 0)
  )

effect_strip <- contrast_spec %>%
  mutate(
    contrast_key = factor(contrast_key, levels = contrast_spec$contrast_key),
    stage = factor(stage, levels = stage_levels),
    label = subtype
  )
pF_effect_strip <- ggplot(effect_strip, aes(contrast_key, 1, fill = stage)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = label), colour = "white", size = 2.05, fontface = "bold") +
  scale_fill_manual(values = pal_stage, guide = "none") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(0, 1, 0, 0))

group_mean_data <- cohort_group_means %>%
  group_by(stage, phenotype, species) %>%
  summarise(mean_ra_pct = mean(mean_ra_pct), n_cohorts = n(), .groups = "drop") %>%
  mutate(group_key = paste0("S", sub("Stage ", "", stage), "-", phenotype))
abundance_spec <- tidyr::expand_grid(
  stage = stage_levels,
  phenotype = c("Control", "UC", "CD")
) %>%
  mutate(
    group_key = paste0("S", sub("Stage ", "", stage), "-", phenotype),
    group_order = row_number()
  )
positive_group_means <- group_mean_data$mean_ra_pct[group_mean_data$mean_ra_pct > 0]
abundance_pseudocount <- if (length(positive_group_means)) min(positive_group_means) / 2 else 1e-6
abundance_plot_data <- tidyr::expand_grid(
  species = species_order,
  group_key = abundance_spec$group_key
) %>%
  left_join(
    group_mean_data %>% select(species, group_key, mean_ra_pct, n_cohorts),
    by = c("species", "group_key")
  ) %>%
  mutate(
    species = factor(species, levels = species_levels),
    group_key = factor(group_key, levels = abundance_spec$group_key),
    log10_mean_ra = ifelse(is.na(mean_ra_pct), NA_real_, log10(mean_ra_pct + abundance_pseudocount))
  )

pF_abundance_heat <- ggplot(abundance_plot_data, aes(group_key, species, fill = log10_mean_ra)) +
  geom_tile(colour = "white", linewidth = 0.22) +
  scale_fill_viridis_c(
    na.value = "#E6E6E6",
    guide = guide_colorbar(
      title = "log10 RA (%)", title.position = "top", title.hjust = 0.5,
      barwidth = grid::unit(25, "mm"), barheight = grid::unit(2.2, "mm")
    )
  ) +
  geom_vline(xintercept = c(3.5, 6.5), colour = "white", linewidth = 0.55) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(title = "Mean abundance", x = NULL, y = NULL) +
  reference_theme +
  theme(
    legend.position = "top", axis.text = element_blank(), axis.ticks = element_blank(),
    panel.grid = element_blank(), panel.border = element_blank(),
    plot.title = element_text(size = 6.5, hjust = 0.5, margin = margin(b = 1)),
    plot.margin = margin(0, 1, 0, 1)
  )

abundance_strip <- abundance_spec %>%
  mutate(
    group_key = factor(group_key, levels = abundance_spec$group_key),
    stage = factor(stage, levels = stage_levels),
    label = ifelse(phenotype == "Control", "Control", phenotype)
  )
pF_abundance_strip <- ggplot(abundance_strip, aes(group_key, 1, fill = stage)) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = label), colour = "white", size = 1.9, fontface = "bold") +
  scale_fill_manual(values = pal_stage, guide = "none") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_continuous(expand = c(0, 0)) +
  theme_void() + theme(plot.margin = margin(0, 1, 0, 1))

pF_mean_bar_body <- ggplot(overall_species_mean, aes(overall_mean_ra_pct, species)) +
  geom_col(fill = "black", width = 0.78) +
  geom_text(
    aes(label = scales::label_number(accuracy = 0.001)(overall_mean_ra_pct)),
    hjust = -0.12, size = 1.7, colour = "#222222"
  ) +
  scale_x_continuous(
    expand = expansion(mult = c(0, 0.24))
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(title = "Overall mean RA (%)", x = NULL, y = NULL) +
  reference_theme +
  theme(
    axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    panel.grid = element_blank(), panel.border = element_blank(),
    plot.title = element_text(size = 6.5, hjust = 0.5, margin = margin(b = 1)),
    plot.margin = margin(0, 0, 0, 0)
  )

# Build the three components with a shared header and identically proportioned
# content blocks. Keeping each annotation strip attached to its heatmap avoids
# nested-patchwork expansion while the blank strip below the bar plot preserves
# exact taxon-by-taxon alignment across all three bodies.
pF_effect_legend <- cowplot::get_legend(pF_effect_heat + theme(legend.position = "top"))
pF_abundance_legend <- cowplot::get_legend(pF_abundance_heat + theme(legend.position = "top"))
make_f_header_title <- function(label) {
  ggplot() + theme_void() + labs(title = label) +
    theme(plot.title = element_text(face = "bold", size = 6.5, hjust = 0.5, margin = margin(0, 0, 0, 0)),
          plot.margin = margin(0, 0, 0, 0))
}
pF_effect_header <- make_f_header_title("Disease association") /
  wrap_elements(full = pF_effect_legend) + plot_layout(heights = c(0.30, 0.70))
pF_abundance_header <- make_f_header_title("Mean abundance") /
  wrap_elements(full = pF_abundance_legend) + plot_layout(heights = c(0.30, 0.70))
pF_bar_header <- make_f_header_title("Overall mean RA (%)") /
  plot_spacer() + plot_layout(heights = c(0.30, 0.70))

pF_effect_body <- pF_effect_heat +
  labs(title = NULL) +
  theme(
    legend.position = "none", plot.title = element_blank(),
    plot.margin = margin(0, 0, 0, 0),
    axis.text.y = element_text(size = 5.2, face = "italic", margin = margin(r = 1.5))
  )
pF_abundance_body <- pF_abundance_heat +
  labs(title = NULL) +
  theme(legend.position = "none", plot.title = element_blank(), plot.margin = margin(0, 0, 0, 0))
pF_bar_body <- pF_mean_bar_body +
  labs(title = NULL) +
  theme(
    plot.title = element_blank(), axis.text.x = element_blank(), axis.ticks.x = element_blank(),
    axis.title.x = element_blank(), plot.margin = margin(0, 0, 0, 0)
  )

# Give each bottom strip the same left/right gtable widths as its heatmap.
# In particular, the disease-association heatmap has long species labels; without
# this alignment its stage strip would incorrectly extend underneath those labels.
pF_effect_aligned <- cowplot::align_plots(
  pF_effect_body, pF_effect_strip, align = "v", axis = "lr"
)
pF_effect_body_aligned <- pF_effect_aligned[[1]]
pF_effect_strip_aligned <- pF_effect_aligned[[2]]
pF_abundance_aligned <- cowplot::align_plots(
  pF_abundance_body, pF_abundance_strip, align = "v", axis = "lr"
)
pF_abundance_body_aligned <- pF_abundance_aligned[[1]]
pF_abundance_strip_aligned <- pF_abundance_aligned[[2]]

f_widths <- c(1.10, 1.35, 0.48)
pF_header_row <- cowplot::plot_grid(
  pF_effect_header, pF_abundance_header, pF_bar_header,
  nrow = 1, rel_widths = f_widths, align = "h", axis = "tb"
)

# Align the three data bodies before adding their bottom annotation row. This
# prevents the bar panel from independently shrinking its discrete y scale.
pF_body_row <- cowplot::plot_grid(
  pF_effect_body_aligned, pF_abundance_body_aligned, pF_bar_body,
  nrow = 1, rel_widths = f_widths, align = "h", axis = "tb"
)
pF_bar_strip <- ggplot() + theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
pF_strip_row <- cowplot::plot_grid(
  pF_effect_strip_aligned, pF_abundance_strip_aligned, pF_bar_strip,
  nrow = 1, rel_widths = f_widths, align = "h", axis = "tb"
)
pF_content_row <- cowplot::plot_grid(
  pF_body_row, pF_strip_row,
  ncol = 1, rel_heights = c(14, 1.15), align = "h", axis = "lr"
)

pF_composite <- wrap_elements(full = pF_header_row) /
  wrap_elements(full = pF_content_row) +
  plot_layout(heights = c(4.1, 15.15)) +
  plot_annotation(
    title = "Oral-reference species: stage-specific disease associations",
    subtitle = "Cell colour: BH-FDR; +/-: effect direction; header colours denote Stage 1-3",
    theme = theme(
      plot.title = element_text(face = "bold", size = 8.2, hjust = 0.5, margin = margin(b = 1)),
      plot.subtitle = element_text(size = 5.4, colour = "#5A5A5A", hjust = 0.5, margin = margin(b = 1))
    )
  )
pF <- wrap_elements(full = pF_composite)
stopifnot(nrow(abundance_plot_data)==99L)
left_tag_theme <- theme(plot.tag.position = c(0.055, 0.985))
top_row <- (pA + left_tag_theme) + pB + plot_layout(widths = c(0.78, 1.22), guides = "keep")
middle_row <- (pC_forest + left_tag_theme) + pD + plot_layout(widths = c(0.92, 1.28), guides = "keep")
third_row_inner <- plot_spacer() + pE + plot_spacer() +
  plot_layout(nrow = 1, widths = c(0.14, 0.72, 0.14))
third_row <- wrap_elements(full = third_row_inner) + left_tag_theme
fourth_row <- pF + left_tag_theme
figure5 <- top_row / middle_row / third_row / fourth_row +
  plot_layout(heights = c(0.60, 0.78, 0.72, 1.25)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 11, colour = "#111111"))
figure_dir<-file.path(ROOT,'figures/Figure5');dir.create(figure_dir,recursive=TRUE,showWarnings=FALSE)
export<-function(p,stem,w,h){
 for(ext in 'pdf'){
  path<-file.path(figure_dir,paste0(stem,'.',ext))
  if(ext=='png')ragg::agg_png(path,width=w,height=h,units='mm',res=400,background='white')
  if(ext=='pdf')cairo_pdf(path,width=w/25.4,height=h/25.4,family='Arial',bg='white')
  if(ext=='svg')svglite(path,width=w/25.4,height=h/25.4,bg='white')
  print(p);dev.off()
 }
}
figure5 <- cowplot::plot_grid(cowplot::plot_grid(pA + labs(title=NULL,subtitle=NULL), pD + labs(title=NULL,subtitle=NULL), pB + labs(title=NULL,subtitle=NULL),nrow=1,labels=c('A','B','C')),cowplot::plot_grid(pC_forest + labs(title=NULL,subtitle=NULL),pE + labs(title=NULL,subtitle=NULL),nrow=1,labels=c('D','E')),pF_composite + patchwork::plot_annotation(title=NULL,subtitle=NULL),ncol=1, rel_heights=c(1,1.1,1.1),labels=c('','','F'))
export(figure5,'Figure5_final_data',185,247)
