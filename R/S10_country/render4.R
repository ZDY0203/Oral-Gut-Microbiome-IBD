.libPaths(unique(c(
  "@PROJECT@/tools/R_library_r441",
  "@PROJECT@/tools/R_library",
  "@PROJECT@/tools/R_legacy",
  .libPaths()
)))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(cowplot)
  library(ggridges)
  library(viridis)
  library(colorspace)
  library(scales)
  library(grid)
})

ROOT <- "@PROJECT@/analysis/manuscript_all_used_2026-12-05"
VARIANT <- Sys.getenv("FIGURE4_VARIANT", "strict")
ANALYSIS_NAME <- if (identical(VARIANT, "strict")) {
  "figure4_country_differences"
} else {
  paste0("figure4_country_differences_", VARIANT)
}
FIGURE_NAME <- if (identical(VARIANT, "strict")) {
  "Figure4_country_differences"
} else {
  paste0("Figure4_country_differences_", VARIANT)
}
ANALYSIS_DIR <- file.path(ROOT, "analysis", ANALYSIS_NAME)
SOURCE_DIR <- file.path(ANALYSIS_DIR, "source_data")
LOG_DIR <- file.path(ANALYSIS_DIR, "logs")
FIG_DIR <- file.path(ROOT, "figures", FIGURE_NAME)
PANEL_DIR <- file.path(FIG_DIR, "panels")
SUPP_DIR <- file.path(FIG_DIR, "supplementary")
dir.create(FIG_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(PANEL_DIR, recursive = TRUE, showWarnings = FALSE)
dir.create(SUPP_DIR, recursive = TRUE, showWarnings = FALSE)

pair_counts <- fread(file.path(SOURCE_DIR, "Figure4_country_pair_DA_counts.tsv"))
us_results <- fread(file.path(SOURCE_DIR, "Figure4_country_vs_US_LMM.tsv"))
country_means <- fread(file.path(SOURCE_DIR, "Figure4_country_genus_means.tsv"))
overall_means <- fread(file.path(SOURCE_DIR, "Figure4_genus_overall_means.tsv"))

stage_levels <- c("Stage 1", "Stage 2", "Stage 3")
stage_colors <- c("Stage 1" = "#1B9E77", "Stage 2" = "#D95F02", "Stage 3" = "#7570B3")

read_eligibility <- function(site) {
  x <- fread(file.path(SOURCE_DIR, sprintf("Figure4_%s_country_eligibility.tsv", site)))
  x <- x[eligible == TRUE]
  x[, stage := factor(stage, levels = stage_levels)]
  setorder(x, stage, iso2)
  x
}

eligibility <- list(oral = read_eligibility("oral"), gut = read_eligibility("gut"))
all_iso <- unique(c(eligibility$oral$iso2, eligibility$gut$iso2))
country_colors <- setNames(
  colorspace::qualitative_hcl(length(all_iso), palette = "Dark 3", h = c(0, 360), c = 60, l = 65),
  all_iso
)

theme_set(theme_bw(base_size = 8) + theme(
  text = element_text(family = "sans", colour = "#202020"),
  strip.background = element_rect(fill = "#ECECEC", colour = "#BDBDBD", linewidth = 0.35),
  strip.text = element_text(face = "bold", size = 8),
  panel.grid.minor = element_blank()
))

# Direct adaptation of build_overview_bubble() from Zhai et al. FIG3A-F.R.
build_overview_bubble <- function(taxa_counts, fill_values, label_levels,
                                  bubble_size = 3, panel_title = NULL) {
  plot_region_order <- label_levels
  taxa_counts <- copy(taxa_counts)
  taxa_counts[, region1 := factor(country1, levels = rev(plot_region_order))]
  taxa_counts[, region2 := factor(country2, levels = rev(plot_region_order))]
  labels <- data.table(
    region2 = factor(rev(plot_region_order), levels = rev(plot_region_order)),
    regionLabel = rev(plot_region_order)
  )
  num_taxa <- max(taxa_counts$differentially_abundant_genera, na.rm = TRUE)
  bubble_breaks <- unique(sort(c(10, 20, 30, 50, num_taxa)))
  bubble_breaks <- bubble_breaks[bubble_breaks <= num_taxa]
  if (!length(bubble_breaks)) bubble_breaks <- num_taxa

  bubble <- ggplot() +
    geom_point(
      data = taxa_counts,
      aes(x = region1, y = region2, size = differentially_abundant_genera),
      fill = "grey", shape = 21, stroke = 0
    ) +
    geom_text(
      data = taxa_counts,
      aes(x = region1, y = region2, label = differentially_abundant_genera),
      size = bubble_size, vjust = 0
    ) +
    geom_label(
      data = labels,
      aes(x = region2, y = region2, label = regionLabel,
          fill = factor(regionLabel, levels = rev(plot_region_order))),
      size = bubble_size + 0.75, fontface = "bold",
      label.padding = unit(0.14, "lines"), linewidth = 0.25
    ) +
    scale_fill_manual(values = fill_values, aesthetics = c("colour", "fill"), drop = FALSE) +
    scale_x_discrete(limits = rev(plot_region_order), expand = expansion(add = 1.0), drop = FALSE) +
    scale_y_discrete(limits = rev(plot_region_order), expand = expansion(add = 1.0), drop = FALSE) +
    scale_radius(
      range = c(2, 22), limits = c(0, max(70, num_taxa)), breaks = bubble_breaks
    ) +
    labs(size = "Number of\ndifferentially\nabundant genera", x = NULL, y = NULL,
         title = panel_title) +
    guides(
      size = guide_legend(override.aes = list(fill = "grey", stroke = 0.25),
                          label.position = "bottom", title.position = "top", order = 1),
      fill = "none", colour = "none"
    ) +
    theme_bw(base_size = 8) +
    theme(
      text = element_text(family = "sans", colour = "#202020"),
      legend.position = "inside", legend.position.inside = c(0.22, 0.79),
      legend.direction = "horizontal",
      legend.background = element_rect(fill = "white", colour = NA),
      axis.text = element_blank(), axis.ticks = element_blank(),
      panel.background = element_rect(fill = "#EBEBEB", colour = "#8C8C8C", linewidth = 0.35),
      panel.grid.major = element_line(colour = "white", linewidth = 0.38),
      panel.grid.minor = element_blank(), plot.margin = unit(c(1, 1, 1, 1), "pt"),
      plot.title = element_text(face = "bold", size = 9, hjust = 0.5)
    )

  lp <- ggplot(labels) +
    geom_tile(aes(x = region2, y = 1,
                  fill = factor(regionLabel, levels = rev(plot_region_order)))) +
    scale_fill_manual(values = fill_values, aesthetics = c("colour", "fill"), drop = FALSE) +
    theme_void() +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = 9.0, face = "bold", angle = 90,
                                 hjust = 1, vjust = 0.5,
                                 colour = "#202020", family = "sans"),
      plot.margin = unit(c(0, 0, 5, 0), "pt")
    ) +
    scale_x_discrete(expand = expansion(add = 1.0), drop = FALSE) +
    scale_y_discrete(expand = c(0, 0))

  bubble / lp + patchwork::plot_layout(heights = c(35, 4.0))
}

# Direct adaptation of the p-value heatmap in Zhai et al. FIG3A-F.R.
build_pval_heatmap <- function(pvals, taxa_order, x_levels, fill_values, x_labels = x_levels) {
  pvals <- copy(pvals)
  pvals[, iso2 := factor(iso2, levels = x_levels)]
  pvals[, genus := factor(genus, levels = rev(taxa_order))]
  pvals[, plot_fdr := pmax(fdr, 1e-300)]
  hm <- ggplot(pvals) +
    geom_tile(aes(x = iso2, y = genus, fill = log10(plot_fdr)),
              colour = "#E0E0E0", linewidth = 0.16) +
    scale_fill_gradient2(low = "red", high = "white") +
    theme(
      axis.text.x = element_blank(), axis.title = element_blank(), axis.ticks = element_blank(),
      axis.text.y = element_text(size = 5.2, face = "italic"),
      legend.position = "top", legend.title = element_text(size = 8),
      legend.text = element_text(size = 7), plot.margin = unit(c(0, 0, 0, 0), "pt")
    ) +
    scale_x_discrete(expand = c(0, 0), drop = FALSE) +
    scale_y_discrete(expand = c(0, 0)) +
    guides(fill = guide_colorbar(title = "Adjusted P value", title.position = "top", title.hjust = 0.5))

  ldf <- data.table(iso2 = factor(x_levels, levels = x_levels))
  lp <- ggplot(ldf) +
    geom_tile(aes(x = iso2, y = 1, fill = iso2)) +
    scale_fill_manual(values = fill_values, aesthetics = c("colour", "fill"), drop = FALSE) +
    theme_void() + theme(
      legend.position = "none",
      axis.text.x = element_text(size = 9.0, face = "bold", angle = 90,
                                 hjust = 1, vjust = 0.5,
                                 colour = "#202020", family = "sans"),
      plot.margin = unit(c(0, 0, 5, 0), "pt")
    ) +
    scale_x_discrete(expand = c(0, 0), drop = FALSE, labels = x_labels) +
    scale_y_discrete(expand = c(0, 0))
  list(
    plot = hm + theme(legend.position = "none"),
    legend = cowplot::get_legend(hm),
    label = lp
  )
}

# Direct adaptation of the mean-abundance heatmap in Zhai et al. FIG3A-F.R.
build_mean_heatmap <- function(mean_df, taxa_order, x_levels, fill_values, x_labels = x_levels) {
  mean_df <- copy(mean_df)
  mean_df[, iso2 := factor(iso2, levels = x_levels)]
  mean_df[, genus := factor(genus, levels = rev(taxa_order))]
  mean_df[, plot_mean := pmax(mean_relative_abundance, 1e-6)]
  hm <- ggplot(mean_df) +
    geom_tile(aes(x = iso2, y = genus, fill = log10(plot_mean)),
              colour = "#D9D9D9", linewidth = 0.16) +
    viridis::scale_fill_viridis(option = "D") +
    theme(
      axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
      legend.position = "top", legend.text = element_text(size = 7),
      legend.title = element_text(size = 8), plot.margin = unit(c(0, 0, 0, 0), "pt")
    ) +
    scale_x_discrete(expand = c(0, 0), drop = FALSE) +
    scale_y_discrete(expand = c(0, 0)) +
    guides(fill = guide_colorbar(title = "Mean relative abundance", title.position = "top", title.hjust = 0.5))

  ldf <- data.table(iso2 = factor(x_levels, levels = x_levels))
  lp <- ggplot(ldf) +
    geom_tile(aes(x = iso2, y = 1, fill = iso2)) +
    scale_fill_manual(values = fill_values, aesthetics = c("colour", "fill"), drop = FALSE) +
    theme_void() + theme(
      legend.position = "none",
      axis.text.x = element_text(size = 9.0, face = "bold", angle = 90,
                                 hjust = 1, vjust = 0.5,
                                 colour = "#202020", family = "sans"),
      plot.margin = unit(c(0, 0, 5, 0), "pt")
    ) +
    scale_x_discrete(expand = c(0, 0), drop = FALSE, labels = x_labels) +
    scale_y_discrete(expand = c(0, 0))
  list(
    plot = hm + theme(legend.position = "none"),
    legend = cowplot::get_legend(hm),
    label = lp
  )
}

# Direct adaptation of build_mean_bar() from Zhai et al. FIG3A-F.R.
build_mean_bar <- function(taxa_means, taxa_order) {
  taxa_means <- copy(taxa_means)
  taxa_means[, genus := factor(genus, levels = rev(taxa_order))]
  ggplot(taxa_means) +
    geom_col(aes(x = overall_mean_relative_abundance, y = genus), width = 0.6, fill = "#4D4D4D") +
    xlab("Overall mean\nrelative abundance") +
    theme(
      axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      axis.title.x = element_text(size = 7), axis.text.x = element_text(size = 6),
      panel.background = element_rect(fill = "#EBEBEB", colour = "#8C8C8C", linewidth = 0.25),
      panel.grid.major.x = element_line(colour = "white", linewidth = 0.35),
      panel.grid.minor = element_blank(),
      panel.spacing = unit(c(0, 0, 0, 0), "pt"), plot.margin = unit(c(0, 0, 0, 0), "pt")
    ) +
    scale_y_discrete(limits = rev(taxa_order), expand = c(0, 0), drop = FALSE)
}

# Direct adaptation of build_ridges() from Zhai et al. FIG3A-F.R.
build_ridges <- function(abundance_long, taxa_order, group_levels, fill_values, panel_title,
                         group_labels = NULL) {
  x <- copy(abundance_long)
  x <- x[genus %in% taxa_order]
  x[, iso2 := factor(iso2, levels = group_levels)]
  x[, genus := factor(genus, levels = taxa_order)]
  x[, plot_abundance := pmax(relative_abundance, 1e-6)]
  ggplot(x) +
    ggridges::geom_density_ridges(
      aes(x = log10(plot_abundance), y = iso2, fill = iso2),
      quantile_lines = TRUE, quantiles = 2, scale = 1.25, rel_min_height = 0.01,
      linewidth = 0.2, alpha = 0.85
    ) +
    scale_y_discrete(labels = group_labels, drop = FALSE) +
    scale_fill_manual(values = fill_values, aesthetics = c("colour", "fill"), drop = FALSE) +
    labs(x = "Relative abundance", y = "Density", title = panel_title) +
    theme(
      legend.position = "none", axis.text.y = element_text(size = 8.5, face = "bold"),
      axis.ticks.y = element_blank(), text = element_text(colour = "black"),
      plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
      plot.margin = unit(c(3, 3, 3, 3), "pt"),
      panel.background = element_rect(fill = "#EBEBEB", colour = "#A0A0A0", linewidth = 0.28),
      panel.grid.major.x = element_line(colour = "white", linewidth = 0.38),
      panel.grid.minor = element_blank(), panel.grid.major.y = element_blank()
    ) +
    scale_x_continuous(labels = scales::math_format(), breaks = c(-5, -1)) +
    facet_wrap(~genus, ncol = 5)
}

save_panel <- function(plot, stem, width, height, dpi = 300) {
  message("Rendering panel: ", stem)
  ggsave(file.path(PANEL_DIR, paste0(stem, ".pdf")), plot, width = width, height = height,
         units = "in", device = cairo_pdf)
  ggsave(file.path(PANEL_DIR, paste0(stem, ".png")), plot, width = width, height = height,
         units = "in", dpi = dpi, device = ragg::agg_png, background = "white")
}

prepare_site_plots <- function(site, display_n = 30L) {
  site_name <- site
  elig <- eligibility[[site]]
  x_levels <- elig$iso2
  fills <- country_colors[x_levels]
  display_map <- setNames(elig$iso2, elig$iso2)

  counts <- copy(pair_counts[site == site_name])
  counts[, country1 := unname(display_map[country1])]
  counts[, country2 := unname(display_map[country2])]
  display_levels <- unname(display_map[x_levels])
  display_fills <- setNames(unname(fills), display_levels)
  bubble <- build_overview_bubble(
    counts, display_fills, display_levels,
    bubble_size = if (site == "oral") 2.15 else 3.0,
    panel_title = sprintf("%s (%d countries)",
                          if (site == "oral") "Oral 16S" else "Gut 16S",
                          length(x_levels))
  )

  means <- country_means[site == site_name]
  overall <- overall_means[site == site_name][order(-overall_mean_relative_abundance)]
  us <- us_results[site == site_name]

  sig_genera <- unique(us[significant == TRUE, genus])
  ranked <- overall[genus %in% sig_genera, genus]
  if (length(ranked) < display_n) ranked <- unique(c(ranked, overall$genus))
  display_taxa <- head(ranked, display_n)
  all_taxa <- overall$genus

  make_heatmap <- function(taxa_order) {
    pvals <- us[genus %in% taxa_order, .(iso2 = country, genus, fdr)]
    us_self <- data.table(iso2 = "US", genus = taxa_order, fdr = 1)
    pvals <- unique(rbind(pvals, us_self, fill = TRUE), by = c("iso2", "genus"))
    pvals <- merge(CJ(iso2 = x_levels, genus = taxa_order, unique = TRUE), pvals,
                   by = c("iso2", "genus"), all.x = TRUE)
    pvals[is.na(fdr), fdr := 1]

    mean_sub <- means[genus %in% taxa_order]
    mean_sub <- merge(CJ(iso2 = x_levels, genus = taxa_order, unique = TRUE), mean_sub,
                      by = c("iso2", "genus"), all.x = TRUE)
    mean_sub[is.na(mean_relative_abundance), mean_relative_abundance := 0]
    overall_sub <- overall[match(taxa_order, genus)]

    pval_plot <- build_pval_heatmap(pvals, taxa_order, x_levels, fills, display_map)
    mean_plot <- build_mean_heatmap(mean_sub, taxa_order, x_levels, fills, display_map)
    mean_bar <- build_mean_bar(overall_sub, taxa_order)
    panel_widths <- c(1.05, 1.05, 0.34)

    legend_row <- (
      patchwork::wrap_elements(full = pval_plot$legend) |
        patchwork::wrap_elements(full = mean_plot$legend) |
        plot_spacer()
    ) + plot_layout(widths = panel_widths)

    heatmap_row <- (
      pval_plot$plot | mean_plot$plot | mean_bar
    ) + plot_layout(widths = panel_widths)

    label_row <- (
      pval_plot$label | mean_plot$label | plot_spacer()
    ) + plot_layout(widths = panel_widths)

    legend_row / heatmap_row / label_row +
      plot_layout(heights = c(4.6, 38, 4.2))
  }

  heatmap_main <- make_heatmap(display_taxa)
  heatmap_full <- make_heatmap(all_taxa)

  abundance_long <- readRDS(file.path(SOURCE_DIR, sprintf("Figure4_%s_abundance_long.rds", site)))
  top10 <- head(overall$genus, 10L)
  ridges <- build_ridges(
    abundance_long, top10, x_levels, fills,
    sprintf("%s (%d countries)", if (site == "oral") "Oral 16S" else "Gut 16S",
            length(x_levels)),
    group_labels = display_map
  )

  fwrite(data.table(site = site, rank = seq_along(display_taxa), genus = display_taxa),
         file.path(SOURCE_DIR, sprintf("Figure4_%s_main_heatmap_taxa.tsv", site)), sep = "\t")
  fwrite(data.table(site = site, rank = seq_along(top10), genus = top10),
         file.path(SOURCE_DIR, sprintf("Figure4_%s_ridge_top10_taxa.tsv", site)), sep = "\t")

  list(bubble = bubble, heatmap = heatmap_main, heatmap_full = heatmap_full,
       ridges = ridges, n_countries = length(x_levels), n_taxa = length(all_taxa))
}

plots <- list(
  oral = prepare_site_plots("oral", display_n = 30L),
  gut = prepare_site_plots("gut", display_n = 30L)
)

bubble_to_plot <- function(x) {
  grob <- grid::grid.grabExpr(print(x), wrap = TRUE)
  cowplot::ggdraw() + cowplot::draw_grob(grob)
}

A <- patchwork::wrap_elements(full = bubble_to_plot(plots$oral$bubble))
B <- patchwork::wrap_elements(full = bubble_to_plot(plots$gut$bubble))
C <- patchwork::wrap_elements(full = plots$oral$heatmap)
D <- patchwork::wrap_elements(full = plots$gut$heatmap)
E <- patchwork::wrap_elements(full = plots$oral$ridges)
F <- patchwork::wrap_elements(full = plots$gut$ridges)

row1 <- (A | B) + plot_layout(widths = c(1.25, 0.82))
row2 <- (C | D) + plot_layout(widths = c(1.18, 0.95))
row3 <- (E | F) + plot_layout(widths = c(1, 1))

figure4_ab <- row1 +
  plot_annotation(tag_levels = list(c("A", "B"))) &
  theme(plot.tag = element_text(size = 17, face = "bold", family = "sans"))
figure4_cd <- row2 +
  plot_annotation(tag_levels = list(c("C", "D"))) &
  theme(plot.tag = element_text(size = 17, face = "bold", family = "sans"))
figure4_ef <- row3 +
  plot_annotation(tag_levels = list(c("E", "F"))) &
  theme(plot.tag = element_text(size = 17, face = "bold", family = "sans"))

figure4 <- (row1 / plot_spacer() / row2 / plot_spacer() / row3) +
  plot_layout(heights = c(1.00, 0.055, 0.84, 0.055, 1.02)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(size = 17, face = "bold", family = "sans"))

svglite::svglite('figures/Figure4.svg',width=23,height=29);print(figure4);dev.off()
