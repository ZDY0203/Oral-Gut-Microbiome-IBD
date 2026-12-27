#!/usr/bin/env Rscript

# A/B: taxon effects. C: LMM counts. D/E: frozen density estimates and medians.
options(stringsAsFactors = FALSE)
.libPaths(c(
  "@PROJECT@/tools/R_library_r441",
  "@PROJECT@/tools/R_library",
  "@PROJECT@/tools/R_legacy", .libPaths()
))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
  library(ggridges)
  library(scales)
  library(grid)
})

root <- "@PROJECT@/analysis/manuscript_all_used_2026-12-05"
variant <- Sys.getenv("FIG3_VARIANT", "")
multimethod_name <- if (nzchar(variant)) paste0("figure3_multimethod_v2_", variant) else "figure3_multimethod_v2"
reference_name <- if (nzchar(variant)) paste0("figure3_reference_adapted_", variant) else "figure3_reference_adapted"
refined_name <- if (nzchar(variant)) paste0("figure3_multimethod_refined_", variant) else "figure3_multimethod_refined"
figure_name <- if (nzchar(variant)) paste0("Figure3_multimethod_refined_", variant) else "Figure3_multimethod_refined"
reference_source_dir <- file.path(root, "analysis", reference_name, "source_data")
multimethod_source_dir <- file.path(root, "analysis", multimethod_name, "source_data")
analysis_dir <- file.path(root, "analysis", refined_name)
source_dir <- file.path(analysis_dir, "source_data")
log_dir <- file.path(analysis_dir, "logs")
figure_dir <- file.path(root, "figures", figure_name)
panel_dir <- file.path(figure_dir, "panels")
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(panel_dir, recursive = TRUE, showWarnings = FALSE)

stage_levels <- c("Stage 1", "Stage 2", "Stage 3")
contrast_levels <- c(
  "Stage 1 - Stage 2",
  "Stage 1 - Stage 3",
  "Stage 2 - Stage 3"
)
contrast_labels <- c(
  "Stage 1 - Stage 2" = "S1-S2",
  "Stage 1 - Stage 3" = "S1-S3",
  "Stage 2 - Stage 3" = "S2-S3"
)
stage_colors <- c(
  "Stage 1" = "#1B9E77",
  "Stage 2" = "#D95F02",
  "Stage 3" = "#7570B3"
)
site_labels <- c(oral = "Oral 16S", gut = "Gut 16S")

theme_figure3 <- theme_bw(base_size = 7.4, base_family = "sans") +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(linewidth = 0.25, colour = "#E7E7E7"),
    panel.border = element_rect(colour = "#666666", linewidth = 0.35),
    axis.text = element_text(colour = "#202020"),
    axis.title = element_text(colour = "#202020"),
    strip.background = element_rect(fill = "#E6E6E6", colour = "#777777", linewidth = 0.35),
    strip.text = element_text(face = "bold", size = 7.2),
    legend.title = element_text(face = "bold", size = 6.8),
    legend.text = element_text(size = 6.4),
    plot.title = element_text(face = "bold", size = 8.1, hjust = 0),
    plot.tag = element_text(face = "bold", size = 11),
    plot.tag.position = c(0, 1),
    plot.margin = margin(3, 3, 3, 3),
    panel.spacing = unit(1.2, "mm")
  )

bubble_counts <- fread(file.path(multimethod_source_dir, "Figure3A_bubble_counts.tsv"))
method_support <- fread(file.path(multimethod_source_dir, "Figure3_method_support_by_taxon_contrast.tsv"))
effects <- fread(file.path(reference_source_dir, "Figure3_BC_stage_effects.tsv"))
selected <- fread(file.path(reference_source_dir, "Figure3_BC_selected_genera.tsv"))
stage_means <- fread(file.path(reference_source_dir, "Figure3_BC_stage_mean_abundance.tsv"))
overall_means <- fread(file.path(reference_source_dir, "Figure3_BC_overall_mean_abundance.tsv"))
ridge <- fread("summary/densities.tsv")
representatives <- fread(file.path(reference_source_dir, "Figure3_DE_representative_genera.tsv"))
counts <- fread("summary/T21.tsv")[figure=="Figure3" & role=="main", .(total=sum(n)), by=modality]
sample_counts <- c(oral=counts[modality=="Oral 16S",total], gut=counts[modality=="Gut 16S",total])
stopifnot(all(sample_counts == c(3851L,1185L)), nrow(ridge[datatype == "vline"]) == 30L)
site_axis_labels <- c(
  oral = paste0("Oral 16S\n(n = ", comma(sample_counts[["oral"]]), ")"),
  gut = paste0("Gut 16S\n(n = ", comma(sample_counts[["gut"]]), ")")
)

build_panel_a <- function() {
  d <- copy(bubble_counts)
  pair_positions <- data.table(
    contrast = contrast_levels,
    x = c(2, 3, 3),
    y = c(1, 1, 2)
  )
  d <- merge(d, pair_positions, by = "contrast", all.x = TRUE, sort = FALSE)
  max_count <- max(d$differentially_abundant_taxa, na.rm = TRUE)
  diagonal <- data.table(
    stage = factor(stage_levels, levels = stage_levels),
    index = 1:3
  )

  build_stage_matrix <- function(site_name) {
    dd <- copy(d[site == site_name])
    modeled <- unique(dd$modeled_taxa)

    ggplot() +
      geom_point(
        data = dd,
        aes(x = x, y = y, size = differentially_abundant_taxa),
        shape = 21, fill = "#BDBDBD", colour = "#4D4D4D", stroke = 0.45
      ) +
      geom_text(
        data = dd,
        aes(x = x, y = y, label = differentially_abundant_taxa),
        size = 3.0, fontface = "bold"
      ) +
      geom_label(
        data = diagonal,
        aes(x = index, y = index, label = paste0("S",index), fill = stage),
        size = 2.45, fontface = "bold", colour = "#111111",
        label.padding = unit(0.08, "lines"), label.r = unit(0.08, "lines"),
        linewidth = 0.35, show.legend = FALSE
      ) +
      geom_rect(
        data = diagonal,
        aes(xmin = index - 0.5, xmax = index + 0.5,
            ymin = 0.36, ymax = 0.50, fill = stage),
        colour = NA, show.legend = FALSE
      ) +
      scale_fill_manual(values = stage_colors, guide = "none") +
      scale_size_area(
        name = NULL,
        max_size = 8,
        limits = c(0, max_count),
        breaks = unique(sort(c(2, 4, 9, max_count))),
        guide = guide_legend(
          override.aes = list(fill = "#BDBDBD", colour = "#4D4D4D")
        )
      ) +
      coord_fixed(xlim = c(0.5, 3.5), ylim = c(0.32, 3.5), expand = FALSE, clip = "off") +
      labs(
        x = NULL, y = NULL,
        title = paste0(site_labels[[site_name]], " (", modeled, " genera tested)")
      ) +
      theme_gray(base_size = 7.4, base_family = "sans") +
      theme(
        axis.text = element_blank(), axis.ticks = element_blank(),
        panel.grid.major = element_line(colour = "white", linewidth = 0.5),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(colour = "#666666", fill = NA, linewidth = 0.4),
        plot.title = element_text(face = "bold", size = 7.5, hjust = 0.5, margin = margin(b = 2)),
        legend.text = element_text(size = 6.0),
        legend.key.height = unit(6, "mm"),
        legend.spacing.y = unit(0.5, "mm"),
        plot.margin = margin(2, 3, 1, 3)
      )
  }

  oral_matrix <- build_stage_matrix("oral")
  gut_matrix <- build_stage_matrix("gut")
  matrix_pair <- (oral_matrix / gut_matrix) +
    plot_layout(guides = "collect") &
    theme(legend.position = "left")

  return(matrix_pair)
  header_plot <- ggplot() +
    annotate("text", x = 0.000, y = 0.5, label = "A", hjust = 0,
             family = "sans", fontface = "bold", size = 3.9) +
    annotate("text", x = 0.075, y = 0.5,
             label = "Number of stage-associated genera across pairwise comparisons",
             hjust = 0, family = "sans", fontface = "bold", size = 2.95) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE, clip = "off") +
    theme_void(base_family = "sans") +
    theme(plot.margin = margin(0, 3, 0, 0))

  wrap_elements(full = header_plot, clip = FALSE) /
    wrap_elements(full = matrix_pair, clip = FALSE) +
    plot_layout(heights = c(0.10, 1))
}

effect_limit <- max(abs(effects$estimate), na.rm = TRUE)
mean_limits <- range(
  log10(pmax(stage_means$mean_relative_abundance, 1e-7)),
  finite = TRUE
)

build_taxon_block <- function(site_name, panel_tag) {
  selected_taxa <- selected[site == site_name]$genus
  taxa_order <- overall_means[
    site == site_name & genus %chin% selected_taxa
  ][order(-mean_relative_abundance, genus)]$genus
  taxa_levels <- rev(taxa_order)

  effect_data <- copy(effects[site == site_name])
  effect_data[, genus := factor(genus, levels = taxa_levels)]
  effect_data[, contrast := factor(
    as.character(contrast), levels = contrast_levels, labels = contrast_labels
  )]
  effect_plot <- ggplot(effect_data, aes(contrast, genus, fill = estimate)) +
    geom_tile(colour = "white", linewidth = 0.34) +
    geom_text(aes(label = significance), size = 2.05, colour = "#202020") +
    scale_fill_gradient2(
      name = "LMM effect",
      low = "#414487", mid = "#FFFFFF", high = "#D73027", midpoint = 0,
      limits = c(-effect_limit, effect_limit), oob = squish,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(26, "mm"), barheight = unit(2.3, "mm")
      )
    ) +
    labs(x = NULL, y = NULL, tag = NULL, title = site_labels[[site_name]]) +
    theme_figure3 +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(face = "bold", size = 6.1),
      axis.text.y = element_text(size = 6.25, face = "italic"),
      axis.ticks = element_blank(),
      legend.position = "top",
      plot.title = element_text(face = "bold", size = 8.1, hjust = 0),
      plot.tag.position = c(0, 1),
      plot.margin = margin(2, 1, 2, 2)
    )

  mean_data <- copy(stage_means[site == site_name])
  mean_data[, genus := factor(genus, levels = taxa_levels)]
  mean_data[, stage := factor(stage, levels = stage_levels, labels = c("S1", "S2", "S3"))]
  mean_data[, log10_mean := log10(pmax(mean_relative_abundance, 1e-7))]
  mean_plot <- ggplot(mean_data, aes(stage, genus, fill = log10_mean)) +
    geom_tile(colour = "white", linewidth = 0.34) +
    scale_fill_viridis_c(
      name = "Mean RA (log10)", option = "D", direction = 1,
      limits = mean_limits, oob = squish,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(26, "mm"), barheight = unit(2.3, "mm")
      )
    ) +
    labs(x = NULL, y = NULL) +
    theme_figure3 +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(face = "bold", size = 6.1),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "top",
      plot.margin = margin(2, 1, 2, 1)
    )

  support_data <- copy(method_support[
    site == site_name & genus %chin% selected_taxa
  ])
  support_data[, genus := factor(genus, levels = taxa_levels)]
  support_data[, contrast := factor(
    contrast, levels = contrast_levels, labels = contrast_labels
  )]
  support_plot <- ggplot(support_data, aes(contrast, genus, fill = n_methods_sig_dir)) +
    geom_tile(colour = "white", linewidth = 0.34) +
    geom_text(aes(label = n_methods_sig_dir, colour = I(ifelse(n_methods_sig_dir %in% c(1,2), "white", "#202020"))), size = 2.0) +
    scale_fill_gradientn(
      name = "Methods sig. + direction",
      colours = c("#F2F2F2", viridisLite::viridis(4, option="D")),
      values = rescale(0:4),
      limits = c(0, 4), breaks = 0:4, oob = squish,
      guide = guide_colorbar(
        title.position = "top", title.hjust = 0.5,
        barwidth = unit(26, "mm"), barheight = unit(2.3, "mm")
      )
    ) +
    labs(x = NULL, y = NULL) +
    theme_figure3 +
    theme(
      panel.grid = element_blank(),
      axis.text.x = element_text(face = "bold", size = 6.1),
      axis.text.y = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "top",
      plot.margin = margin(2, 1, 2, 1)
    )

  overall_data <- copy(overall_means[site == site_name])
  overall_data[, genus := factor(genus, levels = taxa_levels)]
  overall_data[, mean_percent := 100 * mean_relative_abundance]
  overall_axis_max <- max(overall_data$mean_percent, na.rm = TRUE)
  overall_plot <- ggplot(overall_data, aes(mean_percent, genus)) +
    geom_col(width = 0.72, fill = "#595959") +
    scale_x_continuous(
      labels = label_number(accuracy = 0.01),
      breaks = c(0, overall_axis_max),
      limits = c(0, overall_axis_max * 1.18),
      expand = expansion(mult = c(0, 0))
    ) +
    labs(x = "Overall mean (%)", y = NULL) +
    theme_figure3 +
    theme(
      panel.grid.major.y = element_blank(),
      axis.text.y = element_blank(), axis.ticks.y = element_blank(),
      axis.title.x = element_text(size = 5.5, margin = margin(t = 1.5, b = 1.5)),
      axis.text.x = element_text(size = 5.7),
      legend.position = "none",
      plot.margin = margin(2, 2, 6, 1)
    )

  effect_plot + mean_plot + support_plot + overall_plot +
    plot_layout(widths = c(1.72, 1.18, 1.18, 1.08), guides = "keep")
}

build_separate_ridge_group <- function(site_name, panel_tag) {
  d <- copy(ridge[site == site_name])
  taxa_order <- representatives[site == site_name][order(display_order)]$genus
  d[, genus := factor(genus, levels = taxa_order)]
  d[, stage := factor(stage, levels = rev(stage_levels))]

  fixed_height_taxon <- function(x) {
    vapply(x, function(value) {
      lines <- strwrap(gsub("_", " ",value,fixed=TRUE), width = 16)
      lines <- unlist(lapply(lines,function(s) if(nchar(s)>18) c(substr(s,1,14),substring(s,15)) else s))
      lines <- c(lines, rep(" ", max(0, 3 - length(lines))))
      paste(lines[seq_len(3)], collapse = "\n")
    }, character(1))
  }

  ridge_plot <- ggplot(d, aes(x, stage, height = height, datatype = datatype, group = stage, fill = stage, colour = stage)) +
    geom_density_ridges(
      stat = "identity",
      scale = 0.88, rel_min_height = 0.01,
      alpha = 0.78, linewidth = 0.28
    ) +
    facet_grid(. ~ genus, labeller = labeller(genus = fixed_height_taxon)) +
    scale_fill_manual(values = stage_colors, guide = "none") +
    scale_colour_manual(values = stage_colors, guide = "none") +
    scale_x_continuous(
      name = expression(log[10]~relative~abundance),
      breaks = c(-7, -5, -3, -1),
      labels = c("-7", "-5", "-3", "-1")
    ) +
    labs(y = NULL) +
    theme_figure3 +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text.y = element_text(
        size = 6.0,
        colour = "#202020"
      ),
      axis.text.x = element_text(size = 5.7),
      axis.title.x = element_text(size = 6.5),
      axis.ticks.y = element_blank(),
      strip.text = element_text(face = "italic", size = 6.2, lineheight = 0.9),
      strip.background = element_rect(fill = "#E6E6E6", colour = "#777777", linewidth = 0.3),
      legend.position = "none",
      plot.margin = margin(0, 0, 2, 0)
    )

  return(ridge_plot + labs(title=site_labels[[site_name]]) + theme(plot.title=element_text(size=7,face="bold",hjust=.5)))
}
library(cowplot)
frame <- function(p,tag) {
 ggdraw()+draw_plot(as_grob(p),x=.012,y=0,width=.976,height=.93)+
 draw_label(tag,x=.006,y=.995,hjust=0,vjust=1,size=10,fontface='bold')
}

AA<-build_taxon_block('oral','A')
BB<-build_taxon_block('gut','B')
CC<-build_panel_a()
DD<-build_separate_ridge_group('oral','D')
EE<-build_separate_ridge_group('gut','E')
right<-plot_grid(frame(DD,'D'),frame(EE,'E'),ncol=1)
bottom<-plot_grid(frame(CC,'C'),right,rel_widths=c(.32,.68))
note<-ggdraw()+draw_label('BH-adjusted P:  * < 0.05;  ** < 0.01;  *** < 0.001.',size=6.6)
whole<-plot_grid(frame(AA,'A'),frame(BB,'B'),note,bottom,ncol=1,rel_heights=c(.28,.28,.024,.416))
svglite::svglite('@PROJECT@/analysis/manuscript_all_used_2026-12-05/figures/Figure3.svg',width=185/25.4,height=247/25.4);print(whole);dev.off()
