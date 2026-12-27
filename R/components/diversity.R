# Panel definitions used by the study. See Index/author-sources.tsv.

p_g <- ggplot(stage_counts, aes(x = samples, y = stage, fill = stage)) + geom_col(alpha = 0.55) + scale_fill_manual(values = stage_colors) +
    scale_x_continuous(labels = label_number(scale_cut = cut_short_scale())) + theme_bw() + labs(x = "Samples",
    y = "Stage") + theme(legend.position = "none")

build_stage_violin <- function(df, value_col, xlab, show_y = FALSE) {
    p <- ggplot(df, aes(x = .data[[value_col]], y = stage, fill = stage)) + geom_violin(trim = FALSE,
        linewidth = 0.25) + stat_summary(fun = median, geom = "point", size = 0.5, color = "black") +
        scale_fill_manual(values = stage_colors) + theme_bw() + labs(x = xlab, y = if (show_y)
        "Stage"
    else "")
    if (show_y) {
        p + theme(legend.position = "none")
    }
    else {
        p + theme(legend.position = "none", axis.text.y = element_blank(), axis.ticks.y = element_blank())
    }
}

p_i_scatter <- ggplot(points.annotated, aes(x = mds1, y = mds2, color = stage)) + geom_point(size = 0.08,
    alpha = 0.32) + scale_color_manual(values = stage_colors, name = "Stage") + scale_x_continuous(limits = xlims,
    expand = c(0, 0)) + scale_y_continuous(limits = ylims, expand = c(0, 0)) + theme_bw() + labs(x = "",
    y = paste0("MDS2 (", round(nmds$eigen[2]/eigen_total, 1), "%)"), title = paste0("MDS1 (", round(nmds$eigen[1]/eigen_total,
        1), "%)")) + theme(legend.position = "bottom", plot.title = element_text(face = "bold"))

p_s23 <- ggplot(country_diversity_df, aes(x = shannon, y = iso, fill = iso)) + geom_violin(trim = FALSE) +
    stat_summary(fun = median, geom = "point", size = 0.5, color = "black") + scale_fill_manual(values = expanded_colors,
    name = "Country") + theme_bw() + theme(axis.title.y = element_blank(), axis.text.x = element_text(size = 10),
    axis.text.y = element_text(size = 8), axis.ticks.y = element_blank(), legend.position = "none") +
    labs(x = "Shannon diversity")

p_s24 <- ggplot(country_diversity_df, aes(x = simpson, y = iso, fill = iso)) + geom_violin(trim = FALSE) +
    stat_summary(fun = median, geom = "point", size = 0.5, color = "black") + scale_fill_manual(values = expanded_colors,
    name = "Country") + theme_bw() + theme(axis.title.y = element_blank(), axis.text.x = element_text(size = 11),
    axis.ticks.y = element_blank(), legend.position = "none") + labs(x = "Simpson diversity")

p_s25 <- ggplot(country_diversity_df, aes(x = species_count, y = iso, fill = iso)) + geom_violin(trim = FALSE) +
    stat_summary(fun = median, geom = "point", size = 0.5, color = "black") + scale_fill_manual(values = expanded_colors,
    name = "Country") + coord_cartesian(xlim = c(0, 180)) + theme_bw() + theme(axis.title.y = element_blank(),
    axis.text.x = element_text(size = 11), axis.ticks.y = element_blank(), legend.position = "none") +
    labs(x = "Species count")
