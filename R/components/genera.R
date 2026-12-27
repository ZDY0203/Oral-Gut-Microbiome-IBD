# Panel definitions used by the study. See Index/author-sources.tsv.

build_pval_heatmap <- function(pvals, taxa_means, x_var, x_levels, fill_values) {
    pvals_plot <- dplyr::filter(pvals, !is.na(.data[[x_var]]), !is.na(taxon))
    pvals_plot[[x_var]] <- factor(as.character(pvals_plot[[x_var]]), levels = x_levels)
    hm <- ggplot(pvals_plot) + geom_tile(aes(x = .data[[x_var]], y = factor(taxon, levels = rev(taxa_means$taxon)),
        fill = log10(p.adj))) + scale_fill_gradient2(low = "red", high = "white") + theme(axis.text.x = element_blank(),
        axis.title = element_blank(), axis.ticks = element_blank(), text = element_text(size = 8), legend.position = "top",
        legend.title = element_text(size = 9)) + scale_x_discrete(expand = c(0, 0), drop = FALSE) + scale_y_discrete(expand = c(0,
        0)) + guides(fill = guide_colorbar(title = "Adjusted P Value", title.position = "top", title.hjust = 0.5))
    ldf <- tibble::tibble(x_ = factor(x_levels, levels = x_levels))
    names(ldf) <- x_var
    lp <- ggplot(ldf) + geom_tile(aes(x = .data[[x_var]], y = 1, fill = .data[[x_var]])) + scale_fill_manual(values = fill_values,
        aesthetics = c("colour", "fill"), drop = FALSE) + theme_void() + theme(legend.position = "none",
        plot.margin = grid::unit(c(0, 0, 0, 0), "pt")) + scale_x_discrete(expand = c(0, 0), drop = FALSE) +
        scale_y_discrete(expand = c(0, 0))
    combined <- hm + patchwork::inset_element(lp, 0, -0.02, 1, 0, align_to = "panel", ignore_tag = TRUE)
    list(plot = hm, legend = cowplot::get_legend(hm), combined = combined)
}
