# Panel definitions used by the study. See Index/author-sources.tsv.

mean_bar_sp2 <- ggplot(data = taxa_means_sp2) + geom_col(aes(x = taxa.means, y = taxon), fill = "gray30") +
    xlab("Mean Relative \nAbundance") + theme(axis.title.y = element_blank(), axis.text.y = element_blank(),
    axis.ticks.y = element_blank(), panel.spacing = unit(c(0, 0, 0, 0), "pt"), plot.margin = unit(c(0,
        0, 0, 0), "pt"), axis.title.x = element_text(size = 7), axis.text.x = element_text(size = 6)) +
    scale_x_continuous(breaks = c(0, 0.1)) + scale_y_discrete(limits = rev(levels(taxa_means_sp2$taxon)))

pval_hm_sp2 <- ggplot(data = pvals_sp2 %>% filter(!is.na(Taxon))) + geom_tile(aes(x = factor(region2,
    levels = c("healthy", "IBD")), y = factor(Taxon, levels = rev(as.character(taxa_means_sp2$taxon))),
    fill = log10(AdjP_BH))) + scale_fill_gradient2(low = "red", high = "white") + theme(axis.text.x = element_text(angle = 0,
    vjust = 0.5, hjust = 1, size = 6), axis.title = element_blank(), axis.ticks = element_blank(), legend.position = "top",
    legend.title = element_text(size = 9), text = element_text(size = 8)) + scale_x_discrete(expand = c(0,
    0)) + scale_y_discrete(expand = c(0, 0), labels = function(x) paste0("s__", x)) + guides(fill = guide_colorbar(title = "Adjusted P Value",
    title.position = "top", title.hjust = 0.5))

mean_hm_sp2 <- ggplot(counts_sp2) + geom_tile(aes(x = factor(region, levels = c("healthy", "IBD")), y = factor(taxon,
    levels = rev(as.character(taxa_means_sp2$taxon))), fill = log10(mean))) + scale_fill_viridis() +
    scale_x_discrete(limits = c("healthy", "IBD"), expand = c(0, 0)) + scale_y_discrete(expand = c(0,
    0)) + theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
    panel.spacing = unit(c(0, 0, 0, 0), "pt"), plot.margin = unit(c(0, 0, 0, 0), "pt"), legend.position = "top",
    legend.title = element_text(size = 9), legend.text = element_text(size = 8)) + guides(fill = guide_colorbar(title = "Mean Relative Abundance",
    title.position = "top", title.hjust = 0.5))
