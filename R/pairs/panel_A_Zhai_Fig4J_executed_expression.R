ggplot(counts_sp2) + geom_tile(aes(x = factor(region, levels = region_levels), y = factor(taxon, levels = rev(as.character(taxa_means_sp2$taxon))), 
    fill = mean)) + scale_fill_viridis() + scale_x_discrete(limits = region_levels, expand = c(0, 0)) + scale_y_discrete(expand = c(0, 
    0)) + theme(axis.title = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(), panel.spacing = unit(c(0, 
    0, 0, 0), "pt"), plot.margin = unit(c(0, 0, 0, 0), "pt"), legend.position = "top", legend.title = element_text(size = 9), 
    legend.text = element_text(size = 8)) + guides(fill = guide_colorbar(title = "Mean Relative Abundance", title.position = "top", 
    title.hjust = 0.5))
