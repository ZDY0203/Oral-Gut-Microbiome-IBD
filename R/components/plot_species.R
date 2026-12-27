species_panel <- function(oral = FALSE) {
    r <- copy(meta)
    if (oral)
        r <- r[oral_reference_exact == TRUE]
    else {
        setorder(r, qvalue, exact_name)
        r <- head(r, 30)
    }
    setorder(r, -mean_all_pct, exact_name)
    r[, `:=`(taxon, sub("^s__", "", exact_name))]
    taxa_means_sp2 <<- data.frame(taxon = factor(r$taxon, levels = r$taxon), taxa.means = r$mean_all_pct)
    pvals_sp2 <<- rbind(data.frame(Taxon = r$taxon, region2 = "healthy", AdjP_BH = r$qvalue), data.frame(Taxon = r$taxon,
        region2 = "IBD", AdjP_BH = r$HC3_qvalue))
    counts_sp2 <<- rbind(data.frame(taxon = r$taxon, region = "healthy", mean = pmax(r$mean_HC_pct/100, 0.00000001)), data.frame(taxon = r$taxon,
        region = "IBD", mean = pmax(r$mean_IBD_pct/100, 0.00000001)))
    for (n in c("mean_bar_sp2", "pval_hm_sp2", "mean_hm_sp2")) execute(p4, n)
    ys <- function(labels = TRUE) scale_y_discrete(limits = rev(r$taxon), expand = c(0, 0), labels = if (labels)
        function(x) gsub("_", " ", x, fixed = TRUE)
    else NULL)
    a <- pval_hm_sp2 + ys() + scale_x_discrete(limits = c("healthy", "IBD"), labels = c("REML", "HC3"), expand = c(0, 0)) +
        scale_fill_gradient2(low = "red", mid = "white", high = "white", midpoint = 0, limits = c(-4, 0), oob = scales::squish,
            breaks = c(-4, -2, 0)) + th + labs(x = NULL, y = NULL) + theme(axis.text.y = element_text(size = 5.8, face = "italic"),
        axis.text.x = element_text(size = 5.8, hjust = 0.5), panel.border = element_blank(), panel.grid = element_blank()) +
        guides(fill = guide_colorbar(title = "BH-FDR (log10)", title.position = "top", barwidth = unit(15, "mm"), barheight = unit(1.6,
            "mm")))
    b <- mean_hm_sp2 + ys(FALSE) + scale_x_discrete(limits = c("healthy", "IBD"), labels = c("Control", "IBD"), expand = c(0,
        0)) + scale_fill_viridis(limits = c(-5, 0), oob = scales::squish, breaks = c(-5, -3, -1)) + th + labs(x = NULL, y = NULL) +
        theme(axis.text.y = element_blank(), axis.text.x = element_text(size = 5.8, hjust = 0.5), panel.border = element_blank(),
            panel.grid = element_blank()) + guides(fill = guide_colorbar(title = "Mean RA (log10)", title.position = "top",
        barwidth = unit(15, "mm"), barheight = unit(1.6, "mm")))
    c <- mean_bar_sp2 + ys(FALSE) + scale_x_continuous(breaks = scales::breaks_pretty(n = 2), expand = expansion(mult = c(0,
        0.12))) + th + labs(x = "Mean RA (%)") + theme(axis.title.y = element_blank(), axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        panel.grid.major.y = element_blank())
    leg <- plot_grid(get_legend(a + theme(legend.position = "top")), get_legend(b + theme(legend.position = "top")), nrow = 1)
    body <- (a + theme(legend.position = "none")) + (b + theme(legend.position = "none")) + (c + theme(legend.position = "none")) +
        plot_layout(nrow = 1, widths = c(0.45, 1, 1.05))
    letter <- if (oral)
        "B"
    else "A"
    title <- if (oral)
        "Oral-reference species in the integrated model"
    else "Gut species across ten comparison blocks"
    fig <- plot_grid(heading(letter, title), leg, body, ncol = 1, rel_heights = c(0.055, 0.105, 0.84))
    stem <- paste0("Figure6_", letter, if (oral)
        "_oral_species"
    else "_gut_species")
    fwrite(r, file.path("source_data", paste0(stem, "_display.tsv")), sep = "\t")
    export(fig, stem, 105, 92)
    provenance[[letter]] <<- list(original_figure = "4J", actual_expressions = c("pval_hm_sp2", "mean_hm_sp2", "mean_bar_sp2"),
        meaning = "REML and HC3 full-family BH FDR; descriptive model-participant-weighted raw means; not pooled cross-version abundance model",
        rows = nrow(r), tested_family = nrow(meta), maximum_model_people = NULL, blocks = NULL, selection = if (oral) "All eligible fixed-list oral reference features, including negatives" else "30 lowest full-family q values; display sorted by model-participant-weighted overall mean",
        log_display_only = "Mean proportions floored at 1e-8; palette clipped below1e-5. Source means unmodified.", adaptations = c("Published contrast columns map to REML/HC3; control label does not mean strict HC in Dutch support",
            "Common fixed y-scale and gtable alignment preserve exact row registration", "Count-weighted raw means replace previous equal-block/diagnosis means"))
    fig
}
