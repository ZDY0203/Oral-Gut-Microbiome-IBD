draw_paths <- function(r, selection, letter, title, meanlabel, difflabel, small = FALSE, ordering = NULL, full_labels = FALSE) {
    q <- merge(copy(r[pathway %chin% selection]), dict[, .(pathway = pathway_id, label, met_func)], by = "pathway", all.x = TRUE)
    q[is.na(label) | !nzchar(label), `:=`(label, pathway)]
    q[is.na(met_func) | !met_func %chin% met_levels, `:=`(met_func, "Other categories")]
    q[, `:=`(pathway_label_full, paste0(pathway, " | ", label))]
    q[, `:=`(pathway_label, str_trunc(label, width = if (small)
        43
    else 65, ellipsis = "..."))]
    if (full_labels)
        q[, `:=`(pathway_label, paste0(pathway, " | ", str_wrap(label, width = 55)))]
    du <- unique(q[, .(pathway, pathway_label)])[, .(n = .N), by = pathway_label][n > 1, pathway_label]
    q[pathway_label %chin% du, `:=`(pathway_label, paste0(pathway, " | ", str_trunc(label, 35, ellipsis = "...")))]
    levels_dt <- unique(q[, .(pathway, pathway_label, met_func)])
    means <- q[case == "IBD", .(pathway, mean_case_all = mean_case)]
    levels_dt <- merge(levels_dt, means, by = "pathway")
    levels_dt[, `:=`(category_order, match(met_func, met_levels))]
    setorder(levels_dt, category_order, -mean_case_all, pathway)
    if (!is.null(ordering)) {
        levels_dt[, `:=`(fixed_order, match(pathway, ordering))]
        setorder(levels_dt, fixed_order)
    }
    ys <- rev(levels_dt$pathway_label)
    q[, `:=`(pathway_label, factor(pathway_label, levels = ys))]
    bar_plot <<- levels_dt[, .(pathway, pathway_label = factor(pathway_label, levels = ys), met_func, mean_case_all)]
    res_plot_only_CD_UC <<- q
    sig_dt <<- q[is.finite(fdr) & fdr < 0.05]
    execute(p5, "p_left")
    execute(p5, "p_right")
    used <- intersect(met_levels, q$met_func)
    pl <- p_left + th + scale_fill_manual(values = met_cols, breaks = used, drop = TRUE, labels = function(x) str_wrap(x,
        32)) + scale_x_continuous(breaks = scales::breaks_pretty(n = 2), expand = expansion(mult = c(0, 0.08))) + labs(x = meanlabel) +
        theme(axis.text.y = element_text(size = if (small)
            5.6
        else 5.7), legend.position = "bottom", axis.title.x = element_text(size = 6)) + guides(fill = guide_legend(title = "Metabolic functions",
        ncol = if (small)
            2
        else 4, keyheight = unit(1.6, "mm"), keywidth = unit(1.8, "mm")))
    if (small)
        pl <- pl + scale_x_continuous(breaks = function(lims) c(0, signif(lims[2] * 0.9, 1)), labels = function(x) ifelse(x ==
            0, "0", format(x, scientific = FALSE, trim = TRUE)), expand = expansion(mult = c(0, 0.08))) + theme(axis.text.x = element_text(hjust = 1))
    pr <- p_right + th + scale_x_continuous(breaks = scales::breaks_pretty(n = 2), labels = function(x) ifelse(x == 0, "0",
        format(x, scientific = FALSE, trim = TRUE)), expand = expansion(mult = c(0.1, 0.25))) + labs(x = difflabel) + theme(axis.text.y = element_blank(),
        axis.ticks.y = element_blank(), axis.text.x = element_text(size = 5.4, angle = 0), axis.title.x = element_text(size = 6),
        legend.position = "none", strip.text = element_text(size = 6), panel.spacing.x = unit(2, "mm"), plot.margin = margin(2,
            2, 2, if (small)
                6
            else 2))
    leg <- get_legend(pl)
    body <- plot_grid(pl + theme(legend.position = "none"), pr, nrow = 1, rel_widths = if (small)
        c(2.4, 1)
    else c(1.65, 1.75), align = "h", axis = "tb")
    lh <- if (small)
        0
    else 0.16
    fig <- if (small)
        plot_grid(heading(letter, title), body, ncol = 1, rel_heights = c(0.065, 0.935))
    else plot_grid(heading(letter, title), body, leg, ncol = 1, rel_heights = c(0.055, 1 - 0.055 - lh, lh))
    if (!full_labels) {
        fwrite(q, file.path("source_data", paste0("Figure6_", letter, "_display.tsv")), sep = "\t")
        fwrite(bar_plot, file.path("source_data", paste0("Figure6_", letter, "_mean_bars.tsv")), sep = "\t")
        provenance[[letter]] <<- list(original_figure = "5C", actual_expressions = c("p_left", "p_right", "met_cols", "met_levels"),
            rows = length(selection), all_FDR_from_full_test_family = TRUE, mean_definition = "All unique IBD cases for this estimand; not the mean of overlapping IBD/CD/UC means",
            adaptations = c("Own actual source data and published blocked Wilcoxon functions; figures do not supply significance",
                "Original metabolic category colors retained", "Raw group means/differences are descriptive, not covariate-adjusted effects",
                "Rows ordered by original category then descending IBD mean, left and right identical; E/F use identical fixed overall-mean order",
                "Stars denote full-family BH-FDR<0.05; absent stars are retained negative results", "Single-line abbreviated labels for main-page readability; full MetaCyc IDs and names retained in source table; D palette also applies to E/F"))
    }
    fig
}
