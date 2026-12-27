# Panel definitions used by the study. See Index/author-sources.tsv.

p_a <- ggplot(plot_4a_subtype, aes(x = disease_subtype, y = mean_abund, fill = met_func_plot)) + geom_col(width = 0.8,
    position = position_stack(reverse = TRUE)) + scale_fill_manual(values = cols, name = "Metabolic functions") +
    guides(fill = guide_legend(reverse = TRUE, override.aes = list(colour = "black", linewidth = 0.6))) +
    labs(y = "Relative abundance", x = NULL) + theme_classic() + theme(legend.key.size = unit(0.45, "cm"),
    legend.title = element_text(size = 10), legend.text = element_text(size = 10), legend.key = element_rect(fill = NA,
        colour = NA))

p_b <- ggplot(plot_4a_disease, aes(x = disease, y = mean_abund, fill = met_func_plot)) + geom_col(width = 0.8,
    position = position_stack(reverse = TRUE)) + scale_fill_manual(values = cols2, name = "Metabolic functions") +
    guides(fill = guide_legend(reverse = TRUE, override.aes = list(colour = "black", linewidth = 0.6))) +
    labs(y = "Relative abundance", x = NULL) + theme_classic() + theme(legend.key.size = unit(0.45, "cm"),
    legend.title = element_text(size = 10), legend.text = element_text(size = 10), legend.key = element_rect(fill = NA,
        colour = NA))

met_levels <- c("Amino-Acid-Biosynthesis", "Aminoacyl-tRNAs-Charging", "Cell-Wall-Biosynthesis", "Chorismate-Biosynthesis",
    "CO2-Fixation", "Coenzyme-A-Biosynthesis", "Deoxyribonucleotide-Biosynthesis", "Fatty-acid-biosynthesis",
    "Fermentation-to-Alcohols", "GLYCOLYSIS-VARIANTS", "NAD-Metabolism", "Nucleic-Acid-Processing", "Other-Amino-Acid-Biosynthesis",
    "Pentose-Phosphate-Cycle", "Phospholipid-Biosynthesis", "Polysaccharide Degradation", "Polysaccharides-Biosynthesis",
    "Proteinogenic-Amino-Acid-Biosynthesis", "Purine-Degradation", "Purine-Nucleotide-Biosynthesis",
    "Pyrimidine-Nucleotide-Biosynthesis", "SECONDARY-METABOLITE-BIOSYNTHESIS", "Sugar-Biosynthesis",
    "Sugars-Degradation", "Vitamin-Biosynthesis")

met_cols <- c(`Amino-Acid-Biosynthesis` = "#666666", `Aminoacyl-tRNAs-Charging` = "#999999", `Cell-Wall-Biosynthesis` = "#377EB8",
    `Chorismate-Biosynthesis` = "#8DA0CB", `CO2-Fixation` = "#B3B3B3", `Coenzyme-A-Biosynthesis` = "#984EA3",
    `Deoxyribonucleotide-Biosynthesis` = "#7570B3", `Fatty-acid-biosynthesis` = "#E41A1C", `Fermentation-to-Alcohols` = "#E7298A",
    `GLYCOLYSIS-VARIANTS` = "#F781BF", `NAD-Metabolism` = "#E78AC3", `Nucleic-Acid-Processing` = "#A65628",
    `Other-Amino-Acid-Biosynthesis` = "#A6761D", `Pentose-Phosphate-Cycle` = "#E6AB02", `Phospholipid-Biosynthesis` = "#E5C494",
    `Polysaccharide Degradation` = "#D95F02", `Polysaccharides-Biosynthesis` = "#FF7F00", `Proteinogenic-Amino-Acid-Biosynthesis` = "#FC8D62",
    `Purine-Degradation` = "#FFD92F", `Purine-Nucleotide-Biosynthesis` = "#FFFF33", `Pyrimidine-Nucleotide-Biosynthesis` = "#A6D854",
    `SECONDARY-METABOLITE-BIOSYNTHESIS` = "#66A61E", `Sugar-Biosynthesis` = "#4DAF4A", `Sugars-Degradation` = "#66C2A5",
    `Vitamin-Biosynthesis` = "#1B9E77")

p_left <- ggplot(bar_plot, aes(y = pathway_label, x = mean_case_all * 100, fill = factor(met_func, levels = met_levels))) +
    geom_col(width = 0.75) + scale_fill_manual(values = met_cols, breaks = met_levels, drop = FALSE) +
    guides(fill = guide_legend(title = "Metabolic functions", ncol = 2, byrow = FALSE)) + labs(x = "Relative abundance, %",
    y = NULL) + theme_classic() + theme(axis.text.y = element_text(size = 7), legend.position = "left",
    legend.title = element_text(size = 10), legend.text = element_text(size = 9), legend.key.height = unit(0.45,
        "cm"), legend.key.width = unit(0.28, "cm"))

p_right <- ggplot(res_plot_only_CD_UC, aes(y = pathway_label, x = diff * 100, fill = factor(met_func,
    levels = met_levels))) + geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.4, colour = "grey40") +
    geom_col(width = 0.75) + geom_text(data = sig_dt, aes(x = diff * 100, label = "*", hjust = ifelse(diff >=
    0, -0.15, 1.15)), vjust = 0.5, size = 3, colour = "black") + facet_grid(. ~ case_lab, scales = "free_x") +
    scale_fill_manual(values = met_cols, breaks = met_levels, drop = FALSE) + scale_x_continuous(expand = expansion(mult = c(0.05,
    0.2))) + coord_cartesian(clip = "off") + labs(x = "Difference of relative abundance (case - control), %",
    y = NULL) + theme_classic() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
    legend.position = "none", strip.background = element_rect(fill = "grey90", colour = "black", linewidth = 0.4),
    strip.text = element_text(size = 8), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.4),
    panel.spacing.x = unit(0.25, "cm"), axis.text.x = element_text(size = 7, angle = 45, hjust = 1),
    plot.margin = margin(5.5, 14, 5.5, 0))
