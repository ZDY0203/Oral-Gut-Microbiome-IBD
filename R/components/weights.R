# Weight and selection panels in the frozen feature order.

pt <- theme_bw(base_size = 10, base_family = "sans") + theme(panel.grid = element_blank(), panel.border = element_rect(colour = "black",
    fill = NA, linewidth = 0.45), axis.text = element_text(colour = "black", size = 8), axis.title = element_text(size = 9),
    plot.title = element_blank(), plot.subtitle = element_blank(), plot.margin = margin(6, 6, 6, 6),
    legend.position = "none", strip.background = element_rect(fill = "#F0F0F0", colour = "#555555", linewidth = 0.3),
    strip.text = element_text(size = 8, face = "bold"), panel.spacing = unit(3, "mm"))

title_wrap <- function(g, letter, title) {
    cowplot::ggdraw() + cowplot::draw_plot(g, x = 0, y = 0, width = 1, height = 0.9) + cowplot::draw_label(letter,
        x = 0.009, y = 0.965, hjust = 0, vjust = 1, fontface = "bold", size = 16) + cowplot::draw_label(title,
        x = 0.07, y = 0.96, hjust = 0, vjust = 1, fontface = "bold", size = 11.2)
}

weight_bars <- quote(feature_values %>% dplyr::mutate(protein = factor(protein, levels = rev(W$label))) %>%
    ggplot2::ggplot() + ggplot2::geom_col(ggplot2::aes(x = protein, y = value, fill = value),
    width = 0.8, color = NA) + ggplot2::coord_flip() + ggplot2::scale_fill_gradient(low = "#1B9E77",
    high = "#7570B3") + ggplot2::labs(x = NULL, y = "Feature Importance") + ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(panel.grid = ggplot2::element_blank(), panel.border = ggplot2::element_rect(color = "black",
        fill = NA, linewidth = 0.6), legend.position = "none", axis.text.y = ggplot2::element_text(size = 8),
        axis.text.x = ggplot2::element_text(size = 10), axis.title.x = ggplot2::element_text(size = 11)))

signed_bars <- quote(ggplot2::ggplot(data.frame(Genus = names(sorted_importance1), Coefficient = as.numeric(sorted_importance1)),
    ggplot2::aes(x = Coefficient, y = factor(Genus, levels = rev(W$label)), fill = Coefficient > 0)) +
    ggplot2::geom_col() + ggplot2::scale_fill_manual(values = c(`TRUE` = "tomato", `FALSE` = "steelblue"),
    guide = "none") + ggplot2::labs(x = "Coefficient Value", y = NULL, title = "Signed standardized coefficients") +
    ggplot2::theme_bw(base_size = 12))
