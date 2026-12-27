build_stage_violin <- function(df, value_col, xlab, show_y = FALSE) {
    p <- ggplot(df, aes(x = .data[[value_col]], y = stage, fill = stage)) + 
        geom_violin(trim = FALSE, linewidth = 0.25) + stat_summary(fun = median, 
        geom = "point", size = 0.5, color = "black") + scale_fill_manual(values = stage_colors) + 
        theme_bw() + labs(x = xlab, y = if (show_y) 
        "Stage"
    else "")
    if (show_y) {
        p + theme(legend.position = "none")
    }
    else {
        p + theme(legend.position = "none", axis.text.y = element_blank(), 
            axis.ticks.y = element_blank())
    }
}
