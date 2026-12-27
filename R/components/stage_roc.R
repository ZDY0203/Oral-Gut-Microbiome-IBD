# Four classifiers evaluated on each common external sample set.

draw_stage <- function() {
    graphics::plot(NA, xlim = c(0, 1), ylim = c(0, 1), xlab = "1-Specificity", ylab = "Sensitivity",
        type = "n")
    graphics::abline(0, 1, col = "grey75", lty = 2, lwd = 0.8)
    {
        graphics::par(lty = 1L)
        draw_roc_manual(roc_full, col = "#1576ae", lwd = 2, add = TRUE, xlim = c(0, 1), ylim = c(0, 1))
    }
    {
        graphics::par(lty = 4L)
        draw_roc_manual(roc_micro19, add = TRUE, col = "#d33524", lwd = 2, xlim = c(0, 1), ylim = c(0,
            1))
    }
    {
        graphics::par(lty = 2L)
        draw_roc_manual(roc_age_country, add = TRUE, col = "#fd9200", lwd = 2, xlim = c(0, 1), ylim = c(0,
            1))
    }
    {
        graphics::par(lty = 3L)
        draw_roc_manual(roc_oral, col = "#7570B3", lwd = 2, add = TRUE, xlim = c(0, 1), ylim = c(0, 1))
    }
    legend(0, -0.25, legend = legend_text, col = colors, lty = line_types, lwd = 2, bty = "n", cex = 0.71,
        xpd = NA, xjust = 0, yjust = 1, y.intersp = 1.12, seg.len = 2.3)
}
