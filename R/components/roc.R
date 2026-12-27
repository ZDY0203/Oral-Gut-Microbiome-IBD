# Panel definitions used by the study. See Index/author-sources.tsv.

draw_roc_manual <- function(roc_obj, col, lwd = 2, add = FALSE, xlab = "1-Specificity", ylab = "Sensitivity",
    xlim = c(0, 1), ylim = c(0, 1), main = NULL) {
    x <- 1 - roc_obj$specificities
    y <- roc_obj$sensitivities
    ord <- order(x, y)
    if (isTRUE(add)) {
        graphics::lines(x[ord], y[ord], col = col, lwd = lwd)
    }
    else {
        graphics::plot(x[ord], y[ord], type = "l", col = col, lwd = lwd, xlab = xlab, ylab = ylab, xlim = xlim,
            ylim = ylim, main = main)
    }
}
