# Cohort-balanced ROC curves from held-out predictions, in the frozen model order.
roc_panel <- function(which, objects, metric, title, letter) {
    curves <- objects[which]
    rows <- metric[match(which, metric$model)]
    labels <- sprintf("%s  %.3f [%.2f, %.2f]", unname(model_names[which]),
                      rows$AUROC, rows$low, rows$high)
    cols <- unname(colors[which])
    force(letter)
    force(title)
    list(fun = function() {
        graphics::par(mar=c(3.4, 3.5, 3.4, .8), mgp=c(2.1, .65, 0), las=1,
                      tcl=-.22, family="sans", cex=.78, xaxs="i", yaxs="i")
        graphics::plot(NA, xlim=c(0,1), ylim=c(0,1), xlab="1-Specificity",
                       ylab="Sensitivity", type="n")
        graphics::abline(0, 1, col="grey80", lty=2)
        for (i in seq_along(curves)) {
            draw_roc_manual(curves[[i]], col=cols[i], lwd=2.2, add=TRUE)
        }
        graphics::legend("bottomright", legend=labels, col=cols, lty=1,
                         lwd=2.2, cex=.82, bty="n", inset=.02, y.intersp=1.25)
        graphics::mtext("Equal-cohort LOCO; n = 745", side=3, line=.15, adj=0, cex=.68)
        graphics::mtext(paste(letter, title), side=3, line=1.55, adj=0, cex=.88, font=2)
    })
}
