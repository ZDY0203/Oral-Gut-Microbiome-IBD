# Fixed internal ROC coordinates and combined curve.

draw_features <- function() {
    graphics::par(mar = c(4.6, 4.5, 3.8, 24), mgp = c(2.4, 0.75, 0), las = 1, tcl = -0.2, family = "sans",
        cex = 0.9, xaxs = "i", yaxs = "i", pty = "s")
    roc_first <- by_label[[top_feats[1]]]
    {
        graphics::par(lty = line_types[1])
        draw_roc_manual(roc_first, col = cols[1], lwd = 1.25, xlim = c(0, 1), ylim = c(0, 1), main = "")
    }
    graphics::abline(0, 1, col = "grey82", lty = 2)
    auc_labels <- paste0(top_feats[1], " (AUC=", sprintf("%.3f", auc(roc_first)), ")")
    if (topN >= 2) {
        for (i in 2:topN) {
            rci <- by_label[[top_feats[i]]]
            {
                graphics::par(lty = line_types[i])
                draw_roc_manual(rci, add = TRUE, col = cols[i], lwd = 1.25, xlim = c(0, 1), ylim = c(0,
                  1))
            }
            auc_labels <- c(auc_labels, paste0(top_feats[i], " (AUC=", sprintf("%.3f", auc(rci)), ")"))
        }
    }
    {
        graphics::par(lty = 1)
        draw_roc_manual(roc_combined, add = TRUE, col = "#171717", lwd = 2.8, xlim = c(0, 1), ylim = c(0,
            1))
    }
    legend(1.07, legend = c(auc_labels, paste0("17-species EN, apparent (AUC=", sprintf("%.3f", auc(roc_combined)),
        ")")), col = c(cols[1:topN], "#171717"), lty = c(line_types, 1), lwd = c(rep(1.25, topN), 2.8),
        cex = 0.82, bty = "n", y = 1, xjust = 0, yjust = 1, xpd = NA, y.intersp = 1.18, seg.len = 2.8)
}
