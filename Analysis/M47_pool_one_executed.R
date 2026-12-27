pool_one <- function(a, se_col = "stderr") {
    sc <- 1/median(a[[se_col]])
    y <- a$coef * sc
    se <- a[[se_col]] * sc
    loss <- function(t) {
        v <- se^2 + t
        w <- 1/v
        mu <- sum(w * y)/sum(w)
        0.5 * (sum(log(v)) + log(sum(w)) + sum(w * (y - mu)^2))
    }
    up <- max(var(y), max(se^2), 1) * 25
    g <- c(0, exp(seq(log(1e-12), log(up), length.out = 1200)))
    v <- vapply(g, loss, 0)
    ix <- which(v[2:(length(v) - 1)] <= v[1:(length(v) - 2)] & v[2:(length(v) - 1)] <= v[3:length(v)]) + 1L
    cand <- c(0, up)
    for (j in ix) cand <- c(cand, optimize(loss, c(g[j - 1], g[j + 1]), tol = 1e-12)$minimum)
    tau <- cand[which.min(vapply(cand, loss, 0))]
    fit <- rma.uni(yi = y, sei = se, tau2 = tau, method = "REML", test = "knha")
    list(estimate = as.numeric(fit$b)/sc, stderr = fit$se/sc, pvalue = fit$pval, ci_low = fit$ci.lb/sc, ci_high = fit$ci.ub/sc, 
        tau2 = tau/sc^2, I2 = fit$I2, Q_pvalue = fit$QEp)
}
