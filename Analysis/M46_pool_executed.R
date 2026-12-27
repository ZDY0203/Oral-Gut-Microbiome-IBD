pool <- function(a, cmp, scope) {
    sc <- 1/median(a$stderr)
    y <- a$estimate * sc
    se <- a$stderr * sc
    loss <- function(tau) {
        v <- se^2 + tau
        w <- 1/v
        mu <- sum(w * y)/sum(w)
        0.5 * (sum(log(v)) + log(sum(w)) + sum(w * (y - mu)^2))
    }
    up <- max(var(y), max(se^2), 1) * 25
    gr <- c(0, exp(seq(log(1e-12), log(up), length.out = 1500)))
    ll <- vapply(gr, loss, 0)
    ix <- which(ll[2:(length(ll) - 1)] <= ll[1:(length(ll) - 2)] & ll[2:(length(ll) - 1)] <= ll[3:length(ll)]) + 1L
    cand <- c(0, up)
    for (j in ix) cand <- c(cand, optimize(loss, c(gr[j - 1], gr[j + 1]), tol = 1e-12)$minimum)
    tau <- cand[which.min(vapply(cand, loss, 0))]
    f <- rma.uni(yi = y, sei = se, tau2 = tau, method = "REML", test = "knha")
    data.table(comparison = cmp, scope = scope, k = nrow(a), N = sum(a$N), HC = sum(a$HC), case_n = sum(a$case_n), estimate = as.numeric(f$b)/sc, 
        stderr = f$se/sc, ci_low = f$ci.lb/sc, ci_high = f$ci.ub/sc, pvalue = f$pval, I2 = f$I2, tau2 = tau/sc^2)
}
