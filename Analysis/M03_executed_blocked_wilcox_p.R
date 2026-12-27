blocked_wilcox_p <- function(dt_one_feature) {
    as.numeric(coin::pvalue(wilcox_test(abund ~ group2 | block, data = dt_one_feature, distribution = "approximate")))
}
