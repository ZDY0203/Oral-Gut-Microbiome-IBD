analyze_pathways_blocked <- function(pw_dt, group_col, control, case, block_col = "project") {
    dt <- copy(pw_dt)[get(group_col) %in% c(control, case)]
    dt[, `:=`(group2, factor(get(group_col), levels = c(control, case)))]
    dt[, `:=`(block, factor(get(block_col)))]
    dt <- dt[!is.na(block)]
    valid_blocks <- dt[, uniqueN(group2), by = block][V1 == 2, block]
    dt <- dt[block %in% valid_blocks]
    setkey(dt, pathway)
    pws <- unique(dt$pathway)
    res <- rbindlist(lapply(pws, function(pw) {
        x <- dt[J(pw)]
        if (length(unique(x$block)) < 2) 
            return(NULL)
        if (any(table(x$group2) < 2)) 
            return(NULL)
        if (sd(x$abund, na.rm = TRUE) == 0) 
            return(NULL)
        x <- x[!is.na(abund)]
        if (nrow(x) < 4) 
            return(NULL)
        m_ctrl <- mean(x[group2 == control, abund])
        m_case <- mean(x[group2 == case, abund])
        pv <- tryCatch(as.numeric(coin::pvalue(wilcox_test(abund ~ group2 | block, data = x, distribution = "approximate"))), 
            error = function(e) NA_real_)
        data.table(pathway = pw, case = case, control = control, mean_case = m_case, mean_control = m_ctrl, diff = (m_case - 
            m_ctrl), pval = pv)
    }), fill = TRUE)
    res[, `:=`(fdr, p.adjust(pval, method = "BH"))]
    res
}
