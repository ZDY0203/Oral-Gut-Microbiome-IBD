prepare_blocked_data <- function(dt, group_col, levels_keep, block_col = "project") {
    out <- copy(dt)[get(group_col) %in% levels_keep]
    out[, `:=`(group2, factor(get(group_col), levels = levels_keep))]
    out[, `:=`(block, factor(get(block_col)))]
    out <- out[!is.na(block)]
    valid_blocks <- out[, uniqueN(group2), by = block][V1 == length(levels_keep), block]
    out[block %in% valid_blocks]
}
