# Author-side export only. Do not distribute the clinical input or linkage keys.
# 'long' is the species_long output of the historical M36/M45 calculation.
# Store only cross-products of case, standardized abundance and cohort indicators
# after projection off the nuisance columns. No observation-level values are saved.
export_design <- function(long, destination) {
    d <- as.data.frame(long)
    stopifnot(!anyDuplicated(d[c("person_key","species")]))
    models <- list()
    for (stage in paste("Stage", 1:3)) for (dx in c("CD","UC")) {
        key <- paste0(sub("Stage ", "S", stage), "-", dx)
        x <- d[d$stage == stage & d$phenotype %in% c("Control",dx), ]
        md <- x[!duplicated(x$person_key), ]
        tab <- table(md$cohort, factor(md$phenotype, levels=c("Control",dx)))
        keep <- rownames(tab)[apply(tab >= 5, 1, all)]
        if (!length(keep)) next
        x <- x[x$cohort %in% keep, ]
        x$sex_model <- factor(x$sex, levels=c("female","male"))
        md <- x[!duplicated(x$person_key), ]
        usable <- function(column) {
            ok <- if (is.numeric(column)) is.finite(column) else !is.na(column)
            all(tapply(ok, md$phenotype, mean) >= 0.8) && length(unique(column[ok])) > 1
        }
        adjust <- c(if (usable(md$age)) "age", if (usable(md$sex_model)) "sex_model")
        if (length(adjust)) x <- x[complete.cases(x[adjust]), ]
        for (taxon in sort(unique(x$species))) {
            dat <- x[x$species == taxon, ]
            ra <- asin(sqrt(pmax(0, pmin(1, dat$relative_abundance / 100))))
            if (sd(ra) == 0) next
            y <- as.numeric(scale(ra))
            case <- as.numeric(dat$phenotype == dx)
            size <- sort(table(dat$cohort))
            idx <- match(dat$cohort, names(size))
            indicators <- outer(idx, seq_along(size), "==") * 1
            nuisance <- if (length(adjust)) model.matrix(reformulate(adjust), dat) else matrix(1,nrow(dat))
            q <- qr(nuisance)
            residual <- qr.resid(q, cbind(case, y, indicators))
            gram <- crossprod(residual)
            # Default random-intercept starting ratio used by lme4::mkLmerDevfun.
            between <- var(ave(y, idx))
            theta_start <- if (between < var(y)) sqrt(between / (var(y) - between)) else 1
            models[[length(models)+1L]] <- data.frame(
                contrast_key=key, species=taxon, n=nrow(dat), n_case=sum(case),
                nuisance_rank=q$rank, start=theta_start, sizes=paste(as.integer(size), collapse=";"),
                lower=paste(sprintf("%.15g", gram[lower.tri(gram,diag=TRUE)]),collapse=";"))
        }
    }
    write.table(do.call(rbind, models), destination, quote=FALSE, sep="\t", row.names=FALSE)
}
