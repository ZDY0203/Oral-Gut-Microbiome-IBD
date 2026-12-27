# Independent calculation of T08h from projected cross-products, not coefficient inputs.
# M45 used a Gaussian ML random intercept by cohort (OLS for one cohort).
# Projecting out the intercept and clinical covariates first leaves a small
# Schur complement for the case coefficient and response. ML retains the
# determinant of the original covariance, using the unprojected cohort sizes.
decode <- function(x) as.numeric(strsplit(x, ";", fixed=TRUE)[[1]])

fit <- function(row) {
    sizes <- decode(row$sizes)
    k <- length(sizes)
    n <- row$n
    gram <- matrix(0, k+2L, k+2L)
    lower <- decode(row$lower)
    stopifnot(sum(sizes)==n, length(lower)==sum(lower.tri(gram,diag=TRUE)))
    gram[lower.tri(gram, diag=TRUE)] <- lower
    gram[upper.tri(gram)] <- t(gram)[upper.tri(gram)]
    block <- gram[1:2, 1:2]
    cross <- gram[-(1:2), 1:2, drop=FALSE]
    z <- gram[-(1:2), -(1:2), drop=FALSE]

    at <- function(theta) {
        # theta = random-intercept SD / residual SD.
        t2 <- theta^2
        a <- block - t2 * crossprod(cross, solve(diag(k) + t2*z, cross))
        beta <- a[1,2]/a[1,1]
        rss <- a[2,2] - beta*a[1,2]
        list(beta=beta, rss=rss, info=a[1,1], logdet=sum(log1p(t2*sizes)))
    }
    criterion <- function(theta) {
        a <- at(theta)
        a$logdet + n*log(a$rss/n)
    }
    theta <- boundary_gain <- 0
    if (k > 1) {
        # Match the M45 optimizer; test the zero-variance boundary independently.
        start <- if (row$start == 0) .001 else row$start
        solution <- minqa::bobyqa(start, criterion, lower=0)
        if (solution$ierr != 0) stop("BOBYQA did not converge.")
        theta <- solution$par[1]
        if (theta < 1e-5 && criterion(0) <= criterion(theta)+1e-10) theta <- 0
        boundary_gain <- criterion(theta) - criterion(0)
    }
    best <- at(theta)
    df <- n - row$nuisance_rank - 1
    sigma <- sqrt(best$rss / if (k > 1) n else df)
    variance <- sigma^2/best$info
    if (k > 1) {
        # Satterthwaite approximation, following the lmerTest ML method.
        dev <- function(v) {
            a <- at(v[1])
            a$logdet + 2*n*log(v[2]) + a$rss/v[2]^2
        }
        pars <- c(theta,sigma)
        eig <- eigen(numDeriv::hessian(dev, pars), symmetric=TRUE)
        pos <- eig$values > 1e-8
        vec <- eig$vectors[,pos,drop=FALSE]
        grad <- numDeriv::grad(function(v) v[2]^2 / at(v[1])$info, pars)
        var_variance <- 2*sum(crossprod(vec,grad)^2 / eig$values[pos])
        df <- 2*variance^2/var_variance
    }
    se <- sqrt(variance)
    stopifnot(is.finite(df), df>0, is.finite(se), se>0)
    data.frame(contrast_key=row$contrast_key, species=row$species, n=n, n_case=row$n_case,
               n_control=n-row$n_case, n_cohorts=k, beta_sd=best$beta, se=se,
               p_raw=2*pt(-abs(best$beta/se),df), theta=theta, df=df,
               zero_variance_gain=boundary_gain, zero_variance_beta=at(0)$beta)
}

inputs <- read.delim("measurements/model_moments.tsv", stringsAsFactors=FALSE)
computed <- do.call(rbind, lapply(seq_len(nrow(inputs)), function(i) fit(inputs[i,])))
computed$fdr <- ave(computed$p_raw, computed$contrast_key, FUN=function(p) p.adjust(p,"BH",n=11))
stopifnot(nrow(computed)==55L, all(table(computed$contrast_key)==11L))
key <- c("contrast_key","species")
stopifnot(!anyDuplicated(computed[key]))
# Only now read the manuscript table, for comparison, never for the fits.
reference <- read.delim("Data/S5/T08h.tsv", stringsAsFactors=FALSE, fileEncoding="UTF-8-BOM")
stopifnot(nrow(reference)==55L, !anyDuplicated(reference[key]))
joined <- merge(computed, reference, by=c(key,"n","n_case","n_control","n_cohorts"),
                suffixes=c("",".ref"))
stopifnot(nrow(joined)==55L)
fields <- c("beta_sd","se","p_raw","fdr")
error <- sapply(fields, function(k) max(abs(joined[[k]]-joined[[paste0(k,".ref")]])))
print(error)
if (any(computed$zero_variance_gain > 1e-6)) {
    message("Boundary check: lower deviance at zero cohort variance; see T08h_recomputed.tsv")
    print(subset(computed, zero_variance_gain > 1e-6,
                 select=c(contrast_key,species,theta,beta_sd,zero_variance_beta,zero_variance_gain)))
}
write.table(computed, file.path(Sys.getenv("CHM_SCRATCH"),"T08h_recomputed.tsv"),
            quote=FALSE, sep="\t",row.names=FALSE)
stopifnot(all(error < 1e-5), identical(joined$fdr < .05, joined$fdr.ref < .05))
message("PASS  55 adjusted effect estimates, SEs, raw P values and BH-adjusted P values")
