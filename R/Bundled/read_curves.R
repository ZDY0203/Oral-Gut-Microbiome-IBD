# Plotting coordinates only. No subject identifiers or prediction thresholds.
read_curves <- function(type) {
  paths <- fread(file.path("summary", paste0(type, "_curves.tsv")))
  stopifnot(identical(names(paths), c("curve","specificity","sensitivity")),
            all(is.finite(paths$specificity)), all(is.finite(paths$sensitivity)),
            all(paths$specificity >= 0 & paths$specificity <= 1),
            all(paths$sensitivity >= 0 & paths$sensitivity <= 1))
  lapply(split(paths, paths$curve), function(d) {
    list(specificities = d$specificity, sensitivities = d$sensitivity)
  })
}

# Verify empirical curves, not the averaged macro grid (its legend reports mean fold AUC).
check_area <- function(curve, expected) {
  x <- 1 - curve$specificities
  y <- curve$sensitivities
  stopifnot(length(x) >= 2L, length(x) == length(y), length(expected) == 1L)
  area <- abs(sum(diff(x) * (head(y,-1L) + tail(y,-1L)) / 2))
  stopifnot(abs(area - expected) < 1e-10)
}
