# Consistency checks requiring only the aggregate source tables and base R.
# These are not tests of sample identity or independent model fits.
read_table <- function(book, id) {
  path <- file.path("Data", paste0("S", book), paste0("T", id, ".tsv"))
  read.delim(path, quote = "", fileEncoding = "UTF-8-BOM", check.names = FALSE,
             stringsAsFactors = FALSE, na.strings = c("", "NA"))
}

same <- function(label, observed, expected, tolerance = 1e-10) {
  if (!isTRUE(all.equal(as.vector(observed), as.vector(expected),
                        tolerance = tolerance, check.attributes = FALSE))) {
    stop(label, ": inconsistent source values; check the analysis family.", call. = FALSE)
  }
  message("PASS  ", label)
}

# 1. Count assay records once. Do not sum over downstream figure memberships.
inventory <- read_table(1, "01")
cells <- read_table(1, "02")
overall <- subset(inventory, role == "All used" & stage == "All" & modality == "All")
same("F1: assay records", sum(cells$n), overall$records)
same("F1: unique countries", length(unique(cells$country)), overall$countries)

# 2. Three contrasts per site, metric and (where relevant) stage.
for (id in c("18a", "18b")) {
  pairs <- read_table(2, id)
  strata <- interaction(pairs$site, pairs$metric, ifelse(is.na(pairs$stage), "All", pairs$stage))
  adjusted <- ave(pairs$p, strata, FUN = function(x) p.adjust(x, "BH"))
  same(paste("F2: pairwise BH", id), adjusted, pairs$p_fdr)
}

# 3. Retain the published package-specific adjustment families in the input.
methods <- read_table(3, "19a")
consensus <- read_table(3, "19b")
key <- function(x) paste(x$site, x$genus, x$contrast, sep = "|")
sets <- split(methods, key(methods))
supported <- vapply(sets, function(tab) {
  length(unique(tab$method)) == 4 && all(tab$significant %in% TRUE) &&
    length(unique(sign(tab$estimate))) == 1
}, logical(1))
same("F3: concordance across four methods", supported[key(consensus)], consensus$four_method_consensus)

# 4. Use the adult cohort model and not the broader descriptive denominator.
scores <- subset(read_table(5, "08"), scope == "Adult core" & stage == "Overall" & comparison == "IBD")
same("F4: case and control denominators", scores$N, scores$case_n + scores$Control)
screen <- read_table(5, "08h")
same("F4: species by contrast", nrow(screen), length(unique(screen$contrast_key)) * length(unique(screen$species)))

# 5. Multiple testing is performed before the restriction to oral reference species.
species <- subset(read_table(6, "22"), scope == "Adult core" & stage == "Overall")
same("F5: species correction family", p.adjust(species$pvalue, "BH"), species$qvalue)

# 6. Abundance and share have different eligible sets.
paths <- read_table(7, "31c")
same("F6: abundance and share correction families",
     ave(paths$pvalue, paths$metric, FUN = function(x) p.adjust(x, "BH")), paths$qvalue)
same("F6: pathway denominators", paths$N, paths$Control + paths$case_n)

# 7. Contrasts use the same records within each external stage.
external <- read_table(8, "32d")
for (s in split(external, external$stage)) {
  same(paste("F7:", s$stage[1], "distinct models"), length(unique(s$model)), 4)
  same(paste("F7:", s$stage[1], "matched denominators"),
       nrow(unique(s[c("N", "IBD", "controls")])), 1)
}
same("F7: stage totals", external$N, external$IBD + external$controls)

