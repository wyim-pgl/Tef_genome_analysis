#!/usr/bin/env Rscript
# (c) Marker-based drought-severity index to align timepoints across species (todo A3/T4).
# No physiology (RWC) is available, so severity is proxied by the drought-control log2FC of
# canonical drought/ABA marker families chosen from the literature BEFORE looking at the
# DE results.  Only triplet genes are used, so both species contribute the same orthologs.
# LFC is unitless and comparable across species; z-scores would not be.
# Photosynthesis markers are reported separately because they are harvest-time sensitive.
args <- commandArgs(trailingOnly = TRUE); TRI <- args[1]; DEC <- args[2]; TDE <- args[3]; ANN <- args[4]; OUT <- args[5]
tri <- read.delim(TRI, stringsAsFactors = FALSE)
ann <- read.delim(ANN, header = FALSE, col.names = c("gene","id","desc"), quote = "", stringsAsFactors = FALSE)
fam <- list(
  dehydrin  = list(re = "IPR000167|Dehydrin", dir = "up"),
  LEA       = list(re = "Late embryogenesis abundant|LEA", dir = "up"),
  P5CS      = list(re = "Glutamate 5-kinase|gamma-glutamyl phosphate reductase|pyrroline-5-carboxylate synth", dir = "up"),
  NCED      = list(re = "Carotenoid oxygenase", dir = "up"),
  HSP20     = list(re = "Alpha crystallin/Hsp20|HSP20-like chaperone", dir = "up"),
  LHC       = list(re = "Chlorophyll A-B binding", dir = "down(harvest-sensitive)"),
  RBCS      = list(re = "IPR000894|Ribulose bisphosphate carboxylase small", dir = "down(harvest-sensitive)"))
ec <- read.csv(DEC, stringsAsFactors = FALSE)
td <- lapply(setNames(c("D","P37","P55"), c("D","P37","P55")),
             function(g) read.csv(file.path(TDE, paste0("DE_simple_", g, ".csv")), stringsAsFactors = FALSE))
LAB <- paste0("T", 0:3); rows <- list()
cat("median drought-control log2FC over triplet members of each marker family (teff: A and B pooled)\n")
for (f in names(fam)) {
  gA <- unique(ann$gene[grepl(fam[[f]]$re, ann$id) | grepl(fam[[f]]$re, ann$desc)])
  t3 <- tri[tri$teffA %in% gA | tri$teffB %in% gA, ]
  cat(sprintf("\n%s [%s]: %d triplets\n", f, fam[[f]]$dir, nrow(t3)))
  if (!nrow(t3)) next
  e <- ec[match(t3$ecurv, ec$gene), ]
  v <- sapply(LAB, function(k) median(e[[paste0("lfc_", k)]], na.rm = TRUE))
  cat(sprintf("  %-9s %s\n", "curvula", paste(sprintf("%s %+6.2f", LAB, v), collapse = "  ")))
  rows[[length(rows)+1]] <- data.frame(family = f, line = "curvula", t(v))
  for (g in names(td)) {
    t <- td[[g]]; l <- rbind(t[match(t3$teffA, t$gene), ], t[match(t3$teffB, t$gene), ])
    v <- sapply(LAB, function(k) median(l[[paste0("lfc_", k)]], na.rm = TRUE))
    cat(sprintf("  %-9s %s\n", paste0("teff ", g), paste(sprintf("%s %+6.2f", LAB, v), collapse = "  ")))
    rows[[length(rows)+1]] <- data.frame(family = f, line = paste0("teff_", g), t(v))
  }
}
r <- do.call(rbind, rows); write.csv(r, file.path(OUT, "stress_marker_lfc.csv"), row.names = FALSE)

# composite severity = mean over 'up' families of the per-family median LFC
up <- r[r$family %in% names(fam)[sapply(fam, `[[`, "dir") == "up"], ]
comp <- aggregate(cbind(T0, T1, T2, T3) ~ line, data = up, FUN = mean)
cat("\n=== composite severity (mean of up-marker family medians) ===\n")
print(format(comp, digits = 2), row.names = FALSE)
cat("\nalignment: where does each curvula timepoint fall on each teff genotype's T1-T3 scale?\n")
cv <- unlist(comp[comp$line == "curvula", c("T1","T2","T3")])
for (g in c("teff_D","teff_P37","teff_P55")) {
  tv <- unlist(comp[comp$line == g, c("T1","T2","T3")])
  cat(sprintf("  %-9s teff T1 %.2f / T2 %.2f / T3 %.2f | curvula T2 %.2f, T3 %.2f -> curvula T3 at %.0f%% of the way from teff T2 to T3\n",
              g, tv[1], tv[2], tv[3], cv[2], cv[3], 100 * (cv[3] - tv[2]) / (tv[3] - tv[2])))
}
