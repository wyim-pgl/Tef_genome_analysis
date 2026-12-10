#!/usr/bin/env Rscript
# Sensitivity analysis agreed 2026-09-23 (todo T10):
#   - T0 is never a null.
#   - T1 is the null for D and P55; NOT for P37 (its control group carries the
#     T0 light/circadian signature again at T1).
#   - No replicate is dropped (leave-one-out showed a whole control-group shift).
#   - Every DE / HEB count is reported twice: all genes, and with the 1,423 P37
#     T0&T1 signature genes removed.  The removal is applied to ALL genotypes so
#     that genotype comparisons stay on the same gene set.
# Inputs: de_simple/DE_simple_{g}.csv, heb_p3_did/P3_simple_{g}.csv,
#         de_simple/T10_P37_stable_genes.csv   (all from pronghorn)
args <- commandArgs(trailingOnly = TRUE)
IN  <- if (length(args)) args[1] else path.expand("~/scratch/data/Teff/sens_p37")
sig <- read.csv(file.path(IN, "T10_P37_stable_genes.csv"), stringsAsFactors = FALSE)$gene
stopifnot(length(sig) == 1423, !anyDuplicated(sig))
LAB <- paste0("T", 0:3); G <- c("D", "P37", "P55")

cat(sprintf("signature genes removed in the 'excl' columns: %d\n", length(sig)))
rows <- list()
for (g in G) {
  x <- read.csv(file.path(IN, paste0("DE_simple_", g, ".csv")), stringsAsFactors = FALSE)
  ex <- x$gene %in% sig
  for (k in LAB) {
    p <- x[[paste0("padj_", k)]]; l <- x[[paste0("lfc_", k)]]
    s <- !is.na(p) & p < 0.05 & abs(l) >= 1
    tested <- !is.na(p)
    rows[[length(rows) + 1]] <- data.frame(
      analysis = "DE", genotype = g, time = k,
      all_n = sum(s), all_up = sum(s & l > 0), all_down = sum(s & l < 0), all_tested = sum(tested),
      excl_n = sum(s & !ex), excl_up = sum(s & !ex & l > 0), excl_down = sum(s & !ex & l < 0),
      excl_tested = sum(tested & !ex), sig_genes_in_call = sum(s & ex))
  }
}
de <- do.call(rbind, rows)

rows <- list()
for (g in G) {
  x <- read.csv(file.path(IN, paste0("P3_simple_", g, ".csv")), stringsAsFactors = FALSE)
  ab <- do.call(rbind, strsplit(x$pair, "|", fixed = TRUE))
  ex <- ab[, 1] %in% sig | ab[, 2] %in% sig
  for (k in LAB) {
    p <- x[[paste0("padj_", k)]]; cf <- x[[paste0("coef_", k)]]
    s <- !is.na(p) & p < 0.05; tested <- !is.na(p)
    rows[[length(rows) + 1]] <- data.frame(
      analysis = "HEB_P3", genotype = g, time = k,
      all_n = sum(s), all_up = sum(s & cf > 0), all_down = sum(s & cf < 0), all_tested = sum(tested),
      excl_n = sum(s & !ex), excl_up = sum(s & !ex & cf > 0), excl_down = sum(s & !ex & cf < 0),
      excl_tested = sum(tested & !ex), sig_genes_in_call = sum(s & ex))
  }
}
heb <- do.call(rbind, rows)
out <- rbind(de, heb)
out$null_ok <- !(out$time == "T0" | (out$genotype == "P37" & out$time == "T1"))
write.csv(out, file.path(IN, "sensitivity_P37_signature.csv"), row.names = FALSE)

show <- function(d, lab, dirlab) {
  cat(sprintf("=== %s ===\n", lab))
  cat(sprintf("  %-4s %-3s %20s %20s %8s  %s\n", "gtyp", "t", "all genes", "excl 1,423", "change", "note"))
  for (i in seq_len(nrow(d))) {
    r <- d[i, ]
    note <- if (r$time == "T0") "confound (never a null)" else
            if (r$genotype == "P37" & r$time == "T1") "NOT a valid null for P37" else
            if (r$time == "T1") "null" else ""
    cat(sprintf("  %-4s %-3s %6d (%5d/%5d) %6d (%5d/%5d) %7.1f%%  %s\n", r$genotype, r$time,
                r$all_n, r$all_up, r$all_down, r$excl_n, r$excl_up, r$excl_down,
                100 * (r$excl_n - r$all_n) / max(r$all_n, 1), note))
  }
  cat(sprintf("  (up/down = %s)\n\n", dirlab))
}
show(de,  "total-expression DE, padj<0.05 & |LFC|>=1", "drought higher / control higher")
show(heb, "HEB P3 pairs, padj<0.05 (pair excluded if A or B is a signature gene)", "toward A / toward B")

# P37 null substitute: empirical null rate borrowed from D and P55 at T1
r1 <- de[de$time == "T1" & de$genotype %in% c("D", "P55"), ]
cat(sprintf("borrowed null (D/P55 T1, excl set): %s of tested genes\n",
            paste(sprintf("%s %.2f%%", r1$genotype, 100 * r1$excl_n / r1$excl_tested), collapse = ", ")))
p37 <- de[de$genotype == "P37", ]
cat(sprintf("P37 excl-set rates: T1 %.2f%% | T2 %.2f%% | T3 %.2f%%\n",
            100 * p37$excl_n[p37$time == "T1"] / p37$excl_tested[p37$time == "T1"],
            100 * p37$excl_n[p37$time == "T2"] / p37$excl_tested[p37$time == "T2"],
            100 * p37$excl_n[p37$time == "T3"] / p37$excl_tested[p37$time == "T3"]))
cat("\nwrote:", file.path(IN, "sensitivity_P37_signature.csv"), "\n")
