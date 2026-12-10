#!/usr/bin/env Rscript
# T2 harvest-time (diel) sensitivity.  Harvester unreachable -> no harvest records.
# The clock panel (clock_phase.R) shows a large dawn-minus-dusk index gap between
# condition groups at T0 (pre-drought) and a much smaller one at T2.
#
# Harvest-sensitive gene set = genes DE at T0 (padj<0.05 & |LFC|>=1).  T0 has no drought,
# and T0 samples are disjoint from T2/T3 samples, so using this set to audit T2/T3 is not
# circular.  Applied as the union over genotypes to every genotype (same gene set).
#
# Predicted residual harvest artifact at time K, per gene (linear small-shift approx.):
#     artifact_K ~ beta_K * LFC_T0,   beta_K = dIdx_K / dIdx_T0
# where dIdx = mean clock index (drought) - mean clock index (control).  beta comes only
# from the 20 clock genes, so it is independent of the genes it is applied to.
# Test: regress LFC_K on LFC_T0 within the harvest-sensitive set; the empirical slope
# should be near beta_K if the residual is harvest-driven.  T3 is reported but its
# clock index is confounded with severe drought (drought itself shifts the clock).
args <- commandArgs(trailingOnly = TRUE); CNT <- args[1]; DE <- args[2]; OUT <- args[3]
G <- c("D", "P37", "P55"); LAB <- paste0("T", 0:3)

# ---- clock index gap per genotype x time (same panel/definition as clock_phase.R) ----
dawn <- c("Teff1H8A_17610","Teff1H8B_16760")
dusk <- c("Teff1H1A_13410","Teff1H1B_13370","Teff1H3A_11740","Teff1H3B_11400",
          "Teff1H3A_19880","Teff1H3B_19970","Teff1H3A_44970","Teff1H3B_44330",
          "Teff1H6A_18520","Teff1H6B_16300")
cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE))
lc  <- log2(t(t(cts) / colSums(cts)) * 1e6 + 1)
didx <- matrix(NA, 3, 4, dimnames = list(G, LAB))
for (g in G) {
  s <- grep(paste0("^", g, "C?_"), colnames(lc), value = TRUE)
  m <- lc[c(dawn, dusk), s]; m <- m[apply(m, 1, sd) > 0, , drop = FALSE]
  z <- t(scale(t(m)))
  idx <- colMeans(z[intersect(dawn, rownames(z)), , drop = FALSE]) -
         colMeans(z[intersect(dusk, rownames(z)), , drop = FALSE])
  for (k in 0:3)
    didx[g, k + 1] <- mean(idx[grep(paste0("^", g, "_", k, "_"), s)]) -
                      mean(idx[grep(paste0("^", g, "C_", k, "_"), s)])
}
beta <- didx / didx[, "T0"]
cat("clock-index gap (drought - control) and beta = gap_K / gap_T0\n")
for (g in G) cat(sprintf("  %-4s gap %s | beta %s\n", g,
  paste(sprintf("%s %+.2f", LAB, didx[g, ]), collapse = " "),
  paste(sprintf("%s %+.2f", LAB[-1], beta[g, -1]), collapse = " ")))

# ---- harvest-sensitive set: union of T0 DE over genotypes ----
de <- lapply(setNames(G, G), function(g)
  read.csv(file.path(DE, paste0("DE_simple_", g, ".csv")), stringsAsFactors = FALSE))
t0set <- unique(unlist(lapply(de, function(x)
  x$gene[which(x$padj_T0 < 0.05 & abs(x$lfc_T0) >= 1)])))
cat(sprintf("\nharvest-sensitive set (union of T0 DE, padj<0.05 & |LFC|>=1): %d genes\n", length(t0set)))

rows <- list()
cat("\n=== empirical slope of LFC_K on LFC_T0 (own-genotype T0-DE genes) vs clock-predicted beta ===\n")
for (g in G) {
  x <- de[[g]]; own <- which(x$padj_T0 < 0.05 & abs(x$lfc_T0) >= 1)
  for (k in c("T1", "T2", "T3")) {
    y <- x[[paste0("lfc_", k)]][own]; x0 <- x$lfc_T0[own]; ok <- is.finite(y) & is.finite(x0)
    f <- lm(y[ok] ~ x0[ok]); ci <- confint(f)[2, ]
    cat(sprintf("  %-4s %s  slope %+.3f [%+.3f, %+.3f]  | clock beta %+.3f %s\n", g, k,
                coef(f)[2], ci[1], ci[2], beta[g, k],
                if (k == "T3") "(T3 clock index confounded with drought)" else ""))
  }
}

cat("\n=== T2/T3 DE (padj<0.05 & |LFC|>=1): all | excl harvest-sensitive set | rough artifact-adjusted ===\n")
cat("    rough adjusted = padj<0.05 & |LFC_K - beta_K*LFC_T0| >= 1  (indicator only: padj not recomputed)\n")
for (g in G) {
  x <- de[[g]]; ex <- x$gene %in% t0set
  for (k in c("T1", "T2", "T3")) {
    p <- x[[paste0("padj_", k)]]; l <- x[[paste0("lfc_", k)]]
    s <- !is.na(p) & p < 0.05 & abs(l) >= 1
    adj <- l - beta[g, k] * x$lfc_T0
    sa <- !is.na(p) & p < 0.05 & abs(adj) >= 1 & is.finite(adj)
    note <- if (k == "T3") "  (beta unreliable at T3)" else if (g == "P37" & k == "T1") "  (P37 T1)" else ""
    cat(sprintf("  %-4s %s  all %6d (up %5d/down %5d) | excl %6d (%+.1f%%) | adj %6d (%+.1f%%)%s\n",
                g, k, sum(s), sum(s & l > 0), sum(s & l < 0), sum(s & !ex),
                100 * (sum(s & !ex) - sum(s)) / max(sum(s), 1), sum(sa),
                100 * (sum(sa) - sum(s)) / max(sum(s), 1), note))
    rows[[length(rows) + 1]] <- data.frame(genotype = g, time = k, beta = beta[g, k],
      all = sum(s), excl_harvest_set = sum(s & !ex), rough_adjusted = sum(sa),
      harvest_set_in_calls = sum(s & ex))
  }
}
write.csv(do.call(rbind, rows), file.path(OUT, "sens_T2_diel.csv"), row.names = FALSE)
writeLines(t0set, file.path(OUT, "harvest_sensitive_T0DE_union.txt"))
cat("\nwrote:", OUT, "\n")
