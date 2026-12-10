#!/usr/bin/env Rscript
# Three follow-ups (2026-09-23):
#  (1) marker alignment with sequence-defined P5CS / RBCS (clock/marker_map2.sh; >=50% id,
#      >=60% of the reference length) -- family-level, species-specific gene sets.
#  (2) P55 T1 early drought response?  If drought had started acting at T1 in P55, genes
#      that respond at T3 should already lean the same way at T1.  Signed T1 LFC in the
#      direction of each gene's T3 response, compared across genotypes.  Harvest check:
#      P55 T1 clock gap (+0.36) matches D (+0.35), so a harvest offset cannot explain a
#      P55-specific lean.  P37 T1 is descriptive only (control-group harvest shift).
#  (3) subgenome-divergent conserved responses: conserved T3 triplets (conserved_drought.R)
#      whose A/B ratio changes under drought at T3 (HEB P3 simple effect padj<0.05) in >=2
#      genotypes with the same direction; which homeolog tracks curvula?
args <- commandArgs(trailingOnly = TRUE)
TK <- args[1]; EK <- args[2]; DEC <- args[3]; TDE <- args[4]; CONS <- args[5]; HEB <- args[6]; OUT <- args[7]
G <- c("D", "P37", "P55"); LAB <- paste0("T", 0:3)
ec <- read.csv(DEC, stringsAsFactors = FALSE)
td <- lapply(setNames(G, G), function(g) read.csv(file.path(TDE, paste0("DE_simple_", g, ".csv")), stringsAsFactors = FALSE))

# ---- (1) ----
cat("=== (1) sequence-defined markers: median drought-control LFC ===\n")
tk <- read.delim(TK, header = FALSE, col.names = c("gene", "fam", "pid", "aln"))
ek <- read.delim(EK, header = FALSE, col.names = c("gene", "fam", "pid", "aln"))
m1 <- list()
for (f in c("P5CS", "RBCS")) {
  e <- ec[ec$gene %in% ek$gene[ek$fam == f], ]
  v <- sapply(LAB, function(k) median(e[[paste0("lfc_", k)]], na.rm = TRUE))
  cat(sprintf("%s  curvula (n=%d)  %s\n", f, nrow(e), paste(sprintf("%s %+6.2f", LAB, v), collapse = "  ")))
  m1[[length(m1) + 1]] <- data.frame(family = f, line = "curvula", n = nrow(e), t(v))
  for (g in G) {
    t <- td[[g]][td[[g]]$gene %in% tk$gene[tk$fam == f], ]
    v <- sapply(LAB, function(k) median(t[[paste0("lfc_", k)]], na.rm = TRUE))
    cat(sprintf("%s  teff %-4s (n=%d)  %s\n", f, g, nrow(t), paste(sprintf("%s %+6.2f", LAB, v), collapse = "  ")))
    m1[[length(m1) + 1]] <- data.frame(family = f, line = paste0("teff_", g), n = nrow(t), t(v))
  }
}
write.csv(do.call(rbind, m1), file.path(OUT, "marker_P5CS_RBCS_lfc.csv"), row.names = FALSE)

# ---- (2) ----
cat("\n=== (2) early response: T1 LFC signed by each gene's own T3 direction ===\n")
cat("    set = genes DE at T3 in that genotype (padj<0.05 & |LFC|>=1); lean = sign(T3)*LFC_T1\n")
r2 <- list()
for (g in G) {
  x <- td[[g]]; s <- which(x$padj_T3 < 0.05 & abs(x$lfc_T3) >= 1 & is.finite(x$lfc_T1))
  lean <- sign(x$lfc_T3[s]) * x$lfc_T1[s]
  # null: same number of random non-T3-DE genes, sign taken from their own (non-significant) T3 LFC
  ns <- which(!(x$padj_T3 < 0.05) & is.finite(x$lfc_T1) & is.finite(x$lfc_T3))
  nlean <- sign(x$lfc_T3[ns]) * x$lfc_T1[ns]
  w <- wilcox.test(lean, nlean, alternative = "greater")
  for (d in c("up", "down")) {
    k <- if (d == "up") x$lfc_T3[s] > 0 else x$lfc_T3[s] < 0
    cat(sprintf("  %-4s T3-%-4s n=%5d | median lean %+.3f | frac leaning with T3 %.1f%%\n",
                g, d, sum(k), median(lean[k]), 100 * mean(lean[k] > 0)))
  }
  cat(sprintf("  %-4s all T3-DE: median lean %+.3f (%.1f%% >0) vs non-DE background %+.3f (%.1f%%) | Wilcoxon p %.1e%s\n",
              g, median(lean), 100 * mean(lean > 0), median(nlean), 100 * mean(nlean > 0), w$p.value,
              if (g == "P37") "  [P37 T1 descriptive]" else ""))
  r2[[g]] <- data.frame(genotype = g, n = length(s), median_lean = median(lean), frac_pos = mean(lean > 0),
                        bg_median = median(nlean), bg_frac_pos = mean(nlean > 0), p = w$p.value)
}
cons <- read.csv(CONS, stringsAsFactors = FALSE); c3 <- cons[cons$conserved_T3 != "", ]
cat("  conserved T3 triplets (both species), lean at T1 per genotype (A and B pooled):\n")
for (g in G) {
  x <- td[[g]]; d <- ifelse(c3$conserved_T3 == "up", 1, -1)
  l <- c(d * x$lfc_T1[match(c3$teffA, x$gene)], d * x$lfc_T1[match(c3$teffB, x$gene)]); l <- l[is.finite(l)]
  cat(sprintf("    %-4s median lean %+.3f, %.1f%% leaning with T3\n", g, median(l), 100 * mean(l > 0)))
}
e1 <- sign(ifelse(c3$conserved_T3 == "up", 1, -1)) * ec$lfc_T1[match(c3$ecurv, ec$gene)]
cat(sprintf("    curvula median lean %+.3f, %.1f%% leaning with T3\n", median(e1, na.rm = TRUE), 100 * mean(e1 > 0, na.rm = TRUE)))
write.csv(do.call(rbind, r2), file.path(OUT, "early_response_T1.csv"), row.names = FALSE)

# ---- (3) ----
cat("\n=== (3) subgenome-divergent conserved responses (T3) ===\n")
key <- paste0(c3$teffA, "|", c3$teffB)
hb <- lapply(setNames(G, G), function(g) { h <- read.csv(file.path(HEB, paste0("P3_simple_", g, ".csv")), stringsAsFactors = FALSE)
  h[match(key, h$pair), ] })
sigdir <- sapply(hb, function(h) ifelse(!is.na(h$padj_T3) & h$padj_T3 < 0.05, sign(h$coef_T3), 0))
tested <- rowSums(sapply(hb, function(h) !is.na(h$padj_T3)))
nA <- rowSums(sigdir > 0); nB <- rowSums(sigdir < 0)
div <- (nA >= 2 & nB == 0) | (nB >= 2 & nA == 0)
dir <- ifelse(nA >= 2, "toward_A", ifelse(nB >= 2, "toward_B", ""))
cat(sprintf("  conserved T3 triplets: %d | with HEB test in >=2 genotypes: %d | ratio shift in >=2 genotypes, same direction: %d (toward A %d / toward B %d)\n",
            nrow(c3), sum(tested >= 2), sum(div), sum(dir[div] == "toward_A"), sum(dir[div] == "toward_B")))
# which homeolog tracks curvula: mean over genotypes of |lfcA - lfcE| vs |lfcB - lfcE|
le <- ec$lfc_T3[match(c3$ecurv, ec$gene)]
dA <- rowMeans(sapply(td, function(x) abs(x$lfc_T3[match(c3$teffA, x$gene)] - le)), na.rm = TRUE)
dB <- rowMeans(sapply(td, function(x) abs(x$lfc_T3[match(c3$teffB, x$gene)] - le)), na.rm = TRUE)
trk <- ifelse(dA < dB, "A", "B")
b <- binom.test(sum(trk[div] == "A"), sum(div))
cat(sprintf("  among divergent: homeolog closer to curvula A %d / B %d (binomial p %.2f)\n",
            sum(trk[div] == "A"), sum(div & trk == "B"), b$p.value))
cat(sprintf("  among divergent: response direction up %d / down %d\n",
            sum(c3$conserved_T3[div] == "up"), sum(c3$conserved_T3[div] == "down")))
out <- data.frame(c3[div, c("ecurv", "teffA", "teffB", "conserved_T3", "harvest_flag")], HEB_shift = dir[div],
                  closer_to_curvula = trk[div], lfc_E_T3 = le[div],
                  sapply(td, function(x) x$lfc_T3[match(c3$teffA[div], x$gene)]),
                  sapply(td, function(x) x$lfc_T3[match(c3$teffB[div], x$gene)]))
names(out)[(ncol(out) - 5):ncol(out)] <- c(paste0("lfcA_T3_", G), paste0("lfcB_T3_", G))
write.csv(out, file.path(OUT, "subgenome_divergent_conserved_T3.csv"), row.names = FALSE)
cat(sprintf("  harvest-flagged among divergent: %d\n", sum(out$harvest_flag)))
cat("\nwrote:", OUT, "\n")
