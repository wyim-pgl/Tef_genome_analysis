#!/usr/bin/env Rscript
# T8: is D's T3 DE count (20,414 at padj<0.05 & |LFC|>=1, 42.9% of tested genes)
# a credible size?  Same inputs, filter and model as de_simple.R.  Checks:
#   (1) formal |LFC|>1 test (lfcThreshold=1) instead of the post-hoc filter
#   (2) composition: does a few-gene read takeover at T3 drought distort size
#       factors?  (top-100 share, global LFC centre, TMM-based refit)
#   (3) replicate agreement per T3 cell -- is D just better powered?
#   (4) magnitude: D vs P37/P55 LFC slope on the union of T3 calls
#   (5) D-only calls: do they lean the same way in P37/P55?
# Also (T5 side check) per-chromosome HEB direction, to compare with
# VanBuren 2020 (8 chromosome pairs toward B, chr 1 and 8 toward A).
suppressPackageStartupMessages({library(DESeq2); library(edgeR)})
args <- commandArgs(TRUE); IN <- args[1]; OUT <- args[2]
dir.create(OUT, showWarnings = FALSE)

cts <- as.matrix(read.delim(file.path(IN, "teff_hap1_counts_s0.tsv"), row.names=1, check.names=FALSE))
mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(
  genotype=factor(sapply(m,`[`,2), levels=c("D","P37","P55")),
  condition=factor(ifelse(sapply(m,`[`,3)=="C","control","drought"), levels=c("control","drought")),
  time=factor(sapply(m,`[`,4), levels=as.character(0:3)),
  row.names=colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]
cat("genes after filter:", nrow(cts), "\n")

nde <- function(r) { k <- which(r$padj < 0.05 & abs(r$log2FoldChange) >= 1); length(k) }
res <- list(); L3 <- list(); P3 <- list()
for (g in levels(coldata$genotype)) {
  s <- coldata$genotype == g; cd <- droplevels(coldata[s, ])
  d <- DESeq(DESeqDataSetFromMatrix(cts[, s], cd, ~ time + time:condition), quiet = TRUE)
  nm <- "time3.conditiondrought"
  r  <- results(d, name = nm)
  rt <- results(d, name = nm, lfcThreshold = 1, altHypothesis = "greaterAbs")
  tested <- sum(!is.na(r$padj))
  L3[[g]] <- setNames(r$log2FoldChange, rownames(r)); P3[[g]] <- setNames(r$padj, rownames(r))

  # (2) composition
  nc <- counts(d, normalized = TRUE); raw <- counts(d)
  t3 <- cd$time == "3"
  top <- function(j) { x <- raw[, j]; sum(sort(x, decreasing = TRUE)[1:100]) / sum(x) }
  share <- sapply(which(t3), top)
  sf <- sizeFactors(d)[t3]
  ctr <- median(r$log2FoldChange[!is.na(r$padj)])
  dens <- density(r$log2FoldChange[!is.na(r$padj)], from = -3, to = 3)
  mode_lfc <- dens$x[which.max(dens$y)]
  # TMM refit: DESeq2 with size factors from edgeR TMM effective library sizes
  y <- calcNormFactors(DGEList(cts[, s]), method = "TMM")
  eff <- y$samples$lib.size * y$samples$norm.factors
  d2 <- DESeqDataSetFromMatrix(cts[, s], cd, ~ time + time:condition)
  sizeFactors(d2) <- eff / exp(mean(log(eff)))
  d2 <- DESeq(d2, quiet = TRUE)
  r2 <- results(d2, name = nm)

  # (3) replicate agreement in each T3 cell (log2 normalised, expressed genes)
  lg <- log2(nc + 1); ex <- rowMeans(nc) >= 10
  repcor <- sapply(c("control", "drought"), function(cn) {
    j <- which(t3 & cd$condition == cn); cc <- cor(lg[ex, j]); mean(cc[upper.tri(cc)]) })
  disp_med <- median(dispersions(d)[ex], na.rm = TRUE)

  res[[g]] <- data.frame(genotype = g, tested = tested,
    n_filter = nde(r), pct_filter = round(100 * nde(r) / tested, 1),
    n_lfcThr1 = sum(rt$padj < 0.05, na.rm = TRUE),
    pct_lfcThr1 = round(100 * sum(rt$padj < 0.05, na.rm = TRUE) / tested, 1),
    n_padj_only = sum(r$padj < 0.05, na.rm = TRUE),
    n_TMM = nde(r2),
    lfc_centre = round(ctr, 3), lfc_mode = round(mode_lfc, 3),
    top100_share_C = round(mean(share[cd$condition[t3] == "control"]), 3),
    top100_share_D = round(mean(share[cd$condition[t3] == "drought"]), 3),
    sf_C = round(mean(sf[cd$condition[t3] == "control"]), 2),
    sf_D = round(mean(sf[cd$condition[t3] == "drought"]), 2),
    repcor_C = round(repcor["control"], 3), repcor_D = round(repcor["drought"], 3),
    disp_median = signif(disp_med, 3))
}
tab <- do.call(rbind, res); rownames(tab) <- NULL
cat("\n=== T3 DE scale diagnostics ===\n"); print(t(tab))
write.csv(tab, file.path(OUT, "t8_diagnostics.csv"), row.names = FALSE)

# (4) magnitude: slope of other genotype's LFC on D's, union of T3 calls
common <- Reduce(intersect, lapply(L3, names))
sig <- function(g) names(which(P3[[g]][common] < 0.05 & abs(L3[[g]][common]) >= 1))
U <- unique(unlist(lapply(names(L3), sig)))
U <- U[complete.cases(sapply(L3, function(v) v[U]))]
cat(sprintf("\n=== magnitude on union of T3 calls (%d genes) ===\n", length(U)))
for (g in c("P37", "P55")) {
  x <- L3$D[U]; yv <- L3[[g]][U]
  # major-axis (orthogonal) slope: symmetric in x/y, not attenuated like OLS
  v <- var(cbind(x, yv)); ev <- eigen(v)$vectors[, 1]
  cat(sprintf("  %s vs D: spearman %.3f | median |LFC| D %.2f vs %s %.2f | major-axis slope %s/D %.2f\n",
              g, cor(x, yv, method = "spearman"), median(abs(x)), g, median(abs(yv)), g, ev[2] / ev[1]))
}

# (5) D-only calls
dsig <- sig("D"); only <- setdiff(dsig, union(sig("P37"), sig("P55")))
cat(sprintf("\n=== D-only T3 calls: %d of %d ===\n", length(only), length(dsig)))
for (g in c("P37", "P55")) {
  same <- mean(sign(L3[[g]][only]) == sign(L3$D[only]), na.rm = TRUE)
  nom  <- mean(P3[[g]][only] < 0.05 & sign(L3[[g]][only]) == sign(L3$D[only]), na.rm = TRUE)
  cat(sprintf("  in %s: same direction %.1f%% | padj<0.05 same direction %.1f%% | median |LFC| %.2f (D %.2f)\n",
              g, 100 * same, 100 * nom, median(abs(L3[[g]][only]), na.rm = TRUE), median(abs(L3$D[only]))))
}

# (T5) per-chromosome HEB direction, cleanly quantified pairs
h <- read.csv(file.path(IN, "P2_HEB_bias_corrected.csv"))
h <- h[h$clean, ]
h$chr <- sub("^Teff1H([0-9]+)A_.*", "\\1", h$pair)
cat("\n=== per-chromosome HEB (clean pairs, vs simulation null) ===\n")
pc <- do.call(rbind, lapply(split(h, factor(h$chr, levels = as.character(1:10))), function(x) {
  b <- x$p_vs_sim < 0.05 & abs(x$A_frac_vs_sim - x$sim_frac) >= 0.10
  data.frame(chr = x$chr[1], pairs = nrow(x), biased = sum(b),
             towardA_pct = round(100 * mean(x$A_frac_vs_sim[b] > x$sim_frac[b]), 1),
             median_Afrac = round(median(x$A_frac_vs_sim), 3))
}))
print(pc, row.names = FALSE)
write.csv(pc, file.path(OUT, "t5_heb_per_chromosome.csv"), row.names = FALSE)
cat("[VanBuren 2020: 8 chromosome pairs toward B; chr 1 and 8 toward A (n.s.)]\n")
