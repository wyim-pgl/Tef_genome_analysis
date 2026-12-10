#!/usr/bin/env Rscript
# Teff hap1-only re-quantification: drought DE + A/B homoeolog expression bias,
# and the interaction between them (the go/no-go for novelty claim N3).
suppressPackageStartupMessages({library(DESeq2); library(matrixStats)})

Q   <- path.expand("~/scratch/data/Teff/hap1_quant")
AB  <- path.expand("~/scratch/data/Teff/jcvi_AB/AB_homoeolog_pairs.tsv")
OUT <- path.expand("~/scratch/data/Teff/heb"); dir.create(OUT, showWarnings = FALSE)

cts <- read.delim(file.path(Q, "teff_hap1_counts_s0.tsv"), row.names = 1, check.names = FALSE)
cts <- as.matrix(cts); mode(cts) <- "integer"
cat("counts:", nrow(cts), "genes x", ncol(cts), "samples\n")

## ---- sample table --------------------------------------------------------
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(
  genotype  = factor(sapply(m, `[`, 2), levels = c("D", "P37", "P55")),
  condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"),
                     levels = c("control", "drought")),
  time      = factor(sapply(m, `[`, 4), levels = as.character(0:3)),
  rep       = factor(sapply(m, `[`, 5)),
  row.names = colnames(cts))
cat("\ndesign:\n"); print(table(coldata$genotype, coldata$condition, coldata$time))

keep <- rowSums(cts >= 10) >= 3
cat("\ngenes passing filter (>=10 counts in >=3 samples):", sum(keep), "/", nrow(cts), "\n")
cts <- cts[keep, ]

## ---- size factors on the full matrix -------------------------------------
dds0 <- DESeqDataSetFromMatrix(cts, coldata, ~ genotype + condition + time)
dds0 <- estimateSizeFactors(dds0)
norm <- counts(dds0, normalized = TRUE)

## ---- Part 1: drought-responsive genes, per genotype -----------------------
de <- list()
for (g in levels(coldata$genotype)) {
  s <- coldata$genotype == g
  d <- DESeqDataSetFromMatrix(cts[, s], droplevels(coldata[s, ]), ~ condition + time + condition:time)
  d <- DESeq(d, test = "LRT", reduced = ~ condition + time, quiet = TRUE)
  r <- results(d)
  de[[g]] <- r
  cat(sprintf("\n%-4s condition:time LRT  padj<0.05: %d / %d tested\n",
              g, sum(r$padj < 0.05, na.rm = TRUE), sum(!is.na(r$padj))))
  write.csv(as.data.frame(r), file.path(OUT, paste0("DE_LRT_", g, ".csv")))
}

## ---- Part 2: A/B homoeolog expression bias -------------------------------
pairs <- read.delim(AB, header = FALSE, col.names = c("A", "B"), stringsAsFactors = FALSE)
pairs <- pairs[pairs$A %in% rownames(norm) & pairs$B %in% rownames(norm), ]
cat("\nA/B pairs with both members expressed:", nrow(pairs), "/", 23732, "\n")

Aq <- norm[pairs$A, , drop = FALSE]; Bq <- norm[pairs$B, , drop = FALSE]
tot <- Aq + Bq
frac <- Aq / tot                      # A fraction per pair per sample
frac[tot < 10] <- NA                  # too shallow to call

grp <- interaction(coldata$genotype, coldata$condition, coldata$time, drop = TRUE)
gm  <- sapply(levels(grp), function(k) rowMeans(frac[, grp == k, drop = FALSE], na.rm = TRUE))

usable <- rowSums(!is.na(frac)) >= 36
cat("pairs callable in >=36 samples:", sum(usable), "\n")

# HEB across the whole experiment: is mean A fraction different from 0.5?
mf <- rowMeans(frac, na.rm = TRUE)
pv <- apply(frac[usable, , drop = FALSE], 1, function(x) {
  x <- x[!is.na(x)]; if (length(x) < 10) return(NA_real_)
  tryCatch(t.test(x, mu = 0.5)$p.value, error = function(e) NA_real_)
})
padj <- p.adjust(pv, "BH")
biased <- !is.na(padj) & padj < 0.05 & abs(mf[usable] - 0.5) >= 0.1
cat(sprintf("HEB pairs (padj<0.05 & |A_frac-0.5|>=0.1): %d / %d (%.1f%%)\n",
            sum(biased), sum(usable), 100 * sum(biased) / sum(usable)))
towardB <- sum(mf[usable][biased] < 0.5); towardA <- sum(mf[usable][biased] > 0.5)
cat(sprintf("  toward A: %d (%.1f%%)   toward B: %d (%.1f%%)   [VanBuren 2020: ~56%% toward B]\n",
            towardA, 100*towardA/(towardA+towardB), towardB, 100*towardB/(towardA+towardB)))

## ---- Part 3: does drought SHIFT the bias?  (N3 go/no-go) -----------------
cat("\n=== N3 checkpoint: drought-dependent shift in homoeolog bias ===\n")
res3 <- list()
for (g in levels(coldata$genotype)) {
  dfr <- numeric(0)
  for (tp in levels(coldata$time)) {
    ic <- coldata$genotype == g & coldata$condition == "control" & coldata$time == tp
    id <- coldata$genotype == g & coldata$condition == "drought" & coldata$time == tp
    delta <- rowMeans(frac[, id, drop = FALSE], na.rm = TRUE) -
             rowMeans(frac[, ic, drop = FALSE], na.rm = TRUE)
    p <- sapply(seq_len(nrow(frac)), function(i) {
      a <- frac[i, id]; b <- frac[i, ic]; a <- a[!is.na(a)]; b <- b[!is.na(b)]
      if (length(a) < 2 || length(b) < 2) return(NA_real_)
      tryCatch(t.test(a, b)$p.value, error = function(e) NA_real_)
    })
    q <- p.adjust(p, "BH")
    sig <- !is.na(q) & q < 0.05 & abs(delta) >= 0.1
    cat(sprintf("  %-4s T%s  shifted pairs: %5d   (median |delta A_frac| = %.4f)\n",
                g, tp, sum(sig), median(abs(delta), na.rm = TRUE)))
    res3[[paste(g, tp)]] <- data.frame(pair = paste0(pairs$A, "|", pairs$B),
                                       delta = delta, padj = q)
    dfr <- c(dfr, sum(sig))
  }
  # is the shift enriched among drought-responsive genes?
  r <- de[[g]]
  deA <- rownames(r)[which(r$padj < 0.05)]
  isDE <- pairs$A %in% deA | pairs$B %in% deA
  d3 <- res3[[paste(g, "3")]]$delta
  w <- tryCatch(wilcox.test(abs(d3[isDE]), abs(d3[!isDE]))$p.value, error = function(e) NA)
  cat(sprintf("  %-4s T3: median |delta| DE-pairs %.4f vs non-DE %.4f   Wilcoxon p = %.3g\n",
              g, median(abs(d3[isDE]), na.rm = TRUE), median(abs(d3[!isDE]), na.rm = TRUE), w))
}

saveRDS(list(frac = frac, pairs = pairs, coldata = coldata, groupmean = gm),
        file.path(OUT, "heb_objects.rds"))
write.csv(data.frame(pair = paste0(pairs$A, "|", pairs$B), mean_A_frac = mf),
          file.path(OUT, "HEB_mean_A_fraction.csv"), row.names = FALSE)
cat("\nwrote:", OUT, "\n")
