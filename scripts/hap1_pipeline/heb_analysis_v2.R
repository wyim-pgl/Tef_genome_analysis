#!/usr/bin/env Rscript
# ============================================================================
# Teff hap1-only: drought DE + A/B homoeolog bias  -- v2
#
# Rewritten after the Codex review of v1 and the batch-structure probe.
# What changed and why:
#
#  P1. v1 used an omnibus LRT (~condition+time+condition:time vs ~condition+time)
#      and called 63.5% of genes significant in D.  The FASTQ headers show
#      flowcell is nearly aliased with timepoint (T0->HCHN5DSXY:1,
#      T1->HCHTTDSXY:3, T2->HC5K3DSXY:3, T3->HHGW7DSXY:4), and a condition-
#      aligned perturbation already exists at T0 where no drought effect can.
#      condition and genotype ARE balanced within flowcell, so within-timepoint
#      drought-vs-control is protected; the omnibus interaction is not.
#      v2 therefore uses difference-in-differences: with T0 as the reference
#      level of `time`, the coefficient conditiondrought.timeK is exactly
#      (drought-control)@TK - (drought-control)@T0, so the T0 offset is
#      subtracted by construction.  The T0-only condition test is reported
#      as an explicit QC number, not hidden.
#
#  P2. v1 tested A_fraction against 0.5 with a one-sample t-test pooled over all
#      72 samples: pseudoreplication (72 treated as iid when there are 24 cells)
#      and a Gaussian test on a bounded, depth-dependent ratio.  v2 fits a
#      quasibinomial GLM on the raw A/B counts, so overdispersion absorbs the
#      non-independence and read depth weights each observation.
#
#  P3. v1 compared |delta A_frac| between pairs containing a DE gene and pairs
#      not -- circular, because the DE list and the delta come from the same
#      counts and overlapping samples (p = 3.9e-76 was algebra, not biology).
#      v2 drops that comparison entirely and instead fits, per pair,
#      cbind(A,B) ~ condition*time and tests the interaction directly.
#
#  Pairs are the strict 1:1 set (22,486).  v1 used 23,732 rows, of which 1,246
#  involved a gene appearing more than once -- that broke the independence
#  assumption behind every per-pair test.
# ============================================================================
suppressPackageStartupMessages({library(DESeq2)})

Q   <- path.expand("~/scratch/data/Teff/hap1_quant")
AB  <- path.expand("~/scratch/data/Teff/jcvi_AB/AB_homoeolog_pairs.tsv")
OUT <- path.expand("~/scratch/data/Teff/heb_v2"); dir.create(OUT, showWarnings = FALSE)
MIN_TOT <- 20L   # raw A+B counts required for a pair to be callable in a sample
MIN_N   <- 48L   # samples a pair must be callable in (of 72)

cts <- as.matrix(read.delim(file.path(Q, "teff_hap1_counts_s0.tsv"),
                            row.names = 1, check.names = FALSE))
mode(cts) <- "integer"

m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(
  genotype  = factor(sapply(m, `[`, 2), levels = c("D", "P37", "P55")),
  condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"),
                     levels = c("control", "drought")),
  time      = factor(sapply(m, `[`, 4), levels = as.character(0:3)),  # T0 = reference
  rep       = factor(sapply(m, `[`, 5)),
  row.names = colnames(cts))
cat("counts:", nrow(cts), "x", ncol(cts), "\n")

keep <- rowSums(cts >= 10) >= 3
cts  <- cts[keep, ]
cat("genes after filter:", nrow(cts), "\n")

## ===========================================================================
## QC0 -- how big is the T0 artifact?  Drought has not been applied at T0, so
## every gene called here is a lower bound on the condition-aligned confounder.
## ===========================================================================
cat("\n=== QC0: condition effect at T0 (should be ~0 biologically) ===\n")
t0summary <- data.frame()
for (g in levels(coldata$genotype)) {
  s <- coldata$genotype == g & coldata$time == "0"
  d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(coldata[s, ]), ~ condition), quiet = TRUE)
  r <- results(d, contrast = c("condition", "drought", "control"))
  n <- sum(r$padj < 0.05, na.rm = TRUE); tot <- sum(!is.na(r$padj))
  cat(sprintf("  %-4s %6d / %6d (%5.2f%%) DE at T0  -- confounder magnitude\n",
              g, n, tot, 100 * n / tot))
  t0summary <- rbind(t0summary, data.frame(genotype = g, DE_T0 = n, tested = tot))
}
write.csv(t0summary, file.path(OUT, "QC0_T0_confounder.csv"), row.names = FALSE)

## ===========================================================================
## P1 -- drought response as difference-in-differences vs T0
## ===========================================================================
cat("\n=== P1: drought response, DiD contrasts (T0 as baseline) ===\n")
de <- list()
for (g in levels(coldata$genotype)) {
  s <- coldata$genotype == g
  d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(coldata[s, ]), ~ condition * time),
             quiet = TRUE)
  for (k in 1:3) {
    nm <- paste0("conditiondrought.time", k)
    if (!nm %in% resultsNames(d)) { cat("  missing coef:", nm, "\n"); next }
    r <- results(d, name = nm)
    sig <- which(r$padj < 0.05 & abs(r$log2FoldChange) >= 1)
    cat(sprintf("  %-4s T%d vs T0  DiD padj<0.05 & |LFC|>=1: %5d / %5d  (up %d / down %d)\n",
                g, k, length(sig), sum(!is.na(r$padj)),
                sum(r$log2FoldChange[sig] > 0), sum(r$log2FoldChange[sig] < 0)))
    de[[paste0(g, "_T", k)]] <- r
    write.csv(as.data.frame(r), file.path(OUT, sprintf("DE_DiD_%s_T%d.csv", g, k)))
  }
}

## ===========================================================================
## P2/P3 -- homoeolog bias on raw counts, quasibinomial
## ===========================================================================
pairs <- read.delim(AB, header = FALSE, col.names = c("A", "B"), stringsAsFactors = FALSE)
stopifnot(!any(duplicated(pairs$A)), !any(duplicated(pairs$B)))   # strict 1:1
pairs <- pairs[pairs$A %in% rownames(cts) & pairs$B %in% rownames(cts), ]
Am <- cts[pairs$A, , drop = FALSE]; Bm <- cts[pairs$B, , drop = FALSE]
tot <- Am + Bm
ok  <- tot >= MIN_TOT
use <- rowSums(ok) >= MIN_N
cat(sprintf("\npairs: %d strict 1:1 with both expressed; %d callable in >=%d samples\n",
            nrow(pairs), sum(use), MIN_N))
Am <- Am[use, ]; Bm <- Bm[use, ]; ok <- ok[use, ]; pid <- paste0(pairs$A[use], "|", pairs$B[use])

## ---- P2: is the pair biased overall? quasibinomial intercept ---------------
cat("\n=== P2: homoeolog expression bias (quasibinomial, overdispersion-aware) ===\n")
p2 <- t(vapply(seq_len(nrow(Am)), function(i) {
  j <- ok[i, ]; n <- sum(j)
  if (n < MIN_N) return(c(NA_real_, NA_real_, NA_real_))
  y <- cbind(Am[i, j], Bm[i, j])
  fit <- try(glm(y ~ 1, family = quasibinomial), silent = TRUE)
  if (inherits(fit, "try-error")) return(c(NA_real_, NA_real_, NA_real_))
  sm <- summary(fit)$coefficients
  c(plogis(unname(sm[1, 1])), unname(sm[1, 4]), n)
}, numeric(3)))
colnames(p2) <- c("A_frac", "p", "n")
padj <- p.adjust(p2[, "p"], "BH")
bias <- !is.na(padj) & padj < 0.05
cat(sprintf("  biased pairs (padj<0.05, no effect-size gate): %d / %d (%.1f%%)\n",
            sum(bias), nrow(p2), 100 * sum(bias) / nrow(p2)))
for (thr in c(0.05, 0.10, 0.20)) {
  b <- bias & abs(p2[, "A_frac"] - 0.5) >= thr
  tA <- sum(p2[b, "A_frac"] > 0.5); tB <- sum(p2[b, "A_frac"] < 0.5)
  cat(sprintf("    |A_frac-0.5|>=%.2f : %5d pairs | toward A %5d (%.1f%%) | toward B %5d (%.1f%%)\n",
              thr, sum(b), tA, 100*tA/(tA+tB), tB, 100*tB/(tA+tB)))
}
cat("    [VanBuren 2020 cv. Dabbi: 15,325 / 23,303 biased in >=1 tissue; ~56% toward B]\n")
write.csv(data.frame(pair = pid, p2, padj = padj), file.path(OUT, "P2_HEB.csv"), row.names = FALSE)

## ---- P3: does drought shift the bias? joint per-pair interaction ----------
cat("\n=== P3: drought x time interaction on the pair itself (non-circular) ===\n")
p3all <- list()
for (g in levels(coldata$genotype)) {
  s <- which(coldata$genotype == g)
  cd <- droplevels(coldata[s, ])
  pv <- vapply(seq_len(nrow(Am)), function(i) {
    j <- s[ok[i, s]]
    if (length(j) < 18) return(NA_real_)
    cdj <- droplevels(coldata[j, ])
    if (nlevels(cdj$condition) < 2 || nlevels(cdj$time) < 2) return(NA_real_)
    y <- cbind(Am[i, j], Bm[i, j])
    f1 <- try(glm(y ~ condition * time, data = cdj, family = quasibinomial), silent = TRUE)
    f0 <- try(glm(y ~ condition + time, data = cdj, family = quasibinomial), silent = TRUE)
    if (inherits(f1, "try-error") || inherits(f0, "try-error")) return(NA_real_)
    a <- try(anova(f0, f1, test = "F"), silent = TRUE)
    if (inherits(a, "try-error")) return(NA_real_)
    a[2, ncol(a)]
  }, numeric(1))
  q <- p.adjust(pv, "BH")
  cat(sprintf("  %-4s pairs with condition:time interaction  padj<0.05: %5d / %5d tested\n",
              g, sum(q < 0.05, na.rm = TRUE), sum(!is.na(q))))
  p3all[[g]] <- data.frame(pair = pid, p = pv, padj = q)
  write.csv(p3all[[g]], file.path(OUT, paste0("P3_interaction_", g, ".csv")), row.names = FALSE)
}

saveRDS(list(coldata = coldata, pairs = pairs[use, ], p2 = p2, p3 = p3all),
        file.path(OUT, "heb_v2.rds"))
cat("\nwrote:", OUT, "\n")
