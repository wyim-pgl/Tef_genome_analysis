#!/usr/bin/env Rscript
# P55 focus, step 2 (2026-10-07): joint DESeq2 interaction model on all analysed tef libraries (72 until rev2;
# since rev2, 2026-10-08, 71: P37C_1_Rep3 excluded, quarantine Q28.1, with the 71-library count matrix).
# Contrasts frozen in analysis/p55_focus/CONTRASTS.md before this was run.
#   design  ~ 0 + group + group:drought   (group = genotype x time, drought = 0/1)
#           = full genotype*time*condition model; group:drought = within-cell drought effect beta_g,k
#   contrasts at T2, T3:  a = P55 - D ; b = P55 - P37 ; c = P55 - (D + P37)/2
#   each: Wald (padj<0.05) and lfcThreshold = 1, altHypothesis greaterAbs (formal twofold test)
# Variants: baseline | noharvest (harvest set removed, refit: 6,152 genes on 72 / 6,193 on 71 libraries) | dropoff (6 off-flowcell libraries) |
#           fcadj (+ flowcell covariate, only if full rank)
# Also: per-genotype ~ time + time:condition refits (reproduction of de_simple_v2 + dispersion comparison).
# Same inputs, gene exclusion and filter as scripts/v2_reruns/de_simple_v2.R.
# Usage: joint_model.R <counts> <excluded_genes> <run_ids.tsv> <harvest_set> <outdir> [ncores]
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE)
CNT <- a[1]; EXCL <- a[2]; RUNS <- a[3]; HARV <- a[4]; OUT <- a[5]
NC <- if (length(a) > 5) as.integer(a[6]) else 4L
register(MulticoreParam(NC)); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
cat("R", as.character(getRversion()), "| DESeq2", as.character(packageVersion("DESeq2")), "\n")

G <- c("D", "P37", "P55"); K <- 0:3
DROP <- c("DC_0_Rep3", "DC_3_Rep2", "P37_3_Rep1", "P37_3_Rep2", "P55_2_Rep1", "P55_2_Rep2")   # = refit.R DROP (tef)

cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
cts <- cts[!rownames(cts) %in% excl, ]
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
# rev2 (2026-10-08): 71 libraries = primary (P37C_1_Rep3 excluded, quarantine Q28.1); 72 = inclusive sensitivity
stopifnot(all(lengths(m) == 5), ncol(cts) == 72 || (ncol(cts) == 71 && !"P37C_1_Rep3" %in% colnames(cts)))
fc <- read.delim(RUNS); fc <- setNames(fc$flowcell, fc$sample)
cd <- data.frame(genotype = factor(sapply(m, `[`, 2), levels = G),
                 condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 4), levels = as.character(K)),
                 row.names = colnames(cts))
stopifnot(all(rownames(cd) %in% names(fc)))
cd$flowcell <- factor(fc[rownames(cd)])
cd$group <- factor(paste(cd$genotype, cd$time, sep = "_"), levels = as.vector(t(outer(G, K, paste, sep = "_"))))
cd$drought <- as.integer(cd$condition == "drought")
cts <- cts[rowSums(cts >= 10) >= 3, ]
cat("genes after filter:", nrow(cts), "\n")
harv <- readLines(HARV); stopifnot(length(harv) == if (ncol(cts) == 72) 6152 else 6193)   # set re-derived on 71 (v3.0 rev3)

coefname <- function(rn, g, k) { nm <- grep(paste0("^group", g, "_", k, "\\.drought$"), rn, value = TRUE); stopifnot(length(nm) == 1); nm }
CON <- list(a = c(P55 = 1, D = -1, P37 = 0), b = c(P55 = 1, D = 0, P37 = -1), c = c(P55 = 1, D = -0.5, P37 = -0.5))

summ <- list()
fit_joint <- function(cts_v, cd_v, lab, flowcell = FALSE) {
  cd_v <- droplevels(cd_v)
  mm <- if (flowcell) model.matrix(~ 0 + group + group:drought + flowcell, cd_v) else model.matrix(~ 0 + group + group:drought, cd_v)
  colnames(mm) <- make.names(colnames(mm))
  rk <- qr(mm)$rank
  cat(sprintf("\n== %s: %d genes x %d libraries | design %d columns, rank %d ==\n", lab, nrow(cts_v), ncol(cts_v), ncol(mm), rk))
  print(table(cd_v$group, cd_v$condition))
  if (rk < ncol(mm)) { cat("  NOT full rank -> skipped\n"); return(invisible(NULL)) }
  dds <- DESeqDataSetFromMatrix(cts_v, cd_v, ~ 1)
  dds <- DESeq(dds, full = mm, quiet = TRUE, parallel = TRUE)
  rn <- resultsNames(dds)
  disp <- mcols(dds)
  cat(sprintf("  dispersion: median gene-wise %.4f | median fitted (trend) %.4f | median final %.4f | dispOutlier %d\n",
              median(disp$dispGeneEst, na.rm = TRUE), median(disp$dispFit, na.rm = TRUE),
              median(dispersions(dds), na.rm = TRUE), sum(disp$dispOutlier, na.rm = TRUE)))
  png(file.path(OUT, paste0("dispersion_", lab, ".png")), width = 900, height = 700, res = 120)
  plotDispEsts(dds, main = paste("joint model,", lab)); dev.off()
  res <- data.frame(gene = rownames(dds), baseMean = mcols(dds)$baseMean, dispersion = dispersions(dds),
                    harvest = rownames(dds) %in% harv)
  for (g in G) for (k in K) {
    r <- results(dds, name = coefname(rn, g, k))
    res[[paste0("beta_", g, "_T", k)]] <- r$log2FoldChange; res[[paste0("se_", g, "_T", k)]] <- r$lfcSE
    res[[paste0("padj_", g, "_T", k)]] <- r$padj
  }
  for (k in 2:3) for (cn in names(CON)) {
    v <- setNames(rep(0, length(rn)), rn)
    for (g in G) v[coefname(rn, g, k)] <- CON[[cn]][[g]]
    r0 <- results(dds, contrast = v)
    r1 <- results(dds, contrast = v, lfcThreshold = 1, altHypothesis = "greaterAbs")
    tag <- paste0(cn, "_T", k)
    res[[paste0("lfc_", tag)]] <- r0$log2FoldChange; res[[paste0("se_", tag)]] <- r0$lfcSE
    res[[paste0("p_", tag)]] <- r0$pvalue; res[[paste0("padj_", tag)]] <- r0$padj
    res[[paste0("padjLFC1_", tag)]] <- r1$padj
    s0 <- !is.na(r0$padj) & r0$padj < 0.05; s1 <- !is.na(r1$padj) & r1$padj < 0.05
    sf <- s0 & abs(r0$log2FoldChange) >= 1
    summ[[length(summ) + 1]] <<- data.frame(variant = lab, contrast = cn, time = paste0("T", k),
      tested = sum(!is.na(r0$padj)), n_padj = sum(s0), up = sum(s0 & r0$log2FoldChange > 0), down = sum(s0 & r0$log2FoldChange < 0),
      n_padj_absLFC1_filter = sum(sf), n_lfcThreshold1 = sum(s1), up_lfcT1 = sum(s1 & r1$log2FoldChange > 0),
      down_lfcT1 = sum(s1 & r1$log2FoldChange < 0), n_in_harvest = sum(s0 & res$harvest))
    cat(sprintf("  %-9s (%s) T%d tested %5d | padj<0.05 %5d (up %d / down %d) | &|LFC|>=1 filter %5d | lfcThreshold=1 %5d\n",
                lab, cn, k, sum(!is.na(r0$padj)), sum(s0), sum(s0 & r0$log2FoldChange > 0), sum(s0 & r0$log2FoldChange < 0), sum(sf), sum(s1)))
  }
  for (g in G) for (k in K) {
    p <- res[[paste0("padj_", g, "_T", k)]]; l <- res[[paste0("beta_", g, "_T", k)]]
    s <- !is.na(p) & p < 0.05 & abs(l) >= 1
    cat(sprintf("  %-9s beta %-4s T%d drought DE (padj<0.05 & |LFC|>=1) %6d | finite padj %d\n", lab, g, k, sum(s), sum(!is.na(p))))
  }
  f <- gzfile(file.path(OUT, paste0("joint_", lab, ".tsv.gz")), "w")
  write.table(res, f, sep = "\t", quote = FALSE, row.names = FALSE); close(f)
  invisible(res)
}

fit_joint(cts, cd, "baseline")
keep <- !rownames(cts) %in% harv
fit_joint(cts[keep, ], cd, "noharvest")
s <- !rownames(cd) %in% DROP; stopifnot(sum(!s) == 6)
fit_joint(cts[, s], cd[s, ], "dropoff")
fit_joint(cts, cd, "fcadj", flowcell = TRUE)
write.table(do.call(rbind, summ), file.path(OUT, "contrast_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# ---- per-genotype models (reproduction of de_simple_v2 + dispersion comparison) ----
cat("\n== per-genotype ~ time + time:condition (de_simple_v2 reproduction) ==\n")
pg <- list()
for (g in G) {
  s <- cd$genotype == g
  d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(cd[s, c("condition", "time")]), ~ time + time:condition), quiet = TRUE, parallel = TRUE)
  r <- results(d, name = "time3.conditiondrought")
  n3 <- sum(!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1)
  cat(sprintf("  %-4s T3 DE %6d | dispersion median gene-wise %.4f final %.4f\n", g, n3,
              median(mcols(d)$dispGeneEst, na.rm = TRUE), median(dispersions(d), na.rm = TRUE)))
  pg[[g]] <- data.frame(gene = rownames(d), dispersion = dispersions(d))
}
dd <- Reduce(function(x, y) merge(x, y, by = "gene"), Map(function(x, g) setNames(x, c("gene", paste0("disp_", g))), pg, names(pg)))
f <- gzfile(file.path(OUT, "pergenotype_dispersions.tsv.gz"), "w"); write.table(dd, f, sep = "\t", quote = FALSE, row.names = FALSE); close(f)
cat("\nwrote:", OUT, "\n")
