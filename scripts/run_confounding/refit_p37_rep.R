#!/usr/bin/env Rscript
# Separates replicate outlier from flowcell in the P37 T3 drop-off refit (2026-10-05).
# P37_3_Rep1 and P37_3_Rep2 share flowcell HC5K3 (off the T3 control flowcell HHGW7);
# P37_3_Rep1 is a weak-stress outlier (evidence.txt e1/e2). Refit P37 dropping each one alone.
# Usage: refit_p37_rep.R <teff_counts> <excluded_genes> <outdir>
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE); register(MulticoreParam(4))
cts <- as.matrix(read.delim(a[1], row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
cts <- cts[!rownames(cts) %in% readLines(a[2]), ]; cts <- cts[rowSums(cts >= 10) >= 3, ]
cts <- cts[, grepl("^P37", colnames(cts))]
m <- regmatches(colnames(cts), regexec("^P37(C?)_([0-3])_Rep([123])$", colnames(cts)))
cd <- data.frame(condition = factor(ifelse(sapply(m, `[`, 2) == "C", "control", "drought"), levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 3)), row.names = colnames(cts))
for (drop in c("P37_3_Rep1", "P37_3_Rep2")) {
  k <- colnames(cts) != drop
  d <- DESeq(DESeqDataSetFromMatrix(cts[, k], cd[k, ], ~ time + time:condition), quiet = TRUE, parallel = TRUE)
  out <- data.frame(gene = rownames(d))
  for (t in 0:3) { r <- results(d, name = paste0("time", t, ".conditiondrought"))
    out[[paste0("lfc_T", t)]] <- r$log2FoldChange; out[[paste0("padj_T", t)]] <- r$padj
    s <- !is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1
    cat(sprintf("drop %s  T%d DE %6d (up %d / down %d)\n", drop, t, sum(s), sum(s & r$log2FoldChange > 0), sum(s & r$log2FoldChange < 0))) }
  write.csv(out, file.path(a[3], paste0("DE_drop_", drop, ".csv")), row.names = FALSE)
}
