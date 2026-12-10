#!/usr/bin/env Rscript
# P37C_1_Rep3 exclusion, filter-decision comparison (README §1).
# Variant "filter72": gene filter rowSums(cts >= 10) >= 3 computed over all 72 tef libraries (as in v2),
# then P37 refitted on its 23 remaining libraries. D and P55 are then identical to the v2 canonical fit by
# construction (same genes, same 24 libraries), so only P37 is refitted. Model, v2 gene exclusion and
# output columns are those of scripts/v2_reruns/de_simple_v2.R.
# Usage: de_filter72_variant.R <counts72.tsv> <excluded_v2_genes.txt> <out_dir>
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE)
CNT <- a[1]; EXCL <- a[2]; OUT <- a[3]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
DROP <- "P37C_1_Rep3"
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))
cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
stopifnot(ncol(cts) == 72, DROP %in% colnames(cts))
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
cts <- cts[!rownames(cts) %in% excl, ]
cts <- cts[rowSums(cts >= 10) >= 3, ]                       # filter over 72 libraries
cat("genes after filter (72 libraries):", nrow(cts), "\n")
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
coldata <- data.frame(
  genotype = factor(sapply(m, `[`, 2), levels = c("D", "P37", "P55")),
  condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
  time = factor(sapply(m, `[`, 4), levels = as.character(0:3)), row.names = colnames(cts))
s <- coldata$genotype == "P37" & rownames(coldata) != DROP
stopifnot(sum(s) == 23)
d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(coldata[s, ]), ~ time + time:condition), quiet = TRUE, parallel = TRUE)
LAB <- paste0("T", 0:3)
rs <- lapply(0:3, function(k) results(d, name = paste0("time", k, ".conditiondrought")))
lfc <- sapply(rs, function(r) r$log2FoldChange); padj <- sapply(rs, function(r) r$padj)
colnames(lfc) <- colnames(padj) <- LAB
write.csv(data.frame(gene = rownames(d), baseMean = rs[[1]]$baseMean,
                     setNames(as.data.frame(lfc), paste0("lfc_", LAB)), setNames(as.data.frame(padj), paste0("padj_", LAB))),
          file.path(OUT, "DE_simple_P37.csv"), row.names = FALSE)
for (k in LAB) {
  s2 <- which(padj[, k] < 0.05 & abs(lfc[, k]) >= 1)
  cat(sprintf("  P37 (23 libs, filter72) @%s padj<0.05: %6d | & |LFC|>=1: %6d (up %d / down %d) | finite padj %d\n", k,
              sum(padj[, k] < 0.05, na.rm = TRUE), length(s2), sum(lfc[s2, k] > 0), sum(lfc[s2, k] < 0), sum(!is.na(padj[, k]))))
}
cat("done\n")
