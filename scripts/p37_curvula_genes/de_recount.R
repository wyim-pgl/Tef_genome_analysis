#!/usr/bin/env Rscript
# Q3c sensitivity: per-genotype DE refit on the multi-mapping-inclusive recount (featureCounts -M --fraction,
# rounded). Model, filter and exclusions identical to the canonical 71-library run
# (scripts/exclude_P37C_1_Rep3/patched/de_simple_v2.R; scripts/ecurv_pipeline/ecurv_de_compare.R):
#   ~ time + time:condition per genotype; filter >= 10 reads in >= 3 libraries over the analysed libraries;
#   629 v2-excluded hap1 genes removed; P37C_1_Rep3 removed.
# Usage: de_recount.R <tef_matrix.tsv> <curvula_matrix.tsv> <excluded_v2_genes.txt> <out_dir> [nocook]
# nocook: results(..., cooksCutoff = FALSE) — sensitivity for genes whose padj is NA from Cook's outlier filtering.
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE)
NOCOOK <- length(a) >= 5 && a[5] == "nocook"
OUT <- a[4]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))
LAB <- paste0("T", 0:3)
fit <- function(cts, cd, tag) {
  d <- DESeq(DESeqDataSetFromMatrix(cts, cd, ~ time + time:condition), quiet = TRUE, parallel = TRUE)
  rs <- lapply(0:3, function(k) results(d, name = paste0("time", k, ".conditiondrought"), cooksCutoff = !NOCOOK))
  out <- data.frame(gene = rownames(d), baseMean = rs[[1]]$baseMean,
                    setNames(as.data.frame(sapply(rs, `[[`, "log2FoldChange")), paste0("lfc_", LAB)),
                    setNames(as.data.frame(sapply(rs, `[[`, "padj")), paste0("padj_", LAB)))
  write.csv(out, file.path(OUT, paste0("DE_simple_", tag, ".csv")), row.names = FALSE)
  for (k in LAB) cat(sprintf("%s %s padj<0.05 & |LFC|>=1: %d\n", tag, k,
                             sum(out[[paste0("padj_", k)]] < 0.05 & abs(out[[paste0("lfc_", k)]]) >= 1, na.rm = TRUE)))
}
cts <- as.matrix(read.delim(a[1], row.names = 1, check.names = FALSE))
cts <- round(cts); mode(cts) <- "integer"
excl <- readLines(a[3]); stopifnot(length(excl) == 629)
cts <- cts[!rownames(cts) %in% excl, setdiff(colnames(cts), "P37C_1_Rep3")]
stopifnot(ncol(cts) == 71)
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
cd <- data.frame(genotype = sapply(m, `[`, 2),
                 condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 4), levels = as.character(0:3)), row.names = colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]
cat("tef genes after filter:", nrow(cts), "\n")
for (g in c("D", "P37", "P55")) { s <- cd$genotype == g; fit(cts[, s], droplevels(cd[s, ]), g) }
ec <- as.matrix(read.delim(a[2], row.names = 1, check.names = FALSE)); ec <- round(ec); mode(ec) <- "integer"
m <- regmatches(colnames(ec), regexec("^E(C?)_([0-3])_Rep([123])$", colnames(ec)))
stopifnot(all(lengths(m) == 4), ncol(ec) == 24)
cde <- data.frame(condition = factor(ifelse(sapply(m, `[`, 2) == "C", "control", "drought"), levels = c("control", "drought")),
                  time = factor(sapply(m, `[`, 3), levels = as.character(0:3)), row.names = colnames(ec))
ec <- ec[rowSums(ec >= 10) >= 3, ]
cat("curvula genes after filter:", nrow(ec), "\n")
fit(ec, cde, "Ecurvula")
print(sessionInfo()$otherPkgs$DESeq2$Version)
