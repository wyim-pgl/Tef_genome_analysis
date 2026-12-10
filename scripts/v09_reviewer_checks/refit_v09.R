#!/usr/bin/env Rscript
# v0.9 Reviewer-2/3 checks (2026-10-05): DESeq2 refits, same model/filter/exclusion as
# scripts/run_confounding/refit.R (~ time + time:condition per line; tef filter on all 72 samples).
#   1. curvula: drop E_3_Rep3 only (check 1)   -> DE_dropE33_Ecurvula.csv
#   2. leave-one-library-out at T3 for all 24 T3 libraries (check 9) -> loo/T3_drop_<lib>.csv (lfc_T3, padj_T3)
# Usage: refit_v09.R <teff_counts> <excluded_genes> <ecurv_counts> <outdir> [ncores]
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE)
TC <- a[1]; EXCL <- a[2]; ECC <- a[3]; OUT <- a[4]; NC <- if (length(a) > 4) as.integer(a[5]) else 4L
register(MulticoreParam(NC)); dir.create(file.path(OUT, "loo"), showWarnings = FALSE, recursive = TRUE)
LAB <- paste0("T", 0:3)

coldata_of <- function(nm) {
  m <- regmatches(nm, regexec("^(D|P37|P55|E)(C?)_([0-3])_Rep([123])$", nm))
  stopifnot(all(lengths(m) == 5))
  data.frame(genotype = sapply(m, `[`, 2),
             condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
             time = factor(sapply(m, `[`, 4), levels = as.character(0:3)), row.names = nm)
}
fit <- function(cts, cd) {
  d <- DESeq(DESeqDataSetFromMatrix(cts, droplevels(cd), ~ time + time:condition), quiet = TRUE, parallel = TRUE)
  rs <- lapply(0:3, function(k) results(d, name = paste0("time", k, ".conditiondrought")))
  data.frame(gene = rownames(d), baseMean = rs[[1]]$baseMean,
             setNames(as.data.frame(sapply(rs, `[[`, "log2FoldChange")), paste0("lfc_", LAB)),
             setNames(as.data.frame(sapply(rs, `[[`, "padj")), paste0("padj_", LAB)))
}
nde <- function(o, k = "T3") { l <- o[[paste0("lfc_", k)]]; p <- o[[paste0("padj_", k)]]; sum(!is.na(p) & p < 0.05 & abs(l) >= 1) }

ec <- as.matrix(read.delim(ECC, row.names = 1, check.names = FALSE)); mode(ec) <- "integer"
ec <- ec[rowSums(ec >= 10) >= 3, ]; ce <- coldata_of(colnames(ec))
keep <- rownames(ce) != "E_3_Rep3"
o <- fit(ec[, keep], ce[keep, ])
write.csv(o, file.path(OUT, "DE_dropE33_Ecurvula.csv"), row.names = FALSE)
cat(sprintf("curvula drop E_3_Rep3 only: T2 DE %d | T3 DE %d\n", nde(o, "T2"), nde(o)))

cts <- as.matrix(read.delim(TC, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
cts <- cts[!rownames(cts) %in% excl, ]; cts <- cts[rowSums(cts >= 10) >= 3, ]
cd <- coldata_of(colnames(cts))

libs <- c(grep("_3_Rep", colnames(cts), value = TRUE), grep("_3_Rep", colnames(ec), value = TRUE))
stopifnot(length(libs) == 24)
for (lib in libs) {
  f <- file.path(OUT, "loo", paste0("T3_drop_", lib, ".csv"))
  if (file.exists(f)) next
  g <- coldata_of(lib)$genotype
  if (g == "E") { keep <- rownames(ce) != lib; o <- fit(ec[, keep], ce[keep, ]) }
  else { keep <- cd$genotype == g & rownames(cd) != lib; o <- fit(cts[, keep], cd[keep, ]) }
  write.csv(o[, c("gene", "lfc_T3", "padj_T3")], f, row.names = FALSE)
  cat(sprintf("LOO %-11s T3 DE %6d\n", lib, nde(o)))
}
cat("done\n")
