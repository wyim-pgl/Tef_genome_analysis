#!/usr/bin/env Rscript
# P55 focus rev1 (2026-10-07): extra DESeq2 fits for the review round (analysis/p55_focus/README.md "rev1").
# Same inputs, gene exclusion, filter and joint parameterisation as joint_model.R.
#   mode loo <i>     : joint ~ 0 + group + group:drought with T3 tef library i (1..18) omitted
#                      -> out/loo/joint_T3_drop_<lib>.tsv.gz  (beta/se/padj per genotype at T3; contrasts a/b/c T3)
#   mode pergenotype : (1) per-genotype ~ time + time:condition (genotype-specific dispersion), beta/SE/p for T0-T3
#                          -> out/pergenotype/pg_<g>.tsv.gz
#                      (2) two-genotype joint fits (P55 + D, P55 + P37; dispersion shared by the two lines only),
#                          contrasts at T2/T3 -> out/pergenotype/pair_<a|b>.tsv.gz
#                      (3) baseline joint size factors (all analysed libraries) -> out/pergenotype/sizefactors_joint_baseline.tsv
# Every fit logs the number of genes whose GLM did not converge (mcols(dds)$betaConv == FALSE).
# Usage: rev1_models.R <counts> <excluded_genes> <outdir> <mode> [i] [ncores]
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE)
CNT <- a[1]; EXCL <- a[2]; OUT <- a[3]; MODE <- a[4]
IDX <- if (MODE == "loo") as.integer(a[5]) else NA_integer_
NC <- as.integer(if (MODE == "loo") a[6] else a[5]); if (is.na(NC)) NC <- 4L
register(MulticoreParam(NC))
cat("R", as.character(getRversion()), "| DESeq2", as.character(packageVersion("DESeq2")), "| mode", MODE, "\n")
G <- c("D", "P37", "P55"); K <- 0:3

cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
cts <- cts[!rownames(cts) %in% excl, ]
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
# rev2 (2026-10-08): 71 libraries = primary (P37C_1_Rep3 excluded, quarantine Q28.1); 72 = inclusive sensitivity
stopifnot(all(lengths(m) == 5), ncol(cts) == 72 || (ncol(cts) == 71 && !"P37C_1_Rep3" %in% colnames(cts)))
cd <- data.frame(genotype = factor(sapply(m, `[`, 2), levels = G),
                 condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 4), levels = as.character(K)), row.names = colnames(cts))
cd$group <- factor(paste(cd$genotype, cd$time, sep = "_"), levels = as.vector(t(outer(G, K, paste, sep = "_"))))
cd$drought <- as.integer(cd$condition == "drought")
cts <- cts[rowSums(cts >= 10) >= 3, ]          # filter on all analysed libraries (fixed gene universe for every fit)
cat("genes after filter:", nrow(cts), "\n"); stopifnot(nrow(cts) == if (ncol(cts) == 72) 47801 else 47790)

coefname <- function(rn, g, k) { nm <- grep(paste0("^group", g, "_", k, "\\.drought$"), rn, value = TRUE); stopifnot(length(nm) == 1); nm }
CON <- list(a = c(P55 = 1, D = -1, P37 = 0), b = c(P55 = 1, D = 0, P37 = -1), c = c(P55 = 1, D = -0.5, P37 = -0.5))
wgz <- function(df, path) { f <- gzfile(path, "w"); write.table(df, f, sep = "\t", quote = FALSE, row.names = FALSE); close(f) }
nonconv <- function(dds) sum(!mcols(dds)$betaConv, na.rm = TRUE)

fit_joint <- function(cts_v, cd_v, gens, times, cons) {
  cd_v <- droplevels(cd_v)
  mm <- model.matrix(~ 0 + group + group:drought, cd_v); colnames(mm) <- make.names(colnames(mm))
  stopifnot(qr(mm)$rank == ncol(mm))
  dds <- DESeq(DESeqDataSetFromMatrix(cts_v, cd_v, ~ 1), full = mm, quiet = TRUE, parallel = TRUE)
  rn <- resultsNames(dds)
  cat(sprintf("  %d genes x %d libraries | median dispersion %.4f | non-converged %d\n",
              nrow(dds), ncol(dds), median(dispersions(dds), na.rm = TRUE), nonconv(dds)))
  res <- data.frame(gene = rownames(dds), baseMean = mcols(dds)$baseMean, dispersion = dispersions(dds),
                    betaConv = mcols(dds)$betaConv)
  for (g in gens) for (k in times) {
    r <- results(dds, name = coefname(rn, g, k))
    res[[paste0("beta_", g, "_T", k)]] <- r$log2FoldChange; res[[paste0("se_", g, "_T", k)]] <- r$lfcSE
    res[[paste0("padj_", g, "_T", k)]] <- r$padj
  }
  for (k in times) for (cn in names(cons)) {
    v <- setNames(rep(0, length(rn)), rn)
    for (g in gens) v[coefname(rn, g, k)] <- cons[[cn]][[g]]
    r0 <- results(dds, contrast = v); r1 <- results(dds, contrast = v, lfcThreshold = 1, altHypothesis = "greaterAbs")
    tag <- paste0(cn, "_T", k)
    res[[paste0("lfc_", tag)]] <- r0$log2FoldChange; res[[paste0("se_", tag)]] <- r0$lfcSE
    res[[paste0("p_", tag)]] <- r0$pvalue; res[[paste0("padj_", tag)]] <- r0$padj; res[[paste0("padjLFC1_", tag)]] <- r1$padj
    cat(sprintf("    (%s) T%d padj<0.05 %d | lfcThreshold=1 %d\n", cn, k, sum(r0$padj < 0.05, na.rm = TRUE), sum(r1$padj < 0.05, na.rm = TRUE)))
  }
  list(res = res, dds = dds)
}

if (MODE == "loo") {
  t3 <- rownames(cd)[cd$time == "3"]; stopifnot(length(t3) == 18)
  lib <- sort(t3)[IDX]; cat("drop", lib, "\n")
  dir.create(file.path(OUT, "loo"), showWarnings = FALSE, recursive = TRUE)
  s <- rownames(cd) != lib
  f <- fit_joint(cts[, s], cd[s, ], G, 3, CON)
  f$res$dropped <- lib
  wgz(f$res, file.path(OUT, "loo", paste0("joint_T3_drop_", lib, ".tsv.gz")))
} else if (MODE == "pergenotype") {
  dir.create(file.path(OUT, "pergenotype"), showWarnings = FALSE, recursive = TRUE)
  for (g in G) {
    s <- cd$genotype == g
    d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(cd[s, c("condition", "time")]), ~ time + time:condition),
               quiet = TRUE, parallel = TRUE)
    cat(sprintf("== per-genotype %s: median dispersion %.4f | non-converged %d\n", g, median(dispersions(d), na.rm = TRUE), nonconv(d)))
    res <- data.frame(gene = rownames(d), baseMean = mcols(d)$baseMean, dispersion = dispersions(d), betaConv = mcols(d)$betaConv)
    for (k in K) {
      r <- results(d, name = paste0("time", k, ".conditiondrought"))
      res[[paste0("beta_T", k)]] <- r$log2FoldChange; res[[paste0("se_T", k)]] <- r$lfcSE
      res[[paste0("p_T", k)]] <- r$pvalue; res[[paste0("padj_T", k)]] <- r$padj
    }
    cat(sprintf("   T3 DE (padj<0.05 & |LFC|>=1) %d\n", sum(res$padj_T3 < 0.05 & abs(res$beta_T3) >= 1, na.rm = TRUE)))
    wgz(res, file.path(OUT, "pergenotype", paste0("pg_", g, ".tsv.gz")))
  }
  for (pc in list(list(id = "a", g = c("D", "P55")), list(id = "b", g = c("P37", "P55")))) {
    cat("== two-genotype joint fit", paste(pc$g, collapse = "+"), "(contrast", pc$id, ")\n")
    s <- cd$genotype %in% pc$g
    f <- fit_joint(cts[, s], cd[s, ], pc$g, 2:3, CON[pc$id])
    wgz(f$res, file.path(OUT, "pergenotype", paste0("pair_", pc$id, ".tsv.gz")))
  }
  cat("== baseline joint size factors\n")
  dds <- estimateSizeFactors(DESeqDataSetFromMatrix(cts, cd, ~ 1))
  write.table(data.frame(library = colnames(dds), sizeFactor = sizeFactors(dds)),
              file.path(OUT, "pergenotype", "sizefactors_joint_baseline.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
} else stop("unknown mode ", MODE)
cat("done\n")
