#!/usr/bin/env Rscript
# Can the T0 confound (all genotypes) or the P37 T1 artifact be removed by dropping
# ONE replicate?  If a single sample drives it, leaving that sample out collapses
# the DE count while the other leave-one-outs do not.  Dropping any sample costs
# power (3v3 -> 2v3), so each drop is judged against the other five drops, not
# against the full 3v3 fit.
# Second view: per-sample score on the light/circadian signature (T10 genes).
# If one sample is the outlier, its score sits apart; if the whole group is
# shifted, all three drought (or control) samples sit together.
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
Q   <- path.expand("~/scratch/data/Teff/hap1_quant")
D   <- path.expand("~/scratch/data/Teff/de_simple")
OUT <- path.expand("~/scratch/data/Teff/loo_rep"); dir.create(OUT, showWarnings = FALSE)
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))

cts <- as.matrix(read.delim(file.path(Q,"teff_hap1_counts_s0.tsv"), row.names=1, check.names=FALSE))
mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(
  genotype=factor(sapply(m,`[`,2), levels=c("D","P37","P55")),
  condition=factor(ifelse(sapply(m,`[`,3)=="C","control","drought"), levels=c("control","drought")),
  time=factor(sapply(m,`[`,4), levels=as.character(0:3)),
  rep=sapply(m,`[`,5), row.names=colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]

de_n <- function(s) {
  d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(coldata[s, ]), ~ condition),
             quiet=TRUE, parallel=TRUE)
  r <- results(d, contrast=c("condition","drought","control"))
  c(padj=sum(r$padj < 0.05, na.rm=TRUE),
    lfc1=sum(r$padj < 0.05 & abs(r$log2FoldChange) >= 1, na.rm=TRUE))
}

rows <- list()
for (g in levels(coldata$genotype)) for (tp in c("0","1")) {
  s <- rownames(coldata)[coldata$genotype==g & coldata$time==tp]
  full <- de_n(s)
  cat(sprintf("\n=== %s T%s  full 3v3: padj<0.05 %d | &|LFC|>=1 %d ===\n", g, tp, full[1], full[2]))
  rows[[length(rows)+1]] <- data.frame(genotype=g, time=tp, dropped="none", padj=full[1], lfc1=full[2])
  for (x in s) {
    n <- de_n(setdiff(s, x))
    cat(sprintf("  drop %-14s padj<0.05 %6d (%5.1f%% of full) | &|LFC|>=1 %6d\n",
                x, n[1], 100*n[1]/max(full[1],1), n[2]))
    rows[[length(rows)+1]] <- data.frame(genotype=g, time=tp, dropped=x, padj=n[1], lfc1=n[2])
  }
}
write.csv(do.call(rbind, rows), file.path(OUT, "loo_counts.csv"), row.names=FALSE)

# ---- per-sample signature score (T10 light/circadian genes, drought-down set) ----
sig <- read.csv(file.path(D, "T10_P37_stable_genes.csv"), stringsAsFactors=FALSE)
dn  <- intersect(sig$gene[sig$lfc_T0 < 0], rownames(cts))
lc  <- log2(t(t(cts) / colSums(cts)) * 1e6 + 1)
cat(sprintf("\n=== signature score: mean z(log2CPM) over %d drought-down signature genes ===\n", length(dn)))
cat("    (z within genotype across its 24 samples; lower = more 'drought-group-like' at T0)\n")
for (g in levels(coldata$genotype)) {
  s <- rownames(coldata)[coldata$genotype==g]
  z <- t(scale(t(lc[dn, s]))); sc <- colMeans(z, na.rm=TRUE)
  for (tp in c("0","1","2","3")) {
    k <- s[coldata[s,"time"]==tp]; k <- k[order(coldata[k,"condition"], coldata[k,"rep"])]
    cat(sprintf("  %-4s T%s  %s\n", g, tp,
                paste(sprintf("%s=%+.2f", sub(paste0("_",tp,"_"), "_", k), sc[k]), collapse="  ")))
  }
}
cat("\nwrote:", OUT, "\n")
