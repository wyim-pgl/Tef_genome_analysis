#!/usr/bin/env Rscript
# v2 rerun copy of pronghorn ~/scratch/data/Teff/de_simple.R (v1 copy: de_simple_v1_reference.R):
# OUT path and exclusion of the 629 genes removed/withheld in assembly v2; model, filter and output unchanged.
# T9: does the total-expression DE DiD (heb_analysis_v2.R P1, heb_v2/DE_DiD_*)
# carry the same defect found for HEB P3 in T6 (quarantine Q12.7)?
#
# DiD_K = (drought - control)@TK - (drought - control)@T0.  If the T0 offset is
# per-harvest noise rather than a stable condition-group effect, subtracting it
# injects that noise, sign-flipped, into every DiD.  Two tests:
#   (a) of genes called by DiD at T1, what fraction are T0-offset genes with
#       the opposite sign (vs the background T0-offset rate)
#   (b) Spearman r between per-timepoint simple-effect LFCs, esp. r(T0,T1).
#       Simple effects at different timepoints come from disjoint samples, so
#       unlike DiD there is no mechanical correlation between them.
# Model: ~ time + time:condition, full 24 samples per genotype (shared dispersion).
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
ARGS <- commandArgs(trailingOnly = TRUE); Q <- ARGS[1]   # exclude_P37C_1_Rep3: was ~/scratch/data/Teff/hap1_quant
V2  <- path.expand("~/scratch/data/Teff/heb_v2")
OUT <- ARGS[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)   # exclude_P37C_1_Rep3
register(MulticoreParam(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))))

# ---- identical inputs and filter to heb_analysis_v2.R ----
cts <- as.matrix(read.delim(file.path(Q,"teff_hap1_counts_s0.tsv"), row.names=1, check.names=FALSE))
mode(cts) <- "integer"
# v2: drop the 629 hap1 genes absent from the v2 GTF (624 organellar + 5 withheld split models)
excl <- readLines(path.expand("~/scratch/data/Teff/v2_reruns_20261004/scripts/excluded_v2_genes.txt"))
stopifnot(length(excl) == 629)
cat("v2 excluded genes present in count matrix:", sum(rownames(cts) %in% excl), "\n")
cts <- cts[!rownames(cts) %in% excl, ]
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(
  genotype=factor(sapply(m,`[`,2), levels=c("D","P37","P55")),
  condition=factor(ifelse(sapply(m,`[`,3)=="C","control","drought"), levels=c("control","drought")),
  time=factor(sapply(m,`[`,4), levels=as.character(0:3)),
  row.names=colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]
cat("genes after filter:", nrow(cts), "\n")

LAB <- paste0("T", 0:3)
summ <- list()
for (g in levels(coldata$genotype)) {
  s <- coldata$genotype == g
  d <- DESeq(DESeqDataSetFromMatrix(cts[, s], droplevels(coldata[s, ]), ~ time + time:condition),
             quiet = TRUE, parallel = TRUE)
  rs <- lapply(0:3, function(k) results(d, name = paste0("time", k, ".conditiondrought")))
  names(rs) <- LAB
  lfc  <- sapply(rs, function(r) r$log2FoldChange)
  padj <- sapply(rs, function(r) r$padj)
  rownames(lfc) <- rownames(padj) <- rownames(d)
  write.csv(data.frame(gene=rownames(d), baseMean=rs$T0$baseMean,
                       setNames(as.data.frame(lfc),  paste0("lfc_", LAB)),
                       setNames(as.data.frame(padj), paste0("padj_", LAB))),
            file.path(OUT, paste0("DE_simple_", g, ".csv")), row.names = FALSE)

  cat(sprintf("\n=== %s  (genes with padj: %d) ===\n", g, sum(!is.na(padj[,"T0"]))))
  for (k in LAB) {
    s1 <- which(padj[,k] < 0.05); s2 <- which(padj[,k] < 0.05 & abs(lfc[,k]) >= 1)
    cat(sprintf("  simple drought-vs-control @%s  padj<0.05: %6d | & |LFC|>=1: %6d (up %d / down %d)\n",
                k, length(s1), length(s2), sum(lfc[s2,k] > 0), sum(lfc[s2,k] < 0)))
    summ[[length(summ)+1]] <- data.frame(genotype=g, term=k, n_padj=length(s1), n_lfc1=length(s2),
                                         up=sum(lfc[s2,k] > 0), down=sum(lfc[s2,k] < 0))
  }
  # (b) is the T0 offset a stable group effect or per-harvest noise?
  okr <- complete.cases(padj)
  cc <- cor(lfc[okr,], method = "spearman")
  cat(sprintf("  spearman r(simple LFC): T0~T1 %.3f | T0~T2 %.3f | T0~T3 %.3f | T1~T2 %.3f | T1~T3 %.3f | T2~T3 %.3f\n",
              cc[1,2], cc[1,3], cc[1,4], cc[2,3], cc[2,4], cc[3,4]))
  t0 <- which(padj[,"T0"] < 0.05); t1 <- which(padj[,"T1"] < 0.05)
  both <- intersect(t0, t1)
  cat(sprintf("  T0-offset genes also sig @T1: %d / %d, same sign %d\n", length(both), length(t0),
              sum(sign(lfc[both,"T0"]) == sign(lfc[both,"T1"]))))

  # (a) inheritance of T0 offset by the retired DiD calls
  bg <- mean(padj[okr,"T0"] < 0.05)
  for (k in 1:3) {
    did <- read.csv(file.path(V2, sprintf("DE_DiD_%s_T%d.csv", g, k)), row.names = 1)
    did <- did[intersect(rownames(did), rownames(padj)), ]
    sig <- rownames(did)[which(did$padj < 0.05 & abs(did$log2FoldChange) >= 1)]
    in0 <- sig[which(padj[sig,"T0"] < 0.05)]
    opp <- sum(sign(did[in0,"log2FoldChange"]) != sign(lfc[in0,"T0"]))
    cat(sprintf("  retired DiD T%d sig %6d | T0-offset %6d (%.1f%%; bg %.1f%%) | opposite sign %d (%.0f%%) | r(DiD,T0) %.2f\n",
                k, length(sig), length(in0), 100*length(in0)/max(length(sig),1), 100*bg,
                opp, 100*opp/max(length(in0),1),
                cor(did$log2FoldChange, lfc[rownames(did),"T0"], method="spearman", use="complete.obs")))
  }
}
summ <- do.call(rbind, summ)
write.csv(summ, file.path(OUT, "DE_simple_summary.csv"), row.names = FALSE)

# Coherence (CLAUDE.md rule 4): T1 has no stress, so it should be near-null and
# counts should rise T1 <= T2 <= T3.
cat("\n=== coherence: padj<0.05 & |LFC|>=1, T1 <= T2 <= T3 ? ===\n")
for (g in levels(coldata$genotype)) {
  n <- summ$n_lfc1[summ$genotype == g & summ$term %in% c("T1","T2","T3")]
  cat(sprintf("  %-4s %s -> %s\n", g, paste(n, collapse=" / "), if (all(diff(n) >= 0)) "PASS" else "FAIL"))
}
cat("\nwrote:", OUT, "\n")
