#!/usr/bin/env Rscript
# Run-confounding sensitivity refits (2026-10-05). Local; same model, filter and v2 gene
# exclusion as scripts/v2_reruns/de_simple_v2.R (~ time + time:condition per line).
#   1. baseline   : full 24 samples per tef genotype (reproduction check vs analysis/rna_v2/de_simple_v2)
#   2. dropoff    : drop libraries sequenced off the cell's matched flowcell (see condition_flowcell.tsv)
#                   D: DC_0_Rep3, DC_3_Rep2 | P37: P37_3_Rep1/2 | P55: P55_2_Rep1/2 | curvula: E_1_Rep2/3, E_3_Rep3
#                   P37 T2 and curvula T0 are disjoint and cannot be repaired by dropping.
#   3. fcadj      : 72 tef samples, ~ 0 + group + group:drought + flowcell (group = genotype x time);
#                   flowcell effects are identified only from within-group flowcell variation
#                   (D T0C, D T3C, P37 T2D, P37 T3D, P55 T2D) -> exploratory, few df.
# Usage: refit.R <teff_counts> <excluded_genes> <ecurv_counts|NA> <outdir> [ncores]
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
a <- commandArgs(trailingOnly = TRUE)
TC <- a[1]; EXCL <- a[2]; ECC <- a[3]; OUT <- a[4]; NC <- if (length(a) > 4) as.integer(a[5]) else 4L
register(MulticoreParam(NC)); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
LAB <- paste0("T", 0:3)
DROP <- list(D = c("DC_0_Rep3", "DC_3_Rep2"), P37 = c("P37_3_Rep1", "P37_3_Rep2"),
             P55 = c("P55_2_Rep1", "P55_2_Rep2"), E = c("E_1_Rep2", "E_1_Rep3", "E_3_Rep3"))
FC <- read.delim(file.path(dirname(OUT), "..", "figures_final", "inputs", "run_ids.tsv"))
FC <- setNames(FC$flowcell, FC$sample)

coldata_of <- function(nm) {
  m <- regmatches(nm, regexec("^(D|P37|P55|E)(C?)_([0-3])_Rep([123])$", nm))
  stopifnot(all(lengths(m) == 5))
  data.frame(genotype = sapply(m, `[`, 2),
             condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
             time = factor(sapply(m, `[`, 4), levels = as.character(0:3)),
             flowcell = factor(FC[nm]), row.names = nm)
}
fit_simple <- function(cts, cd, lab) {
  d <- DESeq(DESeqDataSetFromMatrix(cts, droplevels(cd), ~ time + time:condition), quiet = TRUE, parallel = TRUE)
  rs <- lapply(0:3, function(k) results(d, name = paste0("time", k, ".conditiondrought")))
  out <- data.frame(gene = rownames(d), baseMean = rs[[1]]$baseMean,
                    setNames(as.data.frame(sapply(rs, `[[`, "log2FoldChange")), paste0("lfc_", LAB)),
                    setNames(as.data.frame(sapply(rs, `[[`, "padj")), paste0("padj_", LAB)))
  write.csv(out, file.path(OUT, paste0("DE_", lab, ".csv")), row.names = FALSE)
  for (k in LAB) { l <- out[[paste0("lfc_", k)]]; p <- out[[paste0("padj_", k)]]
    s <- !is.na(p) & p < 0.05 & abs(l) >= 1
    cat(sprintf("  %-14s %s DE %6d (up %d / down %d) | finite padj %d\n", lab, k, sum(s), sum(s & l > 0), sum(s & l < 0), sum(!is.na(p)))) }
  invisible(out)
}

cts <- as.matrix(read.delim(TC, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
cts <- cts[!rownames(cts) %in% excl, ]
cts <- cts[rowSums(cts >= 10) >= 3, ]          # filter on all 72 tef samples, as in de_simple_v2.R
cd <- coldata_of(colnames(cts))
cat("tef genes after filter:", nrow(cts), "\n")

for (g in c("D", "P37", "P55")) {
  s <- cd$genotype == g
  cat(sprintf("\n== %s ==\n", g))
  if (g == "P37") fit_simple(cts[, s], cd[s, ], "baseline_P37")
  keep <- s & !rownames(cd) %in% DROP[[g]]
  fit_simple(cts[, keep], cd[keep, ], paste0("dropoff_", g))
}

# ---- 3. flowcell-adjusted pooled model ----
cd$group <- factor(paste(cd$genotype, cd$time, sep = "_"))
cd$drought <- as.integer(cd$condition == "drought")
mm <- model.matrix(~ 0 + group + group:drought + flowcell, cd)
colnames(mm) <- make.names(colnames(mm))
cat(sprintf("\nfcadj design: %d columns, rank %d\n", ncol(mm), qr(mm)$rank))
stopifnot(qr(mm)$rank == ncol(mm))
dds <- DESeqDataSetFromMatrix(cts, cd, ~ 1)
dds <- DESeq(dds, full = mm, quiet = TRUE, parallel = TRUE)
rn <- resultsNames(dds)
fca <- data.frame(gene = rownames(dds))
for (g in c("D", "P37", "P55")) for (k in 0:3) {
  nm <- grep(paste0("^group", g, "_", k, "\\.drought$"), rn, value = TRUE); stopifnot(length(nm) == 1)
  r <- results(dds, name = nm)
  fca[[paste0("lfc_", g, "_T", k)]] <- r$log2FoldChange; fca[[paste0("padj_", g, "_T", k)]] <- r$padj
  s <- !is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1
  cat(sprintf("  fcadj %-4s T%d DE %6d (up %d / down %d)\n", g, k, sum(s), sum(s & r$log2FoldChange > 0), sum(s & r$log2FoldChange < 0)))
}
for (nm in grep("^flowcell", rn, value = TRUE)) {
  r <- results(dds, name = nm)
  fca[[paste0("lfc_", nm)]] <- r$log2FoldChange; fca[[paste0("padj_", nm)]] <- r$padj
  cat(sprintf("  flowcell term %-20s padj<0.05 %6d | &|LFC|>=1 %6d\n", nm, sum(r$padj < 0.05, na.rm = TRUE),
              sum(r$padj < 0.05 & abs(r$log2FoldChange) >= 1, na.rm = TRUE)))
}
write.csv(fca, file.path(OUT, "DE_fcadj_teff72.csv"), row.names = FALSE)

# ---- 4. curvula drop-off refit ----
if (ECC != "NA" && file.exists(ECC)) {
  ec <- as.matrix(read.delim(ECC, row.names = 1, check.names = FALSE)); mode(ec) <- "integer"
  ec <- ec[rowSums(ec >= 10) >= 3, ]
  ce <- coldata_of(colnames(ec))
  cat("\n== curvula ==\n")
  fit_simple(ec, ce, "baseline_Ecurvula")
  keep <- !rownames(ce) %in% DROP$E
  fit_simple(ec[, keep], ce[keep, ], "dropoff_Ecurvula")
}
cat("\nwrote:", OUT, "\n")
