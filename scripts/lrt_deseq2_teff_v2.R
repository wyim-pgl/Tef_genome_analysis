#!/usr/bin/env Rscript
# =============================================================================
# Teff drought time-course — corrected DESeq2 analysis (v2)
#
# Replaces timecourse/{D,P37,P55}/ltr_deseq2_teff_*.r, which had three defects:
#
#   R1  |log2FC| >= 1 was applied to results(contrast = c("Condition", x, y)).
#       With Condition:Time in the design that coefficient is the condition
#       effect AT THE REFERENCE LEVEL OF Time (T0), not an average effect.
#       Measured consequence: only 18-22% of genes that are genuinely DE at T3
#       survived into the filtered set, while 39-47% of T0 genes did -- and T0
#       carries no biological signal (drought markers show control/drought = 1.00
#       at T0). The filter diluted real biology 5x and enriched noise 2x.
#
#   R2  reduced = ~Time drops BOTH the Condition main effect and the interaction,
#       so the LRT tested "any condition effect at any time", not "does the
#       drought response change over time". Two distinct questions were conflated.
#
#   R3  Up/Down lists were split at a row offset of a sorted file rather than by
#       sign, putting 23-27% of genes in the wrong list and dropping one gene
#       entirely.
#
# Fixes: LRT is used for SELECTION only; effect sizes and direction come from
# per-timepoint Wald contrasts on a ~Group design. Two LRTs are reported
# separately. Direction is written into the output, never inferred from a filename.
#
# Direction convention (explicit, not alphabetical):
#   Condition is releveled so "control" is the reference.
#   => positive log2FoldChange = HIGHER IN DROUGHT.
#   Verified independently: at T3 dehydrin/P5CS/galactinol are 13-136x higher in
#   the non-"C" group and RBCS/expansin 3-9x lower, so non-"C" = drought.
#
# Usage:
#   Rscript lrt_deseq2_teff_v2.R <counts.tsv> <outdir> [genotype ...]
# =============================================================================

suppressPackageStartupMessages({
  library(DESeq2); library(edgeR)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: lrt_deseq2_teff_v2.R <counts.tsv> <outdir> [genotype ...]")
}
counts_file <- args[[1]]
outdir      <- args[[2]]
genotypes   <- if (length(args) > 2L) args[-(1:2)] else c("D", "P37", "P55")

CPM_MIN        <- 1     # cpm > 1 ...
CPM_MIN_SAMPLES<- 2     # ... in at least this many samples
ROWSUM_MIN     <- 25    # and total count across kept samples
PADJ           <- 0.05
L2FC           <- 1

dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# --- choose the shrinkage estimator ONCE ------------------------------------
# Deciding per contrast (e.g. in a tryCatch around each lfcShrink call) can
# shrink some timepoints and not others, putting non-comparable effect sizes in
# adjacent columns of one table. Decide here, record it, apply it everywhere.
# apeglm cannot be used: it takes `coef`, not `contrast`, and we need arbitrary
# group-vs-group contrasts.
SHRINK <- local({
  if (requireNamespace("ashr", quietly = TRUE)) return("ashr")
  warning("ashr not installed; falling back to DESeq2's \"normal\" shrinkage ",
          "for ALL contrasts. Install ashr for better-behaved estimates.",
          immediate. = TRUE)
  "normal"
})
message("shrinkage estimator: ", SHRINK)

# --- sample metadata ---------------------------------------------------------
# Sample names are "<prefix>_<time>_Rep<n>", prefix = genotype with an optional
# trailing "C" marking the well-watered control (D/DC, P37/P37C, P55/P55C).
# NOTE: a genotype whose own name ends in "C" would be misparsed as control
# samples of a shorter genotype. Only the degenerate prefix "C" is caught below.
# Verified safe for D/DC, P37/P37C, P55/P55C.
parse_samples <- function(nms) {
  parts <- strsplit(nms, "_", fixed = TRUE)
  stopifnot(all(lengths(parts) == 3L))
  prefix <- vapply(parts, `[`, character(1), 1L)
  time   <- vapply(parts, `[`, character(1), 2L)
  rep_   <- vapply(parts, `[`, character(1), 3L)
  is_ctrl  <- grepl("C$", prefix)
  genotype <- sub("C$", "", prefix)
  if (any(genotype == "")) stop("genotype parsed as empty from prefix: ",
                                paste(unique(prefix[genotype == ""]), collapse = ", "))
  data.frame(
    sample    = nms,
    genotype  = genotype,
    condition = factor(ifelse(is_ctrl, "control", "drought"),
                       levels = c("control", "drought")),   # control = reference
    # numeric sort: sort(unique(.)) on character would put "10" before "2"
    time      = factor(time, levels = unique(time)[order(as.numeric(unique(time)))]),
    replicate = rep_,
    stringsAsFactors = FALSE
  )
}

message("reading ", counts_file)
raw <- read.delim(counts_file, check.names = FALSE, comment.char = "#")
gene_ids <- raw[[1]]
mat_all  <- as.matrix(raw[, -1, drop = FALSE])
storage.mode(mat_all) <- "double"
rownames(mat_all) <- gene_ids
meta_all <- parse_samples(colnames(mat_all))

# every genotype must have both conditions at every timepoint, or the
# interaction model is not estimable -- fail loudly rather than silently
check_balance <- function(md, g) {
  tb <- table(md$time, md$condition)
  if (any(tb == 0L)) {
    stop("genotype ", g, ": empty condition x time cell(s):\n",
         paste(capture.output(print(tb)), collapse = "\n"))
  }
  tb
}

run_genotype <- function(g) {
  message("\n=== ", g, " ===")
  keep_cols <- meta_all$genotype == g
  if (!any(keep_cols)) stop("no samples for genotype ", g)
  md  <- meta_all[keep_cols, , drop = FALSE]
  mat <- floor(mat_all[, keep_cols, drop = FALSE])
  md$time <- droplevels(md$time)
  print(check_balance(md, g))

  # --- filtering (same thresholds as v1, applied identically) ----------------
  n0 <- nrow(mat)
  mat <- mat[rowSums(cpm(mat) > CPM_MIN) >= CPM_MIN_SAMPLES, , drop = FALSE]
  mat <- mat[rowSums(mat) >= ROWSUM_MIN, , drop = FALSE]
  message(sprintf("genes: %d -> %d after filtering", n0, nrow(mat)))

  rownames(md) <- md$sample

  # --- (1) LRT, selection only ----------------------------------------------
  dds <- DESeqDataSetFromMatrix(mat, md, design = ~ condition + time + condition:time)

  # Dispersions depend only on the FULL design, so estimate them once and run
  # both LRTs off that fit rather than calling DESeq() twice.
  dds <- estimateSizeFactors(dds)
  dds <- estimateDispersions(dds, quiet = TRUE)
  # LRT-A: any condition effect at any timepoint (drops main effect + interaction)
  resA <- results(nbinomLRT(dds, reduced = ~ time, quiet = TRUE), alpha = PADJ)
  # LRT-B: does the condition effect CHANGE over time (interaction only)
  resB <- results(nbinomLRT(dds, reduced = ~ condition + time, quiet = TRUE), alpha = PADJ)
  # Only $padj/$baseMean are used below. results() on an LRT fit attaches the MLE
  # LFC of an arbitrary model coefficient, which is not a condition effect size.

  # --- (2) per-timepoint Wald effect sizes on a ~group design ----------------
  md$group <- factor(paste(md$condition, md$time, sep = "_"))
  dds2 <- DESeqDataSetFromMatrix(mat, md, design = ~ group)
  dds2 <- DESeq(dds2, quiet = TRUE)

  shrink <- function(ct) {
    if (identical(SHRINK, "none")) results(dds2, contrast = ct, alpha = PADJ)
    else lfcShrink(dds2, contrast = ct, type = SHRINK,
                   quiet = TRUE, alpha = PADJ)
  }

  tps <- levels(md$time)
  per_tp <- lapply(tps, function(tp) {
    ct <- c("group", paste0("drought_", tp), paste0("control_", tp))
    r  <- shrink(ct)                      # positive = higher in drought
    data.frame(log2FC = r$log2FoldChange, padj = r$padj)
  })
  names(per_tp) <- tps

  # --- (3) assemble ----------------------------------------------------------
  tab <- data.frame(
    Geneid      = rownames(mat),
    baseMean    = resA$baseMean,
    LRT_any_padj         = resA$padj,   # condition effect at any time
    LRT_interaction_padj = resB$padj,   # response changes over time
    stringsAsFactors = FALSE
  )
  # Omnibus gates. The per-timepoint Wald tests below are four independent tests
  # per gene; without a joint gate an isolated chance hit at one timepoint would
  # enter the reported lists. NA padj (independent filtering / outliers) = fail.
  tab$LRT_any_sig <- !is.na(resA$padj) & resA$padj < PADJ
  tab$LRT_int_sig <- !is.na(resB$padj) & resB$padj < PADJ
  for (tp in tps) {
    tab[[paste0("log2FC_T", tp)]] <- per_tp[[tp]]$log2FC
    tab[[paste0("padj_T",   tp)]] <- per_tp[[tp]]$padj
    tab[[paste0("dir_T",    tp)]] <- with(per_tp[[tp]], ifelse(
      is.na(padj) | is.na(log2FC) | padj >= PADJ | abs(log2FC) < L2FC, "ns",
      ifelse(log2FC > 0, "up_in_drought", "down_in_drought")))
  }
  write.table(tab, file.path(outdir, sprintf("%s_timecourse_v2_full.tsv", g)),
              sep = "\t", quote = FALSE, row.names = FALSE)

  # Per-timepoint DE lists. Direction comes from that timepoint's own Wald
  # contrast, but membership additionally requires passing an omnibus LRT:
  #   *_anyLRT_*  : gene shows a condition effect somewhere  (LRT-A)
  #   *_intLRT_*  : gene's response changes over time        (LRT-B)
  # The ungated Wald calls remain in the full table as dir_T* for transparency.
  for (tp in tps) {
    d <- tab[[paste0("dir_T", tp)]]
    for (gate in c("anyLRT", "intLRT")) {
      pass <- if (gate == "anyLRT") tab$LRT_any_sig else tab$LRT_int_sig
      for (lab in c("up_in_drought", "down_in_drought")) {
        sel <- tab[which(d == lab & pass),
                   c("Geneid", "baseMean", "LRT_any_padj", "LRT_interaction_padj",
                     paste0(c("log2FC_T", "padj_T"), tp))]
        write.table(sel, file.path(outdir,
                    sprintf("%s_T%s_%s_%s.tsv", g, tp, gate, lab)),
                    sep = "\t", quote = FALSE, row.names = FALSE)
      }
    }
  }

  # --- (4) QC ----------------------------------------------------------------
  de_n  <- vapply(tps, function(tp) sum(tab[[paste0("dir_T", tp)]] != "ns"), integer(1))
  up_n  <- vapply(tps, function(tp) sum(tab[[paste0("dir_T", tp)]] == "up_in_drought"), integer(1))
  gat_n <- vapply(tps, function(tp) sum(tab[[paste0("dir_T", tp)]] != "ns" & tab$LRT_any_sig), integer(1))
  gup_n <- vapply(tps, function(tp) sum(tab[[paste0("dir_T", tp)]] == "up_in_drought" & tab$LRT_any_sig), integer(1))
  qc <- data.frame(
    genotype = g, timepoint = tps,
    DE_wald_only = de_n, up_wald_only = up_n, down_wald_only = de_n - up_n,
    DE = gat_n, up_in_drought = gup_n, down_in_drought = gat_n - gup_n,
    LRT_any = sum(!is.na(tab$LRT_any_padj) & tab$LRT_any_padj < PADJ),
    LRT_interaction = sum(!is.na(tab$LRT_interaction_padj) & tab$LRT_interaction_padj < PADJ),
    shrinkage = SHRINK
  )
  print(qc)
  # T0 is a built-in negative control: drought markers are flat there, so DE at
  # T0 estimates the pipeline's false-positive load. v1 reported 1925-2561.
  message(sprintf("  T0 DE = %d gated (%d ungated)  <- negative control; drought markers are flat at T0, so this estimates the false-positive load (v1: 1925-2561)",
                  gat_n[[1]], de_n[[1]]))
  qc
}

qc_all <- do.call(rbind, lapply(genotypes, run_genotype))
write.table(qc_all, file.path(outdir, "qc_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("\nwrote results to ", normalizePath(outdir))
