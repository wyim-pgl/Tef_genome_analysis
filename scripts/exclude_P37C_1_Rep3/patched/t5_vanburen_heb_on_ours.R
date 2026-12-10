#!/usr/bin/env Rscript
# T5 step 2: apply the VanBuren et al. 2020 (Nat Commun 11:884) HEB definition to
# our hap1 counts, and tally their Source Data on the matched pair set.
#
# Their definition (Methods, PMC7021729): within each atlas sample (tissue, 3
# biological replicates) compare the two homoeologs of every 1:1 pair with the
# DESeq2 Wald test, FDR < 0.05, no effect-size threshold; count significant
# pairs per tissue and pool across tissues (52.3% B). Separately, the sign of
# HEB on mean TPM over all pair x tissue comparisons (56% B, untested).
#
# Our translation: "sample" = one genotype x condition x time group (24 groups x
# 3 replicates). Per group a 6-column pseudo-matrix (A rep1-3, B rep1-3), rows =
# pairs, design ~copy, contrast B vs A (LFC > 0 = toward B). Their exact DESeq2
# design is not recoverable (model 1 names a 'timepoint' term), so variants:
#   V1 lib_copy          per-library size factors (A and B columns of the same
#                        library share one factor, estimated from all 65,658
#                        genes of the 3 libraries), ~copy            [primary, (i)]
#   V2 lib_copy_mapbias  as V1 + per-pair mapping-bias offset via
#                        normalizationFactors: A = sf*2f, B = sf*2(1-f), f =
#                        simulated A read share (mapping_bias_per_pair.csv,
#                        clamped 0.005-0.995 as heb_v3.R)           [primary, (ii)]
#   V3 lib_rep_copy      as V1 with ~rep + copy (replicate pairing)  [sensitivity]
#   V4 mr_copy           DESeq2 median-ratio size factors on the 6 pseudo-columns
#                        (A and B treated as separate samples), ~copy [sensitivity]
# Each variant is fitted separately on (1) all pairs and (2) the matched set
# (step 1), so dispersion fitting and BH use that set only. results() defaults
# (independent filtering, alpha 0.1), significance padj < 0.05.
#
# Usage: Rscript 02_vanburen_heb_on_ours.R REPO_ROOT OUT_DIR WORK_DIR [NCORES]
suppressPackageStartupMessages({
  library(DESeq2); library(data.table); library(GenomicRanges); library(parallel)
})
args <- commandArgs(TRUE)
if (length(args) < 5) stop("usage: REPO_ROOT OUT_DIR WORK_DIR NCORES COUNTS_TSV")   # exclude_P37C_1_Rep3: counts path is an argument
ROOT <- args[1]; OUT <- args[2]; WORK <- args[3]
NC <- if (length(args) >= 4) as.integer(args[4]) else 4L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE); dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
IN <- file.path(ROOT, "analysis/genome_publication/rna_annotation_impact/inputs")
set.seed(20261003)

## ---- inputs ----------------------------------------------------------------
cts <- fread(args[5])   # exclude_P37C_1_Rep3: 71-library matrix (P37C_1_Rep3 removed)
genes <- cts$gene_id; cts <- as.matrix(cts[, -1]); rownames(cts) <- genes
stopifnot(ncol(cts) %in% c(71, 72), !anyDuplicated(genes))   # exclude_P37C_1_Rep3

gtf <- fread(file.path(IN, "ref__HAP1.gtf"), header = FALSE, sep = "\t", quote = "")
gtf <- gtf[V3 == "exon"]
gtf[, gene := sub('.*gene_id "([^"]+)".*', "\\1", V9)]
glen <- sum(width(reduce(split(GRanges(gtf$V1, IRanges(gtf$V4, gtf$V5)), gtf$gene))))
stopifnot(all(genes %in% names(glen)))
glen <- glen[genes]

pairs <- fread(file.path(IN, "jcvi_AB__AB_homoeolog_pairs.tsv"), header = FALSE, col.names = c("A", "B"))
stopifnot(nrow(pairs) == 22486, !anyDuplicated(pairs$A), !anyDuplicated(pairs$B),
          all(pairs$A %in% genes), all(pairs$B %in% genes))
pairs[, key := paste0(A, "|", B)]

sim <- fread(file.path(ROOT, "analysis/heb_inputs/mapping_bias_per_pair.csv"))
sim[, key := paste0(A, "|", B)]
pairs[sim, f := i.frac, on = "key"]
pairs[, f := pmin(pmax(f, 0.005), 0.995)]

matched <- fread(file.path(OUT, "matched_pairs_cov70.tsv"))
pairs[, matched := key %in% paste0(matched$own_A, "|", matched$own_B)]
stopifnot(sum(pairs$matched) == nrow(matched))
cat(sprintf("pairs %d | with mapping-bias f %d | matched %d | matched with f %d\n",
            nrow(pairs), sum(!is.na(pairs$f)), sum(pairs$matched), sum(pairs$matched & !is.na(pairs$f))))

m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
cd <- data.table(sample = colnames(cts), genotype = sapply(m, `[`, 2),
                 condition = ifelse(sapply(m, `[`, 3) == "C", "control", "drought"),
                 time = paste0("T", sapply(m, `[`, 4)), rep = sapply(m, `[`, 5))
cd[, group := paste0(genotype, ifelse(condition == "control", "C", ""), "_", time)]
groups <- unique(cd$group); stopifnot(length(groups) == 24, all(table(cd$group) %in% 2:3))   # exclude_P37C_1_Rep3: P37C_T1 has 2

## ---- DESeq2 per group -------------------------------------------------------
fit_group <- function(g, variant, idx) {
  s <- cd[group == g][order(rep)]
  sf <- estimateSizeFactorsForMatrix(cts[, s$sample])        # per-library, all genes
  M <- cbind(cts[pairs$A[idx], s$sample], cts[pairs$B[idx], s$sample])
  rownames(M) <- pairs$key[idx]
  colnames(M) <- c(paste0("A_", s$rep), paste0("B_", s$rep))
  nr <- nrow(s)   # exclude_P37C_1_Rep3: number of libraries in the group (2 or 3)
  col <- data.frame(copy = factor(rep(c("A", "B"), each = nr), levels = c("A", "B")),
                    rep = factor(rep(s$rep, 2)), row.names = colnames(M))
  keep <- rowSums(M) > 0; M <- M[keep, , drop = FALSE]
  design <- if (variant == "V3_lib_rep_copy") ~ rep + copy else ~ copy
  dds <- DESeqDataSetFromMatrix(M, col, design)
  if (variant == "V2_lib_copy_mapbias") {
    f <- pairs$f[idx][keep]
    nf <- cbind(outer(2 * f, sf), outer(2 * (1 - f), sf))
    dimnames(nf) <- dimnames(M); normalizationFactors(dds) <- nf
  } else if (variant == "V4_mr_copy") {
    dds <- estimateSizeFactors(dds)
  } else {
    sizeFactors(dds) <- rep(unname(sf), 2)
  }
  dds <- DESeq(dds, quiet = TRUE)
  r <- results(dds, contrast = c("copy", "B", "A"))
  data.table(group = g, pair = rownames(r), baseMean = r$baseMean, lfc = r$log2FoldChange,
             pvalue = r$pvalue, padj = r$padj,
             rawB_gt_A = rowSums(M[, nr + seq_len(nr), drop = FALSE]) > rowSums(M[, seq_len(nr), drop = FALSE]),   # exclude_P37C_1_Rep3
             rawA_eq_B = rowSums(M[, nr + seq_len(nr), drop = FALSE]) == rowSums(M[, seq_len(nr), drop = FALSE]))
}
variants <- c("V1_lib_copy", "V2_lib_copy_mapbias", "V3_lib_rep_copy", "V4_mr_copy")
jobs <- CJ(variant = variants, set = c("all", "matched"), group = groups, sorted = FALSE)
cache <- file.path(WORK, "deseq2_calls_long.csv.gz")
if (Sys.getenv("T5_REUSE_CALLS") == "1" && file.exists(cache)) {
  calls <- fread(cmd = paste("gzip -dc", shQuote(cache))); cat("reusing cached DESeq2 calls:", cache, "\n")
} else {
t0 <- Sys.time()
res <- mclapply(seq_len(nrow(jobs)), function(k) {
  j <- jobs[k]
  idx <- if (j$set == "all") seq_len(nrow(pairs)) else which(pairs$matched)
  if (j$variant == "V2_lib_copy_mapbias") idx <- idx[!is.na(pairs$f[idx])]
  out <- fit_group(j$group, j$variant, idx); out[, `:=`(variant = j$variant, set = j$set)]; out
}, mc.cores = NC, mc.preschedule = FALSE)
bad <- vapply(res, inherits, logical(1), "try-error")
if (any(bad)) stop("DESeq2 fits failed: ", paste(which(bad), collapse = ","), "\n", res[[which(bad)[1]]])
calls <- rbindlist(res)
cat(sprintf("fits: %d in %.1f min\n", nrow(jobs), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
fwrite(calls, cache)
}

## ---- scopes ------------------------------------------------------------------
gi <- unique(cd[, .(group, genotype, condition, time)])
scopes <- list(
  control_all12      = gi[condition == "control", group],
  control_noT0C      = gi[condition == "control" & time != "T0", group],
  control_noT0C_noP37T1C = gi[condition == "control" & time != "T0" & !(genotype == "P37" & time == "T1"), group],
  drought_all12      = gi[condition == "drought", group],
  all24              = gi$group,
  all_noT0C          = gi[!(condition == "control" & time == "T0"), group])

cp <- function(x, n) if (n > 0) binom.test(x, n)$conf.int * 100 else c(NA, NA)
# cluster (pair) bootstrap for a ratio pooled over pair x group cells
boot_ratio <- function(nb, n, B = 2000) {
  if (length(n) == 0 || sum(n) == 0) return(c(NA, NA))
  bs <- replicate(B, { i <- sample.int(length(n), replace = TRUE); sum(nb[i]) / sum(n[i]) })
  unname(quantile(bs, c(0.025, 0.975)) * 100)
}

## ---- (A) significant-pair pooling: 52.3% B analogue --------------------------
pooled <- list(); pairlvl <- list(); pergrp <- list()
for (v in variants) for (st in c("all", "matched")) for (sc in names(scopes)) {
  x <- calls[variant == v & set == st & group %in% scopes[[sc]]]
  sig <- x[!is.na(padj) & padj < 0.05]
  nB <- sum(sig$lfc > 0); n <- nrow(sig)
  per_pair <- sig[, .(n = .N, nB = sum(lfc > 0)), by = pair]
  bt <- boot_ratio(per_pair$nB, per_pair$n)
  ci <- cp(nB, n)
  pooled[[length(pooled) + 1]] <- data.table(variant = v, set = st, scope = sc, n_groups = length(scopes[[sc]]),
    pairs_in_set = uniqueN(x$pair), pair_group_tested = sum(!is.na(x$padj)), sig_calls = n, toward_B = nB,
    pct_B = 100 * nB / n, cp_lo = ci[1], cp_hi = ci[2], pairboot_lo = bt[1], pairboot_hi = bt[2])
  tested_pairs <- uniqueN(x[!is.na(padj), pair])
  maj <- per_pair[nB != n - nB]
  ci2 <- cp(sum(maj$nB > maj$n - maj$nB), nrow(maj))
  pairlvl[[length(pairlvl) + 1]] <- data.table(variant = v, set = st, scope = sc,
    pairs_tested = tested_pairs, pairs_biased_ge1 = nrow(per_pair),
    pct_biased = 100 * nrow(per_pair) / tested_pairs,
    consistent_dir = sum(per_pair$nB == 0 | per_pair$nB == per_pair$n),
    reversed_dir = sum(per_pair$nB > 0 & per_pair$nB < per_pair$n),
    majority_pairs = nrow(maj), majority_B = sum(maj$nB > maj$n - maj$nB),
    pct_majority_B = 100 * sum(maj$nB > maj$n - maj$nB) / nrow(maj), cp_lo = ci2[1], cp_hi = ci2[2])
}
for (v in variants) for (st in c("all", "matched")) {
  x <- calls[variant == v & set == st & !is.na(padj) & padj < 0.05]
  pergrp[[length(pergrp) + 1]] <- x[, .(variant = v, set = st, sig = .N, toward_B = sum(lfc > 0),
                                        pct_B = 100 * mean(lfc > 0)), by = group]
}
pooled <- rbindlist(pooled); pairlvl <- rbindlist(pairlvl); pergrp <- rbindlist(pergrp)
fwrite(pooled, file.path(OUT, "sig_pooled_pctB.csv")); fwrite(pairlvl, file.path(OUT, "sig_pair_level.csv"))
fwrite(pergrp, file.path(OUT, "sig_per_group.csv"))

## ---- (B) mean-TPM sign tally: 56% B analogue ---------------------------------
rpk <- cts / (glen / 1e3); tpm <- t(t(rpk) / colSums(rpk) * 1e6)
tally <- list()
for (st in c("all", "matched")) for (sc in names(scopes)) {
  idx <- if (st == "all") seq_len(nrow(pairs)) else which(pairs$matched)
  rows <- list()
  for (g in scopes[[sc]]) {
    s <- cd[group == g, sample]
    tA <- rowMeans(tpm[pairs$A[idx], s]); tB <- rowMeans(tpm[pairs$B[idx], s])
    cA <- rowMeans(cts[pairs$A[idx], s]); cB <- rowMeans(cts[pairs$B[idx], s])
    f <- pairs$f[idx]
    # mapping-bias corrected: divide each copy by its simulated recovery (2f, 2(1-f))
    cAc <- cA / (2 * f); cBc <- cB / (2 * (1 - f)); tAc <- tA / (2 * f); tBc <- tB / (2 * (1 - f))
    rows[[g]] <- data.table(pair = pairs$key[idx],
      tpm_n = tA != tB, tpm_B = tB > tA,
      cnt_n = cA != cB, cnt_B = cB > cA,
      cntc_n = !is.na(f) & cAc != cBc, cntc_B = !is.na(f) & cBc > cAc,
      tpmc_n = !is.na(f) & tAc != tBc, tpmc_B = !is.na(f) & tBc > tAc)
  }
  r <- rbindlist(rows)
  for (met in c("tpm", "cnt", "tpmc", "cntc")) {
    pp <- r[, .(n = sum(get(paste0(met, "_n"))), nB = sum(get(paste0(met, "_B")) & get(paste0(met, "_n")))), by = pair]
    pp <- pp[n > 0]
    ci <- cp(sum(pp$nB), sum(pp$n)); bt <- boot_ratio(pp$nB, pp$n)
    tally[[length(tally) + 1]] <- data.table(source = "ours", metric = met, set = st, scope = sc,
      comparisons = sum(pp$n), toward_B = sum(pp$nB), pct_B = 100 * sum(pp$nB) / sum(pp$n),
      cp_lo = ci[1], cp_hi = ci[2], pairboot_lo = bt[1], pairboot_hi = bt[2])
  }
}
src <- fread(cmd = paste("gzip -dc", shQuote(file.path(OUT, "source_tpm_per_pair.tsv.gz"))))
for (ps in unique(src$pair_set)) {
  for (sc in c("all8", "no_seed")) {
    x <- src[pair_set == ps & A_tpm != B_tpm]
    if (sc == "no_seed") x <- x[!grepl("seed", tissue)]
    pp <- x[, .(n = .N, nB = sum(B_tpm > A_tpm)), by = .(dabbi_A, dabbi_B)]
    ci <- cp(sum(pp$nB), sum(pp$n)); bt <- boot_ratio(pp$nB, pp$n)
    tally[[length(tally) + 1]] <- data.table(source = "VanBuren_source_data", metric = "tpm", set = ps, scope = sc,
      comparisons = sum(pp$n), toward_B = sum(pp$nB), pct_B = 100 * sum(pp$nB) / sum(pp$n),
      cp_lo = ci[1], cp_hi = ci[2], pairboot_lo = bt[1], pairboot_hi = bt[2])
  }
}
tally <- rbindlist(tally); fwrite(tally, file.path(OUT, "sign_tally_pctB.csv"))

## ---- sanity checks -----------------------------------------------------------
p2 <- fread(file.path(ROOT, "analysis/heb_inputs/P2_HEB_bias_corrected.csv"))
p2[, q := p.adjust(p_vs_sim, "BH")]; p2[, qh := p.adjust(p_vs_half, "BH")]
s2 <- p2[q < 0.05]
# documented baseline (resume.md HEB v3 table): |dev| >= 0.10 -> (a) 52.1, (b) 51.5, (c) 52.1 % toward A
shareA <- function(d, fr, nul) 100 * mean(d[[fr]] > nul)
a10 <- p2[qh < 0.05 & abs(A_frac_vs_half - 0.5) >= 0.10]
b10 <- s2[abs(A_frac_vs_sim - sim_frac) >= 0.10]
c10 <- b10[clean == TRUE]
san <- list(
  P2a_half_dev010_pctA = shareA(a10, "A_frac_vs_half", 0.5),
  P2b_sim_dev010_pctA = shareA(b10, "A_frac_vs_sim", b10$sim_frac),
  P2c_sim_clean_dev010_pctA = shareA(c10, "A_frac_vs_sim", c10$sim_frac),
  P2b_sim_nothreshold_pctA = shareA(s2, "A_frac_vs_sim", s2$sim_frac),
  P2b_sim_nothreshold_n_sig = nrow(s2))
# label check: DESeq2 LFC sign must agree with raw summed counts (uncorrected V1)
v1 <- calls[variant == "V1_lib_copy" & set == "all" & !is.na(padj) & padj < 0.05 & !rawA_eq_B]
san$V1_lfc_sign_agrees_raw_pct <- 100 * mean((v1$lfc > 0) == v1$rawB_gt_A)
# direction agreement with our P2 on pairs significant in both (V2, all groups, pair majority)
v2 <- calls[variant == "V2_lib_copy_mapbias" & set == "all" & !is.na(padj) & padj < 0.05,
            .(nB = sum(lfc > 0), n = .N), by = pair][nB != n - nB]
both <- merge(v2, s2[, .(pair, p2_B = A_frac_vs_sim < sim_frac)], by = "pair")
san$V2_vs_P2_direction_agree_pct <- 100 * mean((both$nB > both$n - both$nB) == both$p2_B)
san$V2_vs_P2_pairs_compared <- nrow(both)
san <- data.table(check = names(san), value = unlist(san))
fwrite(san, file.path(OUT, "sanity_checks.csv")); print(san)
exp010 <- c(P2a_half_dev010_pctA = 52.1, P2b_sim_dev010_pctA = 51.5, P2c_sim_clean_dev010_pctA = 52.1)
# exclude_P37C_1_Rep3: P2 is now the 71-library refit, so the 72-library values are reported, not enforced
print(data.table(check = names(exp010), expected_72lib = exp010, observed = san[match(names(exp010), check), value]))
if (san[check == "V1_lfc_sign_agrees_raw_pct", value] < 99) stop("label/sign check failed")

cat("\n== pooled significant calls (52.3% B analogue) ==\n")
print(pooled[scope %in% c("control_all12", "control_noT0C", "all24"), .(variant, set, scope, sig_calls, pct_B = round(pct_B, 2),
             cp = sprintf("%.2f-%.2f", cp_lo, cp_hi), boot = sprintf("%.2f-%.2f", pairboot_lo, pairboot_hi))])
cat("\n== sign tally (56% B analogue) ==\n")
print(tally[scope %in% c("control_all12", "control_noT0C", "all24", "all8", "no_seed"),
            .(source, metric, set, scope, comparisons, pct_B = round(pct_B, 2), boot = sprintf("%.2f-%.2f", pairboot_lo, pairboot_hi))])
writeLines(capture.output(sessionInfo()), file.path(OUT, "sessionInfo.txt"))
