#!/usr/bin/env Rscript
# v0.9 reviewer checks, HEB part (2026-10-05). Same inputs, filters and GLMs as
# scripts/hap1_pipeline/heb_v3.R (P2 baseline) and heb_p3_simple.R (P3 simple effects).
#   check 7: baseline HEB (P2, simulation-offset null) in control libraries only, with / without T0 controls;
#            MIN_N scaled to 2/3 of the libraries used (pooled 48/72 -> 24/36, 18/27). Pooled refit = reproduction.
#   check 4b: P3 T3 simple effects after dropping off-flowcell libraries in partial T3 cells
#            (D: DC_3_Rep2; P37: P37_3_Rep1+Rep2, and each alone). Baseline refit per genotype = reproduction.
# v2: pairs containing one of the 629 excluded genes are removed AFTER BH (as in analysis/v2_reruns §6).
# Usage: heb_v09.R <teff_counts> <AB_pairs> <mapping_bias_csv> <excluded_genes> <outdir> [ncores]
suppressPackageStartupMessages({library(parallel)})
a <- commandArgs(trailingOnly = TRUE)
CNT <- a[1]; AB <- a[2]; SIM <- a[3]; EXCL <- a[4]; OUT <- a[5]; NCORE <- if (length(a) > 5) as.integer(a[6]) else 4L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_TOT <- 20L
cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(genotype = factor(sapply(m, `[`, 2), levels = c("D", "P37", "P55")),
  condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
  time = factor(sapply(m, `[`, 4), levels = as.character(0:3)), row.names = colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]
pairs <- read.delim(AB, header = FALSE, col.names = c("A", "B"), stringsAsFactors = FALSE)
sim <- read.csv(SIM, stringsAsFactors = FALSE)
sim$key <- paste0(sim$A, "|", sim$B); pairs$key <- paste0(pairs$A, "|", pairs$B)
pairs <- merge(pairs, sim[, c("key", "frac")], by = "key", all.x = TRUE); names(pairs)[names(pairs) == "frac"] <- "sim_frac"
pairs <- pairs[pairs$A %in% rownames(cts) & pairs$B %in% rownames(cts) & !is.na(pairs$sim_frac), ]
pairs$sim_frac <- pmin(pmax(pairs$sim_frac, 0.005), 0.995)
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
pairs$lost_v2 <- pairs$A %in% excl | pairs$B %in% excl
Am0 <- cts[pairs$A, , drop = FALSE]; Bm0 <- cts[pairs$B, , drop = FALSE]
clean0 <- abs(pairs$sim_frac - 0.5) < 0.05
cat(sprintf("pairs expressed & simulated: %d (v2-lost among them %d)\n", nrow(pairs), sum(pairs$lost_v2)))

ci <- function(x, n) if (n > 0) binom.test(x, n)$conf.int * 100 else c(NA, NA)
p2_rows <- list()
p2 <- function(lab, samp) {
  ns <- length(samp); MIN_N <- as.integer(ceiling(ns * 2 / 3))   # exclude_P37C_1_Rep3: at least two-thirds (48/71, 24/35, 18/26); identical to round() for 72/36/27
  ok <- (Am0[, samp] + Bm0[, samp]) >= MIN_TOT; use <- rowSums(ok) >= MIN_N
  lo <- qlogis(pairs$sim_frac)
  r <- t(vapply(seq_len(nrow(pairs)), function(i) {
    if (!use[i]) return(c(NA, NA)); j <- samp[ok[i, ]]
    f <- try(glm(cbind(Am0[i, j], Bm0[i, j]) ~ 1, family = quasibinomial, offset = rep(lo[i], length(j))), silent = TRUE)
    if (inherits(f, "try-error")) return(c(NA, NA)); s <- summary(f)$coefficients
    c(plogis(s[1, 1] + lo[i]), s[1, 4]) }, numeric(2)))
  tested <- use & !is.na(r[, 2])
  q <- rep(NA, nrow(r)); q[tested] <- p.adjust(r[tested, 2], "BH")      # BH over the v1-equivalent tested set
  keep <- !pairs$lost_v2
  for (sub in c("all", "clean")) for (thr in c(0, 0.10)) {
    s <- keep & tested & (if (sub == "clean") clean0 else TRUE)
    b <- s & q < 0.05; k <- b & abs(r[, 1] - pairs$sim_frac) >= thr
    tA <- sum(r[k, 1] > pairs$sim_frac[k]); n <- sum(k); cc <- ci(tA, n)
    p2_rows[[length(p2_rows) + 1]] <<- data.frame(variant = lab, libs = ns, MIN_N = MIN_N, pairs = sub, dev_thr = thr,
      tested = sum(s), biased = sum(b), n = n, toward_A = tA, pct_A = 100 * tA / max(n, 1), ci_lo = cc[1], ci_hi = cc[2],
      binom_p = if (n) binom.test(tA, n)$p.value else NA)
    cat(sprintf("  P2 %-24s %-5s |dev|>=%.2f tested %5d biased %5d | n %5d toward A %5d (%.2f%%, CI %.2f-%.2f)\n",
                lab, sub, thr, sum(s), sum(b), n, tA, 100 * tA / max(n, 1), cc[1], cc[2]))
  }
  write.csv(data.frame(pair = pairs$key, lost_v2 = pairs$lost_v2, clean = clean0, sim_frac = pairs$sim_frac,
                       A_frac = r[, 1], p = r[, 2], padj = q), file.path(OUT, paste0("P2_", lab, ".csv")), row.names = FALSE)
}
cat("== check 7: baseline HEB ==\n")
p2(paste0("pooled", ncol(cts)), seq_len(ncol(cts)))   # exclude_P37C_1_Rep3: label = n libraries
p2(paste0("control", sum(coldata$condition == "control")), which(coldata$condition == "control"))
p2(paste0("control_noT0_", sum(coldata$condition == "control" & coldata$time != "0")), which(coldata$condition == "control" & coldata$time != "0"))
write.csv(do.call(rbind, p2_rows), file.path(OUT, "check7_baseline_heb.csv"), row.names = FALSE)

# ---- check 4b: P3 simple effects ----
LAB <- c("T0", "T1", "T2", "T3"); TERMS <- paste0("time", 0:3, ":conditiondrought")
MIN_N3 <- 48L
ok72 <- (Am0 + Bm0) >= MIN_TOT; use3 <- rowSums(ok72) >= MIN_N3     # pair set defined on all 72, as heb_p3_simple.R
idx <- which(use3 & clean0)
p3_rows <- list()
p3 <- function(g, drop, lab, min_cell = 2L) {
  s <- which(coldata$genotype == g & !rownames(coldata) %in% drop)
  r <- do.call(rbind, mclapply(idx, function(i) {
    j <- s[ok72[i, s]]; cd <- droplevels(coldata[j, ])
    if (nlevels(cd$condition) < 2 || nlevels(cd$time) < 4 || any(table(cd$condition, cd$time) < min_cell)) return(rep(NA_real_, 2))
    f <- tryCatch(suppressWarnings(glm(cbind(Am0[i, j], Bm0[i, j]) ~ time + time:condition, data = cd, family = quasibinomial)), error = function(e) NULL)
    if (is.null(f)) return(rep(NA_real_, 2)); sc <- summary(f)$coefficients
    if (!TERMS[4] %in% rownames(sc)) return(rep(NA_real_, 2)); sc[TERMS[4], c(1, 4)] }, mc.cores = NCORE))
  t <- !is.na(r[, 2]); q <- rep(NA, nrow(r)); q[t] <- p.adjust(r[t, 2], "BH")
  keep <- !pairs$lost_v2[idx] & t; sg <- keep & q < 0.05; tA <- sum(r[sg, 1] > 0); cc <- ci(tA, sum(sg))
  p3_rows[[length(p3_rows) + 1]] <<- data.frame(genotype = g, variant = lab, dropped = paste(drop, collapse = "+"), min_cell = min_cell,
    tested = sum(keep), n_sig_T3 = sum(sg), pct_sig = 100 * sum(sg) / sum(keep), toward_A = tA,
    pct_A = 100 * tA / max(sum(sg), 1), ci_lo = cc[1], ci_hi = cc[2])
  cat(sprintf("  P3 %-4s %-22s tested %5d | T3 sig %5d (%.1f%%) | toward A %.1f%% (CI %.1f-%.1f)\n", g, lab, sum(keep), sum(sg),
              100 * sum(sg) / sum(keep), 100 * tA / max(sum(sg), 1), cc[1], cc[2]))
  write.csv(data.frame(pair = pairs$key[idx], lost_v2 = pairs$lost_v2[idx], coef_T3 = r[, 1], p_T3 = r[, 2], padj_T3 = q),
            file.path(OUT, paste0("P3_T3_", g, "_", lab, ".csv")), row.names = FALSE)
}
cat("== check 4b: P3 T3 off-flowcell drops ==\n")
p3("D", character(0), "baseline"); p3("D", "DC_3_Rep2", "drop_DC_3_Rep2")
p3("P37", character(0), "baseline")
p3("P37", "P37_3_Rep1", "drop_P37_3_Rep1"); p3("P37", "P37_3_Rep2", "drop_P37_3_Rep2")
p3("P37", c("P37_3_Rep1", "P37_3_Rep2"), "drop_both_mincell1", min_cell = 1L)
write.csv(do.call(rbind, p3_rows), file.path(OUT, "check4b_p3_dropoff.csv"), row.names = FALSE)
cat("done\n")
