#!/usr/bin/env Rscript
# P55 focus, step 6 (2026-10-07): HEB genotype interaction on clean A/B pairs.
# Same inputs and filters as scripts/hap1_pipeline/heb_p3_simple.R (MIN_TOT 20, MIN_N 48 of 72 or of 71 since rev2,
# >= 2 libraries per cell, clean = |sim_frac - 0.5| < 0.05), but one quasibinomial GLM per pair over all
# 72 libraries:  cbind(A, B) ~ 0 + group + group:drought  (= genotype*time*condition; group = genotype x time).
# Contrasts at T3 on the logit scale: a = P55 - D, b = P55 - P37, c = P55 - (D + P37)/2.
# t-test with the quasi dispersion; BH over tested pairs; v2-lost pairs removed AFTER BH (as heb_v09.R).
# Usage: heb_interaction.R <counts> <AB_pairs> <mapping_bias_csv> <excluded_genes> <outdir> [ncores]
suppressPackageStartupMessages({library(parallel)})
a <- commandArgs(trailingOnly = TRUE)
CNT <- a[1]; AB <- a[2]; SIM <- a[3]; EXCL <- a[4]; OUT <- a[5]; NCORE <- if (length(a) > 5) as.integer(a[6]) else 4L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_TOT <- 20L; MIN_N <- 48L; MIN_CELL <- 2L
G <- c("D", "P37", "P55"); K <- 0:3
cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
cd <- data.frame(genotype = factor(sapply(m, `[`, 2), levels = G),
                 condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 4), levels = as.character(K)), row.names = colnames(cts))
cd$group <- factor(paste(cd$genotype, cd$time, sep = "_"), levels = as.vector(t(outer(G, K, paste, sep = "_"))))
cd$drought <- as.integer(cd$condition == "drought")
cts <- cts[rowSums(cts >= 10) >= 3, ]
pairs <- read.delim(AB, header = FALSE, col.names = c("A", "B"), stringsAsFactors = FALSE)
sim <- read.csv(SIM, stringsAsFactors = FALSE)
sim$key <- paste0(sim$A, "|", sim$B); pairs$key <- paste0(pairs$A, "|", pairs$B)
pairs <- merge(pairs, sim[, c("key", "frac")], by = "key", all.x = TRUE); names(pairs)[names(pairs) == "frac"] <- "sim_frac"
pairs <- pairs[pairs$A %in% rownames(cts) & pairs$B %in% rownames(cts), ]
Am <- cts[pairs$A, , drop = FALSE]; Bm <- cts[pairs$B, , drop = FALSE]
ok <- (Am + Bm) >= MIN_TOT; use <- rowSums(ok) >= MIN_N & !is.na(pairs$sim_frac)
Am <- Am[use, ]; Bm <- Bm[use, ]; ok <- ok[use, ]; pr <- pairs[use, ]
pr$sim_frac <- pmin(pmax(pr$sim_frac, 0.005), 0.995)
excl <- readLines(EXCL); stopifnot(length(excl) == 629)
pr$lost_v2 <- pr$A %in% excl | pr$B %in% excl
idx <- which(abs(pr$sim_frac - 0.5) < 0.05)
cat(sprintf("pairs passing MIN_N: %d | clean: %d (v2-lost %d)\n", nrow(pr), length(idx), sum(pr$lost_v2[idx])))

CON <- list(a = c(P55 = 1, D = -1, P37 = 0), b = c(P55 = 1, D = 0, P37 = -1), c = c(P55 = 1, D = -0.5, P37 = -0.5))
NA_ROW <- rep(NA_real_, 3 + 2 * length(CON) + 1)
fit_pair <- function(i) {
  j <- which(ok[i, ]); d <- droplevels(cd[j, ])
  if (nlevels(d$group) < 12 || any(table(d$group, d$drought) < MIN_CELL)) return(NA_ROW)
  y <- cbind(Am[i, j], Bm[i, j])
  f <- tryCatch(suppressWarnings(glm(y ~ 0 + group + group:drought, data = d, family = quasibinomial)), error = function(e) NULL)
  if (is.null(f) || f$rank < length(f$coefficients) || anyNA(f$coefficients)) return(NA_ROW)
  cf <- f$coefficients; V <- vcov(f)
  nm <- function(g) paste0("group", g, "_3:drought")
  beta <- cf[nm(G)]
  out <- beta
  for (cn in names(CON)) {
    L <- setNames(rep(0, length(cf)), names(cf)); for (g in G) L[nm(g)] <- CON[[cn]][[g]]
    est <- sum(L * cf); se <- sqrt(drop(t(L) %*% V %*% L))
    out <- c(out, est, 2 * pt(-abs(est / se), f$df.residual))
  }
  c(out, f$df.residual)
}
r <- do.call(rbind, mclapply(idx, fit_pair, mc.cores = NCORE))
colnames(r) <- c(paste0("beta_", G, "_T3"), as.vector(t(outer(names(CON), c("est", "p"), function(x, y) paste0(y, "_", x, "_T3")))), "df")
res <- data.frame(pair = pr$key[idx], lost_v2 = pr$lost_v2[idx], r, check.names = FALSE)
tested <- !is.na(res$p_c_T3)
for (cn in names(CON)) { q <- rep(NA, nrow(res)); q[tested] <- p.adjust(res[[paste0("p_", cn, "_T3")]][tested], "BH"); res[[paste0("padj_", cn, "_T3")]] <- q }
write.csv(res, file.path(OUT, "heb_interaction_T3.csv"), row.names = FALSE)
keep <- tested & !res$lost_v2
cat(sprintf("tested (all 24 cells >= %d libraries, full rank): %d; reported after v2-lost removal: %d\n", MIN_CELL, sum(tested), sum(keep)))
rows <- list()
for (cn in names(CON)) {
  q <- res[[paste0("padj_", cn, "_T3")]]; e <- res[[paste0("est_", cn, "_T3")]]
  s <- keep & q < 0.05; tA <- sum(e[s] > 0); n <- sum(s)
  ci <- if (n > 0) binom.test(tA, n)$conf.int * 100 else c(NA, NA)
  bp <- if (n > 0) binom.test(tA, n)$p.value else NA
  rows[[cn]] <- data.frame(contrast = cn, time = "T3", tested = sum(keep), n_padj = n, pct = 100 * n / sum(keep),
                           toward_A = tA, pct_toward_A = if (n) 100 * tA / n else NA, ci_lo = ci[1], ci_hi = ci[2], binom_p = bp)
  cat(sprintf("  (%s) T3 tested %5d | padj<0.05 %5d (%.2f%%) | P55 further toward A %d (%.1f%%, CI %.1f-%.1f, binom p %.2g)\n",
              cn, sum(keep), n, 100 * n / sum(keep), tA, if (n) 100 * tA / n else NA, ci[1], ci[2], bp))
}
write.table(do.call(rbind, rows), file.path(OUT, "heb_interaction_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("done\n")
