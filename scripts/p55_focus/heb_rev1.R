#!/usr/bin/env Rscript
# P55 focus rev1 (2026-10-07): HEB genotype interaction with fit diagnostics and sensitivity variants.
# Model, inputs and filters as heb_interaction.R (quasibinomial cbind(A, B) ~ 0 + group + group:drought; clean pairs;
# MIN_TOT 20, MIN_N 48 of 72 or of 71 since rev2). New:
#   * per-pair diagnostics: converged, boundary, warning count/text, quasi dispersion, residual df, SE of each contrast;
#   * failed fit = error, rank deficiency, not converged, boundary, or any glm warning (e.g. fitted probabilities 0/1);
#     failed fits are flagged BEFORE BH: padj_<c>_T3 = BH over all tested fits (as before, reproduces job 6190715),
#     padjOK_<c>_T3 = BH over non-failed fits only;
#   * variants (fixed pair universe = pairs tested in the baseline, MIN_CELL 1 so a cell reduced to one library stays
#     estimable): fcadj (+ flowcell), dropoff (6 off-flowcell libraries removed), loo_<lib> (each of the 18 T3 tef
#     libraries removed).
# Usage: heb_rev1.R <counts> <AB_pairs> <mapping_bias_csv> <excluded_genes> <run_ids.tsv> <outdir> [ncores]
suppressPackageStartupMessages({library(parallel)})
a <- commandArgs(trailingOnly = TRUE)
CNT <- a[1]; AB <- a[2]; SIM <- a[3]; EXCL <- a[4]; RUNS <- a[5]; OUT <- a[6]
NCORE <- if (length(a) > 6) as.integer(a[7]) else 4L
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
MIN_TOT <- 20L; MIN_N <- 48L
G <- c("D", "P37", "P55"); K <- 0:3
DROP <- c("DC_0_Rep3", "DC_3_Rep2", "P37_3_Rep1", "P37_3_Rep2", "P55_2_Rep1", "P55_2_Rep2")
cts <- as.matrix(read.delim(CNT, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
cd <- data.frame(genotype = factor(sapply(m, `[`, 2), levels = G),
                 condition = factor(ifelse(sapply(m, `[`, 3) == "C", "control", "drought"), levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 4), levels = as.character(K)), row.names = colnames(cts))
cd$group <- factor(paste(cd$genotype, cd$time, sep = "_"), levels = as.vector(t(outer(G, K, paste, sep = "_"))))
cd$drought <- as.integer(cd$condition == "drought")
fc <- read.delim(RUNS); fc <- setNames(fc$flowcell, fc$sample); stopifnot(all(rownames(cd) %in% names(fc)))
cd$flowcell <- factor(fc[rownames(cd)])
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
nm <- function(g) paste0("group", g, "_3:drought")
COLS <- c(paste0("beta_", G, "_T3"), as.vector(t(outer(names(CON), c("est", "se", "p"), function(x, y) paste0(y, "_", x, "_T3")))),
          "df", "dispersion", "converged", "boundary", "n_warn", "status")
fit_pair <- function(i, libs, min_cell, flowcell) {
  na <- setNames(as.list(rep(NA, length(COLS))), COLS); na$warn <- ""
  j <- which(ok[i, ] & colnames(ok) %in% libs); d <- droplevels(cd[colnames(ok)[j], ])
  if (nlevels(d$group) < 12 || any(table(d$group, d$drought) < min_cell)) { na$status <- "cell_filter"; return(na) }
  y <- cbind(Am[i, colnames(ok)[j]], Bm[i, colnames(ok)[j]])
  fo <- if (flowcell && nlevels(d$flowcell) > 1) y ~ 0 + group + group:drought + flowcell else y ~ 0 + group + group:drought
  w <- character(0)
  f <- tryCatch(withCallingHandlers(glm(fo, data = d, family = quasibinomial),
                                    warning = function(x) { w <<- c(w, conditionMessage(x)); invokeRestart("muffleWarning") }),
                error = function(e) NULL)
  if (is.null(f)) { na$status <- "error"; return(na) }
  cf <- f$coefficients
  # without flowcell: any aliased coefficient = untestable (as heb_interaction.R); with flowcell: aliased flowcell
  # columns are dropped, but every group:drought coefficient must be estimable
  if ((!flowcell && (f$rank < length(cf) || anyNA(cf))) || anyNA(cf[nm(G)])) { na$status <- "rank_deficient"; return(na) }
  cf <- cf[!is.na(cf)]
  V <- vcov(f, complete = FALSE)[names(cf), names(cf)]
  out <- setNames(as.list(cf[nm(G)]), paste0("beta_", G, "_T3"))
  for (cn in names(CON)) {
    L <- setNames(rep(0, length(cf)), names(cf)); for (g in G) L[nm(g)] <- CON[[cn]][[g]]
    est <- sum(L * cf); se <- sqrt(drop(t(L) %*% V %*% L))
    out[[paste0("est_", cn, "_T3")]] <- est; out[[paste0("se_", cn, "_T3")]] <- se
    out[[paste0("p_", cn, "_T3")]] <- 2 * pt(-abs(est / se), f$df.residual)
  }
  disp <- summary(f)$dispersion
  out$df <- f$df.residual; out$dispersion <- disp; out$converged <- f$converged; out$boundary <- f$boundary
  out$n_warn <- length(w); out$warn <- if (length(w)) paste(unique(w), collapse = "; ") else ""
  out$status <- if (!f$converged || f$boundary || length(w) > 0 || !is.finite(disp)) "failed" else "ok"
  out
}

run_variant <- function(lab, libs, min_cell, flowcell, which_pairs) {
  r <- mclapply(which_pairs, fit_pair, libs = libs, min_cell = min_cell, flowcell = flowcell, mc.cores = NCORE)
  r <- do.call(rbind, lapply(r, function(x) as.data.frame(x[c(COLS, "warn")], stringsAsFactors = FALSE)))
  res <- data.frame(pair = pr$key[which_pairs], lost_v2 = pr$lost_v2[which_pairs], r, check.names = FALSE)
  tested <- !is.na(res$p_c_T3); good <- tested & res$status == "ok"
  for (cn in names(CON)) {
    p <- res[[paste0("p_", cn, "_T3")]]
    q <- rep(NA, nrow(res)); q[tested] <- p.adjust(p[tested], "BH"); res[[paste0("padj_", cn, "_T3")]] <- q
    q2 <- rep(NA, nrow(res)); q2[good] <- p.adjust(p[good], "BH"); res[[paste0("padjOK_", cn, "_T3")]] <- q2
  }
  res$variant <- lab
  st <- table(res$status, useNA = "ifany")
  cat(sprintf("== %s: %d libraries | pairs %d | status %s\n", lab, length(libs), nrow(res),
              paste(names(st), st, sep = " ", collapse = ", ")))
  keep <- tested & !res$lost_v2
  for (cn in names(CON)) cat(sprintf("   (%s) padj<0.05 %d (all fits) | %d (failed fits flagged before BH)\n", cn,
                                     sum(keep & res[[paste0("padj_", cn, "_T3")]] < 0.05, na.rm = TRUE),
                                     sum(keep & res[[paste0("padjOK_", cn, "_T3")]] < 0.05, na.rm = TRUE)))
  res
}

all_libs <- rownames(cd)
base <- run_variant("baseline", all_libs, 2L, FALSE, idx)
write.csv(base, file.path(OUT, "heb_rev1_baseline.csv"), row.names = FALSE)
uni <- idx[!is.na(base$p_c_T3)]          # fixed universe for the variants
cat("fixed universe for variants:", length(uni), "pairs\n")
vars <- list(list("fcadj", all_libs, TRUE), list("dropoff", setdiff(all_libs, DROP), FALSE))
for (lib in sort(all_libs[cd$time == "3"])) vars[[length(vars) + 1]] <- list(paste0("loo_", lib), setdiff(all_libs, lib), FALSE)
sens <- lapply(vars, function(v) run_variant(v[[1]], v[[2]], 1L, v[[3]], uni))
sens <- do.call(rbind, sens)
keepcols <- c("variant", "pair", "lost_v2", "status", "converged", "boundary", "n_warn", "dispersion",
              as.vector(t(outer(names(CON), c("est", "se", "p", "padj", "padjOK"), function(x, y) paste0(y, "_", x, "_T3")))))
f <- gzfile(file.path(OUT, "heb_rev1_variants.tsv.gz"), "w")
write.table(sens[, keepcols], f, sep = "\t", quote = FALSE, row.names = FALSE); close(f)
cat("done\n")
