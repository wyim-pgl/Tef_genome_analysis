#!/usr/bin/env Rscript
# (a) E. curvula T2 harvest-time (diel) sensitivity -- same logic as
# scripts/hap1_pipeline/sens_t2_diel.R.  Harvest-sensitive set = curvula T0 DE
# (T0 samples disjoint from T2/T3 -> non-circular).  beta_K = clock-index gap at K /
# gap at T0, from the curvula orthologs (via triplets) of the teff clock panel.
args <- commandArgs(trailingOnly = TRUE); EC <- args[1]; DEC <- args[2]; TRI <- args[3]; OUT <- args[4]
cts <- as.matrix(read.delim(EC, row.names = 1, check.names = FALSE))
lc  <- log2(t(t(cts) / colSums(cts)) * 1e6 + 1)
tri <- read.delim(TRI, stringsAsFactors = FALSE)
dawnT <- "Teff1H8A_17610"
duskT <- c("Teff1H1A_13410", "Teff1H3A_11740", "Teff1H3A_19880", "Teff1H3A_44970", "Teff1H6A_18520")
dawn <- intersect(tri$ecurv[tri$teffA %in% dawnT], rownames(lc))
dusk <- intersect(tri$ecurv[tri$teffA %in% duskT], rownames(lc))
m <- lc[c(dawn, dusk), ]; m <- m[apply(m, 1, sd) > 0, , drop = FALSE]
z <- t(scale(t(m)))
idx <- colMeans(z[intersect(dawn, rownames(z)), , drop = FALSE]) -
       colMeans(z[intersect(dusk, rownames(z)), , drop = FALSE])
gap <- sapply(0:3, function(k) mean(idx[grep(paste0("^E_", k, "_"), names(idx))]) -
                               mean(idx[grep(paste0("^EC_", k, "_"), names(idx))]))
names(gap) <- paste0("T", 0:3); beta <- gap / gap["T0"]
cat(sprintf("curvula clock genes: dawn %d, dusk %d\n", length(dawn), length(dusk)))
cat(sprintf("clock-index gap (drought-control): %s\nbeta: %s\n",
            paste(sprintf("%s %+.2f", names(gap), gap), collapse = " "),
            paste(sprintf("%s %+.2f", names(beta)[-1], beta[-1]), collapse = " ")))

x <- read.csv(DEC, stringsAsFactors = FALSE)
own <- which(x$padj_T0 < 0.05 & abs(x$lfc_T0) >= 1)
cat(sprintf("harvest-sensitive set (curvula T0 DE): %d genes\n\n", length(own)))
rows <- list()
for (k in c("T1", "T2", "T3")) {
  y <- x[[paste0("lfc_", k)]][own]; x0 <- x$lfc_T0[own]; ok <- is.finite(y) & is.finite(x0)
  f <- lm(y[ok] ~ x0[ok]); ci <- confint(f)[2, ]
  p <- x[[paste0("padj_", k)]]; l <- x[[paste0("lfc_", k)]]
  s <- !is.na(p) & p < 0.05 & abs(l) >= 1; ex <- seq_len(nrow(x)) %in% own
  adj <- l - beta[k] * x$lfc_T0; sa <- s & is.finite(adj) & abs(adj) >= 1
  cat(sprintf("%s slope %+.3f [%+.3f,%+.3f] | clock beta %+.3f%s\n    DE all %d | excl set %d (%+.1f%%) | rough adj %d (%+.1f%%)\n",
              k, coef(f)[2], ci[1], ci[2], beta[k], if (k == "T3") "  (T3 clock confounded with drought)" else "",
              sum(s), sum(s & !ex), 100 * (sum(s & !ex) - sum(s)) / sum(s), sum(sa), 100 * (sum(sa) - sum(s)) / sum(s)))
  rows[[k]] <- data.frame(time = k, beta = beta[k], slope = coef(f)[2], all = sum(s),
                          excl_harvest_set = sum(s & !ex), rough_adjusted = sum(sa))
}
write.csv(do.call(rbind, rows), file.path(OUT, "ecurv_sens_T2_diel.csv"), row.names = FALSE)
