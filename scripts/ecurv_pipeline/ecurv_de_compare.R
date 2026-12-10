#!/usr/bin/env Rscript
# E. curvula DE (same model as teff) + cross-species comparison on MCScan triplets
# (curvula : teff A : teff B).  Rules (CLAUDE.md 2026-09-23): primary = T2/T3 within-time
# drought-control; T0 = comparability check; T1 = early diagnostic; P37 T1 descriptive only.
suppressPackageStartupMessages({library(DESeq2); library(BiocParallel)})
args <- commandArgs(trailingOnly = TRUE)
EC <- args[1]; TRI <- args[2]; TDE <- args[3]; ANN <- args[4]; OUT <- args[5]
register(MulticoreParam(10)); dir.create(OUT, showWarnings = FALSE)
LAB <- paste0("T", 0:3)

# ---- 1. curvula DE ----
cts <- as.matrix(read.delim(EC, row.names = 1, check.names = FALSE)); mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^E(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 4), ncol(cts) == 24)
cd <- data.frame(condition = factor(ifelse(sapply(m, `[`, 2) == "C", "control", "drought"),
                                    levels = c("control", "drought")),
                 time = factor(sapply(m, `[`, 3), levels = as.character(0:3)), row.names = colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]
d <- DESeq(DESeqDataSetFromMatrix(cts, cd, ~ time + time:condition), quiet = TRUE, parallel = TRUE)
rs <- lapply(0:3, function(k) results(d, name = paste0("time", k, ".conditiondrought")))
ec <- data.frame(gene = rownames(d), sapply(rs, `[[`, "log2FoldChange"), sapply(rs, `[[`, "padj"))
names(ec) <- c("gene", paste0("lfc_", LAB), paste0("padj_", LAB))
write.csv(ec, file.path(OUT, "DE_simple_Ecurvula.csv"), row.names = FALSE)
cat(sprintf("curvula genes tested: %d\n", nrow(ec)))
for (k in LAB) {
  s <- which(ec[[paste0("padj_", k)]] < 0.05 & abs(ec[[paste0("lfc_", k)]]) >= 1)
  cat(sprintf("  curvula %s drought-vs-control padj<0.05&|LFC|>=1: %6d (up %d / down %d)\n", k,
              length(s), sum(ec[[paste0("lfc_", k)]][s] > 0), sum(ec[[paste0("lfc_", k)]][s] < 0)))
}

# ---- 2. biological check: dehydrin (IPR000167) via triplets ----
tri <- read.delim(TRI, stringsAsFactors = FALSE)
ann <- read.delim(ANN, header = FALSE, col.names = c("gene", "id", "desc"), quote = "")
deh <- unique(ann$gene[ann$id == "IPR000167"])
dt <- tri[tri$teffA %in% deh | tri$teffB %in% deh, ]
e <- ec[match(dt$ecurv, ec$gene), ]
cat(sprintf("\ndehydrin triplets: %d | curvula median drought-control LFC  T0 %+.2f T1 %+.2f T2 %+.2f T3 %+.2f\n",
            nrow(dt), median(e$lfc_T0, na.rm=TRUE), median(e$lfc_T1, na.rm=TRUE),
            median(e$lfc_T2, na.rm=TRUE), median(e$lfc_T3, na.rm=TRUE)))

# ---- 3. clock panel in curvula (teff clock genes -> curvula via triplets) ----
clock <- c(Teff1H8A_17610 = "CCA1/LHY:dawn", Teff1H4A_12950 = "PRR73", Teff1H5A_00120 = "PRR37",
           Teff1H2A_21120 = "PRR95", Teff1H1A_13410 = "TOC1:dusk", Teff1H3A_11740 = "GI:dusk",
           Teff1H3A_19880 = "ELF3:dusk", Teff1H3A_44970 = "LUX:dusk", Teff1H6A_18520 = "ELF4:dusk")
ck <- tri[tri$teffA %in% names(clock), ]; ck$name <- clock[ck$teffA]
cat(sprintf("\nclock genes with a curvula triplet ortholog: %d / %d\n", nrow(ck), length(clock)))
e <- ec[match(ck$ecurv, ec$gene), ]
for (i in seq_len(nrow(ck)))
  cat(sprintf("  %-14s %-12s LFC T0 %+6.2f  T1 %+6.2f  T2 %+6.2f  T3 %+6.2f\n", ck$name[i], ck$ecurv[i],
              e$lfc_T0[i], e$lfc_T1[i], e$lfc_T2[i], e$lfc_T3[i]))
lc <- log2(t(t(cts) / colSums(cts)) * 1e6 + 1)
dawn <- intersect(ck$ecurv[grepl("dawn", ck$name)], rownames(lc))
dusk <- intersect(ck$ecurv[grepl("dusk", ck$name)], rownames(lc))
if (length(dawn) && length(dusk)) {
  z <- t(scale(t(lc[c(dawn, dusk), ])))
  idx <- colMeans(z[dawn, , drop = FALSE]) - colMeans(z[dusk, , drop = FALSE])
  cat("  curvula dawn-minus-dusk index:\n")
  for (k in 0:3) cat(sprintf("    T%d control %s | drought %s\n", k,
    paste(sprintf("%+.2f", idx[grep(paste0("^EC_", k, "_"), names(idx))]), collapse = " "),
    paste(sprintf("%+.2f", idx[grep(paste0("^E_", k, "_"), names(idx))]), collapse = " ")))
}

# ---- 4. cross-species on triplets ----
cat("\n=== cross-species, triplets with all three genes tested ===\n")
rows <- list()
for (g in c("D", "P37", "P55")) {
  t <- read.csv(file.path(TDE, paste0("DE_simple_", g, ".csv")), stringsAsFactors = FALSE)
  A <- t[match(tri$teffA, t$gene), ]; B <- t[match(tri$teffB, t$gene), ]; E <- ec[match(tri$ecurv, ec$gene), ]
  for (k in c("T1", "T2", "T3")) {
    la <- A[[paste0("lfc_", k)]]; lb <- B[[paste0("lfc_", k)]]; le <- E[[paste0("lfc_", k)]]
    pa <- A[[paste0("padj_", k)]]; pb <- B[[paste0("padj_", k)]]; pe <- E[[paste0("padj_", k)]]
    ok <- is.finite(la) & is.finite(lb) & is.finite(le) & !is.na(pa) & !is.na(pb) & !is.na(pe)
    sig <- function(p, l) p < 0.05 & abs(l) >= 1
    sE <- sig(pe, le) & ok; sA <- sig(pa, la) & ok; sB <- sig(pb, lb) & ok
    concA <- sum(sE & sA & sign(le) == sign(la)); concB <- sum(sE & sB & sign(le) == sign(lb))
    oppA  <- sum(sE & sA & sign(le) != sign(la)); oppB  <- sum(sE & sB & sign(le) != sign(lb))
    # which homeolog tracks curvula more closely, among triplets DE in curvula and in >=1 homeolog
    s3 <- sE & (sA | sB); closerA <- mean(abs(la - le)[s3] < abs(lb - le)[s3])
    r <- data.frame(genotype = g, time = k, n = sum(ok),
      r_EA = cor(le[ok], la[ok], method = "spearman"), r_EB = cor(le[ok], lb[ok], method = "spearman"),
      r_AB = cor(la[ok], lb[ok], method = "spearman"),
      E_sig = sum(sE), A_sig = sum(sA), B_sig = sum(sB),
      conc_EA = concA, opp_EA = oppA, conc_EB = concB, opp_EB = oppB,
      frac_A_closer = closerA, n_closer_test = sum(s3))
    rows[[length(rows) + 1]] <- r
    cat(sprintf("  %-4s %s n=%5d | rho E~A %+.2f E~B %+.2f A~B %+.2f | sig E %4d A %4d B %4d | E&A same %4d opp %3d | E&B same %4d opp %3d | A closer to E %.1f%% (n=%d)%s\n",
                g, k, r$n, r$r_EA, r$r_EB, r$r_AB, r$E_sig, r$A_sig, r$B_sig, concA, oppA, concB, oppB,
                100 * closerA, sum(s3), if (g == "P37" & k == "T1") "  [P37 T1 descriptive]" else ""))
  }
}
write.csv(do.call(rbind, rows), file.path(OUT, "cross_species_triplets.csv"), row.names = FALSE)
cat("\nwrote:", OUT, "\n")
