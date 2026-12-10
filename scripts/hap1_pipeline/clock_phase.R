#!/usr/bin/env Rscript
# T11: does a harvest-time (phase) shift explain the T0C / P37-T1C light-circadian
# group shift?  Panel fixed BEFORE looking at expression and independent of the
# 1,423-gene set: teff A/B orthologs of core clock genes, assigned by full-length
# reciprocal best DIAMOND hit to rice/Arabidopsis reviewed proteins
# (pronghorn clock/clock_map.sh).  Approximate peak phase in grasses (ZT, 12L:12D-ish):
#   CCA1/LHY ~0-2 (dawn) < PRR73 ~4-6 < PRR37 ~6-8 < PRR95/PRR59 ~8-10 < TOC1, GI ~10-12
#   < ELF3/LUX/ELF4 ~12 (dusk).
# Reading: a pure harvest-time offset between condition groups gives drought-control
# LFCs whose SIGN flips monotonically with phase (e.g. dawn genes one sign, dusk
# genes the other).  Uniform sign or no phase order = no coherent phase shift.
args <- commandArgs(trailingOnly=TRUE); CNT <- args[1]; DE <- args[2]; OUT <- args[3]
panel <- read.table(text="
Teff1H8A_17610 CCA1/LHY 1
Teff1H8B_16760 CCA1/LHY 1
Teff1H4A_12950 PRR73 2
Teff1H4B_12970 PRR73 2
Teff1H5A_00120 PRR37 3
Teff1H5B_00370 PRR37 3
Teff1H2A_21120 PRR95 4
Teff1H2B_19230 PRR95 4
Teff1H6A_04470 PRR59-like 4
Teff1H6B_03330 PRR59-like 4
Teff1H1A_13410 TOC1/PRR1 5
Teff1H1B_13370 TOC1/PRR1 5
Teff1H3A_11740 GI 5
Teff1H3B_11400 GI 5
Teff1H3A_19880 ELF3 6
Teff1H3B_19970 ELF3 6
Teff1H3A_44970 LUX 6
Teff1H3B_44330 LUX 6
Teff1H6A_18520 ELF4-like 6
Teff1H6B_16300 ELF4-like 6", col.names=c("gene","name","phase_rank"), stringsAsFactors=FALSE)

cts <- as.matrix(read.delim(CNT, row.names=1, check.names=FALSE))
lc  <- log2(t(t(cts)/colSums(cts))*1e6 + 1)
cat("panel genes present in count matrix:", sum(panel$gene %in% rownames(cts)), "/", nrow(panel), "\n")
cat("mean log2CPM (all 72):", paste(sprintf("%s=%.1f", panel$name, rowMeans(lc[panel$gene,])), collapse=" "), "\n\n")

res <- list()
for (g in c("D","P37","P55")) {
  x <- read.csv(file.path(DE, paste0("DE_simple_", g, ".csv")), stringsAsFactors=FALSE)
  x <- x[match(panel$gene, x$gene), ]
  for (k in paste0("T", 0:3)) {
    l <- x[[paste0("lfc_",k)]]; p <- x[[paste0("padj_",k)]]
    rho <- suppressWarnings(cor.test(panel$phase_rank, l, method="spearman", exact=FALSE))
    res[[length(res)+1]] <- data.frame(genotype=g, time=k, gene=panel$gene, name=panel$name,
                                       phase_rank=panel$phase_rank, lfc=l, padj=p,
                                       rho_phase=unname(rho$estimate), p_phase=rho$p.value)
  }
}
res <- do.call(rbind, res)
write.csv(res, file.path(OUT, "clock_panel_lfc.csv"), row.names=FALSE)

cat("drought-control log2FC per clock gene (A/B averaged), phase order left->right; * = padj<0.05 in >=1 homeolog\n")
nm <- unique(panel$name)
cat(sprintf("%-4s %-3s %s | spearman(phase, LFC) rho  p\n", "gtyp", "t", paste(sprintf("%10s", nm), collapse="")))
for (g in c("D","P37","P55")) for (k in paste0("T",0:3)) {
  r <- res[res$genotype==g & res$time==k, ]
  v <- sapply(nm, function(n) { i <- r$name==n
    sprintf("%9.2f%s", mean(r$lfc[i], na.rm=TRUE), if (any(r$padj[i] < 0.05, na.rm=TRUE)) "*" else " ") })
  cat(sprintf("%-4s %-3s %s | %+.2f  %.1e\n", g, k, paste(sprintf("%10s", v), collapse=""), r$rho_phase[1], r$p_phase[1]))
}

# per-sample view: dawn (CCA1/LHY) minus dusk (ELF3/LUX/ELF4/GI/TOC1) index, z within genotype
cat("\nper-sample dawn-minus-dusk index (mean z of dawn genes - mean z of dusk genes); higher = earlier-in-day profile\n")
dawn <- panel$gene[panel$phase_rank==1]; dusk <- panel$gene[panel$phase_rank>=5]
for (g in c("D","P37","P55")) {
  s <- grep(paste0("^", g, "C?_"), colnames(lc), value=TRUE)
  m <- lc[c(dawn,dusk), s]; m <- m[apply(m, 1, sd) > 0, , drop=FALSE]   # LUX-B is unexpressed
  z <- t(scale(t(m)))
  idx <- colMeans(z[intersect(dawn,rownames(z)),,drop=FALSE]) - colMeans(z[intersect(dusk,rownames(z)),,drop=FALSE])
  for (k in 0:3) {
    ctl <- grep(paste0("^",g,"C_",k,"_"), s, value=TRUE); dr <- grep(paste0("^",g,"_",k,"_"), s, value=TRUE)
    cat(sprintf("  %-4s T%d  control %s | drought %s\n", g, k,
                paste(sprintf("%+.2f", idx[ctl]), collapse=" "), paste(sprintf("%+.2f", idx[dr]), collapse=" ")))
  }
}
