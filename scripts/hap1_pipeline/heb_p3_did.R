#!/usr/bin/env Rscript
# T6: P3 recomputed as per-timepoint difference-in-differences contrasts.
#
# heb_v3.R tested P3 as an omnibus F test (~condition*time vs ~condition+time).
# That is the same structure as the LRT retired in P1: it pools all three
# interaction terms, so the T0 condition offset (22-29% of the transcriptome in
# DE) leaks into "drought moves the homoeolog ratio".  Here each interaction
# coefficient conditiondrought:timeK (T0 reference) is tested on its own:
#   logit A-share: (drought - control)@TK - (drought - control)@T0
# The mapping-bias offset from heb_v3.R is a per-pair constant, so it cancels in
# every condition contrast and is not needed.  Pair set = heb_v3 "clean" pairs.
suppressPackageStartupMessages({library(parallel)})
Q   <- path.expand("~/scratch/data/Teff/hap1_quant")
AB  <- path.expand("~/scratch/data/Teff/jcvi_AB/AB_homoeolog_pairs.tsv")
SIM <- path.expand("~/scratch/data/Teff/mapbias/mapping_bias_per_pair.csv")
V3  <- path.expand("~/scratch/data/Teff/heb_v3")
OUT <- path.expand("~/scratch/data/Teff/heb_p3_did"); dir.create(OUT, showWarnings = FALSE)
MIN_TOT <- 20L; MIN_N <- 48L; MIN_CELL <- 2L
NCORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))

# ---- identical inputs and filters to heb_v3.R ----
cts <- as.matrix(read.delim(file.path(Q,"teff_hap1_counts_s0.tsv"), row.names=1, check.names=FALSE))
mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
stopifnot(all(lengths(m) == 5))
coldata <- data.frame(
  genotype=factor(sapply(m,`[`,2), levels=c("D","P37","P55")),
  condition=factor(ifelse(sapply(m,`[`,3)=="C","control","drought"), levels=c("control","drought")),
  time=factor(sapply(m,`[`,4), levels=as.character(0:3)),
  row.names=colnames(cts))
cts <- cts[rowSums(cts >= 10) >= 3, ]

pairs <- read.delim(AB, header=FALSE, col.names=c("A","B"), stringsAsFactors=FALSE)
sim   <- read.csv(SIM, stringsAsFactors=FALSE)
sim$key <- paste0(sim$A,"|",sim$B); pairs$key <- paste0(pairs$A,"|",pairs$B)
pairs <- merge(pairs, sim[,c("key","frac")], by="key", all.x=TRUE)
names(pairs)[names(pairs)=="frac"] <- "sim_frac"
pairs <- pairs[pairs$A %in% rownames(cts) & pairs$B %in% rownames(cts), ]
Am <- cts[pairs$A,,drop=FALSE]; Bm <- cts[pairs$B,,drop=FALSE]
ok <- (Am+Bm) >= MIN_TOT; use <- rowSums(ok) >= MIN_N & !is.na(pairs$sim_frac)
Am<-Am[use,]; Bm<-Bm[use,]; ok<-ok[use,]; pr<-pairs[use,]
pr$sim_frac <- pmin(pmax(pr$sim_frac, 0.005), 0.995)
clean <- abs(pr$sim_frac - 0.5) < 0.05
cat(sprintf("callable & simulated: %d | clean: %d  (heb_v3: 16,004 / 13,300)\n",
            nrow(pr), sum(clean)))

TERMS <- c("conditiondrought", paste0("conditiondrought:time", 1:3))
LAB   <- c("T0", "T1", "T2", "T3")   # T0 = condition offset at baseline; T1-3 = DiD
NA_ROW <- c(rep(NA_real_, 8), NA_real_, NA_real_)

fit_pair <- function(i, s) {
  j <- s[ok[i,s]]
  cd <- droplevels(coldata[j,])
  if (nlevels(cd$condition) < 2 || nlevels(cd$time) < 4 ||
      any(table(cd$condition, cd$time) < MIN_CELL)) return(NA_ROW)
  y <- cbind(Am[i,j], Bm[i,j])
  warn <- 0
  f <- withCallingHandlers(
    tryCatch(glm(y ~ condition*time, data=cd, family=quasibinomial), error=function(e) NULL),
    warning=function(w) { warn <<- 1; invokeRestart("muffleWarning") })
  if (is.null(f)) return(NA_ROW)
  s <- summary(f)$coefficients
  if (!all(TERMS %in% rownames(s))) return(NA_ROW)
  c(s[TERMS,1], s[TERMS,4], as.numeric(!f$converged), warn)
}

idx <- which(clean)
summ <- list()
for (g in levels(coldata$genotype)) {
  s <- which(coldata$genotype == g)
  r <- do.call(rbind, mclapply(idx, fit_pair, s=s, mc.cores=NCORE))
  colnames(r) <- c(paste0("coef_",LAB), paste0("p_",LAB), "nonconv", "warn")
  padj <- apply(r[,paste0("p_",LAB)], 2, p.adjust, method="BH")
  colnames(padj) <- paste0("padj_",LAB)
  res <- data.frame(pair=pr$key[idx], r, padj, check.names=FALSE)
  write.csv(res, file.path(OUT, paste0("P3_DiD_", g, ".csv")), row.names=FALSE)

  cat(sprintf("\n=== %s  (tested %d pairs; non-converged %d; any glm warning %d) ===\n",
              g, sum(!is.na(r[,"p_T1"])), sum(r[,"nonconv"]==1, na.rm=TRUE),
              sum(r[,"warn"]==1, na.rm=TRUE)))
  bad <- res$pair[which(r[,"nonconv"]==1 | r[,"warn"]==1)]
  if (length(bad)) cat("  flagged pairs:", paste(head(bad, 20), collapse=", "),
                       if (length(bad) > 20) "..." else "", "\n")
  for (k in LAB) {
    sig <- which(padj[,paste0("padj_",k)] < 0.05)
    tA <- sum(r[sig,paste0("coef_",k)] > 0); tB <- length(sig) - tA
    what <- if (k == "T0") "condition offset @T0 (confound)" else sprintf("DiD %s vs T0", k)
    cat(sprintf("  %-34s padj<0.05: %5d | toward A %5d (%.1f%%) | toward B %5d | median|logit| %.2f\n",
                what, length(sig), tA, 100*tA/max(length(sig),1), tB,
                if (length(sig)) median(abs(r[sig,paste0("coef_",k)])) else NA))
    summ[[length(summ)+1]] <- data.frame(genotype=g, term=k, n_sig=length(sig),
                                         toward_A=tA, toward_B=tB)
  }
  # overlap with the retired omnibus call
  old <- read.csv(file.path(V3, paste0("P3_clean_", g, ".csv")), stringsAsFactors=FALSE)
  old_sig <- old$pair[!is.na(old$padj) & old$padj < 0.05]
  new_sig <- res$pair[rowSums(padj[,paste0("padj_",LAB[2:4])] < 0.05, na.rm=TRUE) > 0]
  cat(sprintf("  any DiD sig: %d | omnibus v3 sig: %d | overlap %d\n",
              length(new_sig), length(old_sig), length(intersect(new_sig, old_sig))))
}
summ <- do.call(rbind, summ)
write.csv(summ, file.path(OUT, "P3_DiD_summary.csv"), row.names=FALSE)

# Biological coherence check (CLAUDE.md rule 4): stress is undetectable at T1 and
# severe at T3, so DiD counts should rise T1 <= T2 <= T3 in every genotype.
cat("\n=== coherence: DiD counts monotone T1<=T2<=T3? ===\n")
for (g in levels(coldata$genotype)) {
  n <- summ$n_sig[summ$genotype==g & summ$term %in% c("T1","T2","T3")]
  cat(sprintf("  %-4s %s  -> %s\n", g, paste(n, collapse=" / "),
              if (all(diff(n) >= 0)) "PASS" else "FAIL"))
}
cat("\nwrote:", OUT, "\n")
