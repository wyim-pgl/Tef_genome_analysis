#!/usr/bin/env Rscript
# T6 follow-up. heb_p3_did.R showed the T0-referenced DiD inherits the T0
# condition offset with flipped sign: 79-85% of T1 DiD calls are also T0-offset
# calls, 100% opposite sign.  Which reference is right depends on what the T0
# offset IS:
#   stable condition-group effect (same trays/plant lots at every harvest)
#       -> offset recurs at T1 with the same sign -> DiD is correct, only noisy
#   per-harvest noise (independent at each timepoint)
#       -> T0 and T1 offsets uncorrelated -> subtracting T0 only adds noise;
#          per-timepoint simple effects are the right quantity, and the T1
#          simple effect (no stress yet) is the empirical null for T2/T3
# Model: y ~ time + time:condition  -> one drought-vs-control logit per timepoint.
suppressPackageStartupMessages({library(parallel)})
ARGS <- commandArgs(trailingOnly = TRUE); Q <- ARGS[1]   # exclude_P37C_1_Rep3
AB  <- path.expand("~/scratch/data/Teff/jcvi_AB/AB_homoeolog_pairs.tsv")
SIM <- path.expand("~/scratch/data/Teff/mapbias/mapping_bias_per_pair.csv")
OUT <- ARGS[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)   # exclude_P37C_1_Rep3
MIN_TOT <- 20L; MIN_N <- 48L; MIN_CELL <- 2L
NCORE <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))

# ---- identical inputs and filters to heb_v3.R / heb_p3_did.R ----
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

LAB <- c("T0","T1","T2","T3")
TERMS <- paste0("time", 0:3, ":conditiondrought")
NA_ROW <- rep(NA_real_, 10)
fit_pair <- function(i, s) {
  j <- s[ok[i,s]]; cd <- droplevels(coldata[j,])
  if (nlevels(cd$condition) < 2 || nlevels(cd$time) < 4 ||
      any(table(cd$condition, cd$time) < MIN_CELL)) return(NA_ROW)
  y <- cbind(Am[i,j], Bm[i,j]); warn <- 0
  f <- withCallingHandlers(
    tryCatch(glm(y ~ time + time:condition, data=cd, family=quasibinomial), error=function(e) NULL),
    warning=function(w) { warn <<- 1; invokeRestart("muffleWarning") })
  if (is.null(f)) return(NA_ROW)
  s <- summary(f)$coefficients
  if (!all(TERMS %in% rownames(s))) return(NA_ROW)
  c(s[TERMS,1], s[TERMS,4], as.numeric(!f$converged), warn)
}

idx <- which(clean); summ <- list()
for (g in levels(coldata$genotype)) {
  s <- which(coldata$genotype == g)
  r <- do.call(rbind, mclapply(idx, fit_pair, s=s, mc.cores=NCORE))
  colnames(r) <- c(paste0("coef_",LAB), paste0("p_",LAB), "nonconv", "warn")
  padj <- apply(r[,paste0("p_",LAB)], 2, p.adjust, method="BH"); colnames(padj) <- paste0("padj_",LAB)
  res <- data.frame(pair=pr$key[idx], r, padj, check.names=FALSE)
  write.csv(res, file.path(OUT, paste0("P3_simple_", g, ".csv")), row.names=FALSE)
  res <- res[!is.na(res$p_T0),]
  cat(sprintf("\n=== %s  (tested %d; non-converged %d; glm warning %d) ===\n", g, nrow(res),
              sum(res$nonconv==1), sum(res$warn==1)))
  for (k in LAB) {
    sg <- res[[paste0("padj_",k)]] < 0.05; tA <- sum(res[[paste0("coef_",k)]][sg] > 0)
    cat(sprintf("  simple drought-vs-control @%s  padj<0.05: %5d (%.1f%%) | toward A %.1f%%\n",
                k, sum(sg), 100*mean(sg), 100*tA/max(sum(sg),1)))
    summ[[length(summ)+1]] <- data.frame(genotype=g, term=k, n_sig=sum(sg), frac=mean(sg),
                                         toward_A=tA, toward_B=sum(sg)-tA)
  }
  # The decisive test: is the T0 offset a stable group effect (recurs at T1) or noise?
  cc <- cor(res[,paste0("coef_",LAB)], method="spearman")
  cat("  spearman r between per-timepoint condition effects:\n")
  cat(sprintf("    T0~T1 %.3f | T0~T2 %.3f | T0~T3 %.3f | T1~T2 %.3f | T1~T3 %.3f | T2~T3 %.3f\n",
              cc[1,2], cc[1,3], cc[1,4], cc[2,3], cc[2,4], cc[3,4]))
  s0 <- res$padj_T0 < 0.05; s1 <- res$padj_T1 < 0.05
  cat(sprintf("    T0-offset pairs also sig @T1: %d / %d, same sign %d\n", sum(s0&s1), sum(s0),
              sum(s0 & s1 & sign(res$coef_T0)==sign(res$coef_T1))))
}
write.csv(do.call(rbind, summ), file.path(OUT, "P3_simple_summary.csv"), row.names=FALSE)
cat("\nwrote:", OUT, "\n")
