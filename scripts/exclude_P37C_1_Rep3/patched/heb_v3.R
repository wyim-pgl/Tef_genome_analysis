#!/usr/bin/env Rscript
# v3: recompute HEB against the SIMULATED mapping-bias expectation rather than
# against a flat 0.5.
#
# The simulation (uniform reads from every A and B transcript, identical STAR +
# featureCounts pipeline) showed: globally unbiased (A share 0.5005), but
# per-pair sd 0.1055, with 13.4% of pairs deviating >=0.10 and 6.0% >=0.20 under
# a truth of exactly 0.5.  v2 called 5,947 pairs biased at >=0.10 -- simulation
# says ~2,902 pairs can reach that from mapping alone.  So the DIRECTION of v2's
# result is safe (no global skew to inherit) but a large share of the individual
# calls are not.  Two corrections, reported side by side:
#   (a) offset:  logit(sim_frac) as a GLM offset -> tests deviation from what the
#                pipeline recovers on unbiased input, not from 0.5
#   (b) subset:  restrict to pairs the simulation shows are cleanly quantified
suppressPackageStartupMessages({library(DESeq2)})
ARGS <- commandArgs(trailingOnly = TRUE); Q <- ARGS[1]   # exclude_P37C_1_Rep3
AB  <- path.expand("~/scratch/data/Teff/jcvi_AB/AB_homoeolog_pairs.tsv")
SIM <- path.expand("~/scratch/data/Teff/mapbias/mapping_bias_per_pair.csv")
OUT <- ARGS[2]; dir.create(OUT, showWarnings = FALSE, recursive = TRUE)   # exclude_P37C_1_Rep3
MIN_TOT <- 20L; MIN_N <- 48L

cts <- as.matrix(read.delim(file.path(Q,"teff_hap1_counts_s0.tsv"), row.names=1, check.names=FALSE))
mode(cts) <- "integer"
m <- regmatches(colnames(cts), regexec("^(D|P37|P55)(C?)_([0-3])_Rep([123])$", colnames(cts)))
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
cat(sprintf("pairs expressed: %d | with a simulation estimate: %d\n",
            nrow(pairs), sum(!is.na(pairs$sim_frac))))

Am <- cts[pairs$A,,drop=FALSE]; Bm <- cts[pairs$B,,drop=FALSE]
ok <- (Am+Bm) >= MIN_TOT; use <- rowSums(ok) >= MIN_N & !is.na(pairs$sim_frac)
Am<-Am[use,]; Bm<-Bm[use,]; ok<-ok[use,]; pr<-pairs[use,]
# a sim_frac of exactly 0 or 1 has no finite logit; those pairs are unusable
pr$sim_frac <- pmin(pmax(pr$sim_frac, 0.005), 0.995)
cat(sprintf("callable & simulated: %d pairs\n", nrow(pr)))
clean <- abs(pr$sim_frac - 0.5) < 0.05
cat(sprintf("cleanly quantified (|sim-0.5|<0.05): %d (%.1f%%)\n", sum(clean), 100*mean(clean)))

fit1 <- function(i, off) {
  j <- ok[i,]; if (sum(j) < MIN_N) return(c(NA,NA))
  y <- cbind(Am[i,j], Bm[i,j])
  f <- try(glm(y ~ 1, family=quasibinomial, offset=rep(off[i], sum(j))), silent=TRUE)
  if (inherits(f,"try-error")) return(c(NA,NA))
  s <- summary(f)$coefficients
  c(plogis(unname(s[1,1]) + off[i]), unname(s[1,4]))
}
zero <- rep(0, nrow(pr)); lo <- qlogis(pr$sim_frac)

cat("\n=== P2 (a) vs flat 0.5  [v2 behaviour, for comparison] ===\n")
r0 <- t(vapply(seq_len(nrow(pr)), fit1, numeric(2), off=zero))
cat("\n=== P2 (b) vs simulated mapping-bias expectation ===\n")
r1 <- t(vapply(seq_len(nrow(pr)), fit1, numeric(2), off=lo))

report <- function(r, nullfrac, lab, sub=rep(TRUE,nrow(r))) {
  q <- p.adjust(r[,2],"BH"); b <- !is.na(q) & q<0.05 & sub
  cat(sprintf("%s: biased %d / %d\n", lab, sum(b), sum(sub)))
  for (thr in c(0.05,0.10,0.20)) {
    k <- b & abs(r[,1]-nullfrac) >= thr
    tA <- sum(r[k,1] > nullfrac[k]); tB <- sum(r[k,1] < nullfrac[k])
    cat(sprintf("   |dev|>=%.2f : %5d | toward A %5d (%.1f%%) | toward B %5d (%.1f%%)\n",
                thr, sum(k), tA, 100*tA/max(tA+tB,1), tB, 100*tB/max(tA+tB,1)))
  }
}
report(r0, rep(0.5,nrow(r0)), "\n(a) null = 0.5, all pairs")
report(r1, pr$sim_frac,       "\n(b) null = simulation, all pairs")
report(r1, pr$sim_frac,       "\n(c) null = simulation, cleanly-quantified pairs only", clean)
cat("\n[VanBuren 2020 cv. Dabbi: 15,325 / 23,303 biased in >=1 tissue; ~56% toward B]\n")

write.csv(data.frame(pair=pr$key, sim_frac=pr$sim_frac, clean=clean,
                     A_frac_vs_half=r0[,1], p_vs_half=r0[,2],
                     A_frac_vs_sim=r1[,1],  p_vs_sim=r1[,2]),
          file.path(OUT,"P2_HEB_bias_corrected.csv"), row.names=FALSE)

cat("\n=== P3: condition x time interaction, cleanly-quantified pairs only ===\n")
for (g in levels(coldata$genotype)) {
  s <- which(coldata$genotype==g); idx <- which(clean)
  pv <- vapply(idx, function(i) {
    j <- s[ok[i,s]]; if (length(j) < 18) return(NA_real_)
    cd <- droplevels(coldata[j,]); if (nlevels(cd$condition)<2 || nlevels(cd$time)<2) return(NA_real_)
    y <- cbind(Am[i,j], Bm[i,j])
    f1 <- try(glm(y ~ condition*time, data=cd, family=quasibinomial), silent=TRUE)
    f0 <- try(glm(y ~ condition+time, data=cd, family=quasibinomial), silent=TRUE)
    if (inherits(f1,"try-error")||inherits(f0,"try-error")) return(NA_real_)
    a <- try(anova(f0,f1,test="F"), silent=TRUE); if (inherits(a,"try-error")) return(NA_real_)
    a[2, ncol(a)]
  }, numeric(1))
  q <- p.adjust(pv,"BH")
  cat(sprintf("  %-4s interaction padj<0.05: %5d / %5d tested\n", g, sum(q<0.05,na.rm=TRUE), sum(!is.na(q))))
  write.csv(data.frame(pair=pr$key[idx], p=pv, padj=q),
            file.path(OUT, paste0("P3_clean_", g, ".csv")), row.names=FALSE)
}
cat("\nwrote:", OUT, "\n")
