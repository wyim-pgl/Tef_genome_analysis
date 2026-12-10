#!/usr/bin/env Rscript
# (b) Drought-response genes conserved between E. curvula and teff, on MCScan triplets.
# Conserved at time K (K = T2, T3; primary per CLAUDE.md rules):
#   curvula padj<0.05 & |LFC|>=1  AND  teff (A or B homeolog) padj<0.05 & |LFC|>=1 with the
#   same sign, in >= 2 of the 3 teff genotypes.
# Direction = curvula sign.  Enrichment: one-sided Fisher on InterPro/GO (teff A-gene
# annotation), background = triplets tested in curvula and in all 3 genotypes.
# Harvest flag: triplet has a gene in the teff T0-DE union or the curvula T0-DE set;
# enrichment is reported with and without flagged triplets (sensitivity, not correction).
args <- commandArgs(trailingOnly = TRUE)
TRI <- args[1]; DEC <- args[2]; TDE <- args[3]; ANN <- args[4]; HT <- args[5]; OUT <- args[6]
tri <- read.delim(TRI, stringsAsFactors = FALSE)
ec  <- read.csv(DEC, stringsAsFactors = FALSE)
td  <- lapply(setNames(c("D","P37","P55"), c("D","P37","P55")),
              function(g) read.csv(file.path(TDE, paste0("DE_simple_", g, ".csv")), stringsAsFactors = FALSE))
harvT <- readLines(HT)
harvE <- ec$gene[which(ec$padj_T0 < 0.05 & abs(ec$lfc_T0) >= 1)]
ann <- read.delim(ANN, header = FALSE, col.names = c("gene","id","desc"), quote = "", stringsAsFactors = FALSE)
goname <- NULL
flag <- tri$teffA %in% harvT | tri$teffB %in% harvT | tri$ecurv %in% harvE
sig <- function(p, l) !is.na(p) & p < 0.05 & abs(l) >= 1

E <- ec[match(tri$ecurv, ec$gene), ]
tested <- !is.na(E$padj_T3)
for (g in names(td)) { A <- td[[g]][match(tri$teffA, td[[g]]$gene), ]; B <- td[[g]][match(tri$teffB, td[[g]]$gene), ]
  tested <- tested & (!is.na(A$padj_T3) | !is.na(B$padj_T3)) }
cat(sprintf("triplets: %d | tested in curvula and all genotypes: %d | harvest-flagged: %d\n",
            nrow(tri), sum(tested), sum(flag & tested)))

enrich <- function(set, bg, lab) {
  a <- ann[ann$gene %in% tri$teffA[bg], ]
  set <- tri$teffA[set]; bgg <- tri$teffA[bg]; N <- length(bgg); n <- length(set)
  terms <- split(a$gene, a$id); desc <- tapply(a$desc, a$id, `[`, 1); terms <- terms[lengths(terms) >= 5]
  r <- t(vapply(names(terms), function(t) { K <- length(unique(terms[[t]])); k <- length(intersect(terms[[t]], set))
    c(k, K, phyper(k - 1, K, N - K, n, lower.tail = FALSE)) }, numeric(3)))
  out <- data.frame(id = rownames(r), desc = desc[rownames(r)], k = r[,1], K = r[,2],
                    fold = (r[,1]/n)/(r[,2]/N), p = r[,3], stringsAsFactors = FALSE)
  out$padj <- p.adjust(out$p, "BH"); out <- out[order(out$p), ]
  write.csv(out, file.path(OUT, paste0("conserved_enrich_", lab, ".csv")), row.names = FALSE)
  top <- head(out[out$k >= 3, ], 10)
  cat(sprintf("   enrichment %s (n=%d, bg=%d): padj<0.05 %d\n", lab, n, N, sum(out$padj < 0.05)))
  for (i in seq_len(nrow(top))) cat(sprintf("     %-11s %-55s %4d/%5d x%5.1f padj %.1e\n", top$id[i],
                                            substr(top$desc[i], 1, 55), top$k[i], top$K[i], top$fold[i], top$padj[i]))
}

res <- data.frame(tri)
for (k in c("T2", "T3")) {
  le <- E[[paste0("lfc_", k)]]; sE <- sig(E[[paste0("padj_", k)]], le)
  hits <- sapply(td, function(t) {
    A <- t[match(tri$teffA, t$gene), ]; B <- t[match(tri$teffB, t$gene), ]
    la <- A[[paste0("lfc_", k)]]; lb <- B[[paste0("lfc_", k)]]
    (sig(A[[paste0("padj_", k)]], la) & sign(la) == sign(le)) | (sig(B[[paste0("padj_", k)]], lb) & sign(lb) == sign(le)) })
  hits[is.na(hits)] <- FALSE
  cons <- sE & rowSums(hits) >= 2 & tested
  res[[paste0("conserved_", k)]] <- ifelse(cons, ifelse(le > 0, "up", "down"), "")
  cat(sprintf("\n=== %s: curvula DE %d | conserved (>=2/3 genotypes) %d (up %d / down %d) | of which harvest-flagged %d ===\n",
              k, sum(sE & tested), sum(cons), sum(cons & le > 0), sum(cons & le < 0), sum(cons & flag)))
  cat(sprintf("   per genotype support among conserved: D %d, P37 %d, P55 %d\n",
              sum(cons & hits[, "D"]), sum(cons & hits[, "P37"]), sum(cons & hits[, "P55"])))
  for (d in c("up", "down")) {
    s <- cons & (if (d == "up") le > 0 else le < 0)
    enrich(s, tested, paste0(k, "_", d, "_all"))
    enrich(s & !flag, tested & !flag, paste0(k, "_", d, "_noHarvestFlag"))
  }
}
res$harvest_flag <- flag
write.csv(res[res$conserved_T2 != "" | res$conserved_T3 != "", ], file.path(OUT, "conserved_drought_triplets.csv"), row.names = FALSE)
cat("\nwrote:", OUT, "\n")
