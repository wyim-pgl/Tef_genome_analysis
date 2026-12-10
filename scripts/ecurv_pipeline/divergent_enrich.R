#!/usr/bin/env Rscript
# Functional profile of the 447 subgenome-divergent conserved T3 triplets (followups.R (3)).
# Background = conserved T3 triplets with an HEB test in >=2 genotypes (the set the 447 were
# drawn from), so enrichment asks "what distinguishes divergent from non-divergent conserved
# responders", not "what responds to drought".  Annotation = InterPro/GO of both homeologs.
args <- commandArgs(trailingOnly = TRUE); OUT <- args[1]; ANN <- args[2]; HEB <- args[3]
div <- read.csv(file.path(OUT, "subgenome_divergent_conserved_T3.csv"), stringsAsFactors = FALSE)
cons <- read.csv(file.path(OUT, "conserved_drought_triplets.csv"), stringsAsFactors = FALSE)
c3 <- cons[cons$conserved_T3 != "", ]; key <- paste0(c3$teffA, "|", c3$teffB)
nt <- rowSums(sapply(c("D","P37","P55"), function(g) { h <- read.csv(file.path(HEB, paste0("P3_simple_", g, ".csv")))
  !is.na(h$padj_T3[match(key, h$pair)]) }))
bg <- c3[nt >= 2, ]
ann <- read.delim(ANN, header = FALSE, col.names = c("gene","id","desc"), quote = "", stringsAsFactors = FALSE)
lab <- function(ids) { a <- ann[ann$gene %in% ids & ann$desc != "GO", ]; tapply(a$desc, a$gene, function(v) paste(unique(v)[1:min(2, length(unique(v)))], collapse = "; ")) }
tag <- function(d) paste0(d$teffA, "|", d$teffB)
gl <- function(d) unique(c(d$teffA, d$teffB))
N <- nrow(bg); n <- nrow(div)
a <- ann[ann$gene %in% gl(bg), ]
pair_of <- setNames(c(tag(bg), tag(bg)), c(bg$teffA, bg$teffB))
a$pair <- pair_of[a$gene]; a <- unique(a[, c("pair", "id", "desc")])
terms <- split(a$pair, a$id); desc <- tapply(a$desc, a$id, `[`, 1); terms <- terms[lengths(terms) >= 5]
dset <- tag(div)
r <- t(vapply(names(terms), function(t) { K <- length(unique(terms[[t]])); k <- length(intersect(terms[[t]], dset))
  c(k, K, phyper(k - 1, K, N - K, n, lower.tail = FALSE)) }, numeric(3)))
res <- data.frame(id = rownames(r), desc = desc[rownames(r)], k = r[,1], K = r[,2], fold = (r[,1]/n)/(r[,2]/N), p = r[,3])
res$padj <- p.adjust(res$p, "BH"); res <- res[order(res$p), ]
write.csv(res, file.path(OUT, "divergent_enrich.csv"), row.names = FALSE)
cat(sprintf("divergent %d vs background %d conserved-and-HEB-testable triplets; terms padj<0.05: %d\n", n, N, sum(res$padj < 0.05)))
top <- head(res[res$k >= 3, ], 12)
for (i in seq_len(nrow(top))) cat(sprintf("  %-11s %-50s %3d/%4d x%4.1f p %.1e padj %.2f\n", top$id[i], substr(top$desc[i],1,50), top$k[i], top$K[i], top$fold[i], top$p[i], top$padj[i]))

# representative genes: largest mean |lfcA - lfcB| across genotypes, harvest-unflagged first
A <- as.matrix(div[, grep("^lfcA_T3_", names(div))]); B <- as.matrix(div[, grep("^lfcB_T3_", names(div))])
div$meanA <- rowMeans(A, na.rm = TRUE); div$meanB <- rowMeans(B, na.rm = TRUE); div$gap <- div$meanA - div$meanB
d <- lab(gl(div)); div$annot <- ifelse(!is.na(d[div$teffA]), d[div$teffA], ifelse(!is.na(d[div$teffB]), d[div$teffB], ""))
rep <- div[!div$harvest_flag, ]; rep <- rep[order(-abs(rep$gap)), ]
cat("\nrepresentative divergent triplets (not harvest-flagged, top |mean LFC_A - LFC_B|):\n")
cat(sprintf("  %-12s %-15s %-15s %-5s curv %6s  A %6s  B %6s  %s\n", "curvula", "teffA", "teffB", "dir", "LFC", "LFC", "LFC", "annotation"))
for (i in seq_len(min(20, nrow(rep)))) with(rep[i, ], cat(sprintf("  %-12s %-15s %-15s %-5s %+6.2f  %+6.2f  %+6.2f  %s\n",
  ecurv, teffA, teffB, conserved_T3, lfc_E_T3, meanA, meanB, substr(annot, 1, 60))))
write.csv(div[order(-abs(div$gap)), ], file.path(OUT, "subgenome_divergent_conserved_T3_annotated.csv"), row.names = FALSE)
