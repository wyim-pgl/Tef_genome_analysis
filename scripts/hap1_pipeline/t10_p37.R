#!/usr/bin/env Rscript
# T10: what is the stable condition-group effect in P37?
# P37 alone has r(T0,T1) > 0 for condition simple effects (HEB +0.27, DE +0.28);
# 1,423 genes are significant with the SAME sign at T0 (pre-drought) and T1.
# Competing explanations, and what each predicts for those genes:
#   (a) growth-batch / tray difference  -> photosynthesis, light, growth, circadian
#   (b) early drought stress            -> dehydrin/LEA/P5CS/galactinol UP in drought
#   (c) genetic heterogeneity between the two seed lots (P37 vs P37C plants are
#       not the same genotype)            -> on/off genes (huge |LFC|), no pathway theme,
#                                          and the same genes do not respond in D/P55
# Enrichment: one-sided Fisher on InterPro domains and flat (unpropagated) GO
# terms from teff.pep.interpro; background = genes tested in P37.
D   <- path.expand("~/scratch/data/Teff/de_simple")
ann <- read.delim(file.path(D, "hap1_annot.tsv"), header=FALSE, col.names=c("gene","id","desc"),
                  stringsAsFactors=FALSE, quote="")
obo <- file.path(D, "go-basic.obo")
goname <- character()
if (file.exists(obo)) {
  l <- readLines(obo); i <- grep("^id: GO:", l)
  goname <- setNames(sub("^name: ", "", l[i+1]), sub("^id: ", "", l[i]))
}
ann$desc[ann$desc == "GO"] <- ifelse(ann$id[ann$desc == "GO"] %in% names(goname),
                                     goname[ann$id[ann$desc == "GO"]], ann$id[ann$desc == "GO"])

rd <- function(g) read.csv(file.path(D, paste0("DE_simple_", g, ".csv")), stringsAsFactors=FALSE)
p37 <- rd("P37"); dd <- rd("D"); p55 <- rd("P55")
bg <- p37$gene[!is.na(p37$padj_T0) & !is.na(p37$padj_T1)]
st <- with(p37, gene[which(padj_T0 < 0.05 & padj_T1 < 0.05 & sign(lfc_T0) == sign(lfc_T1))])
p37i <- p37[match(st, p37$gene), ]
up <- st[p37i$lfc_T0 > 0]; dn <- st[p37i$lfc_T0 < 0]
cat(sprintf("P37 stable genes: %d (drought-up %d / drought-down %d) | background %d\n",
            length(st), length(up), length(dn), length(bg)))

# ---- (c) effect-size profile: genetic on/off differences give huge |LFC| ----
q <- quantile(abs(p37i$lfc_T0), c(.25,.5,.75,.9))
cat(sprintf("|LFC| at T0: q25 %.2f  median %.2f  q75 %.2f  q90 %.2f | |LFC|>=5: %d\n",
            q[1], q[2], q[3], q[4], sum(abs(p37i$lfc_T0) >= 5)))
cat(sprintf("r(lfc_T0, lfc_T1) within stable set: %.2f | slope-free agreement |T1|/|T0| median %.2f\n",
            cor(p37i$lfc_T0, p37i$lfc_T1, method="spearman"), median(abs(p37i$lfc_T1)/abs(p37i$lfc_T0))))
# persist to T2/T3 in P37?  do the same genes move in D / P55 at T0/T1?
for (k in c("T2","T3")) {
  s <- p37i[[paste0("padj_",k)]] < 0.05 & sign(p37i[[paste0("lfc_",k)]]) == sign(p37i$lfc_T0)
  cat(sprintf("  still sig & same sign in P37 @%s: %d / %d\n", k, sum(s, na.rm=TRUE), length(st)))
}
for (g in c("D","P55")) {
  o <- get(if (g=="D") "dd" else "p55"); o <- o[match(st, o$gene), ]
  for (k in c("T0","T1")) {
    s <- o[[paste0("padj_",k)]] < 0.05 & sign(o[[paste0("lfc_",k)]]) == sign(p37i$lfc_T0)
    cat(sprintf("  same genes sig & same sign in %s @%s: %d / %d | r(lfc) %.2f\n", g, k,
                sum(s, na.rm=TRUE), length(st),
                cor(o[[paste0("lfc_",k)]], p37i$lfc_T0, method="spearman", use="complete.obs")))
  }
}

# ---- enrichment ----
ann <- ann[ann$gene %in% bg, ]
enrich <- function(set, lab) {
  terms <- split(ann$gene, ann$id); desc <- tapply(ann$desc, ann$id, `[`, 1)
  terms <- terms[lengths(terms) >= 5]
  N <- length(bg); n <- length(set)
  r <- t(vapply(names(terms), function(t) {
    K <- length(unique(terms[[t]])); k <- length(intersect(terms[[t]], set))
    c(k, K, phyper(k - 1, K, N - K, n, lower.tail=FALSE))
  }, numeric(3)))
  out <- data.frame(id=rownames(r), desc=desc[rownames(r)], k=r[,1], K=r[,2],
                    fold=(r[,1]/n)/(r[,2]/N), p=r[,3], stringsAsFactors=FALSE)
  out$padj <- p.adjust(out$p, "BH"); out <- out[order(out$p), ]
  write.csv(out, file.path(D, paste0("T10_enrich_", lab, ".csv")), row.names=FALSE)
  cat(sprintf("\n--- enrichment: %s (n=%d), padj<0.05: %d ---\n", lab, n, sum(out$padj < 0.05)))
  top <- head(out[out$k >= 3, ], 15)
  for (i in seq_len(nrow(top)))
    cat(sprintf("  %-12s %-60s %4d/%5d  x%.1f  padj %.1e\n", top$id[i], substr(top$desc[i],1,60),
                top$k[i], top$K[i], top$fold[i], top$padj[i]))
}
enrich(up, "P37_stable_droughtUP")
enrich(dn, "P37_stable_droughtDOWN")

# ---- (b) drought marker families: are they already up in P37 drought at T0/T1? ----
fam <- list(dehydrin="IPR000167", LEA="Late embryogenesis|LEA", P5CS="IPR005766|IPR020593",
            galactinol="Galactinol|IPR005574", LHC="IPR022796|IPR001344",
            RBCS="IPR000894", expansin="IPR007118|IPR007112")
cat("\n--- marker families: median LFC (drought-control) per timepoint, genes padj available ---\n")
for (f in names(fam)) {
  gs <- unique(ann$gene[grepl(fam[[f]], ann$id) | grepl(fam[[f]], ann$desc, ignore.case=TRUE)])
  for (g in c("D","P37","P55")) {
    o <- get(c(D="dd", P37="p37", P55="p55")[g]); o <- o[o$gene %in% gs, ]
    cat(sprintf("  %-10s %-4s n=%3d  T0 %+.2f  T1 %+.2f  T2 %+.2f  T3 %+.2f\n", f, g, nrow(o),
                median(o$lfc_T0, na.rm=TRUE), median(o$lfc_T1, na.rm=TRUE),
                median(o$lfc_T2, na.rm=TRUE), median(o$lfc_T3, na.rm=TRUE)))
  }
}
write.csv(p37i, file.path(D, "T10_P37_stable_genes.csv"), row.names=FALSE)
