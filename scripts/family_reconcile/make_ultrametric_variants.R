# Ultrametric species trees for the CAFE5 robustness variants (2026-10-04).
# Baseline (as in scripts/gene_families/make_ultrametric.R): ape::chronos, lambda = 1,
# model "correlated", on the OrthoFinder STRIDE-rooted tree. Variants:
#   chronos_corr_l1      baseline method (used for the no-Zoysia and TE-filter variants)
#   chronos_clock        chronos, strict-clock model                  (alternative time tree 1)
#   chronoMPL            ape::chronoMPL mean-path-length method; edges < 1e-3 (MPL gives
#                        negative/zero ones) are set to 1e-3 and tips are extended to the
#                        maximum root-tip depth so the tree is exactly ultrametric (alt. tree 2)
#   (chronos lambda=0.1 "relaxed" was tried first and rejected: Dabbi did not converge and the
#    own tree put the tef-curvula split at 0.87 of root depth, older than Oropetium-Zoysia.)
# All trees are rescaled to root depth = 1 (relative ages only; no calibration).
# Usage: Rscript make_ultrametric_variants.R <rooted tree> <out.nwk> <method> [tips to drop]
suppressMessages(library(ape))
args <- commandArgs(trailingOnly = TRUE)
tree <- read.tree(args[1]); method <- args[3]
if (!is.rooted(tree)) stop("Input tree is unrooted")
if (length(args) >= 4 && nchar(args[4]) > 0) tree <- drop.tip(tree, strsplit(args[4], ",")[[1]])
tree$edge.length[tree$edge.length <= 0] <- 1e-6
set.seed(1)
ctl <- chronos.control(iter.max = 1e4, eval.max = 1e4, tol = 1e-6)
ultra <- switch(method,
  chronos_corr_l1 = chronos(tree, lambda = 1, model = "correlated", control = ctl, quiet = TRUE),
  chronos_clock = chronos(tree, lambda = 1, model = "clock", control = ctl, quiet = TRUE),
  chronoMPL = {u <- chronoMPL(multi2di(tree)); u$edge.length[u$edge.length < 1e-3] <- 1e-3
               nd <- node.depth.edgelength(u); tips <- seq_along(u$tip.label); m <- max(nd[tips])
               for (i in tips) { e <- which(u$edge[, 2] == i)
                 u$edge.length[e] <- max(0, u$edge.length[e] + m - nd[i]) }
               u},
  stop("unknown method"))
class(ultra) <- "phylo"
ultra$edge.length[ultra$edge.length < 0] <- 0
d <- max(node.depth.edgelength(ultra)); ultra$edge.length <- ultra$edge.length / d
ultra$node.label <- NULL
if (!is.ultrametric(ultra, tol = 1e-4)) stop("not ultrametric")
td <- node.depth.edgelength(ultra)
ab <- getMRCA(ultra, grep("^Etef.*A$|^Etef.*B$", ultra$tip.label, value = TRUE))
cat(sprintf("%s %s: tef A/B split depth (root=1) %.3f\n", method, args[2], 1 - td[ab]))
write.tree(ultra, file = args[2])
