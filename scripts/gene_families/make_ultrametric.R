# Ultrametric species tree for CAFE5, mirroring the Teff pangenome repo
# 06_Ultrametric_Species_Tree.sh (ape::chronos, lambda = 1, model "correlated",
# iter.max/eval.max 1e4, tol 1e-6; non-positive branches set to 1e-6). No calibration:
# branch lengths are relative (root depth = 1), not dates.
# Usage: Rscript make_ultrametric.R <rooted OrthoFinder tree> <out.nwk> [tips to drop, comma-sep]
library(ape)
args <- commandArgs(trailingOnly = TRUE)
tree <- read.tree(args[1])
if (!is.rooted(tree)) stop("Input tree is unrooted")
if (length(args) >= 3 && nchar(args[3]) > 0) tree <- drop.tip(tree, strsplit(args[3], ",")[[1]])
tree$edge.length[tree$edge.length <= 0] <- 1e-6
set.seed(1)
ultra <- chronos(tree, lambda = 1, model = "correlated",
                 control = chronos.control(iter.max = 1e4, eval.max = 1e4, tol = 1e-6))
class(ultra) <- "phylo"
ultra$edge.length[ultra$edge.length < 0] <- 0
cat(if (is.ultrametric(ultra, tol = 1e-4)) "OK: ultrametric\n" else "WARNING: not ultrametric\n")
tip_depths <- node.depth.edgelength(ultra)[seq_along(ultra$tip.label)]
cat(sprintf("Tip depth range: %.2e\n", max(tip_depths) - min(tip_depths)))
write.tree(ultra, file = args[2])
