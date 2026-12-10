#!/usr/bin/env Rscript
# Draw Fig. 4c (all quantified drought marker genes across D, P37, P55, and E. curvula) using pheatmap.
# Outputs a pure vector PDF sized for Fig. 4's bottom panel (180 mm figure width).

args <- commandArgs(trailingOnly = TRUE)
in_tsv  <- if (length(args) >= 1) args[1] else "figures/v5/fig4_design_clock/inputs/marker_genes_all_lfc.tsv"
out_pdf <- if (length(args) >= 2) args[2] else "/mnt/f/scratch/tmp/test_fig3c_v2.pdf"
out_ord <- if (length(args) >= 3) args[3] else ""

suppressPackageStartupMessages({
  library(pheatmap)
  library(gtable)
  library(grid)
})

df <- read.delim(in_tsv, stringsAsFactors = FALSE)
fam_order <- c("Dehydrin", "LEA", "NCED", "HSP20", "P5CS", "LHC", "RBCS")
val_cols <- c(paste0("D_T", 0:3), paste0("P37_T", 0:3), paste0("P55_T", 0:3), paste0("Ecurvula_T", 0:3))
tef_cols <- val_cols[1:12]

ordered_idx <- integer(0)
gaps <- integer(0)
fam_info <- list()
cur <- 0L
is_ec_all <- df$subgenome == "E. curvula"

for (fm in fam_order) {
  tef_rows <- which(df$family == fm & !is_ec_all)
  ec_rows  <- which(df$family == fm &  is_ec_all)
  if (length(tef_rows) >= 3L) {
    hc <- hclust(dist(as.matrix(df[tef_rows, tef_cols])), method = "ward.D2")
    tef_rows <- tef_rows[rev(hc$order)]
  }
  if (length(ec_rows) >= 3L) {
    hc2 <- hclust(dist(as.matrix(df[ec_rows, val_cols[13:16]])), method = "ward.D2")
    ec_rows <- ec_rows[rev(hc2$order)]
  }
  blk <- c(tef_rows, ec_rows)
  ordered_idx <- c(ordered_idx, blk)
  start_i <- cur + 1L
  cur <- cur + length(blk)
  lbl <- if (length(ec_rows) > 0L) {
    sprintf("%s (%d+%d)", fm, length(tef_rows), length(ec_rows))
  } else {
    sprintf("%s (%d)", fm, length(tef_rows))
  }
  fam_info[[fm]] <- list(start = start_i, end = cur, n_tef = length(tef_rows), n_ec = length(ec_rows), label = lbl)
  gaps <- c(gaps, cur)
}
gaps <- gaps[-length(gaps)]

df_ord <- df[ordered_idx, , drop = FALSE]
df_ord$plot_order <- seq_len(nrow(df_ord))
if (nzchar(out_ord)) {
  write.table(df_ord, file = out_ord, sep = "\t", quote = FALSE, row.names = FALSE)
}

mat <- as.matrix(df_ord[, val_cols])
rownames(mat) <- df_ord$gene
mat_c <- pmin(pmax(mat, -6), 6)

ann_row <- data.frame(
  Origin = factor(df_ord$subgenome, levels = c("A", "B", "E. curvula")),
  row.names = rownames(mat)
)
ann_col <- data.frame(
  Line = factor(rep(c("Dessie", "P37", "P55", "E. curvula"), each = 4),
                levels = c("Dessie", "P37", "P55", "E. curvula")),
  row.names = val_cols
)
ann_colors <- list(
  Origin = c("A" = "#4C5B9C", "B" = "#B5523B", "E. curvula" = "#5F9A5B"),
  Line = c("Dessie" = "#C9952B", "P37" = "#3C8C98", "P55" = "#8B5A8C", "E. curvula" = "#5F9A5B")
)

pal <- colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(101)
brks <- seq(-6, 6, length.out = 102)
col_labs <- rep(c("T0", "T1", "T2", "T3"), 4)

ph <- pheatmap(
  mat_c,
  color = pal,
  breaks = brks,
  na_col = "#DADADA",
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  gaps_row = gaps,
  gaps_col = c(4, 8, 12),
  annotation_row = ann_row,
  annotation_col = ann_col,
  annotation_colors = ann_colors,
  annotation_names_row = FALSE,
  annotation_names_col = FALSE,
  labels_col = col_labs,
  show_rownames = FALSE,
  border_color = NA,
  fontsize = 8,
  fontsize_col = 8,
  angle_col = 0,
  legend_breaks = c(-6, -3, 0, 3, 6),
  legend_labels = c("-6", "-3", "0", "+3", "+6"),
  silent = TRUE
)

gt <- ph$gtable
# Remove hairline anti-aliasing seams between adjacent same-colour cells in col_annotation
ca_i <- which(gt$layout$name == "col_annotation")
if (length(ca_i) == 1L && inherits(gt$grobs[[ca_i]], "rect")) {
  gt$grobs[[ca_i]]$gp$col <- gt$grobs[[ca_i]]$gp$fill
  gt$grobs[[ca_i]]$gp$lwd <- 0.3
}
# Separate colorbar (legend) and annotation_legend horizontally to avoid "+6" touching "Line"
leg_i <- which(gt$layout$name == "legend")
ann_leg_i <- which(gt$layout$name == "annotation_legend")
if (length(leg_i) == 1L && length(ann_leg_i) == 1L) {
  gt <- gtable_add_cols(gt, unit(3, "mm"), pos = min(gt$layout$l[leg_i], gt$layout$l[ann_leg_i]))
}

# pheatmap reserves 55 bigpts (col 1) for tree_row and hardcodes matrix col width as sum(1npc, -...);
# replace col 1 with our exact 24-mm label slot, add top 5-mm header row, and set matrix col to 1null + outer pad!
gt$widths[1] <- unit(22, "mm")
mat_col <- gt$layout$l[gt$layout$name == "matrix"]
gt$widths[mat_col] <- unit(1, "null")
# Give 3-mm right pad so annotation_legend labels sit comfortably inside 178-mm width
gt <- gtable_add_cols(gt, unit(3, "mm"), pos = -1)

ann_col_top <- min(gt$layout$t[gt$layout$name == "col_annotation"])
gt <- gtable_add_rows(gt, unit(5, "mm"), pos = ann_col_top - 1L)

mat_row <- gt$layout$t[gt$layout$name == "matrix"]
mat_col <- gt$layout$l[gt$layout$name == "matrix"]
col_ann_row <- gt$layout$t[gt$layout$name == "col_annotation"]

# Build Family (n) labels aligned in the exact matrix cell height:
# Replicate pheatmap's exact vertical gap rule: 4pt (= 4 bigpts) per row gap inside matrix cell height
n_rows <- nrow(mat)
n_gaps <- length(gaps)
gap_npc_note <- n_gaps * (4 / 72)

# Custom grob using current viewport convertHeight('1npc', 'inches') at draw time so exact at any figure height!
famLabelsGrob <- function(fam_order, fam_info, gaps, n_rows) {
  grob(fam_order = fam_order, fam_info = fam_info, gaps = gaps, n_rows = n_rows, cl = "famLabelsGrob")
}
drawDetails.famLabelsGrob <- function(x, recording) {
  H_in <- convertHeight(unit(1, "npc"), "inches", valueOnly = TRUE)
  gap_in <- 4 / 72
  row_h <- (H_in - length(x$gaps) * gap_in) / x$n_rows
  for (fm in x$fam_order) {
    info <- x$fam_info[[fm]]
    g0 <- sum(x$gaps < info$start)
    g1 <- sum(x$gaps < info$end)
    top_d <- (info$start - 1) * row_h + g0 * gap_in
    bot_d <- info$end * row_h + g1 * gap_in
    yc <- H_in - (top_d + bot_d) / 2
    grid.text(
      info$label,
      x = unit(1, "npc") - unit(1.5, "mm"),
      y = unit(yc, "inches"),
      just = c("right", "center"),
      gp = gpar(fontsize = 8, col = "#222222", fontfamily = "Helvetica")
    )
  }
}

gt <- gtable_add_grob(
  gt, famLabelsGrob(fam_order, fam_info, gaps, n_rows),
  t = mat_row, b = mat_row, l = 1, r = 1, clip = "off", name = "family_labels"
)

# Line headers cleanly centered over each 4-column block in exact matrix column width!
colHdrGrob <- function() grob(cl = "colHdrGrob")
drawDetails.colHdrGrob <- function(x, recording) {
  W_in <- convertWidth(unit(1, "npc"), "inches", valueOnly = TRUE)
  gap_in <- 4 / 72
  cw <- (W_in - 3 * gap_in) / 16
  hdrs <- list("Dessie", "P37", "P55", expression(italic("E. curvula")))
  for (gi in 1:4) {
    x0 <- (gi - 1L) * 4 * cw + (gi - 1L) * gap_in
    x1 <- gi * 4 * cw + (gi - 1L) * gap_in
    grid.text(
      hdrs[[gi]],
      x = unit((x0 + x1) / 2, "inches"),
      y = unit(0.2, "npc"),
      just = c("center", "bottom"),
      gp = gpar(fontsize = 8, fontface = "bold", col = "#222222", fontfamily = "Helvetica")
    )
  }
}
gt <- gtable_add_grob(
  gt, colHdrGrob(),
  t = col_ann_row - 1L, b = col_ann_row - 1L, l = mat_col, r = mat_col, clip = "off", name = "line_headers"
)

# Colorbar title directly above legend cell + Missing (NA) swatch below legend
leg_idx <- which(gt$layout$name == "legend")
if (length(leg_idx) == 1L) {
  lt <- gt$layout$t[leg_idx]
  ll <- gt$layout$l[leg_idx]
  gt <- gtable_add_grob(
    gt,
    textGrob(expression(log[2]*"FC"), x = unit(0.35, "npc"), y = unit(0.2, "npc"),
             just = c("center", "bottom"),
             gp = gpar(fontsize = 8, fontface = "bold", col = "#222222", fontfamily = "Helvetica")),
    t = col_ann_row - 1L, b = col_ann_row - 1L, l = ll, r = ll, clip = "off", name = "cbar_title"
  )
}
ann_leg_idx <- which(gt$layout$name == "annotation_legend")
if (length(ann_leg_idx) == 1L) {
  al_l <- gt$layout$l[ann_leg_idx]
  na_grob <- gTree(children = gList(
    rectGrob(x = unit(2, "mm"), y = unit(0.45, "npc"), width = unit(3.2, "mm"), height = unit(3.2, "mm"),
             just = c("left", "center"), gp = gpar(fill = "#DADADA", col = "#8A8A8A", lwd = 0.4)),
    textGrob("Missing / NA", x = unit(6.5, "mm"), y = unit(0.45, "npc"), just = c("left", "center"),
             gp = gpar(fontsize = 8, col = "#222222", fontfamily = "Helvetica"))
  ))
  gt <- gtable_add_grob(gt, na_grob, t = mat_row, b = mat_row, l = al_l, r = al_l, clip = "off", name = "na_swatch")
}

W_mm <- 178
H_mm <- 143
pdf(out_pdf, width = W_mm / 25.4, height = H_mm / 25.4, family = "Helvetica")
grid.newpage()
grid.draw(gt)
dev.off()
