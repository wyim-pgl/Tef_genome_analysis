#!/usr/bin/env Rscript
# Physical chromosome lengths only; not a structural-variant analysis.
a <- commandArgs(TRUE)
if (length(a) != 3) stop("Usage: plot_chromosome_lengths.R own_lengths.tsv dabbi_lengths.tsv OUT")
read_lengths <- function(path) {
  x <- read.delim(path, header=FALSE, col.names=c("seqid", "bp"), stringsAsFactors=FALSE)
  if (anyDuplicated(x$seqid) || any(!is.finite(x$bp)) || any(x$bp <= 0)) stop("Invalid sequence lengths")
  setNames(x$bp, x$seqid)
}
own <- read_lengths(a[1]); ref <- read_lengths(a[2])
chrs <- unlist(lapply(c("A", "B"), function(s) paste0(1:10, s)))
if (!all(chrs %in% names(ref))) stop("Expected all 20 chromosomes in Dabbi")
for (h in 1:2) if (!all(paste0("Teff", h, "H", chrs) %in% names(own))) stop("Expected all 20 chromosomes per haplotype")
dir.create(a[3], recursive=TRUE, showWarnings=FALSE)
rows <- do.call(rbind, lapply(1:2, function(h) {
  data.frame(haplotype=paste0("hap",h), chromosome=chrs,
    dabbi_bp=unname(ref[chrs]), own_bp=unname(own[paste0("Teff",h,"H",chrs)]))
}))
write.table(rows, file.path(a[3], "chromosome_length_plot_data.tsv"), sep="\t", quote=FALSE, row.names=FALSE)
for (h in 1:2) {
  dat <- rows[rows$haplotype==paste0("hap",h), ]
  draw <- function() {
    par(mfrow=c(2,1), mar=c(2.7,4.3,2.6,0.8), oma=c(1,0,1,0), las=1, family="sans")
    for (sg in c("A","B")) {
      z <- dat[endsWith(dat$chromosome,sg), ]
      mat <- rbind(z$dabbi_bp,z$own_bp)/1e6
      bp <- barplot(mat, beside=TRUE, col=c("#999999","#0072B2"), border=NA,
         names.arg=z$chromosome, ylim=c(0, max(rows$own_bp, rows$dabbi_bp)/1e6*1.2),
         ylab="Chromosome length (Mb)", cex.names=0.9,
         main=paste0("Subgenome ",sg," | Dabbi vs PI-494237 hap",h))
      if (sg=="A") legend("topright", c("Dabbi",paste0("PI-494237 hap",h)),
                          fill=c("#999999","#0072B2"), border=NA, bty="n", horiz=TRUE, cex=0.8)
    }
    mtext("Chromosome-only sequences; size differences do not establish validated structural variants.",
          side=1, outer=TRUE, cex=0.72, line=0)
  }
  base <- file.path(a[3],paste0("chromosome_lengths_hap",h))
  pdf(paste0(base,".pdf"), width=8, height=6, useDingbats=FALSE); draw(); dev.off()
  svg(paste0(base,".svg"), width=8, height=6); draw(); dev.off()
  png(paste0(base,".png"), width=2400, height=1800, res=300); draw(); dev.off()
}
cat("Wrote chromosome length plots and exact plot data to",a[3],"\n")
