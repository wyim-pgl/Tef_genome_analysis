#!/usr/bin/env Rscript
# Base graphics only. Every selected anchor is drawn; no downsampling.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop('Usage: plot_synteny.R OUTPUT_DIRECTORY')
out <- args[[1]]
read <- function(name) read.delim(file.path(out, name), check.names=FALSE)
a <- read('anchors.tsv')
spans <- read('chromosome_lengths.tsv')
links <- read('chromosome_links.tsv')
chrs <- c(paste0(1:10, 'A'), paste0(1:10, 'B'))
colors <- c(A='#0072B2', B='#D55E00', cross='#888888')
main <- a[a$same_chr == 1, ]
same <- sum(a$same_subgenome == 1)
counts <- data.frame(stage=c('raw_anchor_rows', 'deduplicated_all_pairs',
                            'same_subgenome_pairs', 'main_exact_chromosome_pairs',
                            'main_excluded_same_subgenome_other_chr',
                            'main_excluded_cross_subgenome', 'supplement_all_pairs'),
                     count=c(sum(read('anchor_summary.tsv')$pairs[1:2]), nrow(a), same,
                             nrow(main), same-nrow(main), nrow(a)-same, nrow(a)))
# Raw count comes from metadata, not a deduplicated summary (base R JSON-free extraction).
metadata <- readLines(file.path(out, 'metadata.json'))
raw_line <- grep('"raw_rows":', metadata, value=TRUE)[1]
counts$count[1] <- as.integer(gsub('[^0-9]', '', raw_line))
write.table(counts, file.path(out, 'plot_filter_counts.tsv'), sep='\t', quote=FALSE, row.names=FALSE)
write.table(main, file.path(out, 'main_dotplot_data.tsv'), sep='\t', quote=FALSE, row.names=FALSE)
qmax <- setNames(spans$length_bp[spans$assembly == 'PI494237_hap1'],
                 spans$chr[spans$assembly == 'PI494237_hap1'])
tmax <- setNames(spans$length_bp[spans$assembly == 'Dabbi'],
                 spans$chr[spans$assembly == 'Dabbi'])
qb <- c(0,cumsum(qmax[chrs]))/1e6
tb <- c(0,cumsum(tmax[chrs]))/1e6
qoffset <- setNames(qb[1:20],chrs)
toffset <- setNames(tb[1:20],chrs)
a$query_cumulative_mb <- qoffset[a$query_chr]+a$query_mid_bp/1e6
a$target_cumulative_mb <- toffset[a$target_chr]+a$target_mid_bp/1e6
write.table(a, file.path(out, 'all_subgenome_dotplot_data.tsv'), sep='\t', quote=FALSE, row.names=FALSE)
write.table(links, file.path(out, 'chromosome_matrix_plot_data.tsv'), sep='\t', quote=FALSE, row.names=FALSE)

save_plot <- function(stem, width, height, draw) {
  for (ext in c('pdf', 'svg', 'png')) {
    path <- file.path(out, paste0(stem, '.', ext))
    if (ext == 'pdf') pdf(path, width=width, height=height, useDingbats=FALSE)
    if (ext == 'svg') svg(path, width=width, height=height)
    if (ext == 'png') png(path, width=width, height=height, units='in', res=120, type='cairo')
    draw()
    dev.off()
  }
}

save_plot('main_same_chromosome_dotplots', 13, 13, function() {
  par(mfrow=c(5,4), mar=c(2.4,2.5,2.0,0.6), oma=c(5.7,3.3,4.8,0.5), mgp=c(1.4,0.4,0), tcl=-0.2)
  # Paired columns place A and B separately, with all 20 exact chromosome pairs.
  order <- as.vector(rbind(paste0(1:10, 'A'), paste0(1:10, 'B')))
  for (chr in order) {
    d <- main[main$query_chr == chr, ]
    plot(d$query_mid_bp/1e6, d$target_mid_bp/1e6,
         xlim=c(0,qmax[chr]/1e6), ylim=c(0,tmax[chr]/1e6),
         pch=16, cex=0.22, col=adjustcolor(colors[substr(chr,nchar(chr),nchar(chr))], 0.4),
         xlab='', ylab='', main=sprintf('%s : %s  (n=%s)', chr, chr, format(nrow(d),big.mark=',')),
         cex.main=0.9, cex.axis=0.8, xaxs='i', yaxs='i')
  }
  mtext('PI-494237 hap1 gene midpoint (Mb)', side=1, outer=TRUE, line=0.9)
  mtext('Dabbi gene midpoint (Mb)', side=2, outer=TRUE, line=1.3)
  mtext('Existing gene-synteny anchors: matched chromosomes', side=3, outer=TRUE, line=2.7, cex=1.35, font=2)
  mtext(sprintf('A:A blue; B:B orange. %s plotted / %s unique pairs; no downsampling.',
                format(nrow(main),big.mark=','), format(nrow(a),big.mark=',')),
        side=3, outer=TRUE, line=1.0, cex=0.92)
  mtext(sprintf('Excluded: %s cross-subgenome + %s same-subgenome, other-chromosome pairs; all shown in supplement.',
                format(nrow(a)-same,big.mark=','), format(same-nrow(main),big.mark=',')),
        side=1, outer=TRUE, line=2.8, cex=0.79)
  mtext('Axes span true FASTA chromosome lengths; unplaced excluded. Many-to-many JCVI anchors, not strict orthologs or validated SV.',
        side=1, outer=TRUE, line=4.0, cex=0.77)
})

same_data <- a[a$same_subgenome == 1, ]
write.table(same_data, file.path(out, 'same_subgenome_cumulative_plot_data.tsv'), sep='\t', quote=FALSE, row.names=FALSE)
save_plot('main_same_subgenome_cumulative', 14, 7.5, function() {
  par(mfrow=c(1,2), mar=c(4,4,4,2.5), oma=c(3.4,0,1,0), mgp=c(2.3,0.5,0))
  for (s in c('A','B')) {
    d <- same_data[same_data$query_subgenome == s, ]
    idx <- if (s == 'A') 1:11 else 11:21
    qbounds <- qb[idx]-qb[idx[1]]
    tbounds <- tb[idx]-tb[idx[1]]
    plot(d$query_cumulative_mb-qb[idx[1]], d$target_cumulative_mb-tb[idx[1]],
         xlim=range(qbounds), ylim=range(tbounds), xaxs='i', yaxs='i',
         pch=16, cex=0.22, col=adjustcolor(colors[s],0.45),
         xlab='PI-494237 hap1 cumulative position (Mb)', ylab='Dabbi cumulative position (Mb)',
         main=sprintf('%s:%s, %s pairs',s,s,format(nrow(d),big.mark=',')))
    axis(3, at=(qbounds[-1]+qbounds[-11])/2, labels=paste0(1:10,s), tick=FALSE, cex.axis=0.65)
    axis(4, at=(tbounds[-1]+tbounds[-11])/2, labels=paste0(1:10,s), tick=FALSE, cex.axis=0.65, las=1)
    abline(v=qbounds,h=tbounds,col='#CCCCCC',lwd=0.5)
  }
  mtext(sprintf('All %s same-subgenome pairs; %s cross-subgenome pairs excluded here and retained in supplement. No downsampling.',
                format(nrow(same_data),big.mark=','),format(nrow(a)-same,big.mark=',')),side=1,outer=TRUE,line=0.6,cex=0.85)
  mtext('True FASTA chromosome boundaries; unplaced excluded. Many-to-many JCVI anchors, not strict orthologs or validated SV.',
        side=1,outer=TRUE,line=2,cex=0.83)
})

save_plot('supplement_all_subgenome_dotplot', 12, 12, function() {
  par(mar=c(6.5,5,5,2.5), mgp=c(2.8,0.6,0))
  col <- ifelse(a$same_subgenome == 0, colors['cross'], colors[a$query_subgenome])
  plot(a$query_cumulative_mb, a$target_cumulative_mb, xlim=range(qb), ylim=range(tb),
       xaxs='i', yaxs='i', pch=16, cex=0.16, col=adjustcolor(col,0.35), axes=FALSE,
       xlab='PI-494237 hap1 cumulative physical position (Mb)',
       ylab='Dabbi cumulative physical position (Mb)',
       main=sprintf('All %s unique JCVI anchor pairs', format(nrow(a),big.mark=',')))
  axis(1, cex.axis=0.75)
  axis(2, las=1, cex.axis=0.75)
  axis(3, at=(qb[-1]+qb[-21])/2, labels=chrs, cex.axis=0.65, tick=FALSE)
  axis(4, at=(tb[-1]+tb[-21])/2, labels=chrs, cex.axis=0.65, tick=FALSE, las=1)
  abline(v=qb, h=tb, col='#CCCCCC', lwd=0.45)
  abline(v=qb[11], h=tb[11], col='black', lwd=1)
  box()
  mtext('A:A blue; B:B orange; cross-subgenome grey.', side=3, line=1.1, cex=0.78)
  mtext('Chromosome boundaries use true FASTA lengths. Order: 1A to 10A, then 1B to 10B. Unplaced sequences excluded.',
        side=1, line=4.3, cex=0.78)
  mtext('All pairs retained; no downsampling. Many-to-many gene-synteny evidence, not strict orthologs or validated SV.',
        side=1, line=5.4, cex=0.78)
})

save_plot('supplement_chromosome_link_matrix', 12, 12, function() {
  par(mar=c(5.3,5,5,1), mgp=c(2.8,0.6,0))
  z <- matrix(0,20,20)
  z[cbind(match(links$query_chr,chrs),match(links$target_chr,chrs))] <- links$anchor_pairs
  pal <- colorRampPalette(c('white','#9ECAE1','#08519C'))(100)
  image(1:20,1:20,log10(z+1), col=pal, axes=FALSE, xlab='PI-494237 hap1 chromosome',
        ylab='Dabbi chromosome', main='All-subgenome chromosome links: exact pair counts', xlim=c(0.5,20.5),ylim=c(0.5,20.5))
  axis(1,1:20,chrs,cex.axis=0.7)
  axis(2,1:20,chrs,las=1,cex.axis=0.7)
  abline(v=seq(0.5,20.5),h=seq(0.5,20.5),col='#CCCCCC',lwd=0.4)
  abline(v=10.5,h=10.5,col='black')
  idx <- which(z>0,arr.ind=TRUE)
  text(idx[,1],idx[,2],labels=z[idx],cex=0.46,col=ifelse(z[idx]>1000,'white','black'))
  box()
  mtext('Cell labels = unique anchor pairs (blank = zero); shading = log10(count + 1), darker is larger.',side=1,line=3.8,cex=0.8)
  mtext('All pairs retained. Existing many-to-many JCVI anchors; not reciprocal orthologs or validated SV.',side=3,line=0.5,cex=0.82)
})
writeLines(capture.output(sessionInfo()), file.path(out,'R_sessionInfo.txt'))
