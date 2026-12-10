#!/bin/bash
/data/gpfs/home/wyim/scratch/bin/miniconda3/envs/geta/bin/align_and_estimate_abundance.pl --transcripts reference.fasta --seqType fq --left /data/gpfs/home/wyim/scratch/data/John/Teff/annotation/rnaseq/R1.fastq.gz --right  /data/gpfs/home/wyim/scratch/data/John/Teff/annotation/rnaseq/R2.fastq.gz --est_method RSEM --aln_method bowtie --gene_trans_map gene.map --prep_reference --output_dir rsem_outdir --thread_count 64
samtools sort -@ 64 -o sorted.bam rsem_outdir/bowtie.bam
awk '{print $1"\t1\t"$2}' reference.fasta.fai > gene.bed
awk '{print $1"\t"$2}' reference.fasta.fai > transcriptome_chromSizes.txt
bedtools coverage -a gene.bed -b sorted.bam -sorted -g transcriptome_chromSizes.txt > cov.bed
