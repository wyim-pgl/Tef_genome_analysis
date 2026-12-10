#!/bin/bash
perl /data/gpfs/home/wyim/scratch/bin/miniconda3/envs/geta/bin/pfam_scan.pl -fasta  /data/gpfs/home/wyim/scratch/data/John/Teff/annotation/out.protein.fasta -dir /data/gpfs/home/wyim/scratch/bin/geta/geta_bin/hmmer-3.3.2/ -cpu 64 -outfile pfam.out
