#!/bin/bash
#SBATCH -J f1circos
#SBATCH -p cpu-s2-core-0
#SBATCH -A cpu-s2-pgl-0
#SBATCH -c 1
#SBATCH --mem=16G
#SBATCH -o f1circos_%j.out
~/scratch/bin/conda/conda_envs/teff-tests/bin/python circos_bins_pronghorn.py ~/scratch/data/Teff/hap_pav_final_20261004/inputs out
sha256sum ~/scratch/data/Teff/hap_pav_final_20261004/inputs/{hap1.fa,hap2.fa,h1.fa.out,h2.fa.out,hap1.bed,hap2.bed,h1.idmap.tsv,h2.idmap.tsv} > out/inputs.sha256
