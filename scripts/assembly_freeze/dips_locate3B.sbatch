#!/bin/bash
#SBATCH --job-name=af_dips_loc
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Where is the hap1 3B 7.79-11.31 Mb segment (absent from hap2 3B at the 32l|66l join) in hap2 v2.2?
set -euo pipefail
source "$1/common.sh"
O=$W/dips/locate3B; mkdir -p $O; cd $O
$SAM faidx $H1V2 Teff1H3B:7789564-11305756 > q.fa
$MM -t 8 -cx asm10 --secondary=no $W/v2_2/hap2/PI494237_hap2.v2_2.fa q.fa > q_vs_hap2v22.paf
$MM -t 8 -cx asm10 --secondary=no $V2/hap2/v1.fa q.fa > q_vs_hap2v1.paf
rm q.fa; echo done
