#!/bin/bash
#SBATCH --job-name=qcsg_laichk
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --output=logs/%x_%j.out
# Checks that the FASTAs behind the existing LAI -mono A/B runs carry the final chromosome sequences
# (per-sequence MD5 of upper-cased sequence; names ignored) and copies the LAI outputs.
#   hap1 LAI: assembly_freeze_20261004/genome_structure_v2_2/lai/h1 (-> v2_reruns_20261004/genome_structure_v2/lai/h1; 03_lai.sh, 05_lai_mono.sh)
#   hap2 LAI: assembly_freeze_20261004/genome_structure_v2_2/lai/h2/h2.fa
set -euo pipefail
source $HOME/scratch/data/Teff/qc_subgenome_haplotype_v5_20261123/scripts/common.sh
PY=$WASP/python3
O=$W/lai; mkdir -p "$O"; cd "$O"; rm -f identity.tsv
L1=$T/assembly_freeze_20261004/genome_structure_v2_2/lai/h1   # symlink -> v2_reruns_20261004/genome_structure_v2/lai/h1 (hap1 v2)
L2=$T/assembly_freeze_20261004/genome_structure_v2_2/lai/h2
for spec in "h1 $L1 $H1 Teff1H" "h2 $L2 $H2 Teff2H"; do
  read a L fin pre <<<"$spec"
  ids=$(for i in $(seq 1 10); do echo $pre${i}A $pre${i}B; done)
  $PY $W/scripts/seq_md5.py $L/$a.fa | sort -k3,3 > $a.lai_input.md5
  $PY $W/scripts/seq_md5.py $fin $ids | sort -k3,3 > $a.final_chr.md5
  n_match=$(join -1 3 -2 3 $a.lai_input.md5 $a.final_chr.md5 | wc -l)
  printf '%s\tlai_input_seqs=%s\tfinal_chromosomes=%s\tidentical_sequences=%s\n' \
    $a $(wc -l < $a.lai_input.md5) $(wc -l < $a.final_chr.md5) $n_match | tee -a identity.tsv
  cp $L/$a.monoA.LAI $L/$a.monoB.LAI $L/$a.perchr.LAI .
  [ -s $L/$a.default.LAI ] && cp $L/$a.default.LAI . || true
done
sha256sum *.LAI > lai.sha256
echo done > COMPLETE
