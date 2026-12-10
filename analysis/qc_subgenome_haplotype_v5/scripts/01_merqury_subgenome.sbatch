#!/bin/bash
#SBATCH --job-name=qcsg_merqury
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --array=1-2
#SBATCH --output=logs/%x_%A_%a.out
# Merqury (non-trio) on the A and B chromosome sets (10 chromosomes each) of one haplotype, run as a
# two-"assembly" Merqury call so the output gives QV and completeness for A, for B, and for A+B ("both").
# Same read db (hifi.k21.meryl, k=21), Meryl 1.4.1 and Merqury 88f37c0 as analysis/assembly_freeze
# (scripts/assembly_freeze/merqury_final.sbatch). Task 1 = hap1 v2, task 2 = hap2 v2.2.
set -euo pipefail
source $HOME/scratch/data/Teff/qc_subgenome_haplotype_v5_20261123/scripts/common.sh
HAP=hap$SLURM_ARRAY_TASK_ID
FA=$H1; P=Teff1H; [ "$HAP" = hap2 ] && { FA=$H2; P=Teff2H; }
O=$W/merqury/$HAP; mkdir -p "$O"; cd "$O"
for g in A B; do
  for i in $(seq 1 10); do echo "$P$i$g"; done > $g.ids
  $WASP/samtools faidx "$FA" $(cat $g.ids) > ${HAP}_$g.fa
  $WASP/samtools faidx ${HAP}_$g.fa
done
sha256sum "$FA" ${HAP}_A.fa ${HAP}_B.fa > fasta.sha256
source "$Q/scripts/qv_environment.sh"
ln -sfn "$Q/evaluation/hifi.k21.meryl" hifi.k21.meryl
printf 'k=21\nreads db=%s\nmode=non-trio\nasm1=%s_A.fa asm2=%s_B.fa\n' "$Q/evaluation/hifi.k21.meryl" $HAP $HAP > parameters.txt
rm -rf ${HAP}_A.meryl ${HAP}_B.meryl
bash "$MERQURY/merqury.sh" hifi.k21.meryl ${HAP}_A.fa ${HAP}_B.fa ${HAP}_AB > merqury.log 2>&1
cat ${HAP}_AB.qv ${HAP}_AB.completeness.stats
test -s ${HAP}_AB.qv && test -s ${HAP}_AB.completeness.stats && echo done > COMPLETE
