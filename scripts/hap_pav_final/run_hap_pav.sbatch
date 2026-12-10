#!/bin/bash
#SBATCH --job-name=hap_pav_final
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# hap1 <-> hap2 gene-content reconciliation on the final assembly (hap1 v2 + hap2 v2.2).
# Usage: sbatch run_hap_pav.sbatch <workdir> <script_dir>   (read-only on assemblies/annotation)
set -euo pipefail
WD=$1; SD=$2
T=$HOME/scratch/data/Teff
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$E/wasp/bin:$PATH
MP=$E/pgre/bin/miniprot
G=$T/assembly_freeze_20261004/genome_structure_v2_2
mkdir -p $WD/inputs $WD/aln $WD/h1 $WD/h2; cd $WD
I=$WD/inputs
ln -sf $T/assembly_v2/hap1/PI494237_hap1.v2.fa $I/hap1.fa
ln -sf $T/assembly_v2/hap1/PI494237_hap1.v2.fa.fai $I/hap1.fa.fai
ln -sf $T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa $I/hap2.fa
ln -sf $T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa.fai $I/hap2.fa.fai
ln -sf $T/assembly_v2/hap1/lift/jcvi_pair.HAP1.v2.bed $I/hap1.bed
ln -sf $T/assembly_freeze_20261004/v2_2/hap2/jcvi_pair.HAP2.v2_2.bed $I/hap2.bed
ln -sf $T/assembly_v2/hap1/lift/PI494237_hap1.v2.source_annotation.gff3 $I/hap1.gff3
ln -sf $T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.source_annotation.gff3 $I/hap2.gff3
for h in 1 2; do
  ln -sf $G/inputs/h$h.idmap.tsv $I/h$h.idmap.tsv
  ln -sfn $G/struct/h$h/trf $I/trf_h$h
  ln -sf $G/lai/h$h/h$h.fa.out $I/h$h.fa.out
  ln -sf $T/busco_haps/hap${h}_busco/run_poales_odb10/full_table.tsv $I/busco_h$h.tsv
  ln -sf $T/busco_haps/hap$h.pep $I/hap$h.pep
done
ln -sf $T/jcvi_pair/HAP1.HAP2.last $I/HAP1.HAP2.last
ln -sf $T/jcvi_pair/HAP1.bed $I/v1_HAP1.bed
ln -sf $T/pav/hap1_no_hit.txt $I/v1_hap1_no_hit.txt
sha256sum $I/hap1.fa $I/hap2.fa > inputs_sha256.txt
minimap2 --version; paftools.js version 2>/dev/null || true; $MP --version

python3 $SD/hap_pav.py defA $WD

# whole-chromosome alignments, both directions (v1 div20 settings: asm5 --cs=long)
for n in 1 2 3 4 5 6 7 8 9 10; do for sg in A B; do
  c1=Teff1H$n$sg; c2=Teff2H$n$sg
  samtools faidx $I/hap1.fa $c1 > aln/$c1.fa; samtools faidx $I/hap2.fa $c2 > aln/$c2.fa
  samtools faidx aln/$c1.fa; samtools faidx aln/$c2.fa
  minimap2 -cx asm5 --cs=long -t 16 aln/$c1.fa aln/$c2.fa 2> aln/h1_$c1.mm.err | sort -k6,6 -k8,8n > aln/h1_$c1.paf
  paftools.js call -f aln/$c1.fa aln/h1_$c1.paf 2> aln/h1_$c1.log > aln/h1_$c1.vcf
  minimap2 -cx asm5 --cs=long -t 16 aln/$c2.fa aln/$c1.fa 2> aln/h2_$c2.mm.err | sort -k6,6 -k8,8n > aln/h2_$c2.paf
  paftools.js call -f aln/$c2.fa aln/h2_$c2.paf 2> aln/h2_$c2.log > aln/h2_$c2.vcf
  rm -f aln/$c1.fa* aln/$c2.fa*
done; done

for d in h1 h2; do
  python3 $SD/hap_pav.py align-stats $WD $d
  python3 $SD/hap_pav.py prep $WD $d
done
# miniprot of non-aligned genes' primary proteins against the whole other haplotype
$MP -t 16 -d h1/target_hap2.mpi $I/hap2.fa
$MP -t 16 -d h2/target_hap1.mpi $I/hap1.fa
seqkit grep -f h1/miniprot_candidates.txt $I/hap1.pep > h1/cand.faa
seqkit grep -f h2/miniprot_candidates.txt $I/hap2.pep > h2/cand.faa
$MP -t 16 -N 5 --outs=0.5 --gff h1/target_hap2.mpi h1/cand.faa > h1/miniprot.gff
$MP -t 16 -N 5 --outs=0.5 --gff h2/target_hap1.mpi h2/cand.faa > h2/miniprot.gff
rm -f h1/target_hap2.mpi h2/target_hap1.mpi
for d in h1 h2; do python3 $SD/hap_pav.py final $WD $d; done
echo DONE
