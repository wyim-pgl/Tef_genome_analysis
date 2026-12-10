#!/bin/bash
#SBATCH --job-name=kmer_nuc
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --output=logs/%x_%j.log
# Usage: sbatch 05_nuclear_only.sh <lambda_half> <read_count_threshold>
# Removes organellar k-mers (E. tef plastid NC_029413.1 + the 392 organellar contigs of the
# pre-release hap1 v1, removed from the release) from the read side, then repeats
# the deficit summary and attribution, and an organelle-only histogram correction.
set -euo pipefail
LAM=$1; THR=$2
W=$HOME/scratch/data/Teff/kmer_genome_size_20261118
MQ=$HOME/scratch/data/Teff/assembly_freeze_20261004/partB/merqury_v2_2
GS=$HOME/scratch/data/Teff/genome_structure_20261003
V1=$HOME/scratch/data/Teff/assembly_v2/hap1/v1.fa
export PATH=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/tools/meryl-1.4.1/bin:/data/gpfs/assoc/pgl/bin/conda/conda_envs/kmer_gs/bin:$HOME/scratch/bin/samtools-1.9:$PATH
M="memory=56 threads=8"
cd $W; mkdir -p nuclear
samtools faidx $V1 $(cat probes/organelle_contig_ids_v1hap1.txt) > nuclear/organelle_v1_contigs.fa
cat probes/NC_029413.1.fa nuclear/organelle_v1_contigs.fa > nuclear/organelle.fa
grep -c ">" nuclear/organelle.fa
rm -rf nuclear/organelle.meryl nuclear/hc_nuc.meryl nuclear/reads_org.meryl
meryl $M count k=21 nuclear/organelle.fa output nuclear/organelle.meryl
# organellar read k-mers (all counts) -> histogram, to subtract from the genome-size sum
meryl $M intersect $MQ/hifi.k21.meryl nuclear/organelle.meryl output nuclear/reads_org.meryl
meryl histogram nuclear/reads_org.meryl > nuclear/reads_org.hist
meryl $M difference missing/hc.meryl nuclear/organelle.meryl output nuclear/hc_nuc.meryl
cd nuclear
meryl print hc_nuc.meryl > hc_nuc.txt
python3 ../scripts/missing_kmers.py --reads hc_nuc.txt --asm ../missing/asm_in_hc.txt \
  --hap1 ../missing/hap1_in_hc.txt --lam $LAM --threshold $THR --out missing_summary_nuclear.json > /dev/null
python3 ../scripts/deficit_attribution.py select --reads hc_nuc.txt --hap1 ../missing/hap1_in_hc.txt --lam $LAM --min-hap 5 --out-prefix deficit
rm -rf deficit.meryl
meryl $M count k=21 deficit.fa output deficit.meryl
meryl-lookup -bed -sequence $GS/inputs/h1.fa -mers deficit.meryl -output deficit.h1chr.bed
python3 ../scripts/deficit_attribution.py attribute --tsv deficit.tsv --fasta $GS/inputs/h1.fa \
  --bed deficit.h1chr.bed --trf-dir $GS/struct/h1/trf --rm-out $GS/lai/h1/h1.fa.out --out deficit_attribution_nuclear.json > /dev/null
# per-chromosome 1-Mb bins of deficit (first hit), to see where it sits
python3 - <<'E'
import collections
d={}
for l in open('deficit.tsv'):
    k,h,c,x=l.split(); d[k]=float(x)
comp=str.maketrans('ACGT','TGCA')
seqs={};n=None;b=[]
for l in open('/data/gpfs/home/wyim/scratch/data/Teff/genome_structure_20261003/inputs/h1.fa'):
    if l[0]=='>':
        if n: seqs[n]=''.join(b)
        n=l[1:].split()[0]; b=[]
    else: b.append(l.strip().upper())
seqs[n]=''.join(b)
seen=set(); bins=collections.Counter()
for l in open('deficit.h1chr.bed'):
    c,s,e=l.split()[:3]; s=int(s); k=seqs[c][s:s+21]; r=k.translate(comp)[::-1]; k=min(k,r)
    if k in d and k not in seen:
        seen.add(k); bins[(c,s//1000000)]+=d[k]
with open('deficit_bins_1Mb.tsv','w') as fh:
    for (c,b),v in sorted(bins.items(), key=lambda x:-x[1]):
        fh.write(f"{c}\t{b}\t{v:.0f}\n")
E
head -15 deficit_bins_1Mb.tsv
rm -f hc_nuc.txt deficit.h1chr.bed
echo done
