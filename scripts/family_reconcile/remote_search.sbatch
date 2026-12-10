#!/bin/bash
#SBATCH --job-name=teff_famrec
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=40000M
#SBATCH --output=%x_%j.out
# Family-to-locus reconciliation, remote part (2026-10-04).
#  1) CDS-TE overlap for every own/Dabbi tef proteome gene (te_overlap.py).
#  2) Genome-wide miniprot of every own/Dabbi gene of the 1,176 A-/B-specific orthogroups
#     against the FULL assembly of its own accession (chromosomes + unplaced): own -> HAP1.fa
#     (20 chr + 513 unplaced), Dabbi -> Ensembl toplevel (20 chr + 854 unplaced).
#     Permissive secondary reporting so every candidate copy is kept (as in the fractionation
#     gap search): -N 100 -p 0.05 --outs=0.05 --outn=100, --gff (the ##PAF lines carry AS/fs/st,
#     the mRNA lines carry Identity, needed for the fractionation rule). Classification is local.
#     First submission 6186872 wrote PAF only; resubmitted with --gff (skip_te=1 reuses its TE tables).
# Envs (lab wiki micromamba/README.md): pgre (miniprot), orthofinder (python3).
# Usage: sbatch remote_search.sbatch <workdir containing query_genes.tsv, te_overlap.py>
set -euo pipefail
WD=${1:?workdir}; SKIP_TE=${2:-0}
T=~/scratch/data/Teff
export PATH=/data/gpfs/assoc/pgl/bin/conda/conda_envs/pgre/bin:$PATH
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/orthofinder/bin/python3
GF=$T/gene_families_20261003
RM=$T/genome_comparison_remaining_20260924/repeats
cd "$WD"
ls /data/gpfs/assoc/pgl/bin/conda/conda_envs/pgre/conda-meta | grep -E '^miniprot-' > miniprot_version.txt
if [ "$SKIP_TE" != 1 ]; then
$PY te_overlap.py --gene-map $GF/gene_map.tsv --sets EtefOwnA,EtefOwnB --annot $T/ref/HAP1.gtf --fmt gtf \
    --rm-out $RM/full_PI494237_hap1.chr.fa/PI494237_hap1.chr.fa.out --out te_overlap_own.tsv
$PY te_overlap.py --gene-map $GF/gene_map.tsv --sets EtefDabbiA,EtefDabbiB \
    --annot $T/ab_label/Eragrostis_tef.Salk_teff_dabbi_3.0.63.chr.gff3.gz --fmt gff3 \
    --rm-out $RM/full_Dabbi.chr.fa/Dabbi.chr.fa.out --out te_overlap_dabbi.tsv
fi
$PY - query_genes.tsv $GF/proteomes <<'PY'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
need = {}
for r in rows:
    need.setdefault(r["set"], set()).add(r["gene"])
out = {"own": open("q_own.fa", "w"), "dabbi": open("q_dabbi.fa", "w")}
n = 0
for s, genes in need.items():
    fh = out["own" if "Own" in s else "dabbi"]
    keep = False
    for line in open(f"{sys.argv[2]}/{s}.fa"):
        if line.startswith(">"):
            g = line[1:].split()[0]
            keep = g in genes
            if keep:
                fh.write(f">{s}|{g}\n"); n += 1
        elif keep:
            fh.write(line)
print("queries written", n, "of", len(rows))
assert n == len(rows)
PY
[ -s Dabbi.toplevel.fa ] || zcat $T/genome_comparison_remaining_20260924/inputs/Dabbi.toplevel.fa.gz | cut -d' ' -f1 > Dabbi.toplevel.fa
C=${SLURM_CPUS_PER_TASK:-16}
miniprot -t $C --gff -N 100 -p 0.05 --outs=0.05 --outn=100 $T/ref/HAP1.fa q_own.fa > hits_own.gff 2> miniprot_own.log
miniprot -t $C --gff -N 100 -p 0.05 --outs=0.05 --outn=100 Dabbi.toplevel.fa q_dabbi.fa > hits_dabbi.gff 2> miniprot_dabbi.log
echo "own queries with hits $(grep '^##PAF' hits_own.gff | cut -f2 | sort -u | wc -l); dabbi $(grep '^##PAF' hits_dabbi.gff | cut -f2 | sort -u | wc -l)"
sha256sum te_overlap_*.tsv hits_*.gff > outputs.sha256
echo FAMREC_SEARCH_DONE
