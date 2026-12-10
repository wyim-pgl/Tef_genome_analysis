#!/bin/bash
#SBATCH --job-name=teff_absent
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48000M
#SBATCH --output=%x_%j.out
# Genomic check of sampled orthogroup "absences" with miniprot (lab wiki: pgre env).
# Usage: sbatch run_absence_check.sh <workdir> [sample.tsv] [outdir]  (sample TSV: category, query_set, gene, target)
# Targets: own_full, own_A_chr, own_B_chr (PI-494237 HAP1.fa), dabbi_full (Dabbi.chr.fa), ecurv (Ensembl CERZOS).
set -euo pipefail
WD=${1:?workdir}
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs/pgre
export PATH=$E/bin:$PATH
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/orthofinder/bin/python3
SAMPLE=${2:-absence_sample.tsv}; OUTD=${3:-absence}
cd "$WD"; mkdir -p $OUTD; cd $OUTD
ls $E/conda-meta | grep -E '^miniprot-' > miniprot_version.txt
OWN=~/scratch/data/Teff/ref/HAP1.fa
DAB=~/scratch/data/Teff/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa
ECU=~/scratch/data/Teff/ref_ecurv/ecurv.fa
$PY - "$OWN" <<'PY'
import re, sys
outs = {"A": open("own_A_chr.fa", "w"), "B": open("own_B_chr.fa", "w")}
w = None
for line in open(sys.argv[1]):
    if line.startswith(">"):
        m = re.match(r">(?:HAP1_)?Teff1H\d+([AB])$", line.split()[0])
        w = outs[m.group(1)] if m else None
    if w:
        w.write(line)
PY
$PY - "$DAB" <<'PY'
import re, sys
outs = {"A": open("dabbi_A_chr.fa", "w"), "B": open("dabbi_B_chr.fa", "w")}
w = None
for line in open(sys.argv[1]):
    if line.startswith(">"):
        m = re.match(r">\d+([AB])$", line.split()[0])
        w = outs[m.group(1)] if m else None
    if w:
        w.write(line)
PY
grep -c '>' own_A_chr.fa own_B_chr.fa dabbi_A_chr.fa dabbi_B_chr.fa
declare -A TGT=([own_full]=$OWN [own_A_chr]=own_A_chr.fa [own_B_chr]=own_B_chr.fa [dabbi_full]=$DAB [dabbi_A_chr]=dabbi_A_chr.fa [dabbi_B_chr]=dabbi_B_chr.fa [ecurv]=$ECU)
# query FASTAs per (target) from proteomes
$PY - ../$SAMPLE ../proteomes <<'PY'
import collections, csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
need = collections.defaultdict(set)
for r in rows:
    need[r["query_set"]].add(r["gene"])
seqs = {}
for s, genes in need.items():
    name = None
    for line in open(f"{sys.argv[2]}/{s}.fa"):
        if line.startswith(">"):
            name = line[1:].strip()
            if name in genes:
                seqs[(s, name)] = []
        elif (s, name) in seqs:
            seqs[(s, name)].append(line.strip())
by_t = collections.defaultdict(list)
for r in rows:
    by_t[r["target"]].append(r)
for t, rs in by_t.items():
    with open(f"q_{t}.fa", "w") as fh:
        for r in rs:
            fh.write(f">{r['category']}|{r['query_set']}|{r['gene']}\n{''.join(seqs[(r['query_set'], r['gene'])])}\n")
PY
for t in "${!TGT[@]}"; do
  [ -s q_$t.fa ] || continue
  miniprot -t ${SLURM_CPUS_PER_TASK:-16} -I --outn=1 "${TGT[$t]}" q_$t.fa > hits_$t.paf 2> miniprot_$t.log
  echo "$t $(grep -c '>' q_$t.fa) queries, $(cut -f1 hits_$t.paf | sort -u | wc -l) with hits"
done
echo ABSENCE_DONE
