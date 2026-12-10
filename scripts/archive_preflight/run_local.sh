#!/bin/bash
# Archive preflight (todo G6), local part. Usage: run_local.sh <workdir> [stage2]
# Inputs: release_candidate_v1 genome FASTA/GFF3 (read-only). Outputs go to <workdir>.
# Organelle references (fetched once with NCBI efetch, md5 in <workdir>/organelle/organelle_refs.md5):
#   NC_029413.1 Eragrostis tef plastid (134,435 bp); NC_040989.1 Eleusine indica mt (520,691 bp,
#   Chloridoideae; no Eragrostis mt genome in GenBank); NC_008360.1 Sorghum bicolor mt (468,628 bp).
set -euo pipefail
W=$1; S=$(cd "$(dirname "$0")" && pwd)
RC=/home/wyim/.cache/teff-publication/release_candidate_v1
MM=$HOME/miniconda3/envs/genomeassembly/bin/minimap2      # 2.17-r941
cd "$W"
if [ ! -s organelle/organelles.fa ]; then
  mkdir -p organelle
  for a in NC_029413.1 NC_040989.1 NC_008360.1; do
    curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=$a&rettype=fasta&retmode=text" > organelle/$a.fa
  done
  (cd organelle && md5sum NC_*.fa > organelle_refs.md5)
  cat organelle/NC_029413.1.fa organelle/NC_040989.1.fa organelle/NC_008360.1.fa > organelle/organelles.fa
fi
for h in hap1 hap2; do
  [ -s $h.fa ] || zcat $RC/PI494237_$h.genome.fa.gz > $h.fa
  python3 $S/fasta_checks.py $h.fa $h.fasta_checks.tsv
  "$MM" -c -x asm20 -N 50 --secondary=yes -t 10 organelle/organelles.fa $h.fa > $h.vs_org.paf 2> $h.vs_org.log
  python3 $S/organelle_summary.py $h.vs_org.paf $h.fasta_checks.tsv NC_029413 $h.organelle_by_seq.tsv $h.organelle_hits.tsv
  python3 $S/insertion_regions.py $h.organelle_hits.tsv $h.fa $h.insertion_regions.tsv
  python3 $S/terminal_segments.py $h.organelle_hits.tsv $h.fa $h.organellar_segments.tsv
  gt gff3validator $RC/PI494237_$h.source_annotation.gff3.gz > $h.gt_validator.txt 2>&1 || true
  python3 $S/gff_checks.py $RC/PI494237_$h.source_annotation.gff3.gz $h.fasta_checks.tsv \
    $h.organelle_by_seq.tsv $h.organellar_segments.tsv > $h.gff_checks.txt
done

# ---- stage 2 (after pronghorn_screen.sh and fcs_adaptor.sh finish on pronghorn) ----
# Remote dir: pronghorn:~/scratch/data/Teff/archive_preflight_20261004/ (jobs 6186849/50 screen, 6186854/55 FCS)
if [ "${2:-}" = stage2 ]; then
  R=pronghorn:scratch/data/Teff/archive_preflight_20261004
  mkdir -p fcs
  [ -s organelle/X00755.1.fa ] || curl -fsS "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=X00755.1&rettype=fasta&retmode=text" > organelle/X00755.1.fa
  for h in hap1 hap2; do
    scp -q $R/$h/cov_mq0.tsv $h.cov_mq0.tsv; scp -q $R/$h/cov_mq20.tsv $h.cov_mq20.tsv
    scp -q $R/$h/kraken.classified.tsv $h.kraken.classified.tsv; scp -q $R/$h/kraken.log $h.kraken.log
    for f in fcs_adaptor_report.txt validate_fasta.txt skipped_trims.jsonl; do
      scp -q $R/fcs_adaptor/$h/out/$f fcs/$h.$f
    done
    python3 $S/unplaced_profile.py $h . $h.unplaced_profile.tsv
    python3 $S/rdna_test.py $h . organelle/X00755.1.fa
  done
  python3 $S/duplicate_unplaced.py .
fi
