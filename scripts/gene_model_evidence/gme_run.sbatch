#!/bin/bash
#SBATCH --job-name=teff_gme
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --output=%x_%j.out
# Gene-model evidence ledger (R2): per-gene raw evidence on v1 coordinates.
# Usage: sbatch gme_run.sbatch <workdir>   (scripts in <workdir>/scripts; time limit from SBATCH_TIMELIMIT)
# Each step writes a .done marker and is skipped on rerun.
set -euo pipefail
W=${1:?workdir}
T=$HOME/scratch/data/Teff
REF=$T/ref
E=/data/gpfs/assoc/pgl/bin/conda/conda_envs/evidencemodeler/bin
R=/data/gpfs/assoc/pgl/bin/conda/conda_envs/RNASEQ_bch709/bin
PY=$E/python3
cd "$W"
S=$W/scripts
step() { [ -e "$1.done" ]; }

if ! step prep; then
  sha256sum "$REF/HAP1.gtf" "$REF/HAP1.fa" "$T/helixer_20261003/own_hap1_full/post/own_hap1_full.helixer.TEfilt.gff3" \
    "$T/jcvi_AB/AB_homoeolog_pairs.tsv" > input.sha256
  $PY "$S/gme_prep.py" "$REF/HAP1.gtf" "$REF/HAP1.fa" "$W"
  touch prep.done
fi

if ! step junctions; then
  $PY "$S/gme_junctions.py" models.tsv "$T/hap1_quant/qc" "$W"
  touch junctions.done
fi

if ! step miniprot; then
  [ -s hap1.mpi ] || $E/miniprot -t 32 -d hap1.mpi "$REF/HAP1.fa"
  for sp in sbi oth; do
    $E/miniprot -t 32 --gff -N 10 --outs=0.5 hap1.mpi \
      "$T/outgroups_plaza_monocots05/$sp/proteome.selected_transcript.$sp.fasta.gz" > "miniprot_$sp.gff"
  done
  $E/miniprot --version > miniprot.version
  touch miniprot.done
fi

if ! step structure; then
  $PY "$S/gme_structure.py" models.tsv "$T/helixer_20261003/own_hap1_full/post/own_hap1_full.helixer.TEfilt.gff3" \
    "$W" miniprot_sbi.gff miniprot_oth.gff
  touch structure.done
fi

if ! step mappability; then
  L=$(grep -v '>' transcripts.fa | tr -d '\n' | wc -c)
  N=$(( L / 10 ))
  echo "transcript bp $L -> simulated pairs $N (20x, 2x100 bp)"
  $E/wgsim -N "$N" -1 100 -2 100 -d 200 -s 20 -e 0 -r 0 -R 0 -X 0 -S 20261004 transcripts.fa sim_1.fq sim_2.fq > wgsim.log 2>&1
  echo "skipped (too short): $(grep -c 'skip sequence' wgsim.log || true)"
  $R/STAR --runThreadN 32 --genomeDir "$T/hap1_test/index" --readFilesIn sim_1.fq sim_2.fq \
    --outSAMtype BAM Unsorted --outFileNamePrefix sim. > star.log 2>&1
  grep -E "input reads|Uniquely mapped reads %|multiple loci|too many" sim.Log.final.out
  $E/samtools view -F 4 -f 64 sim.Aligned.out.bam | \
    $PY "$S/gme_mappability.py" models.tsv sim_1.fq "$T/jcvi_AB/AB_homoeolog_pairs.tsv" mappability_gene.tsv
  rm -f sim_1.fq sim_2.fq
  touch mappability.done
fi

sha256sum models.tsv junction_gene.tsv junction_intron.tsv.gz structure_gene.tsv mappability_gene.tsv > output.sha256
echo DONE
