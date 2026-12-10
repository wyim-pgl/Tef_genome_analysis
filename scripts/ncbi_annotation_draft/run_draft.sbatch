#!/bin/bash
#SBATCH --job-name=teff_ncbi_draft
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=32g
#SBATCH --output=%x_%j.out
# NCBI annotation draft, validation only (nothing is submitted).
# Usage: sbatch run_draft.sbatch <workdir> <hap1|hap2> [seqid-for-subset-test]
# table2asn 1.29.324 (NCBI linux64 binary) needs glibc >= 2.28; pronghorn has 2.17, so it runs inside GA.sif
# (Ubuntu 20.04, glibc 2.31). make_ncbi_gff.py also runs there (python 3.7).
set -euo pipefail
W=$1; HAP=$2; SUB=${3:-}
SIF=/data/gpfs/assoc/pgl/bin/Genome_annotation/GA.sif
T=/data/gpfs/home/wyim/scratch/data/Teff
if [ "$HAP" = hap1 ]; then
  FA=$T/assembly_v2/hap1/PI494237_hap1.v2.fa
  GFF=$T/assembly_v2/hap1/lift/PI494237_hap1.v2.source_annotation.gff3
  PFX=PLACEHOLDH1
else
  FA=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa
  GFF=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.source_annotation.gff3
  PFX=PLACEHOLDH2
fi
O=$W/$HAP${SUB:+_$SUB}; mkdir -p $O; cd $O
run() { singularity exec -B /data/gpfs $SIF "$@"; }
# Compute nodes have no internet, so table2asn cannot look up taxonomy; without these modifiers it falls back to
# bacterial rules (GenCodeMismatch, BACTERIAL_JOINED_FEATURES). Values = NCBI Taxonomy efetch id 110835 (2026-10-04).
LINEAGE="cellular organisms; Eukaryota; Viridiplantae; Streptophyta; Streptophytina; Embryophyta; Tracheophyta; Euphyllophyta; Spermatophyta; Magnoliopsida; Mesangiospermae; Liliopsida; Petrosaviidae; commelinids; Poales; Poaceae; PACMAD clade; Chloridoideae; Eragrostideae; Eragrostidinae; Eragrostis"

if [ -n "$SUB" ]; then
  awk -v s="$SUB" 'BEGIN{p=0} /^>/{p=($1==">"s)} p' $FA > in.fsa
  awk -v s="$SUB" -F'\t' '/^#/ || $1==s' $GFF > in.source.gff3
  grep -P "^$SUB\t" $FA.fai > in.fsa.fai
  GFF=$O/in.source.gff3; FAI=$O/in.fsa.fai; FSA=$O/in.fsa
else
  ln -sf $FA in.fsa; FSA=$O/in.fsa; FAI=$FA.fai
fi
sha256sum $FA $GFF $W/tx_annotation.tsv.gz $W/make_ncbi_gff.py $W/bin/table2asn > inputs.sha256

run python3 $W/make_ncbi_gff.py --gff $GFF --fai $FAI --side $W/tx_annotation.tsv.gz --hap $HAP \
  --prefix $PFX --out-gff in.gff --out-xwalk locus_tag_crosswalk.tsv --out-src in.src --out-stats gff_stats.json

# -M n: genome mode (implies -J -c w); -Z: discrepancy report; -V b: validate + GenBank flatfile.
# 100-N runs are unknown-length gaps between Hi-C-scaffolded contigs (archive_preflight G-b recommendation).
run $W/bin/table2asn -i $FSA -f in.gff -o out.sqn -euk -M n -Z -V b \
  -gaps-min 10 -gaps-unknown 100 -l proximity-ligation \
  -j "[organism=Eragrostis tef] [taxid=110835] [gcode=1] [division=PLN] [lineage=$LINEAGE]" -src-file in.src -logfile table2asn.log || echo "table2asn exit $?"
ls -la
echo DONE > COMPLETE
