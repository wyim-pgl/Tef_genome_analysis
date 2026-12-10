#!/bin/bash
#SBATCH --job-name=teff_helixer_post
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# After helixer_run.sbatch: TE-overlap filter + counts + proteins, BUSCO proteins (poales_odb10, BUSCO 5.8.3),
# and for own_hap1_full the GETA-vs-Helixer comparison (gffcompare + flagged-gene classification).
# Usage: sbatch --dependency=afterok:<helixer job> helixer_downstream.sbatch <own_hap1_full|Dabbi_full>
set -euo pipefail
NAME=${1:?own_hap1_full or Dabbi_full}
T=$HOME/scratch/data/Teff
W=$T/helixer_20261003; S=$W/scripts; O=$W/$NAME
IN=$T/genome_publication_20260925/genome_busco/run_20260925T175731Z/inputs/$NAME.fa
RMD=$T/genome_comparison_remaining_20260924/repeats
BE=/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin
GC=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin/gffcompare
export PATH=$BE:$PATH
PY=$BE/python
test -f "$O/COMPLETE" && test -f "$W/repeats_unplaced/$NAME/COMPLETE"
case $NAME in
  own_hap1_full) CHR=$RMD/full_PI494237_hap1.chr.fa/PI494237_hap1.chr.fa.out; CHRFA=$T/genome_comparison_remaining_20260924/inputs/PI494237_hap1.chr.fa
                 PFX=HAP1_Teff1H; RX='^HAP1_Teff1H(\d+)([AB])$';;
  Dabbi_full)    CHR=$RMD/full_Dabbi.chr.fa/Dabbi.chr.fa.out; CHRFA=$T/genome_comparison_remaining_20260924/inputs/Dabbi.chr.fa
                 PFX=""; RX='^(\d+)([AB])$';;
esac
cd "$O"
# The chromosome RepeatMasker run used <genome>.chr.fa; prove its chromosomes equal the full assembly's.
$PY - "$CHRFA" "$IN" "$PFX" > chr_identity.json <<'PY'
import sys, hashlib, json, re
def h(p, rename=lambda x: x):
    d, n, m = {}, None, None
    for l in open(p):
        if l[0] == '>':
            if n: d[n] = m.hexdigest()
            n = rename(l[1:].split()[0]); m = hashlib.md5()
        else: m.update(l.strip().upper().encode())
    if n: d[n] = m.hexdigest()
    return d
pfx = sys.argv[3]
a = h(sys.argv[1], lambda x: pfx + x if re.match(r'^\d+[AB]$', x) else x)
b = h(sys.argv[2])
bad = [k for k in a if b.get(k) != a[k]]
print(json.dumps(dict(chromosomes=len(a), identical=len(a) - len(bad), mismatched=bad)))
assert not bad, bad
PY
$PY $S/helixer_postprocess.py --name $NAME --gff $O/$NAME.helixer.gff3 --genome $IN \
  --rm-out $CHR --rm-out $W/repeats_unplaced/$NAME/$NAME.unplaced.fa.out \
  --rm-chrom-prefix "$PFX" --chrom-regex "$RX" --outdir $O/post | tee post.log
# BUSCO proteins mode, same lineage dataset + BUSCO version as the existing GETA protein BUSCO
busco -i $O/post/$NAME.helixer.TEfilt.pep.fa -o busco_TEfilt --out_path $O -m proteins --offline \
  -l $T/busco_haps/busco_downloads/lineages/poales_odb10 -c 16 --opt-out-run-stats -f > busco.log 2>&1
cat $O/busco_TEfilt/short_summary*.txt | grep -E "C:|Complete|Fragmented|Missing|Total" | tee -a post.log
if [ "$NAME" = own_hap1_full ]; then
  G=$W/geta; C=$O/compare; mkdir -p $C
  echo "dd96377166dbf7d4dd51c42448eb4ba93fd679a1c99ee8dd4c890a73d505dc07  $G/teff.gff3" | sha256sum -c -
  awk -F'\t' '/^#/ || $1 ~ /^(Teff1H|un1h)/' $G/teff.gff3 > $C/geta_hap1.gff3
  sed 's/^HAP1_//' $O/post/$NAME.helixer.TEfilt.gff3 > $C/helixer_hap1.TEfilt.gff3
  sed 's/^HAP1_//' $O/$NAME.helixer.gff3 > $C/helixer_hap1.all.gff3
  # CDS-only versions (CDS segments become exons) so UTR differences do not dominate
  for f in geta_hap1 helixer_hap1.TEfilt; do
    awk -F'\t' 'BEGIN{OFS="\t"} /^#/ {print; next} $3=="gene"||$3=="mRNA" {print; next} $3=="CDS" {$3="exon"; $8="."; print}' $C/$f.gff3 > $C/$f.cdsonly.gff3
  done
  $GC --version > $C/gffcompare.version 2>&1 || true
  $GC -r $C/geta_hap1.gff3 -o $C/gffcmp_exon $C/helixer_hap1.TEfilt.gff3
  $GC -r $C/geta_hap1.cdsonly.gff3 -o $C/gffcmp_cds $C/helixer_hap1.TEfilt.cdsonly.gff3
  cd $S && $PY compare_geta_helixer.py --geta-gff $G/teff.gff3 --helixer-gff $C/helixer_hap1.TEfilt.gff3 \
    --helixer-all-gff $C/helixer_hap1.all.gff3 --flags $G/affected_transcripts.tsv \
    --housekeeping $G/housekeeping_hap1_genes.tsv \
    --busco-table $T/busco_haps/hap1_busco/run_poales_odb10/full_table.tsv --outdir $C | tee -a $O/post.log
fi
touch $O/POST_COMPLETE
