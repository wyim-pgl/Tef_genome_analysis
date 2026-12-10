#!/bin/bash
#SBATCH --job-name=teff_asm_v2
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=%x_%j.out
# Usage: sbatch run_v2.sh <workdir> <hap: 1|2>
# Inputs in <workdir>/inputs: layout.json, PI494237_hap<h>.source_annotation.gff3.gz
# Builds v2 FASTA/AGP/crosswalk, lifts annotation files, re-extracts CDS/protein, runs tidk.
set -euo pipefail
W=$1; H=$2
PY=/data/gpfs/assoc/pgl/bin/conda/conda_envs/benchmark/bin/python3
GFFREAD=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/gffread
SAMTOOLS=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/samtools
TIDK=/data/gpfs/assoc/pgl/bin/conda/conda_envs/tidk/bin/tidk
T=/data/gpfs/home/wyim/scratch/data/Teff
S="$W/scripts/assembly_v2.py"
O=$W/hap$H; mkdir -p "$O"/lift "$O"/check "$O"/tidk; cd "$O"
P=PI494237_hap$H.v2

# v1 FASTA with release IDs (HAPn_ prefix stripped; same sequences, release_QC_linkage.json)
[ -s v1.fa ] || sed "s/^>HAP${H}_/>/" $T/ref/HAP$H.fa > v1.fa
$PY $S build --layout $W/inputs/layout.json --hap $H --fasta v1.fa --out-prefix $P
cat $P.fa $P.organelle_removed.fa > check/v2_plus_removed.fa
$SAMTOOLS faidx $P.fa; $SAMTOOLS faidx $P.organelle_removed.fa; $SAMTOOLS faidx v1.fa

lift() {  # <input> <format> <prefix> <outname>
  $PY $S lift --layout $W/inputs/layout.json --hap $H --input "$1" --format $2 --prefix "$3" \
    --out lift/$4 --out-removed lift/$4.organelle_removed --out-failed lift/$4.failed
}
GFF=$W/inputs/PI494237_hap$H.source_annotation.gff3.gz
lift $GFF gff "" $P.source_annotation.gff3
lift $T/ref/HAP$H.gtf gtf "HAP${H}_" HAP$H.v2.gtf
lift $T/ref/HAP$H.bed bed "" HAP$H.v2.bed
lift $T/jcvi_pair/HAP$H.bed bed "" jcvi_pair.HAP$H.v2.bed
if [ "$H" = 1 ]; then
  lift $T/jcvi_AB/subgA.bed bed "" jcvi_AB.subgA.v2.bed
  lift $T/jcvi_AB/subgB.bed bed "" jcvi_AB.subgB.v2.bed
fi

$PY $S genes --v1-gff $GFF --v2-gff lift/$P.source_annotation.gff3 \
  --removed-gff lift/$P.source_annotation.gff3.organelle_removed --removed-fai $P.organelle_removed.fa.fai \
  --out gene_changes.tsv
$PY $S cds --v1-fasta v1.fa --v1-gff $GFF --v2-fasta $P.fa --removed-fasta $P.organelle_removed.fa \
  --v2-gff lift/$P.source_annotation.gff3 --removed-gff lift/$P.source_annotation.gff3.organelle_removed \
  --withheld lift/$P.source_annotation.gff3.failed --out check/cds_identity.json

# independent re-extraction with gffread (v1 vs v2 + removed records)
zcat $GFF > check/v1.gff3
cat lift/$P.source_annotation.gff3 lift/$P.source_annotation.gff3.organelle_removed > check/v2_plus_removed.gff3
$GFFREAD -g v1.fa -x check/v1.cds.fa -y check/v1.pep.fa check/v1.gff3
$GFFREAD -g check/v2_plus_removed.fa -x check/v2.cds.fa -y check/v2.pep.fa check/v2_plus_removed.gff3
$PY - lift/$P.source_annotation.gff3.failed <<'EOF' > check/gffread_identity.json
import hashlib, json, sys
withheld = set()
for l in open(sys.argv[1]):
    c = l.rstrip('\n').split('\t')
    if len(c) > 10 and c[4] == 'mRNA':
        withheld.add([kv.split('=')[1] for kv in c[10].split(';') if kv.startswith('ID=')][0])
def md5s(p):
    d, n, b = {}, None, []
    for l in open(p):
        if l.startswith('>'):
            if n: d[n] = hashlib.md5(''.join(b).upper().encode()).hexdigest()
            n, b = l[1:].split()[0], []
        else: b.append(l.strip())
    if n: d[n] = hashlib.md5(''.join(b).upper().encode()).hexdigest()
    return d
r = {}
for k in ('cds', 'pep'):
    a, b = md5s(f'check/v1.{k}.fa'), md5s(f'check/v2.{k}.fa')
    miss = sorted(t for t in a if t not in b)
    r[k] = dict(v1=len(a), v2=len(b), identical=sum(a[t] == b.get(t) for t in a),
                missing=miss, missing_all_withheld=set(miss) == withheld,
                differ=[t for t in a if t in b and a[t] != b[t]][:20])
r['withheld_transcripts'] = sorted(withheld)
r['pass'] = all(r[k]['identical'] == r[k]['v2'] == r[k]['v1'] - len(withheld) and r[k]['missing_all_withheld']
                for k in ('cds', 'pep'))
print(json.dumps(r, indent=1))
EOF

# telomere scan (same tidk parameters as scripts/genome_structure/02_struct.sh), chromosomes only
$SAMTOOLS faidx v1.fa $(grep -o "^Teff${H}H[0-9]*[AB]" v1.fa.fai) > tidk/v1.chr.fa
$SAMTOOLS faidx $P.fa $(grep -o "^Teff${H}H[0-9]*[AB]" $P.fa.fai) > tidk/v2.chr.fa
cd tidk
for v in v1 v2; do
  $TIDK search -s TTTAGGG -w 10000 -o ${v}_tidk_TTTAGGG_w10000 -d . $v.chr.fa
done
cd ..
sha256sum $P.fa $P.organelle_removed.fa $P.agp lift/* > sha256.txt
cat check/gffread_identity.json | head -30
echo done
