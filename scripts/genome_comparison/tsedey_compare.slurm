#!/bin/bash
#SBATCH --job-name=tsedey_cmp
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=%x_%j.out
# Tsedey (GCA_000970635.1) vs PI-494237 hap1 v2: (a) matched assembly metrics, (b) minimap2 alignment
# with the Dabbi settings unchanged (minimap2 2.31-r1302 -cx asm5 --eqx --cs=short; target = 20 hap1 v2
# chromosomes renamed 1A..10B exactly as dabbi_v2.sbatch; query = all Tsedey scaffolds).
# Usage: sbatch tsedey_compare.slurm <workdir>   (workdir holds inputs/ and repo/scripts/genome_comparison/)
set -euo pipefail
W=$1
cd "$W"
test ! -e COMPARE_COMPLETE
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
PY=$P/syri/bin/python
MM=$P/ragtag/bin/minimap2
S=$W/repo/scripts/genome_comparison
T=$HOME/scratch/data/Teff
H1=$T/assembly_v2/hap1/PI494237_hap1.v2.fa
H2=$T/assembly_freeze_20261004/v2_2/hap2/PI494237_hap2.v2_2.fa
DB=$T/genome_publication_20260925/genome_busco/run_20260925T175731Z/inputs/Dabbi_full.fa
TS_GZ=$W/inputs/ncbi/GCA_000970635.1_ASM97063v1_genomic.fna.gz
mkdir -p work
# frozen inputs
cat > work/expected.sha256 <<EOF
529af79426df4ac22161d7ff27953c03a04d22f4be80919475d424c7e2b7223e  $H1
3f023c371451c377569af24d314c7cff5678faa3a2ea657d270c96980f1a8fe2  $H2
f833ec3f25c3c063b56d28f2ee3caddb82b4ba8b0d4522fd6b4b2cef76aa91b8  $DB
EOF
sha256sum -c work/expected.sha256
test "$(md5sum "$TS_GZ" | cut -d' ' -f1)" = 8b3c6959b7989d13cdcfc413d8a7a03e
gzip -dc "$TS_GZ" > work/tsedey.fa
# NCBI uncompressed_checksums.txt: md5 1faeb74850533505015a436f7d18f6a1
test "$(md5sum work/tsedey.fa | cut -d' ' -f1)" = 1faeb74850533505015a436f7d18f6a1
sha256sum work/tsedey.fa "$W/inputs/coge/coge22790.genome.fa" "$S"/*.py "$0" > work/inputs_used.sha256
"$MM" --version > work/minimap2.version.txt
test "$(< work/minimap2.version.txt)" = '2.31-r1302'

# (a) metrics
"$PY" "$S/tsedey_assembly_metrics.py" --out metrics \
  --assembly tsedey_ncbi work/tsedey.fa '-' \
  --assembly tsedey_coge22790 "$W/inputs/coge/coge22790.genome.fa" '-' \
  --assembly hap1_v2 "$H1" 'Teff1H(10|[1-9])[AB]' \
  --assembly hap2_v2_2 "$H2" 'Teff2H(10|[1-9])[AB]' \
  --assembly dabbi_toplevel "$DB" '(10|[1-9])[AB]'

# (b) alignment: target = 20 hap1 v2 chromosomes renamed Teff1H1A -> 1A (dabbi_v2.sbatch rule)
"$PY" - "$H1" <<'PYX'
import re, sys
keep = False; n = 0
with open(sys.argv[1]) as fh, open('work/PI494237_hap1_v2.chr.fa', 'w') as out:
    for line in fh:
        if line.startswith('>'):
            m = re.match(r'>Teff1H(\d+[AB])\s*$', line)
            keep = bool(m)
            if keep:
                out.write('>' + m.group(1) + '\n'); n += 1
        elif keep:
            out.write(line)
assert n == 20, n
PYX
"$P/wasp/bin/samtools" faidx work/PI494237_hap1_v2.chr.fa
{ printf 'chr\tlength_bp\n'; cut -f1,2 work/PI494237_hap1_v2.chr.fa.fai; } > work/hap1_v2_chr_lengths.tsv
test "$(awk 'NR>1{s+=$2}END{print s}' work/hap1_v2_chr_lengths.tsv)" = 559176022
mkdir -p dna
printf '%s\n' 'minimap2 -t8 -cx asm5 --eqx --cs=short PI494237_hap1_v2.chr.fa tsedey.fa' > dna/command.txt
"$MM" -t8 -cx asm5 --eqx --cs=short work/PI494237_hap1_v2.chr.fa work/tsedey.fa > dna/tsedey_vs_hap1v2.paf.tmp 2> dna/minimap2.log
mv dna/tsedey_vs_hap1v2.paf.tmp dna/tsedey_vs_hap1v2.paf
sha256sum dna/tsedey_vs_hap1v2.paf > dna/paf.sha256
"$PY" "$S/tsedey_dna_summarize.py" --paf dna/tsedey_vs_hap1v2.paf --query-fasta work/tsedey.fa \
  --target-lengths work/hap1_v2_chr_lengths.tsv --out dna/stats
echo done > COMPARE_COMPLETE
