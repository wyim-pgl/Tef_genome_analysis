#!/bin/bash
#SBATCH --job-name=v2_dabbi_syri
#SBATCH --partition=cpu-s2-core-0
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --output=%x_%j.out
# Usage: sbatch dabbi_v2.sbatch <scripts_dir>
# v2 hap1 chromosomes vs Dabbi with the v1 commands unchanged:
#   forward  minimap2 2.31 -cx asm5 --eqx --cs=short Dabbi.chr.fa hap1.chr.fa -> dna_summarize.py -> SyRI 1.8.2
#   reverse  minimap2 ... hap1.chr.fa Dabbi.chr.fa -> SyRI (reference/query swapped)
#   then dna_syri_summary.py (forward root regions) and dna_syri_direction.py (50/80% reciprocal).
# Dabbi.chr.fa and the SyRI venv are the v1 files (read-only).
# dna_syri_summary.py / dna_syri_direction.py import assembly_stats.py and dna_summarize.py: stage both
# next to them in <scripts_dir> (job 6186899 failed here; the two summary steps were rerun on the login node).
set -euo pipefail
source "$1/common.sh"
module load gcc/9.2.0
G=$T/genome_comparison_remaining_20260924
MM=$P/ragtag/bin/minimap2
SYRI=$G/tools/syri_venv/bin/syri
SPY=$G/tools/syri_venv/bin/python
export PATH=$G/tools/syri_venv/bin:$PATH
PY=$P/syri/bin/python
O=$R/dabbi_v2; mkdir -p "$O"; cd "$O"
test ! -e COMPLETE
# query: 20 v2 chromosomes, renamed Teff1H1A -> 1A (chromosome_rename.tsv rule of v1)
"$PY" - "$H1V2" <<'PYX'
import sys,re
keep=False; n=0
with open(sys.argv[1]) as fh, open('PI494237_hap1_v2.chr.fa','w') as out:
    for line in fh:
        if line.startswith('>'):
            m=re.match(r'>Teff1H(\d+[AB])\s*$',line)
            keep=bool(m)
            if keep: out.write('>'+m.group(1)+'\n'); n+=1
        elif keep: out.write(line)
assert n==20,n
PYX
grep '>' PI494237_hap1_v2.chr.fa | head -3; grep '>' $G/inputs/Dabbi.chr.fa | head -2
"$P/wasp/bin/samtools" faidx PI494237_hap1_v2.chr.fa
{ printf 'assembly\tchr\tlength_bp\n'; awk '{print "PI494237_hap1\t"$1"\t"$2}' PI494237_hap1_v2.chr.fa.fai;
  awk -F'\t' '$1=="Dabbi"' $G/dna_alignment/chromosome_lengths.tsv; } > chromosome_lengths.tsv
test "$(grep -c . chromosome_lengths.tsv)" -eq 41
"$MM" --version > minimap2.version.txt; test "$(< minimap2.version.txt)" = '2.31-r1302'
"$SYRI" --version > syri.version.txt
sha256sum "$H1V2" PI494237_hap1_v2.chr.fa $G/inputs/Dabbi.chr.fa "$1"/dna_summarize.py "$1"/dna_syri_summary.py "$1"/dna_syri_direction.py > inputs.sha256
# forward
"$MM" -t8 -cx asm5 --eqx --cs=short $G/inputs/Dabbi.chr.fa PI494237_hap1_v2.chr.fa > hap1_vs_dabbi.paf 2> minimap2.log
"$PY" "$1/dna_summarize.py" --paf hap1_vs_dabbi.paf --lengths chromosome_lengths.tsv --out stats_v2 > parser.log 2>&1
mkdir syri_calls; ( cd syri_calls
  "$SYRI" -c ../hap1_vs_dabbi.paf -r $G/inputs/Dabbi.chr.fa -q ../PI494237_hap1_v2.chr.fa -F P --prefix hap1_ --nc 8 --no-chrmatch --nosnp > syri.stdout 2> syri.stderr
  test -s hap1_syri.out; grep -q $'\tSYN\t' hap1_syri.out )
# reverse
mkdir dna_reverse; ( cd dna_reverse
  "$MM" -t8 -cx asm5 --eqx --cs=short ../PI494237_hap1_v2.chr.fa $G/inputs/Dabbi.chr.fa > reverse.paf 2> minimap2.log
  "$SYRI" -c reverse.paf -r ../PI494237_hap1_v2.chr.fa -q $G/inputs/Dabbi.chr.fa -F P --prefix reverse_ --nc 8 --no-chrmatch --nosnp > syri.stdout 2> syri.stderr
  test -s reverse_syri.out )
"$PY" "$1/dna_syri_summary.py" --syri syri_calls/hap1_syri.out --reference $G/inputs/Dabbi.chr.fa --query PI494237_hap1_v2.chr.fa --out syri_audit
"$PY" "$1/dna_syri_direction.py" --forward syri_calls/hap1_syri.out --reverse dna_reverse/reverse_syri.out --lengths chromosome_lengths.tsv --out syri_direction
rm -f dna_reverse/reverse.paf
echo done > COMPLETE
