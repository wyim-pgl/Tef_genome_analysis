#!/bin/bash
#SBATCH --job-name=teff_syri_candidates
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=08:00:00
#SBATCH --output=syri_%j.out
#SBATCH --error=syri_%j.err
set -euo pipefail
module load gcc/9.2.0
ROOT="$HOME/scratch/data/Teff/genome_comparison_remaining_20260924"
TOOLS="$ROOT/tools"
SYRI="$TOOLS/syri_venv/bin/syri"
PY="$TOOLS/syri_venv/bin/python"
export PATH="$TOOLS/syri_venv/bin:$PATH"
# Explicit new directories prevent overwriting a prior smoke or candidate run.
mkdir "$ROOT/syri_smoke"
cd "$ROOT/syri_smoke"
cp "$TOOLS/syri_source/test/test_data/"{out.paf,tair10_chr4.fa.gz,ler_chr4.fa.gz} .
"$SYRI" --version > version.txt
"$SYRI" -c out.paf -r tair10_chr4.fa.gz -q ler_chr4.fa.gz -F P --prefix smoke_ --nc 1 > smoke.stdout 2> smoke.stderr
"$PY" - <<'PY'
from pathlib import Path
for name in ['smoke_syri.out','smoke_syri.summary','smoke_syri.vcf']:
    p=Path(name)
    assert p.is_file() and p.stat().st_size>0,name
text=Path('smoke_syri.out').read_text()
assert '\tSYN\t' in text, 'No synteny in official smoke output'
Path('PASS').write_text('Official PAF example completed with nonempty output, summary, VCF and SYN records\n')
PY
mkdir "$ROOT/syri_calls"
cd "$ROOT/syri_calls"
test -s "$ROOT/syri_smoke/PASS"
ln -s "$ROOT/inputs/Dabbi.chr.fa" ref.fa
ln -s "$ROOT/inputs/PI494237_hap1.chr.fa" query.fa
ln -s "$ROOT/dna_alignment/hap1_vs_dabbi.paf" input.paf
sha256sum ref.fa query.fa input.paf > inputs.sha256
"$SYRI" -c input.paf -r ref.fa -q query.fa -F P --prefix hap1_ --nc "$SLURM_CPUS_PER_TASK" --no-chrmatch --nosnp > syri.stdout 2> syri.stderr
# --nosnp deliberately omits short SNP/indel calls. Structural/local candidates remain.
"$PY" - <<'PY'
from pathlib import Path
for name in ['hap1_syri.out','hap1_syri.summary','hap1_syri.vcf']:
    p=Path(name)
    assert p.is_file() and p.stat().st_size>0,name
assert '\tSYN\t' in Path('hap1_syri.out').read_text()
Path('COMPLETE').write_text('SyRI application completed; candidates require independent validation\n')
PY
