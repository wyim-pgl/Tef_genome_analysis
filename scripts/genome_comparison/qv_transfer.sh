#!/usr/bin/env bash
#SBATCH --job-name=teff_qv_transfer
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=1
#SBATCH --mem=2G
#SBATCH --time=12:00:00
set -euo pipefail
ROOT=$HOME/scratch/data/Teff/qv_hifi_k21_20260924
SOURCE=/volume1/data/others/John/Teff/ccs/m64047_210613_103336.ccs.fastq.gz
NAS=wyim@134.197.50.14
test -s "$ROOT/smoke/PASS"
mkdir -p "$ROOT/reads"
ssh -oBatchMode=yes -oConnectTimeout=30 "$NAS" "stat -c '%n %s %y' '$SOURCE'; sha256sum '$SOURCE'" > "$ROOT/logs/nas_source_before.txt"
rsync -t --partial --append-verify --timeout=600 --info=progress2 -e 'ssh -oBatchMode=yes -oConnectTimeout=30' "$NAS:$SOURCE" "$ROOT/reads/"
cd "$ROOT/reads"
test "$(stat -c %s "${SOURCE##*/}")" = 11786465754
sha256sum "${SOURCE##*/}" > "$ROOT/logs/staged.sha256"
ssh -oBatchMode=yes -oConnectTimeout=30 "$NAS" "stat -c '%n %s %y' '$SOURCE'" > "$ROOT/logs/nas_source_after.txt"
"$HOME/scratch/bin/miniconda3/bin/python3" - "$ROOT" <<'PY'
from pathlib import Path
import sys
p = Path(sys.argv[1]) / 'logs'
before = (p/'nas_source_before.txt').read_text().splitlines()
after = (p/'nas_source_after.txt').read_text().strip()
assert before[0] == after, 'source metadata changed during transfer'
assert before[-1].split()[0] == (p/'staged.sha256').read_text().split()[0], 'SHA256 mismatch'
PY
gzip -t "${SOURCE##*/}"
printf 'transfer hash and gzip verified\n' > "$ROOT/reads/PASS"
