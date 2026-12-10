#!/bin/bash
# Submit with explicit CLI account/partition/resources; no activation/global changes.
set -euo pipefail
ROOT=${HIC_ROOT:-$HOME/scratch/data/Teff/Teff_genome_publication/hic_qc}
TOOLS=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export HIC_BWA=$TOOLS/hic/bin/bwa HIC_SAMTOOLS=$TOOLS/wasp/bin/samtools
PY=$TOOLS/wasp/bin/python
NAS=wyim@134.197.50.14
SOURCE=/volume1/data/others/John/Teff/hic/Cleandata/trim
R1=CKDL210007521-1a_L6_1_clean.rd_val_1.fq.gz
R2=CKDL210007521-1a_L6_2_clean.rd_val_2.fq.gz
REF=$HOME/scratch/data/Teff/ref/HAP1.fa
mkdir -p "$ROOT/logs"
cd "$ROOT"
exec > >(tee -a "logs/${1}_${SLURM_JOB_ID}.log") 2>&1
set -x
date -u
hostname
printf 'job=%s phase=%s\n' "$SLURM_JOB_ID" "$1"
if [[ $1 == stage ]]; then
    "$PY" -m unittest discover -s tests -p 'test_publication_hic*.py'
    "$PY" --version > python.version
    "$HIC_SAMTOOLS" --version > samtools.version
    "$HIC_BWA" 2> bwa.version || [[ $? == 1 ]]
    sha256sum scripts/genome_publication/hic_qc* tests/test_publication_hic* > code.sha256
    # Capacity checked before any input staging; 45.9GB inputs plus 30GB reserve.
    "$PY" -c 'import shutil; assert shutil.disk_usage(".").free > 75888797248, "Insufficient free disk: do not delete other data"'
    ssh -o BatchMode=yes "$NAS" "stat -c '%s %Y %n' '$SOURCE/$R1' '$SOURCE/$R2'" > source.before.stat
    mkdir -p staged reference
    # rsync protocol-31 source whole-file MD5 checksums (%C), plus verified transfer.
    # NAS only performs normal file-transfer/checksum I/O; all analysis runs here.
    for READ in "$R1" "$R2"; do
        rsync -avc --append-verify --out-format='%i %l %C %n' -e 'ssh -o BatchMode=yes' "$NAS:$SOURCE/$READ" staged/ | tee -a source.rsync_checksums.log
    done
    ssh -o BatchMode=yes "$NAS" "stat -c '%s %Y %n' '$SOURCE/$R1' '$SOURCE/$R2'" > source.after.stat
    cmp source.before.stat source.after.stat
    sha256sum staged/*.gz > staged.sha256
    # Copy only this reference to isolate the new BWA index from existing analyses.
    cp -p "$REF" reference/HAP1.fa
    sha256sum "$REF" reference/HAP1.fa > reference.sha256
    "$PY" -c 'import sys;sys.path.insert(0,"scripts/genome_publication");import hic_qc; n=hic_qc.reference("reference/HAP1.fa");assert sum(n.values())==581750545;assert len([x for x in n if hic_qc.re.fullmatch(r"HAP1_Teff1H(?:[1-9]|10)[AB]",x)])==20'
    "$PY" scripts/genome_publication/hic_qc.py sample "staged/$R1" "staged/$R2" sample
    touch STAGE_COMPLETE
elif [[ $1 == map ]]; then
    test -f STAGE_COMPLETE
    sha256sum -c reference.sha256
    "$HIC_BWA" index reference/HAP1.fa
    # Six mapper threads plus two sort threads remain within eight CPUs.
    "$HIC_BWA" mem -t 6 -5SP reference/HAP1.fa sample/R1.fq sample/R2.fq 2> logs/bwa.mem.log |
        "$HIC_SAMTOOLS" sort -n -@ 1 -m 2G -T "$ROOT/sort_tmp" -o sample.namesort.bam -
    "$HIC_SAMTOOLS" quickcheck -v sample.namesort.bam
    "$HIC_SAMTOOLS" view -h sample.namesort.bam |
        "$PY" scripts/genome_publication/hic_qc.py contacts reference/HAP1.fa qc
    "$PY" -c 'import json; a=json.load(open("sample/sampling.json")); b=json.load(open("qc/qc.json")); assert a["selected_pairs"]==b["counts"]["input_pairs"], "SAM/input pair accounting mismatch"'
    "$PY" scripts/genome_publication/hic_qc.py plot qc
    sha256sum sample.namesort.bam qc/* > output.sha256
    touch MAP_COMPLETE
else
    printf 'Unknown phase\n' >&2; exit 2
fi
date -u
