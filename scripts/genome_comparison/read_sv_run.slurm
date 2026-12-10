#!/bin/bash
#SBATCH --job-name=teff_read_inv
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=read_sv_%j.out
#SBATCH --error=read_sv_%j.err
set -euo pipefail
set -x
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
W=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/read_sv
cd "$W"
P=/data/gpfs/assoc/pgl/bin/conda/conda_envs
MM=$P/ragtag/bin/minimap2
SAM=$P/wasp/bin/samtools
READS=$HOME/scratch/data/Teff/qv_hifi_k21_20260924/reads/m64047_210613_103336.ccs.fastq.gz
REF=$HOME/scratch/data/Teff/genome_comparison_remaining_20260924/inputs/Dabbi.toplevel.fa.gz
test -s smoke/PASS.json
test ! -e dabbi_hifi.bam
printf '524aaa4d0433f3c1743ca7d800d6cf34b32454956551242831bc94ee447bccae  %s\n002f82993aa5aa14b687368d1e5cdde0cc5afce25e94cb385d07c1c370821d2d  %s\n' "$READS" "$REF" | sha256sum -c - > input_checksums.log
"$MM" --version > versions.txt
"$SAM" --version >> versions.txt
venv/bin/sniffles --version >> versions.txt
# minimap2 -t5 plus its I/O thread, sort main plus -@1: at most eight concurrent threads.
# Secondary alignments suppressed; supplementary alignments and SA tags retained.
"$MM" -ax map-hifi --secondary=no -t 5 "$REF" "$READS" 2> mapping.log | "$SAM" sort -@ 1 -m 2G -T sort_tmp -o dabbi_hifi.bam - 2> sort.log
"$SAM" quickcheck -v dabbi_hifi.bam
"$SAM" index -@ 2 dabbi_hifi.bam
"$SAM" flagstat -@ 2 dabbi_hifi.bam > flagstat.txt
"$SAM" idxstats dabbi_hifi.bam > idxstats.tsv
# Keep QC-filtered records and their FILTER fields rather than discarding them.
venv/bin/sniffles --input dabbi_hifi.bam --vcf calls.vcf --threads 8 --mapq 20 --minsupport 3 --minsvlen 50 --qc-output-all --output-rnames --sample-id PI494237_assembly_HiFi > sniffles.log 2>&1
venv/bin/python read_sv_summary.py --vcf calls.vcf --candidates structural_candidates.tsv --direction directional_support.tsv --out tables
sha256sum calls.vcf > calls.sha256
printf 'Pipeline completed successfully\n' > COMPLETE
