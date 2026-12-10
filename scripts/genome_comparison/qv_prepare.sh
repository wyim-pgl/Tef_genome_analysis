#!/usr/bin/env bash
#SBATCH --job-name=teff_qv_prepare
#SBATCH --account=cpu-s2-pgl-0
#SBATCH --partition=cpu-s2-core-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=01:00:00
set -euo pipefail
ROOT=$HOME/scratch/data/Teff/qv_hifi_k21_20260924
mkdir -p "$ROOT"/{tools,Rlib,smoke,logs}
cd "$ROOT/tools"
curl -fL --retry 3 -o meryl-1.4.1.Linux-amd64.tar.xz https://github.com/marbl/meryl/releases/download/v1.4.1/meryl-1.4.1.Linux-amd64.tar.xz
curl -fL --retry 3 -o merqury-88f37c0f4dbb073001d194bcc5d5989a0b0527df.tar.gz https://codeload.github.com/marbl/merqury/tar.gz/88f37c0f4dbb073001d194bcc5d5989a0b0527df
sha256sum *.tar.* > archive.sha256
tar -xJf meryl-1.4.1.Linux-amd64.tar.xz
tar -xzf merqury-88f37c0f4dbb073001d194bcc5d5989a0b0527df.tar.gz
source "$ROOT/scripts/qv_environment.sh"
Rscript -e 'install.packages("argparse", lib=Sys.getenv("R_LIBS_USER"), repos="https://cloud.r-project.org")'
Rscript -e 'stopifnot(all(vapply(c("argparse","ggplot2","scales"), requireNamespace, logical(1), quietly=TRUE))); sessionInfo()' > "$ROOT/logs/R_session.txt"
java -version
samtools --version
bedtools --version
meryl --version
Rscript "$MERQURY/plot/plot_spectra_cn.R" --help
mkdir "$ROOT/smoke_${SLURM_JOB_ID}"
cd "$ROOT/smoke_${SLURM_JOB_ID}"
python3 "$ROOT/scripts/qv_smoke_data.py"
meryl count k=21 threads=2 memory=4 output smoke_reads.meryl smoke_reads.fa
bash "$MERQURY/merqury.sh" smoke_reads.meryl smoke_hap1.fa smoke_hap2.fa smoke
python3 "$ROOT/scripts/qv_validate.py" smoke
printf 'smoke passed: %s\n' "$PWD" > "$ROOT/smoke/PASS"
