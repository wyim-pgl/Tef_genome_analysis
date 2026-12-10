#!/bin/bash
#SBATCH --job-name=teff_mapbias2
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00
#SBATCH --output=%x_%j.out
set -uo pipefail
REF=$HOME/scratch/data/Teff/ref
IDX=$HOME/scratch/data/Teff/hap1_test/index
AB=$HOME/scratch/data/Teff/jcvi_AB/AB_homoeolog_pairs.tsv
W=$HOME/scratch/data/Teff/mapbias
C=/data/gpfs/assoc/pgl/bin/conda/conda_envs
export PATH=$C/subread206/bin:$C/RNASEQ_bch709/bin:$C/wasp/bin:$PATH
cd "$W"
rm -f sim_1.fq sim_2.fq sim.Aligned.out.bam sim.fc.txt

# FIXES vs attempt 1:
#  -N 200 was 200 read PAIRS TOTAL across a 60 Mb transcriptome -> 0 usable.
#     60,051,633 bp at ~30x with 150 bp PE needs 6e6 pairs.
#  -d 250 made wgsim skip every transcript shorter than 400 bp; -d 200 lowers
#     that floor to 350.  Transcripts below it are still skipped, but A and B
#     homoeologs have near-identical lengths so the loss is symmetric; the
#     number dropped is reported below.
wgsim -N 6000000 -1 150 -2 150 -d 200 -s 20 -e 0 -r 0 -R 0 -X 0 -S 42 \
      paired.cds sim_1.fq sim_2.fq > wgsim.log 2>&1
echo "skipped (too short): $(grep -c 'skip sequence' wgsim.log)"
echo "simulated read pairs: $(( $(wc -l < sim_1.fq) / 4 ))"
[ -s sim_1.fq ] || { echo FATAL: no reads; exit 1; }

STAR --runThreadN 16 --genomeDir "$IDX" --readFilesIn sim_1.fq sim_2.fq \
     --outSAMtype BAM Unsorted --outFileNamePrefix sim. > star.log 2>&1
grep -E "input reads|Uniquely mapped reads %|multiple loci" sim.Log.final.out

featureCounts -T 16 -p --countReadPairs -s 0 -a "$REF/HAP1.gtf" \
    -o sim.fc.txt sim.Aligned.out.bam > fc.log 2>&1
[ -s sim.fc.txt ] || { echo FATAL: featureCounts produced nothing; exit 1; }

export AB
Rscript - <<'RS'
ab <- read.delim(Sys.getenv("AB"), header=FALSE, col.names=c("A","B"))
fc <- read.delim("sim.fc.txt", comment.char="#")
cn <- setNames(fc[[ncol(fc)]], fc$Geneid)
ab$a <- cn[ab$A]; ab$b <- cn[ab$B]
ab <- ab[!is.na(ab$a) & !is.na(ab$b) & (ab$a+ab$b) >= 50, ]
ab$frac <- ab$a/(ab$a+ab$b)
cat(sprintf("\npairs evaluated: %d of %d\n", nrow(ab), length(cn)))
cat("recovered A-fraction under UNIFORM truth (expect 0.5):\n")
cat(sprintf("  mean %.4f   median %.4f   sd %.4f\n", mean(ab$frac), median(ab$frac), sd(ab$frac)))
print(round(quantile(ab$frac, c(.01,.05,.25,.5,.75,.95,.99)), 4))
for (thr in c(0.05,0.10,0.20))
  cat(sprintf("  pairs with |bias| >= %.2f : %5d (%.1f%%)\n", thr,
              sum(abs(ab$frac-0.5)>=thr), 100*mean(abs(ab$frac-0.5)>=thr)))
cat(sprintf("\ntotal reads on A vs B: %d vs %d (A share %.4f)\n",
            sum(ab$a), sum(ab$b), sum(ab$a)/(sum(ab$a)+sum(ab$b))))
write.csv(ab[,c("A","B","a","b","frac")], "mapping_bias_per_pair.csv", row.names=FALSE)
RS
echo DONE
