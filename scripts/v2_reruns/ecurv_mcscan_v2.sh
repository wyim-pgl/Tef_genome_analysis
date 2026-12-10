#!/bin/bash
# v2 rerun copy of pronghorn ~/scratch/data/Teff/ecurv_mcscan.sh (v1 copy: ecurv_mcscan_v1_reference.sh): AB/W paths, v1 curvula inputs reused, --time dropped.
#SBATCH --job-name=v2_ecurv_mcscan
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# E. curvula (diploid, x=10) vs teff hap1 subgenomes A and B, jcvi MCScan on CDS.
# curvula is the outgroup of both A and B (V12: 14.5 vs 5 Mya), so each curvula
# gene should have one syntenic A copy and one syntenic B copy.  Run against A and
# B separately (each expected ~1:1), then join with the A/B homoeolog table
# (jcvi_AB/AB_homoeolog_pairs.tsv) into curvula-A-B triplets.
set -uo pipefail
R=$HOME/scratch/data/Teff/ref_ecurv
AB=$HOME/scratch/data/Teff/v2_reruns_20261004/jcvi_AB_v2   # v2
W=$HOME/scratch/data/Teff/v2_reruns_20261004/mcscan_ecurv_v2   # v2
JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
export PATH=$JP:$WP:$PATH
mkdir -p "$W"; cd "$W"
# v2: reuse v1 curvula CDS/BED (curvula side unchanged); the [ -s ] guards then skip rebuilding
[ -s ecurv.cds ] || cp $HOME/scratch/data/Teff/mcscan_ecurv/ecurv.cds ecurv.cds
[ -s ecurv.bed ] || cp $HOME/scratch/data/Teff/mcscan_ecurv/ecurv.bed ecurv.bed
P=Eragrostis_curvula.CERZOS_E.curvula1.0
B=https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/fasta/eragrostis_curvula/cds

# ---- curvula inputs: longest CDS per protein-coding gene + gene BED ----
if [ ! -s $R/$P.cds.all.fa.gz ]; then
  curl -sSfL -o $R/$P.cds.all.fa.gz $B/$P.cds.all.fa.gz
  curl -sSfL -o $R/CHECKSUMS.cds $B/CHECKSUMS
  [ "$(sum $R/$P.cds.all.fa.gz)" = "$(grep cds.all.fa.gz $R/CHECKSUMS.cds | awk '{print $1" "$2}')" ] \
    || { echo "CDS checksum mismatch"; exit 1; }
fi
[ -s ecurv.cds ] || zcat $R/$P.cds.all.fa.gz \
  | awk '/^>/{if(id)print id"\t"seq; match($0,/gene:[^ ]+/); id=substr($0,RSTART+5,RLENGTH-5); seq=""; next}
         {seq=seq $0} END{print id"\t"seq}' \
  | awk -F'\t' '{if(length($2)>len[$1]){len[$1]=length($2); s[$1]=$2}} END{for(g in s) print ">"g"\n"s[g]}' > ecurv.cds
[ -s ecurv.bed ] || awk -F'\t' 'BEGIN{OFS="\t"} $3=="gene" && $9 ~ /gene_biotype "protein_coding"/ {
    match($9,/gene_id "[^"]+"/); g=substr($9,RSTART+9,RLENGTH-10); print $1,$4-1,$5,g,0,$7}' $R/ecurv.gtf \
  | sort -k1,1 -k2,2n > ecurv.bed
# keep only genes present in both files
cut -f4 ecurv.bed | sort > .bedids; grep '>' ecurv.cds | tr -d '>' | sort > .cdsids
comm -12 .bedids .cdsids > .both
awk 'NR==FNR{k[$1];next} ($4 in k)' .both ecurv.bed > t && mv t ecurv.bed
seqkit grep -f .both ecurv.cds > t && mv t ecurv.cds
echo "curvula: cds=$(grep -c '>' ecurv.cds) bed=$(wc -l < ecurv.bed) seqs=$(cut -f1 ecurv.bed | sort -u | wc -l)"

for SG in A B; do
  ln -sf $AB/subg$SG.cds subg$SG.cds; ln -sf $AB/subg$SG.bed subg$SG.bed
  python -m jcvi.compara.catalog ortholog ecurv subg$SG --no_strip_names --cpus=16
  A=ecurv.subg$SG.anchors
  grep -v '^#' $A | awk -F'\t' 'NF>=2 && $1!=""{print $1"\t"$2}' | sort -u > E_$SG.all.tsv
  # strict 1:1 -- computed AND applied (quarantine Q8.7)
  awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1 && b[$2]==1' E_$SG.all.tsv E_$SG.all.tsv > E_$SG.1to1.tsv
  printf "curvula-%s anchors rows=%s uniqE=%s uniq%s=%s strict1to1=%s\n" $SG \
    $(wc -l < E_$SG.all.tsv) $(cut -f1 E_$SG.all.tsv | sort -u | wc -l) $SG \
    $(cut -f2 E_$SG.all.tsv | sort -u | wc -l) $(wc -l < E_$SG.1to1.tsv)
done

# ---- triplets: curvula gene whose A and B partners are themselves an A/B homoeolog pair ----
awk -F'\t' 'BEGIN{OFS="\t"}
  FILENAME==ARGV[1]{ab[$1]=$2; next}
  FILENAME==ARGV[2]{eA[$1]=$2; next}
  FILENAME==ARGV[3]{eB[$1]=$2; next}
  END{print "ecurv","teffA","teffB";
      for(e in eA) if((e in eB) && ab[eA[e]]==eB[e]) print e,eA[e],eB[e]}' \
  $AB/AB_homoeolog_pairs.tsv E_A.1to1.tsv E_B.1to1.tsv > triplets.tsv
awk -F'\t' 'NR>1{print $1}' triplets.tsv | sort | uniq -d | wc -l | xargs echo "duplicate curvula ids in triplets:"
echo "triplets (curvula : A : B, consistent with A/B table): $(($(wc -l < triplets.tsv)-1))"
echo "curvula-A only 1:1: $(wc -l < E_A.1to1.tsv) | curvula-B only 1:1: $(wc -l < E_B.1to1.tsv)"
head -3 triplets.tsv
echo DONE
