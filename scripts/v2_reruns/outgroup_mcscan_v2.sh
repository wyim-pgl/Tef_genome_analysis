#!/bin/bash
# v2 rerun copy of scripts/outgroups/outgroup_mcscan.sh: only job name and the AB/EC/W paths differ.
#SBATCH --job-name=v2_outgroup_mcscan
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --output=%x_%j.out
# Fig. 2 outgroup synteny + Ks (todo A1). Modes via SP=
#   oth|zjn|sbi|sit|osa|ecu : PLAZA outgroup -> jcvi MCScan vs teff hap1 subgenome A and B, strict 1:1, Ks, triplets
#   AB                      : Ks for the 22,486 canonical A/B homoeolog pairs (jcvi_AB/AB_homoeolog_pairs.tsv)
#   ecurv                   : Ks for the existing curvula-A / curvula-B strict 1:1 pairs (mcscan_ecurv/E_{A,B}.1to1.tsv)
# Pattern follows scripts/ecurv_pipeline/ecurv_mcscan.sh. MCScan min cluster size stays at the jcvi default (4),
# the same setting that produced the canonical A/B pairs and curvula triplets, so Ks sets are comparable.
# jcvi 1.5.8 CLI verified 2026-10-01: ks prepare pairsfile cdsfile -o paired.fa ; ks calc paired.fa -o out.ks --workdir ; ks report.
# Codex review (2026-10-01) applied: 9-column GFF normalisation, gene_id guard, CDS prefilter (frame, stops, >=100 codons),
# chromosome/scaffold filter (>=20 genes), explicit exit-code gating, no --pairs option.
set -uo pipefail
SP=${1:-${SP:-}}; [ -n "$SP" ] || { echo "usage: sbatch outgroup_mcscan.sh <oth|zjn|sbi|sit|osa|ecu|AB|ecurv>"; exit 1; }
D=$HOME/scratch/data/Teff/outgroups_plaza_monocots05
AB=$HOME/scratch/data/Teff/v2_reruns_20261004/jcvi_AB_v2   # v2
EC=$HOME/scratch/data/Teff/v2_reruns_20261004/mcscan_ecurv_v2   # v2
W=$HOME/scratch/data/Teff/v2_reruns_20261004/mcscan_outgroups_v2/$SP   # v2
JP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/jcvi/bin
WP=/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin
export PATH=$JP:$WP:$PATH
mkdir -p "$W"; cd "$W"
: > run_summary.txt
log() { echo "$*" | tee -a run_summary.txt; }
die() { log "FAIL: $*"; exit 1; }

# Keep only CDS that are frame-0 complete ORFs: length%3==0, no internal stop, >=100 codons; strip terminal stop.
filter_cds() { # in out
  python - "$1" "$2" <<'PY'
import sys
inp,out=sys.argv[1],sys.argv[2]; stops={"TAA","TAG","TGA"}
def recs(p):
    h=None;s=[]
    for l in open(p):
        if l.startswith(">"):
            if h: yield h,"".join(s)
            h=l[1:].split()[0]; s=[]
        else: s.append(l.strip().upper())
    if h: yield h,"".join(s)
kept=dropped={"frame":0,"internal_stop":0,"short":0,"ambiguous":0}; n=k=0
with open(out,"w") as f:
    for h,s in recs(inp):
        n+=1
        if len(s)%3: dropped["frame"]+=1; continue
        if s[-3:] in stops: s=s[:-3]
        cod=[s[i:i+3] for i in range(0,len(s),3)]
        if any(c in stops for c in cod): dropped["internal_stop"]+=1; continue
        if len(cod)<100: dropped["short"]+=1; continue
        if any(ch not in "ACGT" for ch in s): dropped["ambiguous"]+=1; continue
        f.write(">"+h+"\n"+s+"\n"); k+=1
print(f"cds_filter {inp}: in={n} kept={k} dropped={dropped}")
PY
}

# Ks for a pairs file: ks_pairs NAME PAIRSFILE CDS1 [CDS2 ...]
ks_pairs() {
  local name=$1 pairs=$2; shift 2
  [ -s "$pairs" ] || die "pairs file $pairs empty"
  cat "$@" > $name.raw.cds
  filter_cds $name.raw.cds $name.filt.cds | tee -a run_summary.txt
  # keep pairs whose both members survived the filter
  grep '>' $name.filt.cds | tr -d '>' | sort > $name.filt.ids
  awk -F'\t' 'NR==FNR{k[$1];next} ($1 in k) && ($2 in k){print $1"\t"$2}' $name.filt.ids "$pairs" > $name.pairs
  log "$name: pairs_in=$(wc -l < "$pairs") pairs_after_cds_filter=$(wc -l < $name.pairs)"
  [ "$(wc -l < $name.pairs)" -gt 100 ] || die "$name too few pairs after filter"
  python -m jcvi.compara.ks prepare $name.pairs $name.filt.cds -o $name.paired.cds.fasta 2> $name.prepare.log || die "ks prepare $name"
  [ -s $name.paired.cds.fasta ] || die "ks prepare produced empty $name.paired.cds.fasta"
  mkdir -p ks_work_$name
  python -m jcvi.compara.ks calc $name.paired.cds.fasta --msa clustalw --workdir $PWD/ks_work_$name -o $name.ks 2> $name.calc.log || die "ks calc $name"
  local n; n=$(grep -v -c '^name' $name.ks || true)
  [ "${n:-0}" -gt 100 ] || die "ks output $name.ks has $n rows"
  python -m jcvi.compara.ks report $name.ks --vmax 3 > $name.ks.report 2>&1 || log "WARN ks report failed for $name"
  log "$name: ks_rows=$n ks_median_yn=$(awk -F',' 'NR>1 && $2+0>0 && $2+0<99 {print $2}' $name.ks | sort -g | awk '{a[NR]=$1} END{print (NR?a[int((NR+1)/2)]:"NA")}')"
}

case $SP in
AB)
  [ -s $AB/AB_homoeolog_pairs.tsv ] || die "missing AB pairs"
  sha256sum $AB/AB_homoeolog_pairs.tsv $AB/subgA.cds $AB/subgB.cds > inputs.sha256
  ks_pairs AB $AB/AB_homoeolog_pairs.tsv $AB/subgA.cds $AB/subgB.cds
  ;;
ecurv)
  for f in $EC/E_A.1to1.tsv $EC/E_B.1to1.tsv $EC/ecurv.cds; do [ -s $f ] || die "missing $f"; done
  sha256sum $EC/E_A.1to1.tsv $EC/E_B.1to1.tsv $EC/ecurv.cds $AB/subgA.cds $AB/subgB.cds > inputs.sha256
  ks_pairs ecurv_A $EC/E_A.1to1.tsv $EC/ecurv.cds $AB/subgA.cds
  ks_pairs ecurv_B $EC/E_B.1to1.tsv $EC/ecurv.cds $AB/subgB.cds
  ;;
*)
  GFF=$D/$SP/annotation.selected_transcript.all_features.$SP.gff3.gz
  CDS=$D/$SP/cds.selected_transcript.$SP.fasta.gz
  for f in "$GFF" "$CDS" $AB/subgA.cds $AB/subgA.bed $AB/subgB.cds $AB/subgB.bed $AB/AB_homoeolog_pairs.tsv; do [ -s "$f" ] || die "missing $f"; done
  grep -F "$(basename $GFF)" $D/manifest.tsv > /dev/null || die "GFF not in download manifest"
  sha256sum "$GFF" "$CDS" > inputs.sha256
  # ---- gene BED: normalise >9-column rows (TAB-split source; lab wiki) by keeping col1 + last 7 columns ----
  zcat "$GFF" | awk -F'\t' 'BEGIN{OFS="\t"} /^#/{next}
      { if (NF>9) { n9++; $2=""; for(i=NF-7;i<=NF;i++) o[i]=$i; line=$1; for(i=NF-7;i<=NF;i++) line=line"\t"$i; $0=line }
        if (NF!=9) { bad++; next }
        if ($3=="gene") { if (match($9,/gene_id=[^;]+/)==0) { nogid++; next }
          g=substr($9,RSTART+8,RLENGTH-8); print $1,$4-1,$5,g,0,$7 } }
      END { printf "gff_norm\tjoined_rows=%d\tunparsable=%d\tgene_without_gene_id=%d\n", n9+0, bad+0, nogid+0 > "/dev/stderr" }' \
      2>> run_summary.txt | sort -k1,1 -k2,2n > $SP.all.bed
  # ---- keep chromosomes/scaffolds with >=20 genes ----
  cut -f1 $SP.all.bed | sort | uniq -c | awk '$1>=20{print $2}' > $SP.keep_seqs
  awk 'NR==FNR{k[$1];next} ($1 in k)' $SP.keep_seqs $SP.all.bed > $SP.bed
  log "$SP: genes_all=$(wc -l < $SP.all.bed) seqs_all=$(cut -f1 $SP.all.bed | sort -u | wc -l) genes_kept=$(wc -l < $SP.bed) seqs_kept=$(wc -l < $SP.keep_seqs)"
  # ---- CDS keyed by gene id ('>transcript | gene' header verified for oth, sbi) ----
  zcat "$CDS" | awk '/^>/{n=split($0,a," \\| "); if(n<2){bad++; next} g=a[2]; print ">"g; next} {print} END{if(bad) print "CDS headers without gene field: " bad > "/dev/stderr"}' 2>> run_summary.txt > $SP.cds
  cut -f4 $SP.bed | sort > .bedids; grep '>' $SP.cds | tr -d '>' | sort > .cdsids
  comm -12 .bedids .cdsids > .both
  awk 'NR==FNR{k[$1];next} ($4 in k)' .both $SP.bed > t && mv t $SP.bed
  seqkit grep -f .both $SP.cds > t && mv t $SP.cds
  log "$SP: bed_cds_shared=$(wc -l < .both)"
  [ "$(wc -l < .both)" -gt 10000 ] || die "too few genes after bed/cds join"
  # ---- MCScan vs subgenome A and B ----
  for SG in A B; do
    ln -sf $AB/subg$SG.cds subg$SG.cds; ln -sf $AB/subg$SG.bed subg$SG.bed
    if [ ! -s $SP.subg$SG.anchors ]; then
      python -m jcvi.compara.catalog ortholog $SP subg$SG --no_strip_names --cpus=16 > ortholog_$SG.log 2>&1 || die "catalog ortholog $SP subg$SG"
    fi
    A=$SP.subg$SG.anchors; [ -s $A ] || die "no anchors for $SP subg$SG"
    grep -v '^#' $A | awk -F'\t' 'NF>=2 && $1!=""{print $1"\t"$2}' | sort -u > ${SP}_$SG.all.tsv
    awk -F'\t' 'NR==FNR{a[$1]++;b[$2]++;next} a[$1]==1 && b[$2]==1' ${SP}_$SG.all.tsv ${SP}_$SG.all.tsv > ${SP}_$SG.1to1.tsv
    log "$SP-$SG: blocks=$(grep -c '^###' $A) anchor_rows=$(wc -l < ${SP}_$SG.all.tsv) uniq_$SP=$(cut -f1 ${SP}_$SG.all.tsv | sort -u | wc -l) uniq_$SG=$(cut -f2 ${SP}_$SG.all.tsv | sort -u | wc -l) strict1to1=$(wc -l < ${SP}_$SG.1to1.tsv)"
    [ "$(wc -l < ${SP}_$SG.1to1.tsv)" -gt 1000 ] || die "too few 1:1 pairs $SP-$SG"
    ks_pairs ${SP}_$SG ${SP}_$SG.1to1.tsv $SP.cds subg$SG.cds
  done
  # ---- triplets: outgroup gene whose A and B partners are an A/B homoeolog pair ----
  awk -F'\t' 'BEGIN{OFS="\t"} FILENAME==ARGV[1]{ab[$1]=$2; next}
    FILENAME==ARGV[2]{ea[$1]=$2; next}
    ($1 in ea) && (ea[$1] in ab) && ab[ea[$1]]==$2 {print $1,ea[$1],$2}' \
    $AB/AB_homoeolog_pairs.tsv ${SP}_A.1to1.tsv ${SP}_B.1to1.tsv > ${SP}_A_B.triplets.tsv
  # per-chromosome symmetry: outgroup seq -> (A chr, B chr) of its triplets
  awk -F'\t' 'NR==FNR{c[$4]=$1; next} {split($2,a,"_"); split($3,b,"_"); print c[$1]"\t"a[1]"\t"b[1]}' $SP.bed ${SP}_A_B.triplets.tsv \
    | sort | uniq -c | sort -k2,2 -k1,1nr > ${SP}_triplet_chromosome_pairing.txt
  log "$SP: triplets=$(wc -l < ${SP}_A_B.triplets.tsv) (A:B partners that are a canonical homoeolog pair); chromosome pairing table ${SP}_triplet_chromosome_pairing.txt"
  ;;
esac
sha256sum *.tsv *.ks 2>/dev/null > outputs.sha256
touch MCSCAN_COMPLETE; log "COMPLETE $(date -u)"
