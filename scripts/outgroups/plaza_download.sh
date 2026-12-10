#!/bin/bash
#SBATCH --job-name=teff_plaza_dl
#SBATCH --account=cpu-s1-pgl-0
#SBATCH --partition=cpu-s1-pgl-0
#SBATCH --cpus-per-task=2
#SBATCH --mem=4G
#SBATCH --output=%x_%j.out
# Download PLAZA Monocots 5.0 outgroup data for the teff Fig. 2 synteny/Ks panel.
# Species: oth Oropetium thomaeum (COGE v2.0), zjn Zoysia japonica (Chloridoideae diploid),
#          sbi Sorghum bicolor (JGI v3.1), sit Setaria italica (JGI v2.2), osa Oryza sativa japonica (IRGSP-1.0),
#          ecu Eragrostis curvula (CERZOS_E.curvula1.0, same source as our Ensembl copy; PLAZA-standardised IDs).
# Nothing is overwritten; every file gets sha256, byte size and server Content-Length in manifest.tsv.
set -uo pipefail
BASE=https://ftp.psb.ugent.be/pub/plaza/plaza_public_monocots_05
OUT=${OUT:-$HOME/scratch/data/Teff/outgroups_plaza_monocots05}
SPECIES=${SPECIES:-"oth zjn sbi sit osa ecu"}
mkdir -p "$OUT"; cd "$OUT"
MAN=manifest.tsv
[ -s $MAN ] || printf 'species\tcategory\tfile\tbytes\tcontent_length\tsha256\turl\tdownloaded_utc\n' > $MAN

fetch() { # species category relpath
  local sp=$1 cat=$2 rel=$3 url=$BASE/$3 dest=$OUT/$1/$(basename "$3")
  mkdir -p "$OUT/$sp"
  if [ -s "$dest" ] && grep -qF "$(basename "$3")" $MAN; then echo "skip $rel"; return 0; fi
  local cl; cl=$(curl -sIL -m 60 "$url" | awk 'tolower($1)=="content-length:"{v=$2} END{gsub("\r","",v); print v}')
  wget -q --tries=5 --waitretry=20 -O "$dest" "$url" || { echo "FAIL $rel"; rm -f "$dest"; return 1; }
  local bytes; bytes=$(stat -c %s "$dest")
  if [ -n "$cl" ] && [ "$cl" != "$bytes" ]; then echo "SIZE MISMATCH $rel ($bytes vs $cl)"; mv "$dest" "$dest.partial"; return 1; fi
  if [[ "$dest" == *.gz ]]; then gzip -t "$dest" || { echo "GZIP CORRUPT $rel"; mv "$dest" "$dest.corrupt"; return 1; }; fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$sp" "$cat" "$(basename "$3")" "$bytes" "${cl:-NA}" \
    "$(sha256sum "$dest" | cut -d' ' -f1)" "$url" "$(date -u +%Y-%m-%dT%H:%M:%SZ)" >> $MAN
  echo "ok $rel $bytes"
}

# global tables
fetch global species_information SpeciesInformation/species_information.csv.gz
fetch global genefamilies GeneFamilies/genefamily_data.ORTHOFAM.csv.gz
fetch global genefamilies GeneFamilies/genefamily_data.HOMFAM.csv.gz
# Global IntegrativeOrthology files (ORTHO 6.7 GB, BHIF 1.0 GB, TROG 0.7 GB, anchor_point 0.2 GB) cover all 52
# species and are redundant with the per-species IntegrativeOrthologySpecies/*.tsv.gz fetched below; skipped.

for sp in $SPECIES; do
  fetch $sp annot_sources SpeciesInformation/annot_sources.$sp.csv.gz
  fetch $sp genome Genomes/$sp.fasta.gz
  fetch $sp cds_selected Fasta/cds.selected_transcript.$sp.fasta.gz
  fetch $sp proteome_selected Fasta/proteome.selected_transcript.$sp.fasta.gz
  fetch $sp cds_all Fasta/cds.all_transcripts.$sp.fasta.gz
  fetch $sp proteome_all Fasta/proteome.all_transcripts.$sp.fasta.gz
  fetch $sp gff_selected GFF/$sp/annotation.selected_transcript.all_features.$sp.gff3.gz
  fetch $sp gff_all GFF/$sp/annotation.all_transcripts.all_features.$sp.gff3.gz
  fetch $sp annotation Annotation/annotation.selected_transcript.$sp.csv.gz
  fetch $sp id_conversion IdConversion/id_conversion.$sp.csv.gz
  fetch $sp integrative_orthology IntegrativeOrthologySpecies/integrative_orthology.$sp.tsv.gz
  fetch $sp anchorpoints_intra AnchorpointsIntraSpecies/anchorpoints_intra_species.$sp.csv.gz
done
echo "DONE $(date -u)"; printf 'manifest rows: %s\n' "$(($(wc -l < $MAN)-1))"
grep -c "" $MAN > /dev/null
touch DOWNLOAD_COMPLETE
