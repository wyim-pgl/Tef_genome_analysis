#!/usr/bin/env python3
"""T5 step 1: map our strict 1:1 hap1 A/B pairs to Dabbi pairs and extract the
VanBuren 2020 Source Data (Fig. 5a mean TPM) sign tally per pair.

Usage: 01_match_pairs_source_tally.py SOURCE_XLSX REPO_ROOT OUT_DIR

SOURCE_XLSX = 41467_2020_14724_MOESM4_ESM.xlsx (Nat Commun 11:884 Source Data),
https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-020-14724-z/MediaObjects/41467_2020_14724_MOESM4_ESM.xlsx
Not stored in the repo; its sha256 is written to OUT_DIR/source_data_sha256.txt.

Matched pair = both copies of our pair have a reciprocal-best-hit candidate at
70% coverage (gene_correspondence/tables/reciprocal_candidates_cov70.tsv),
A maps to a Dabbi A-subgenome gene, B to a Dabbi B gene, and both Dabbi genes
are present in the Source Data TPM sheet.
"""
import collections
import csv
import gzip
import hashlib
import os
import sys

import openpyxl


def subgenome(gene_id):
    # Dabbi IDs look like Et_10A_000001; the chromosome token ends in A/B/n(Un)
    return gene_id.split("_")[1][-1]


def main(xlsx, root, out):
    os.makedirs(out, exist_ok=True)
    with open(xlsx, "rb") as fh:
        digest = hashlib.sha256(fh.read()).hexdigest()
    with open(os.path.join(out, "source_data_sha256.txt"), "w") as fh:
        fh.write(f"{digest}  41467_2020_14724_MOESM4_ESM.xlsx\n")

    wb = openpyxl.load_workbook(xlsx, read_only=True)
    rows = list(wb["Fig 5a"].iter_rows(values_only=True))
    if rows[1][0] != "GeneID":
        sys.exit("unexpected Fig 5a header: %r" % (rows[1],))
    tissues = list(rows[1][1:])
    tpm = {r[0]: [float(v or 0) for v in r[1:]] for r in rows[2:] if r[0]}

    pairs_path = os.path.join(root, "analysis/genome_publication/rna_annotation_impact/inputs/jcvi_AB__AB_homoeolog_pairs.tsv")
    pairs = [line.split() for line in open(pairs_path)]
    if len(pairs) != 22486 or len({p[0] for p in pairs}) != len(pairs) or len({p[1] for p in pairs}) != len(pairs):
        sys.exit("pair table is not the 22,486 strict 1:1 set")

    rbh_path = os.path.join(root, "analysis/genome_comparison/gene_correspondence/tables/reciprocal_candidates_cov70.tsv")
    rbh = {d["own_gene"]: d["dabbi_gene"] for d in csv.DictReader(open(rbh_path), delimiter="\t")}

    matched, why = [], collections.Counter()
    for a, b in pairs:
        da, db = rbh.get(a), rbh.get(b)
        if not da or not db:
            why["copy_without_rbh"] += 1
        elif subgenome(da) != "A" or subgenome(db) != "B":
            why["ab_label_discordant"] += 1
        elif da not in tpm or db not in tpm:
            why["not_in_source_tpm"] += 1
        else:
            matched.append((a, b, da, db))
    assert len({m[2] for m in matched}) == len(matched) == len({m[3] for m in matched})

    with open(os.path.join(out, "matched_pairs_cov70.tsv"), "w") as fh:
        fh.write("own_A\town_B\tdabbi_A\tdabbi_B\n")
        for m in matched:
            fh.write("\t".join(m) + "\n")

    # Oropetium-anchored A/B pairs from the same Source Data, reduced to strict 1:1 (reference set)
    tri = [r for r in list(wb["Fig 4c, Suppl Fig 5, 7, 8"].iter_rows(values_only=True))[2:] if r[1] and r[2]]
    ca = collections.Counter(r[1] for r in tri)
    cb = collections.Counter(r[2] for r in tri)
    orop = sorted({(r[1], r[2]) for r in tri if ca[r[1]] == 1 and cb[r[2]] == 1
                   and r[1] in tpm and r[2] in tpm and subgenome(r[1]) == "A" and subgenome(r[2]) == "B"})

    # long table: pair x tissue mean TPM for both copies (tallied in step 2)
    with gzip.open(os.path.join(out, "source_tpm_per_pair.tsv.gz"), "wt") as fh:
        fh.write("pair_set\tdabbi_A\tdabbi_B\ttissue\tA_tpm\tB_tpm\n")
        for label, plist in (("matched_cov70", [(m[2], m[3]) for m in matched]), ("oropetium_1to1", orop)):
            for da, db in plist:
                for j, t in enumerate(tissues):
                    fh.write(f"{label}\t{da}\t{db}\t{t}\t{tpm[da][j]}\t{tpm[db][j]}\n")

    print(f"pairs {len(pairs)} | matched {len(matched)} | excluded {dict(why)} | oropetium 1:1 {len(orop)}")
    print("source tissues:", ",".join(tissues))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
