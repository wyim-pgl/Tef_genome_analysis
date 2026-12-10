#!/usr/bin/env python3
"""Re-tabulate the fixed annotation audit against the primary 71-library fits.

The September 25 structural audit and its 72-library expression results remain
unchanged. This writes only annotation_overlap71/; it does not refit any model.
"""
import csv
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
IMPACT = "analysis/genome_publication/rna_annotation_impact"
OUT = "analysis/exclude_P37C_1_Rep3/annotation_overlap71"


def finite(value):
    try:
        return math.isfinite(float(value))
    except (ValueError, TypeError):
        return False


def is_de(row, time):
    return (finite(row.get("padj_" + time)) and finite(row.get("lfc_" + time))
            and float(row["padj_" + time]) < 0.05 and abs(float(row["lfc_" + time])) >= 1)


def de_overlap(flagged, de):
    summary, detail = [], []
    exposed = set(flagged)
    novel = {g for g, row in flagged.items() if int(row["novel_gene_union_bp"]) > 0}
    for genotype, rows in de.items():
        if len({r["gene"] for r in rows}) != len(rows):
            raise ValueError(f"duplicate DE gene: {genotype}")
        for time in ("T2", "T3"):
            tested = {r["gene"] for r in rows if finite(r["padj_" + time])}
            hit = {r["gene"] for r in rows if is_de(r, time)}
            summary.append(dict(genotype=genotype, time=time, rows=len(rows), tested_padj=len(tested), DE=len(hit),
                                exposed_tested=len(exposed & tested), exposed_DE=len(exposed & hit),
                                novel_tested=len(novel & tested), novel_DE=len(novel & hit)))
            for r in rows:
                if r["gene"] in exposed:
                    detail.append(dict(genotype=genotype, time=time, gene=r["gene"], tested=r["gene"] in tested,
                                       DE=r["gene"] in hit, lfc=r["lfc_" + time], padj=r["padj_" + time],
                                       novel_union=r["gene"] in novel))
    return summary, detail


def build(root=ROOT):
    root = Path(root)
    sources = {}

    def read(rel, sep=","):
        path = root / rel
        sources[rel] = hashlib.sha256(path.read_bytes()).hexdigest()
        with path.open(newline="") as fh:
            return list(csv.DictReader(fh, delimiter=sep))

    flagged = {r["gene"]: r for r in read(f"{IMPACT}/gene_exposure.tsv", "\t")}
    # Structural audit universes are frozen; only expression status is refreshed.
    pair_rows = read(f"{IMPACT}/HEB_pair_exposure.tsv", "\t")
    exposed_pairs = {r["pair"]: r for r in pair_rows}
    triplets = read(f"{IMPACT}/inputs/mcscan_ecurv__triplets.tsv", "\t")
    de = {g: read(f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv") for g in ("D", "P37", "P55")}
    de_summary, de_detail = de_overlap(flagged, de)
    pooled = read("analysis/heb_inputs/P2_HEB_bias_corrected.csv")
    shifts = {g: read(f"analysis/heb_inputs/P3_simple_{g}.csv") for g in de}
    heb_summary, heb_detail = [], []
    for label, rows in [("P2", pooled)] + list(shifts.items()):
        if len({r["pair"] for r in rows}) != len(rows):
            raise ValueError(f"duplicate HEB pair: {label}")
        for time in (["pooled"] if label == "P2" else ["T2", "T3"]):
            field = "p_vs_sim" if label == "P2" else "padj_" + time
            for scope in (["all", "clean"] if label == "P2" else ["all"]):
                selected = [r for r in rows if scope == "all" or r["clean"] == "TRUE"]
                tested = [r for r in selected if finite(r[field])]
                hits = [r for r in tested if float(r[field]) < 0.05]
                heb_summary.append(dict(result=label, time=time, scope=scope, rows=len(selected), tested=len(tested),
                                        exposed_rows=sum(r["pair"] in exposed_pairs for r in selected),
                                        exposed_tested=sum(r["pair"] in exposed_pairs for r in tested),
                                        significant_padj=len(hits) if label != "P2" else "not_in_file",
                                        exposed_significant_padj=sum(r["pair"] in exposed_pairs for r in hits)
                                        if label != "P2" else "not_in_file"))
                for r in selected:
                    if r["pair"] in exposed_pairs:
                        p = exposed_pairs[r["pair"]]
                        heb_detail.append(dict(result=label, time=time, scope=scope, pair=r["pair"],
                                               tested=finite(r[field]), p_field=field, p_value=r[field],
                                               A_exposed=p["A_exposed"], B_exposed=p["B_exposed"]))
    curvula = {r["gene"]: r for r in read("analysis/ecurv/DE_simple_Ecurvula.csv")}
    triplet_summary, triplet_detail = [], []
    for genotype, rows in de.items():
        genes = {r["gene"]: r for r in rows}
        for time in ("T2", "T3"):
            n_tested = n_exposed = n_de = n_exposed_de = 0
            for r in triplets:
                members = [curvula.get(r["ecurv"], {}), genes.get(r["teffA"], {}), genes.get(r["teffB"], {})]
                tested = all(finite(m.get("padj_" + time)) and finite(m.get("lfc_" + time)) for m in members)
                hit = tested and all(is_de(m, time) for m in members)
                exposed = r["teffA"] in flagged or r["teffB"] in flagged
                n_tested += tested
                n_exposed += tested and exposed
                n_de += hit
                n_exposed_de += hit and exposed
                if exposed:
                    triplet_detail.append(dict(genotype=genotype, time=time, **r, A_exposed=r["teffA"] in flagged,
                                               B_exposed=r["teffB"] in flagged, all3_tested=tested, all3_DE=hit))
            triplet_summary.append(dict(genotype=genotype, time=time, structural_triplets=len(triplets),
                                        all3_tested=n_tested, exposed_all3_tested=n_exposed,
                                        all3_DE=n_de, exposed_all3_DE=n_exposed_de))
    outputs = dict(DE_summary=de_summary, DE_exposed_ids=de_detail, HEB_summary=heb_summary,
                   HEB_exposed_results=heb_detail, triplet_summary=triplet_summary, triplet_exposed_ids=triplet_detail)
    out = root / OUT
    out.mkdir(parents=True, exist_ok=True)
    for name, rows in outputs.items():
        with (out / (name + ".tsv")).open("w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    provenance = dict(tef_libraries=71, excluded_library="P37C_1_Rep3", structural_audit=IMPACT,
                      scope="Fixed v1 annotation audit; primary 71-library DE v2 and HEB expression results",
                      sources=sources,
                      outputs={name + ".tsv": hashlib.sha256((out / (name + ".tsv")).read_bytes()).hexdigest()
                               for name in outputs})
    (out / "provenance.json").write_text(json.dumps(provenance, indent=2, sort_keys=True) + "\n")
    for row in de_summary + heb_summary + triplet_summary:
        print(row)


if __name__ == "__main__":
    build()
