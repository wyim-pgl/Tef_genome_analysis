#!/usr/bin/env python3
"""Parse the collected OMArk .sum files and E. curvula BUSCO JSON summaries into two tidy TSVs.

    python3 scripts/omark_curvula/summarize.py
writes analysis/omark_curvula/omark_summary.tsv and analysis/omark_curvula/busco_ecurvula.tsv.
"""
import csv
import json
import re
from pathlib import Path

D = Path(__file__).resolve().parents[2] / "analysis/omark_curvula"
PROTEOMES = (("hap1", "PI494237_hap1"), ("hap2", "PI494237_hap2"), ("dabbi", "Dabbi"), ("ecurvula", "E_curvula"))


def parse_sum(path):
    text = path.read_text()
    clade = re.search(r"^#The selected clade was (.+)$", text, re.M)[1]
    hogs = int(re.search(r"^#Number of conserved HOGs is: (\d+)$", text, re.M)[1])
    s, d, u, e, m = map(int, re.search(r"^S:(\d+),D:(\d+)\[U:(\d+),E:(\d+)\],M:(\d+)$", text, re.M).groups())
    assert s + d + m == hogs and u + e == d, path
    n = int(re.search(r"^#On the whole proteome, there are (\d+) proteins$", text, re.M)[1])
    a, ap, af, i, ip, if_, c, cp, cf, unk = map(int, re.search(
        r"^A:(\d+)\[P:(\d+),F:(\d+)\],I:(\d+)\[P:(\d+),F:(\d+)\],C:(\d+)\[P:(\d+),F:(\d+)\],U:(\d+)$", text, re.M).groups())
    assert a + i + c + unk == n, path
    pct = lambda x, tot: f"{100 * x / tot:.2f}"
    return {"clade": clade, "conserved_hogs": hogs, "single": s, "duplicated": d, "duplicated_unexpected": u,
            "duplicated_expected": e, "missing": m, "single_pct": pct(s, hogs), "duplicated_pct": pct(d, hogs),
            "missing_pct": pct(m, hogs), "proteins_scored": n, "consistent": a, "consistent_partial": ap,
            "consistent_fragmented": af, "inconsistent": i, "contamination": c, "unknown": unk,
            "consistent_pct": pct(a, n), "inconsistent_pct": pct(i, n), "contamination_pct": pct(c, n),
            "unknown_pct": pct(unk, n)}


def main():
    supplied = dict(ln.split()[:2] for ln in (D / "counts.txt").read_text().splitlines())
    rows = []
    for tag, name in PROTEOMES:
        r = {"proteome": name, "proteins_supplied": int(supplied[f"{tag}.pep"])}
        r.update(parse_sum(D / "omark" / f"{tag}.sum"))
        rows.append(r)
    with open(D / "omark_summary.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    out = []
    for mode in ("genome", "protein"):
        b = json.loads((D / "busco" / f"short_summary.specific.poales_odb10.ecurvula_{mode}.json").read_text())
        r = b["results"]
        assert r["n_markers"] == 4896
        out.append({"assembly": "E_curvula", "mode": b["parameters"]["mode"], "busco": b["versions"]["busco"],
                    "lineage": b["lineage_dataset"]["name"], "complete_pct": r["Complete percentage"],
                    "single_pct": r["Single copy percentage"], "duplicated_pct": r["Multi copy percentage"],
                    "fragmented_pct": r["Fragmented percentage"], "missing_pct": r["Missing percentage"],
                    "single": r["Single copy BUSCOs"], "duplicated": r["Multi copy BUSCOs"],
                    "fragmented": r["Fragmented BUSCOs"], "missing": r["Missing BUSCOs"], "markers": r["n_markers"]})
    with open(D / "busco_ecurvula.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    main()
