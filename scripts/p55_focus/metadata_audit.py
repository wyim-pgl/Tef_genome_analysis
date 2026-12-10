#!/usr/bin/env python3
"""P55 focus, step 1: metadata audit of the 72 tef libraries (2026-10-07).

Input : analysis/figures_final/inputs/run_ids.tsv (one flowcell per library).
Output: analysis/p55_focus/metadata_libraries.tsv  (genotype, time, condition, replicate, flowcell; header fixed rev1)
        analysis/p55_focus/metadata_cells.tsv      (genotype x time: drought / control flowcells, status,
                                                    contrast categories that the cell affects)
Status per genotype x time cell follows scripts/run_confounding/condition_flowcell.py
(same / partial / disjoint). Disjoint = drought - control fully aliased with flowcell.
"""
import csv
import importlib.util
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
_spec = importlib.util.spec_from_file_location("cf", ROOT / "scripts/run_confounding/condition_flowcell.py")
cf = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(cf)

SRC = ROOT / "analysis/figures_final/inputs/run_ids.tsv"
OUT = ROOT / "analysis/p55_focus"
TEF = ("D", "P37", "P55")


LIB_COLUMNS = ["genotype", "time", "condition", "replicate", "flowcell"]   # = field order of cf.parse rows


def validate_row(r):
    """Check one parsed library row against LIB_COLUMNS (rev1 2026-10-07: the v1 header had time and condition
    swapped, so values are now validated against their column names before writing)."""
    g, t, c, rep, fc = r
    if g not in TEF or t not in ("T0", "T1", "T2", "T3") or c not in ("drought", "control") \
            or rep not in ("1", "2", "3") or not fc:
        raise ValueError(f"library row does not match {LIB_COLUMNS}: {r}")
    return r


def tef_rows(rows):
    """Keep tef libraries; check the 3 x 2 x 4 x 3 layout is complete and every value matches its column."""
    tef = [validate_row(r) for r in rows if r[0] in TEF]
    keys = Counter((g, t, c, rep) for g, t, c, rep, _ in tef)
    if len(tef) != 72 or any(v != 1 for v in keys.values()):
        raise ValueError(f"expected 72 unique tef libraries, found {len(tef)}")
    return tef


def cell_table(tef):
    """genotype x time rows: drought/control flowcell counts, matched pairs, status."""
    cells = {}
    for g, t, c, _, fc in tef:
        cells.setdefault((g, t), {"drought": Counter(), "control": Counter()})[c][fc] += 1
    out = []
    for g in TEF:
        for t in ("T0", "T1", "T2", "T3"):
            d = cells[(g, t)]
            shared = sum(min(d["drought"][k], d["control"][k]) for k in set(d["drought"]) | set(d["control"]))
            out.append(dict(genotype=g, time=t,
                            drought_flowcells=";".join(f"{k}x{v}" for k, v in sorted(d["drought"].items())),
                            control_flowcells=";".join(f"{k}x{v}" for k, v in sorted(d["control"].items())),
                            matched_pairs=shared, status=cf.status(d["drought"], d["control"])))
    return out


def contrast_category(cells, time, contrast):
    """Category of a P55 interaction contrast at T2/T3 from the layout of the cells it uses.

    contrast a = P55 - D, b = P55 - P37, c = P55 - mean(D, P37).
    confounded if any cell used is disjoint; 'usable with caveat' if any is partial; else 'usable contrast'.
    At T3 the partial D/P37 cells are covered by the off-flowcell drop sensitivity, so T3 stays usable."""
    used = {"a": ("P55", "D"), "b": ("P55", "P37"), "c": ("P55", "D", "P37")}[contrast]
    st = {(r["genotype"], r["time"]): r["status"] for r in cells}
    s = [st[(g, time)] for g in used]
    if "disjoint" in s:
        return "confounded"
    if time == "T3":
        return "usable contrast"
    return "usable with caveat" if "partial" in s else "usable contrast"


def main():
    tef = tef_rows(cf.parse(SRC))
    OUT.mkdir(parents=True, exist_ok=True)
    with open(OUT / "metadata_libraries.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(LIB_COLUMNS)
        for r in sorted(tef, key=lambda r: (TEF.index(r[0]), r[1], r[2], r[3])):
            w.writerow(r)
    cells = cell_table(tef)
    with open(OUT / "metadata_cells.tsv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cells[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(cells)
    for r in cells:
        print("\t".join(str(v) for v in r.values()))
    print("\ncontrast categories:")
    for t in ("T2", "T3"):
        for c in "abc":
            print(f"  {t} ({c}) {contrast_category(cells, t, c)}")
    fc = Counter((r[4]) for r in tef)
    print("\nflowcells:", dict(sorted(fc.items())))


if __name__ == "__main__":
    sys.exit(main())
