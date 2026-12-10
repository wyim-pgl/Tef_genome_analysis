#!/usr/bin/env python3
"""Condition x flowcell layout per line x time cell (run confounding audit, 2026-10-05).

Input : analysis/figures_final/inputs/run_ids.tsv (sample, instrument, run, flowcell, lane;
        one flowcell per sample, parsed from FASTQ headers).
Output: analysis/run_confounding/condition_flowcell.tsv

Sample names: <line>[C]_<time>_Rep<k>; trailing C = well-watered control, none = drought.
Status per line x time cell (6 libraries):
  same     - drought and control flowcell count vectors are identical (balanced)
  disjoint - no flowcell holds both a drought and a control library
  partial  - otherwise (shared flowcell(s) but unequal composition)
"""
import re
import sys
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "analysis/figures_final/inputs/run_ids.tsv"
OUT = ROOT / "analysis/run_confounding/condition_flowcell.tsv"
NAME = re.compile(r"^(D|P37|P55|E)(C?)_(\d)_Rep(\d)$")


def parse(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        i_s, i_f = header.index("sample"), header.index("flowcell")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            m = NAME.match(f[i_s])
            if not m:
                raise ValueError(f"unparseable sample name: {f[i_s]}")
            line_, c, t, rep = m.groups()
            rows.append((line_, f"T{t}", "control" if c else "drought", rep, f[i_f]))
    return rows


def status(dr, ct):
    if dr == ct:
        return "same"
    if not set(dr) & set(ct):
        return "disjoint"
    return "partial"


def build(rows):
    cells = {}
    for line_, t, cond, rep, fc in rows:
        cells.setdefault((line_, t), {"drought": Counter(), "control": Counter()})[cond][fc] += 1
    out = []
    order = {"D": 0, "P37": 1, "P55": 2, "E": 3}
    for (line_, t), d in sorted(cells.items(), key=lambda k: (order[k[0][0]], k[0][1])):
        n = sum(d["drought"].values()) + sum(d["control"].values())
        if n != 6:
            raise ValueError(f"{line_} {t}: expected 6 libraries, found {n}")
        fmt = lambda c: ";".join(f"{k}x{v}" for k, v in sorted(c.items()))
        st = status(d["drought"], d["control"])
        shared = sum(min(d["drought"][k], d["control"][k]) for k in set(d["drought"]) | set(d["control"]))
        out.append((line_, t, fmt(d["drought"]), fmt(d["control"]), shared, st))
    return out


def main():
    rows = parse(SRC)
    if len(rows) != 96:
        sys.exit(f"expected 96 samples, found {len(rows)}")
    table = build(rows)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    with open(OUT, "w") as fh:
        fh.write("line\ttime\tdrought_flowcells\tcontrol_flowcells\tmatched_pairs\tstatus\n")
        for r in table:
            fh.write("\t".join(map(str, r)) + "\n")
    for r in table:
        print("\t".join(map(str, r)))


if __name__ == "__main__":
    main()
