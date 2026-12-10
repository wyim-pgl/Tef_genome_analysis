#!/usr/bin/env python3
"""Per-set support rates vs matched controls (Fisher exact, BH across sets).

Usage: summarize.py --out <analysis/gene_model_evidence>   -> set_vs_control.tsv
"""
import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from scipy.stats import fisher_exact

from sensitivity import bh

CLASSES = ("supported", "contradicted", "unresolved")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    out = Path(ap.parse_args().out)
    by = defaultdict(list)
    for r in csv.DictReader(open(out / "ledger.tsv"), delimiter="\t"):
        by[r["set"]].append(r)
    rows = []
    for s in [k for k in by if not k.startswith("CTRL_")]:
        mem = {r["gene"]: r["class"] for r in by[s]}
        ctl = [r["class"] for r in by[f"CTRL_{s}"]]
        cm, cc = Counter(mem.values()), Counter(ctl)
        row = {"set": s, "n_genes": len(mem), "n_controls": len(ctl)}
        for c in CLASSES:
            a, b = cm[c], cc[c]
            row[f"{c}_set"] = f"{a} ({a / len(mem):.2f})"
            row[f"{c}_ctrl"] = f"{b} ({b / len(ctl):.2f})" if ctl else "NA"
            row[f"p_{c}"] = fisher_exact([[a, len(mem) - a], [b, len(ctl) - b]])[1] if ctl else float("nan")
        rows.append(row)
    for c in CLASSES:
        for r, q in zip(rows, bh([r[f"p_{c}"] for r in rows])):
            r[f"padj_{c}"] = q
    cols = ["set", "n_genes", "n_controls"] + [k for c in CLASSES for k in (f"{c}_set", f"{c}_ctrl", f"p_{c}", f"padj_{c}")]
    with open(out / "set_vs_control.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.3g}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
            print("\t".join(f"{r[c]:.3g}" if isinstance(r[c], float) else str(r[c]) for c in cols))


if __name__ == "__main__":
    main()
