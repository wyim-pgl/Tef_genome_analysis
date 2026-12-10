#!/usr/bin/env python3
"""Which baseline replicated CAFE5 calls survive the robustness variants (2026-10-04).

A replicated call = same family / branch / direction in own_AB and dabbi_AB, in both k=1 and
k=3 (two-step CAFE5, error model, gate max-min < 70). Each variant directory is first summarised
with scripts/gene_families/cafe_summary.py (same call rule: family BH q < 0.05, branch p < 0.05).
Usage: cafe_variants_compare.py --baseline cafe_replicated_tef_calls.tsv \
          --variant noZ=DIR [--variant TEfilt=DIR ...] [--te-flags te_og_flags.tsv] --out OUTDIR
Outputs: cafe_variant_survival.tsv (one row per baseline call, one column per variant),
         cafe_variant_counts.tsv (counts per branch/direction).
"""
import argparse
import os

import pandas as pd


def replicated(path):
    r = pd.read_csv(path, sep="\t")
    r = r[(r.model == "k1e") & r.in_k1e_and_k3e]
    return set(zip(r.family, r.branch, r.direction)), r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--baseline", required=True)
    ap.add_argument("--variant", action="append", required=True)
    ap.add_argument("--te-flags")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    base, br = replicated(a.baseline)
    variants = dict(v.split("=", 1) for v in a.variant)
    vsets = {k: replicated(os.path.join(d, "cafe_replicated_tef_calls.tsv"))[0] for k, d in variants.items()}
    te_drop = set()
    if a.te_flags:
        f = pd.read_csv(a.te_flags, sep="\t")
        te_drop = set(f.og[f.te_derived])
    rows = []
    for fam, b, d in sorted(base):
        row = {"family": fam, "branch": b, "direction": d}
        for k, s in vsets.items():
            if k == "TEfilt" and fam in te_drop:
                row[k] = "removed_TE_family"
            else:
                row[k] = "kept" if (fam, b, d) in s else "lost"
        row["survives_all"] = all(row[k] == "kept" for k in vsets)
        rows.append(row)
    t = pd.DataFrame(rows).merge(br[["family", "branch", "direction", "pfam_top_own"]].drop_duplicates(
        ["family", "branch", "direction"]), on=["family", "branch", "direction"], how="left")
    t.to_csv(os.path.join(a.out, "cafe_variant_survival.tsv"), sep="\t", index=False)
    cnt = []
    for (b, d), x in t.groupby(["branch", "direction"]):
        r = {"branch": b, "direction": d, "baseline": len(x)}
        for k in vsets:
            r[f"{k}_kept"] = int((x[k] == "kept").sum())
            if k == "TEfilt":
                r["TEfilt_removed_TE_family"] = int((x[k] == "removed_TE_family").sum())
            nb = sum(1 for f, bb, dd in vsets[k] if bb == b and dd == d and (f, bb, dd) not in base)
            r[f"{k}_new_calls"] = nb
        r["survive_all"] = int(x.survives_all.sum())
        cnt.append(r)
    c = pd.DataFrame(cnt)
    c.to_csv(os.path.join(a.out, "cafe_variant_counts.tsv"), sep="\t", index=False)
    print(c.to_string(index=False))


if __name__ == "__main__":
    main()
