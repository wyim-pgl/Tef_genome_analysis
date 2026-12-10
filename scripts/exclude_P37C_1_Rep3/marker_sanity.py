#!/usr/bin/env python3
"""Biological sanity check after the P37C_1_Rep3 exclusion (CLAUDE.md rule 4).

The canonical drought markers of claim D6 must keep their expected direction at T2 and T3 in every tef
genotype: dehydrin and P5CS up (drought - control log2FC > 0), RBCS down (< 0). LEA and LHC are printed for
information only: LHC is harvest-sensitive and LEA is a broad family (D6), and neither is a pass criterion. Values: median LFC per family and line from
analysis/ecurv/stress_marker_lfc.csv (triplet members) and marker_P5CS_RBCS_lfc.csv (sequence-defined).
Prints before (inclusive72 snapshot) and after; exits 1 if any expected direction fails after the exclusion.
"""
import sys
from pathlib import Path

import pandas as pd

R = Path(__file__).resolve().parents[2]
SNAP = R / "analysis/exclude_P37C_1_Rep3/inclusive72"
EXPECT = {"dehydrin": 1, "P5CS": 1, "RBCS": -1}
INFO = {"LEA": 1, "LHC": -1}


def load(base):
    a = pd.read_csv(base / "analysis/ecurv/stress_marker_lfc.csv")
    b = pd.read_csv(base / "analysis/ecurv/marker_P5CS_RBCS_lfc.csv").drop(columns="n")
    b["family"] = b["family"] + " (seq)"
    return pd.concat([a, b])


def main():
    old, new = load(SNAP), load(R)
    bad = []
    print(f"{'family':16s} {'line':10s} {'T2 before':>9s} {'T2 after':>9s} {'T3 before':>9s} {'T3 after':>9s}  expected")
    for _, r in new[new.line.str.startswith("teff")].iterrows():
        fam = r.family.replace(" (seq)", "")
        if fam not in EXPECT and fam not in INFO:
            continue
        exp = EXPECT.get(fam, INFO.get(fam))
        o = old[(old.family == r.family) & (old.line == r.line)].iloc[0]
        ok = all((r[k] > 0) == (exp > 0) for k in ("T2", "T3"))
        same = all(abs(r[k] - o[k]) < 0.05 for k in ("T2", "T3"))
        if not ok and fam in EXPECT:
            bad.append(f"{r.family} {r.line}")
        print(f"{r.family:16s} {r.line:10s} {o.T2:+9.2f} {r.T2:+9.2f} {o.T3:+9.2f} {r.T3:+9.2f}  {'up' if exp > 0 else 'down'}{'' if ok else ('  FAIL' if fam in EXPECT else '  (info: not expected direction)')}{'' if same else '  CHANGED'}")
    print("PASS: dehydrin, P5CS and RBCS keep their expected direction at T2 and T3 in D, P37 and P55" if not bad else "FAIL: " + ", ".join(bad))
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
