#!/usr/bin/env python3
"""E. curvula similarity recheck with P37 as the focal tef line (PREREGISTRATION section C, 2026-10-27).

T3: Spearman rho of tef T3 LFC (de_simple_v2, A and B copies, mean) vs curvula T3 LFC on the tested-triplet mask of
scripts/p55_focus/p55_focus.py, paired triplet bootstrap (2,000, seed 20261007) for rho(P37) - rho(D) and
rho(P37) - rho(P55), in four variants: curvula with / without E_3_Rep3 x P37 with / without P37_3_Rep1.
Gate G6: the baseline variants reproduce analysis/p55_focus/rho_curvula_bootstrap.tsv (rho values; P37 - P55 = negated
P55 - P37 with negated CI bounds) to 1e-4.
LOO: sign counts over the 24 single-library omissions, derived from analysis/p55_focus/rev1_rho_loo.tsv (reused).
T2/T3: single-line conserved counts per genotype (robustness.py rule with support = one line) plus the reused
baseline / D+P55 / all-three sets.
Writes analysis/tolerance_frame_p37/curvula_{rho,rho_loo,conserved}.tsv and curvula_report.txt.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/tolerance_frame_p37"
GEN = ["D", "P37", "P55"]
LOG: list[str] = []


def say(s: str = "") -> None:
    LOG.append(s)
    print(s, flush=True)


def _load(name: str, rel: str):
    spec = importlib.util.spec_from_file_location(name, R / rel)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def rho_variant(pf, tri, ec, tef, focal="P37"):
    le = ec["lfc_T3"].reindex(tri["ecurv"]).to_numpy(float)
    pe = ec["padj_T3"].reindex(tri["ecurv"]).to_numpy(float)
    arr = {g: [tef[g][c].reindex(tri[col]).to_numpy(float) for col in ("teffA", "teffB") for c in ("lfc_T3", "padj_T3")]
           for g in GEN}
    ok = pf.tested_mask(le, pe, [(a[0], a[1], a[2], a[3]) for a in arr.values()])
    lfc = {g: (arr[g][0][ok], arr[g][2][ok]) for g in GEN}
    obs, bt = pf.bootstrap_rho_diff(le[ok], lfc, focal=focal)
    return int(ok.sum()), obs, bt


def loo_signs(loo: pd.DataFrame) -> pd.DataFrame:
    """rho(P37) - rho(D) and rho(P37) - rho(P55) per omission, from the stored rev1_rho_loo table."""
    x = loo.copy()
    x["diff_P37_D"] = x["rho_P37"] - x["rho_D"]
    x["diff_P37_P55"] = x["rho_P37"] - x["rho_P55"]
    return x[["dropped", "n", "rho_D", "rho_P37", "rho_P55", "diff_P37_D", "diff_P37_P55"]]


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    pf = _load("p55_focus", "scripts/p55_focus/p55_focus.py")
    rb = _load("robustness", "scripts/run_confounding/robustness.py")
    tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
    ec0 = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv").set_index("gene")
    ec33 = pd.read_csv(R / "analysis/v09_reviewer_checks/refit/DE_dropE33_Ecurvula.csv").set_index("gene")
    pg = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene") for g in GEN}
    p37r1 = pd.read_csv(R / "analysis/v09_reviewer_checks/refit/loo/T3_drop_P37_3_Rep1.csv").set_index("gene")

    rows = []
    say("== T3 rho, P37 focal; paired triplet bootstrap 2,000 (seed 20261007) ==")
    for elab, ec in [("with_E_3_Rep3", ec0), ("without_E_3_Rep3", ec33)]:
        for plab, p37 in [("with_P37_3_Rep1", pg["P37"]), ("without_P37_3_Rep1", p37r1)]:
            n, obs, bt = rho_variant(pf, tri, ec, {**pg, "P37": p37})
            say(f"  {elab} / {plab}: n {n}")
            for g in GEN:
                rows.append(dict(curvula=elab, p37=plab, n=n, genotype=g, rho_A=obs[g][0], rho_B=obs[g][1], rho_mean=obs[g][2]))
                say(f"    {g:4s} rho A {obs[g][0]:.4f} B {obs[g][1]:.4f} mean {obs[g][2]:.4f}")
            for (o, s), (d, lo, hi, _) in bt.items():
                rows.append(dict(curvula=elab, p37=plab, n=n, genotype=f"P37-{o}", stat=s, diff=d, ci_lo=lo, ci_hi=hi))
                say(f"    rho(P37) - rho({o}) [{s}] {d:+.4f} [{lo:+.4f}, {hi:+.4f}]")
    rho = pd.DataFrame(rows)

    # G6: reproduce the stored P55-focal table
    st = pd.read_csv(R / "analysis/p55_focus/rho_curvula_bootstrap.tsv", sep="\t")
    dev = 0.0
    for elab in ["with_E_3_Rep3", "without_E_3_Rep3"]:
        mine = rho[(rho.curvula == elab) & (rho.p37 == "with_P37_3_Rep1")]
        ref = st[st.curvula == elab]
        for g in GEN:
            a = mine[mine.genotype == g].iloc[0]
            b = ref[ref.genotype == g].iloc[0]
            dev = max(dev, abs(a.rho_mean - b.rho_mean), abs(a.rho_A - b.rho_A), abs(a.rho_B - b.rho_B))
        for s in ["A", "B", "mean"]:
            a = mine[(mine.genotype == "P37-P55") & (mine.stat == s)].iloc[0]
            b = ref[(ref.genotype == "P55-P37") & (ref.stat == s)].iloc[0]
            dev = max(dev, abs(a["diff"] + b["diff"]), abs(a.ci_lo + b.ci_hi), abs(a.ci_hi + b.ci_lo))
    g6 = dev <= 1e-4
    say(f"G6 reproduction of rho_curvula_bootstrap.tsv: max |dev| {dev:.2e} -> {'PASS' if g6 else 'FAIL'}")
    rho.to_csv(OUT / "curvula_rho.tsv", sep="\t", index=False, float_format="%.4f")
    if not g6:
        (OUT / "curvula_report.txt").write_text("\n".join(LOG) + "\n")
        sys.exit(1)

    # decision rule (pre-registered)
    for o in ["D", "P55"]:
        x = rho[(rho.genotype == f"P37-{o}") & (rho.stat == "mean")]
        if (x.ci_hi < 0).all():
            verdict = "less curvula-like"
        elif (x.ci_lo > 0).all():
            verdict = "more curvula-like"
        else:
            verdict = "not distinguishable / variant-dependent"
        say(f"P37 vs {o}: mean-rho difference {x['diff'].min():+.4f} to {x['diff'].max():+.4f} over 4 variants -> {verdict}")

    loo = loo_signs(pd.read_csv(R / "analysis/p55_focus/rev1_rho_loo.tsv", sep="\t"))
    loo.to_csv(OUT / "curvula_rho_loo.tsv", sep="\t", index=False, float_format="%.4f")
    x = loo[loo.dropped != "none"]
    say(f"LOO (24, reused): rho(P37)-rho(D) {x.diff_P37_D.min():+.4f} to {x.diff_P37_D.max():+.4f}, < 0 in "
        f"{int((x.diff_P37_D < 0).sum())}/{len(x)}; rho(P37)-rho(P55) {x.diff_P37_P55.min():+.4f} to "
        f"{x.diff_P37_P55.max():+.4f}, < 0 in {int((x.diff_P37_P55 < 0).sum())}/{len(x)}")

    # conserved counts (robustness.py rule)
    tri2, _, harvT = rb.load()
    ec_flag = set(ec0.index[(ec0["padj_T0"] < 0.05) & (ec0["lfc_T0"].abs() >= 1)])
    crow = []
    for k in ["T2", "T3"]:
        defs = [(f"{g} alone", [g], 1) for g in GEN] + [("baseline >=2 of D,P37,P55", GEN, 2),
                                                        ("D and P55 both", ["D", "P55"], 2), ("all three", GEN, 3)]
        masks = {}
        for lab, sup, need in defs:
            cons, le, tested, flag = rb.conserved(tri2, ec0, pg, k, sup, need, harvT, ec_flag)
            masks[lab] = cons
            crow.append(dict(time=k, definition=lab, n=int(cons.sum()), up=int((cons & (le > 0)).sum()),
                             down=int((cons & (le < 0)).sum()), flagged=int((cons & flag).sum()),
                             no_flag=int((cons & ~flag).sum()), tested=int(tested.sum()),
                             note="P37 T2 run-confounded (L1)" if (k == "T2" and "P37" in sup) else ""))
        dep = masks["baseline >=2 of D,P37,P55"] & ~masks["D and P55 both"]
        crow.append(dict(time=k, definition="baseline needing P37 (baseline and not D+P55)", n=int(dep.sum()),
                         note="P37 T2 run-confounded (L1)" if k == "T2" else ""))
    cdf = pd.DataFrame(crow)
    cdf.to_csv(OUT / "curvula_conserved.tsv", sep="\t", index=False)
    say(cdf.to_string(index=False))
    (OUT / "curvula_report.txt").write_text("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
