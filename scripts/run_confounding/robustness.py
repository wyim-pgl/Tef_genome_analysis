#!/usr/bin/env python3
"""Robustness of conserved-response and enrichment claims to run confounding (2026-10-05).

Re-implements scripts/ecurv_pipeline/conserved_drought.R (same filter, tested set, harvest flag,
one-sided hypergeometric on tef-A InterPro/GO, terms K>=5, BH within each set) and varies
(i) which tef genotypes may support a triplet and (ii) which DE tables are used.
Writes analysis/run_confounding/robustness.txt and robustness_terms.tsv.
"""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom, spearmanr

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/run_confounding"
GEN = ["D", "P37", "P55"]
TERMS = {"T2": {"up": ["IPR001932", "GO:0016791", "GO:0005506"], "down": []},
         "T3": {"up": ["IPR003657", "IPR000232", "GO:0003700"], "down": ["GO:0015979", "IPR002683"]}}
out = []


def say(s=""):
    out.append(s)
    print(s)


def bh(p):
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    r = np.empty(n); r[o] = np.minimum(q, 1); return r


def load():
    tri = pd.read_csv(R / "analysis/ecurv/triplets.tsv", sep="\t")
    ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                      names=["gene", "id", "desc"], quoting=3)
    harvT = set((R / "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt").read_text().split())
    return tri, ann, harvT


def sig(p, l):
    return p.notna() & (p < 0.05) & (l.abs() >= 1)


def conserved(tri, ec, td, k, support, need, harvT, ec_flag):
    E = ec.reindex(tri["ecurv"]).reset_index(drop=True)
    tested = E["padj_T3"].notna()
    for g in GEN:   # tested set always uses the baseline definition (all three genotypes, T3)
        A = td[g].reindex(tri["teffA"]).reset_index(drop=True); B = td[g].reindex(tri["teffB"]).reset_index(drop=True)
        tested &= A["padj_T3"].notna() | B["padj_T3"].notna()
    le = E[f"lfc_{k}"]; sE = sig(E[f"padj_{k}"], le)
    hits = 0
    for g in support:
        A = td[g].reindex(tri["teffA"]).reset_index(drop=True); B = td[g].reindex(tri["teffB"]).reset_index(drop=True)
        la, lb = A[f"lfc_{k}"], B[f"lfc_{k}"]
        h = (sig(A[f"padj_{k}"], la) & (np.sign(la) == np.sign(le))) | (sig(B[f"padj_{k}"], lb) & (np.sign(lb) == np.sign(le)))
        hits = hits + h.fillna(False).astype(int)
    cons = sE & (hits >= need) & tested
    flag = tri["teffA"].isin(harvT) | tri["teffB"].isin(harvT) | tri["ecurv"].isin(ec_flag)
    return cons.values, le.values, tested.values, flag.values


def enrich(tri, ann, s, bg, ids):
    bgg = set(tri["teffA"][bg]); sg = set(tri["teffA"][s]); N, n = len(bgg), len(sg)
    a = ann[ann["gene"].isin(bgg)]
    terms = a.groupby("id")["gene"].apply(set); terms = terms[terms.apply(len) >= 5]
    K = terms.apply(len); k = terms.apply(lambda x: len(x & sg))
    p = hypergeom.sf(k - 1, N, K, n)
    padj = pd.Series(bh(p), index=terms.index)
    fold = (k / max(n, 1)) / (K / N)
    return {i: (int(k.get(i, 0)), int(K.get(i, 0)), float(fold.get(i, np.nan)), float(padj.get(i, np.nan))) for i in ids}, n, N


def run(label, tri, ann, harvT, ec, td, k, support, need, rows):
    ec_flag = set(ec.index[(ec["padj_T0"] < 0.05) & (ec["lfc_T0"].abs() >= 1)])
    cons, le, tested, flag = conserved(tri, ec, td, k, support, need, harvT, ec_flag)
    up, dn = cons & (le > 0), cons & (le < 0)
    say(f"  {label:44s} {k}: conserved {cons.sum():5d} (up {up.sum()} / down {dn.sum()}); flagged {int((cons & flag).sum())}; "
        f"no-flag {int((cons & ~flag).sum())} (up {int((up & ~flag).sum())} / down {int((dn & ~flag).sum())})")
    for d, s in [("up", up), ("down", dn)]:
        for bgname, ss, bg in [("all", s, tested), ("noHarvestFlag", s & ~flag, tested & ~flag)]:
            if not TERMS[k][d]:
                continue
            res, n, N = enrich(tri, ann, ss, bg, TERMS[k][d])
            for i, (kk, KK, fo, pa) in res.items():
                rows.append(dict(variant=label, time=k, dir=d, bg=bgname, n=n, N=N, term=i, k=kk, K=KK, fold=round(fo, 2), padj=pa))
                say(f"      {d:4s} {bgname:13s} {i:11s} {kk:3d}/{KK:4d} x{fo:5.1f} padj {pa:.2g}")
    return cons


def main():
    tri, ann, harvT = load()
    rc = OUT / "refit"
    ec0 = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv").set_index("gene")
    td0 = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene") for g in GEN}
    tdd = {g: pd.read_csv(rc / f"DE_dropoff_{g}.csv").set_index("gene") for g in GEN}
    ecd = pd.read_csv(rc / "DE_dropoff_Ecurvula.csv").set_index("gene") if (rc / "DE_dropoff_Ecurvula.csv").exists() else None
    rows = []
    say("== T2 conserved set and enrichment (v2 tef DE; curvula DE_simple_Ecurvula.csv) ==")
    base = run("baseline >=2 of D,P37,P55", tri, ann, harvT, ec0, td0, "T2", GEN, 2, rows)
    dp = run("D and P55 both (P37 T2 excluded)", tri, ann, harvT, ec0, td0, "T2", ["D", "P55"], 2, rows)
    run("all three genotypes", tri, ann, harvT, ec0, td0, "T2", GEN, 3, rows)
    say(f"  overlap baseline vs D&P55-only: {int((base & dp).sum())} shared; {int((base & ~dp).sum())} baseline-only (need P37)")
    td_p55 = dict(td0); td_p55["P55"] = tdd["P55"]
    run("baseline, P55 off-flowcell T2 libs dropped", tri, ann, harvT, ec0, td_p55, "T2", GEN, 2, rows)
    run("D&P55 only, P55 off-flowcell dropped", tri, ann, harvT, ec0, td_p55, "T2", ["D", "P55"], 2, rows)

    say("\n== T3 conserved set and enrichment ==")
    b3 = run("baseline >=2 of D,P37,P55", tri, ann, harvT, ec0, td0, "T3", GEN, 2, rows)
    run("drop off-flowcell tef libs only (curvula baseline)", tri, ann, harvT, ec0, tdd, "T3", GEN, 2, rows)
    p37r1 = pd.read_csv(rc / "DE_drop_P37_3_Rep1.csv").set_index("gene"); p37r2 = pd.read_csv(rc / "DE_drop_P37_3_Rep2.csv").set_index("gene")
    run("P37: drop P37_3_Rep1 only (outlier)", tri, ann, harvT, ec0, {**td0, "P37": p37r1}, "T3", GEN, 2, rows)
    run("P37: drop P37_3_Rep2 only", tri, ann, harvT, ec0, {**td0, "P37": p37r2}, "T3", GEN, 2, rows)
    d3 = run("drop off-flowcell libs (tef + curvula)", tri, ann, harvT, ecd if ecd is not None else ec0, tdd, "T3", GEN, 2, rows)
    run("D and P55 both (P37 excluded)", tri, ann, harvT, ec0, td0, "T3", ["D", "P55"], 2, rows)
    say(f"  overlap baseline vs drop-off: {int((b3 & d3).sum())} shared / baseline {int(b3.sum())} / drop-off {int(d3.sum())}")

    say("\n== T3 DE retention after dropping off-flowcell libraries (padj<0.05 & |LFC|>=1) ==")
    pairs = [(g, td0[g], tdd[g]) for g in GEN]
    if ecd is not None:
        pairs.append(("curvula", ec0, ecd))
    for k in ["T2", "T3"]:
        for g, a, b in pairs:
            idx = a.index.intersection(b.index)
            a2, b2 = a.loc[idx], b.loc[idx]
            sa, sb = sig(a2[f"padj_{k}"], a2[f"lfc_{k}"]), sig(b2[f"padj_{k}"], b2[f"lfc_{k}"])
            same = sa & sb & (np.sign(a2[f"lfc_{k}"]) == np.sign(b2[f"lfc_{k}"]))
            ok = a2[f"lfc_{k}"].notna() & b2[f"lfc_{k}"].notna()
            r = spearmanr(a2.loc[ok, f"lfc_{k}"], b2.loc[ok, f"lfc_{k}"])[0]
            say(f"  {g:8s} {k}: baseline DE {int(sa.sum()):6d} -> refit {int(sb.sum()):6d}; retained same sign {int(same.sum())} "
                f"({100 * same.sum() / max(sa.sum(), 1):.1f}%); Spearman r(LFC) {r:.3f}")

    fa = rc / "DE_fcadj_teff72.csv"
    if fa.exists():
        say("\n== flowcell-adjusted pooled model (71 tef libs; P37C_1_Rep3 excluded, Q28.1) vs baseline ==")
        f = pd.read_csv(fa).set_index("gene")
        for g in GEN:
            for k in ["T1", "T2", "T3"]:
                a = td0[g]; idx = a.index.intersection(f.index)
                a2 = a.loc[idx]; l, p = f.loc[idx, f"lfc_{g}_{k}"], f.loc[idx, f"padj_{g}_{k}"]
                sa, sb = sig(a2[f"padj_{k}"], a2[f"lfc_{k}"]), sig(p, l)
                same = sa & sb & (np.sign(a2[f"lfc_{k}"]) == np.sign(l))
                ok = a2[f"lfc_{k}"].notna() & l.notna()
                say(f"  {g:4s} {k}: baseline {int(sa.sum()):6d} -> fcadj {int(sb.sum()):6d}; retained {100 * same.sum() / max(sa.sum(), 1):.1f}%; "
                    f"r(LFC) {spearmanr(a2.loc[ok, f'lfc_{k}'], l[ok])[0]:.3f}")
        td_fa = {g: f[[f"lfc_{g}_{k}" for k in ["T0", "T1", "T2", "T3"]] + [f"padj_{g}_{k}" for k in ["T0", "T1", "T2", "T3"]]]
                 .rename(columns=lambda c: c.replace(f"_{g}_", "_")) for g in GEN}
        say("")
        run("flowcell-adjusted tef DE, >=2 of 3", tri, ann, harvT, ec0, td_fa, "T2", GEN, 2, rows)
        run("flowcell-adjusted tef DE, >=2 of 3", tri, ann, harvT, ec0, td_fa, "T3", GEN, 2, rows)

    pd.DataFrame(rows).to_csv(OUT / "robustness_terms.tsv", sep="\t", index=False)
    (OUT / "robustness.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
