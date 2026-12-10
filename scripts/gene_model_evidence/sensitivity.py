#!/usr/bin/env python3
"""Claim-level sensitivities excluding pairs/triplets with contradicted (V1) or
contradicted+unresolved (V2) tef gene models; V0 reproduces the primary result.

Usage: sensitivity.py --root <repo> --out <analysis/gene_model_evidence>
Needs gene_evidence_all.tsv.gz from classify.py. Writes sensitivity.tsv.
"""
import argparse
import csv
import gzip
import math
from pathlib import Path

from scipy.stats import binomtest, hypergeom

GENO = ("D", "P37", "P55")
VARIANTS = {"V0_primary": set(), "V1_drop_contradicted": {"contradicted"},
            "V2_drop_contradicted_unresolved": {"contradicted", "unresolved"}}
TERMS = (("T2", "up", "IPR001932", "PP2C/PPM"), ("T3", "up", "IPR003657", "WRKY"), ("T3", "up", "IPR000232", "HSF"))


def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def bh(p):
    n = len(p)
    order = sorted(range(n), key=lambda i: p[i])
    q, prev = [0.0] * n, 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, p[i] * n / rank)
        q[i] = prev
    return q


def holm(p):
    n = len(p)
    order = sorted(range(n), key=lambda i: p[i])
    adj, run = [0.0] * n, 0.0
    for k, i in enumerate(order):
        run = max(run, min(1.0, (n - k) * p[i]))
        adj[i] = run
    return adj


def sig(p, l):
    return p is not None and l is not None and p < 0.05 and abs(l) >= 1


def load(R):
    # canonical tef DE (v2 gene set, 71 libraries since the P37C_1_Rep3 exclusion, Q28.1); until 2026-10-08 this read the
    # v1 72-library copies analysis/genome_publication/rna_annotation_impact/inputs/de_simple__DE_simple_{g}.csv
    de = {g: {r["gene"]: r for r in csv.DictReader(open(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv"))} for g in GENO}
    ec = {r["gene"]: r for r in csv.DictReader(open(R / "analysis/ecurv/DE_simple_Ecurvula.csv"))}
    tri = list(csv.DictReader(open(R / "analysis/ecurv/triplets.tsv"), delimiter="\t"))
    harvT = {l.strip() for l in open(R / "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt") if l.strip()}
    annot = []
    for line in open(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv"):
        f = line.rstrip("\n").split("\t")
        annot.append((f[0], f[1], f[2] if len(f) > 2 else ""))
    return de, ec, tri, harvT, annot


def get(d, g, col):
    r = d.get(g)
    return fnum(r[col]) if r else None


def conserved_tables(de, ec, tri, harvT):
    harvE = {g for g, r in ec.items() if sig(fnum(r["padj_T0"]), fnum(r["lfc_T0"]))}
    tested, flag, cons = [], [], {"T2": [], "T3": []}
    for t in tri:
        ok = get(ec, t["ecurv"], "padj_T3") is not None
        for g in GENO:
            ok = ok and (get(de[g], t["teffA"], "padj_T3") is not None or get(de[g], t["teffB"], "padj_T3") is not None)
        tested.append(ok)
        flag.append(t["teffA"] in harvT or t["teffB"] in harvT or t["ecurv"] in harvE)
        for k in ("T2", "T3"):
            le = get(ec, t["ecurv"], f"lfc_{k}")
            sE = sig(get(ec, t["ecurv"], f"padj_{k}"), le)
            hits = 0
            for g in GENO:
                la, lb = get(de[g], t["teffA"], f"lfc_{k}"), get(de[g], t["teffB"], f"lfc_{k}")
                ha = sig(get(de[g], t["teffA"], f"padj_{k}"), la) and (la > 0) == (le > 0) if le is not None else False
                hb = sig(get(de[g], t["teffB"], f"padj_{k}"), lb) and (lb > 0) == (le > 0) if le is not None else False
                hits += bool(ha or hb)
            c = sE and hits >= 2 and ok
            cons[k].append("" if not c else ("up" if le > 0 else "down"))
    return tested, flag, cons


def enrich(tri, set_mask, bg_mask, annot):
    bg_genes = {tri[i]["teffA"] for i, b in enumerate(bg_mask) if b}
    set_genes = {tri[i]["teffA"] for i, s in enumerate(set_mask) if s}
    N, n = sum(bg_mask), sum(set_mask)
    rows_by = {}
    for g, tid, _ in annot:
        if g in bg_genes:
            rows_by.setdefault(tid, []).append(g)
    res = {}
    for tid, gl in rows_by.items():
        if len(gl) < 5:
            continue
        K, k = len(set(gl)), len(set(gl) & set_genes)
        res[tid] = (k, K, (k / n) / (K / N) if n and K else float("nan"), hypergeom.sf(k - 1, N, K, n))
    ids = list(res)
    q = bh([res[i][3] for i in ids])
    return {i: (*res[i], qq, n, N) for i, qq in zip(ids, q)}


def binom_row(claim, variant, k, n, note, dropped):
    t = binomtest(k, n, 0.5) if n else None
    ci = t.proportion_ci() if t else None
    return {"claim": claim, "variant": variant, "units_dropped": dropped, "k": k, "n": n,
            "effect": f"{k / n:.4f}" if n else "NA", "ci95": f"{ci.low:.4f}-{ci.high:.4f}" if ci else "NA",
            "p": t.pvalue if t else float("nan"), "note": note}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R, out = Path(a.root), Path(a.out)
    cls = {}
    with gzip.open(out / "gene_evidence_all.tsv.gz", "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            cls[r["gene"]] = r["class"]
    de, ec, tri, harvT, annot = load(R)
    tested, flag, cons = conserved_tables(de, ec, tri, harvT)
    rows = []
    for vname, excl in VARIANTS.items():
        keep_tri = [cls.get(t["teffA"], "unresolved") not in excl and cls.get(t["teffB"], "unresolved") not in excl for t in tri]
        for k, d, term, lab in TERMS:
            for sub in ("all", "noHarvestFlag"):
                bg = [tested[i] and keep_tri[i] and (sub == "all" or not flag[i]) for i in range(len(tri))]
                st = [bg[i] and cons[k][i] == d for i in range(len(tri))]
                full_set = [tested[i] and (sub == "all" or not flag[i]) and cons[k][i] == d for i in range(len(tri))]
                e = enrich(tri, st, bg, annot)
                if term in e:
                    kk, K, fold, p, q, n, N = e[term]
                    eff = f"fold {fold:.2f}"
                else:  # term falls below the K>=5 rule in the reduced background
                    kk, K, n, N, p, q = "NA", "<5", sum(st), sum(bg), "NA", "NA"
                    eff = "untestable (K<5)"
                rows.append({"claim": f"{k} conserved-{d} {lab} ({term}) enrichment, {sub}", "variant": vname,
                             "units_dropped": sum(full_set) - sum(st), "k": kk, "n": n, "K": K, "N": N,
                             "effect": eff, "ci95": "", "p": p, "padj": q, "note": "BH across terms with >=5 annotations"})
        div = list(csv.DictReader(open(R / "analysis/ecurv/subgenome_divergent_conserved_T3.csv")))
        kept = [r for r in div if cls.get(r["teffA"], "unresolved") not in excl and cls.get(r["teffB"], "unresolved") not in excl]
        brows = [binom_row("447 divergent: shift toward A", vname, sum(r["HEB_shift"] == "toward_A" for r in kept), len(kept),
                           f"primary {sum(r['HEB_shift'] == 'toward_A' for r in div)} A / "
                           f"{sum(r['HEB_shift'] == 'toward_B' for r in div)} B", len(div) - len(kept)),
                 binom_row("447 divergent: curvula-like copy = A", vname, sum(r["closer_to_curvula"] == "A" for r in kept), len(kept),
                           f"primary {sum(r['closer_to_curvula'] == 'A' for r in div)} A / "
                           f"{sum(r['closer_to_curvula'] == 'B' for r in div)} B", len(div) - len(kept))]
        for g in GENO:
            kA = n3 = drop = 0
            for t, keep in zip(tri, keep_tri):
                la, lb, le = get(de[g], t["teffA"], "lfc_T3"), get(de[g], t["teffB"], "lfc_T3"), get(ec, t["ecurv"], "lfc_T3")
                pa, pb, pe = get(de[g], t["teffA"], "padj_T3"), get(de[g], t["teffB"], "padj_T3"), get(ec, t["ecurv"], "padj_T3")
                if None in (la, lb, le, pa, pb, pe):
                    continue
                if not (sig(pe, le) and (sig(pa, la) or sig(pb, lb))):
                    continue
                if not keep:
                    drop += 1
                    continue
                n3 += 1
                kA += abs(la - le) < abs(lb - le)
            brows.append(binom_row(f"F7 curvula-like copy = A at T3, {g}", vname, kA, n3,
                                   "curvula DE and >=1 copy DE (ecurv_de_compare.R n_closer_test)", drop))
        v1 = {tuple(l.split()[:2]) for l in open(R / "analysis/genome_publication/rna_annotation_impact/inputs/jcvi_AB__AB_homoeolog_pairs.tsv")}
        v2 = {tuple(l.split()[:2]) for l in open(R / "analysis/synteny_v2/jcvi_AB_v2/AB_homoeolog_pairs.tsv")}
        lost = v1 - v2
        p2 = [r for r in csv.DictReader(open(R / "analysis/heb_inputs/P2_HEB_bias_corrected.csv"))
              if tuple(r["pair"].split("|")) not in lost and fnum(r["p_vs_sim"]) is not None]
        keep_p2 = [r for r in p2 if all(cls.get(x, "unresolved") not in excl for x in r["pair"].split("|"))]
        q = bh([float(r["p_vs_sim"]) for r in keep_p2])
        biased = [r for r, qq in zip(keep_p2, q) if qq < 0.05]
        big = [r for r in biased if abs(float(r["A_frac_vs_sim"]) - float(r["sim_frac"])) >= 0.10]
        tA = sum(float(r["A_frac_vs_sim"]) > float(r["sim_frac"]) for r in big)
        brows.append(binom_row("E1 baseline HEB toward A (sim null, |dev|>=0.10)", vname, tA, len(big),
                               f"tested {len(keep_p2)}, biased {len(biased)}", len(p2) - len(keep_p2)))
        for r, h in zip(brows, holm([b["p"] for b in brows])):
            r["padj"] = h
            r["note"] += "; Holm across the 6 binomial tests of this variant"
        rows += brows
    cols = ["claim", "variant", "units_dropped", "k", "n", "K", "N", "effect", "ci95", "p", "padj", "note"]
    with open(out / "sensitivity.tsv", "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(f"{r[c]:.3g}" if isinstance(r.get(c), float) else str(r.get(c, "")) for c in cols) + "\n")
    print(f"wrote {len(rows)} rows")


if __name__ == "__main__":
    main()
