#!/usr/bin/env python3
"""Summarise the OrthoFinder gene-family run (Teff own hap1 A/B, Dabbi A/B, 6 PLAZA monocots).

Usage: analyze_orthogroups.py <OF Results dir> <gene_map.tsv> <hap1_gene_flags.tsv>
                              <hap1_pfam.tsv> <outdir>
Writes membership/category tables, A/B copy-imbalance tests (main and flag-excluded
sensitivity), CAFE5 input (8 tips: own A, own B, 6 PLAZA) and a JSON summary.
Tests: binomial (scipy.stats.binomtest), BH FDR computed here.
"""
import collections
import csv
import json
import os
import sys

import numpy as np
import pandas as pd
from scipy.stats import binomtest

TEF = ["EtefOwnA", "EtefOwnB", "EtefDabbiA", "EtefDabbiB"]
OUT = ["ecu", "oth", "zjn", "sbi", "sit", "osa"]
NONERAG = ["oth", "zjn", "sbi", "sit", "osa"]
ALL = TEF + OUT


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return p
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.minimum(q, 1)
    return out


def load_members(res):
    og = pd.read_csv(os.path.join(res, "Orthogroups", "Orthogroups.tsv"), sep="\t",
                     dtype=str).fillna("")
    og = og.set_index("Orthogroup")
    missing = [s for s in ALL if s not in og.columns]
    if missing:
        sys.exit(f"species missing from Orthogroups.tsv: {missing}")
    mem = {s: og[s].map(lambda x: [g.strip() for g in x.split(",") if g.strip()]) for s in ALL}
    return pd.DataFrame(mem)


def counts_from(mem, drop=frozenset()):
    return mem.apply(lambda col: col.map(lambda gl: sum(g not in drop for g in gl)))


def categories(c):
    tef_any = (c[TEF] > 0).any(axis=1)
    out_any = (c[OUT] > 0).any(axis=1)
    nonerag_any = (c[NONERAG] > 0).any(axis=1)
    own_any = (c[["EtefOwnA", "EtefOwnB"]] > 0).any(axis=1)
    dab_any = (c[["EtefDabbiA", "EtefDabbiB"]] > 0).any(axis=1)
    A = (c.EtefOwnA > 0) & (c.EtefDabbiA > 0) & (c.EtefOwnB == 0) & (c.EtefDabbiB == 0)
    B = (c.EtefOwnB > 0) & (c.EtefDabbiB > 0) & (c.EtefOwnA == 0) & (c.EtefDabbiA == 0)
    cat = {
        "core_all10": (c[ALL] > 0).all(axis=1),
        "eragrostis_specific": tef_any & (c.ecu > 0) & ~nonerag_any,
        "tef_specific": tef_any & ~out_any,
        "tef_specific_own_and_dabbi": tef_any & ~out_any & own_any & dab_any,
        "tef_specific_own_only": ~out_any & own_any & ~dab_any,
        "tef_specific_dabbi_only": ~out_any & dab_any & ~own_any,
        "A_specific": A,
        "B_specific": B,
        "A_specific_with_outgroup": A & out_any,
        "B_specific_with_outgroup": B & out_any,
        "A_specific_tef_only": A & ~out_any,
        "B_specific_tef_only": B & ~out_any,
        # single-accession A/B absences (annotation-disagreement candidates)
        "ownA_present_ownB_absent_dabbiB_present": (c.EtefOwnA > 0) & (c.EtefOwnB == 0) & (c.EtefDabbiB > 0),
        "ownB_present_ownA_absent_dabbiA_present": (c.EtefOwnB > 0) & (c.EtefOwnA == 0) & (c.EtefDabbiA > 0),
        "own_present_dabbi_absent_any": own_any & ~dab_any,
        "dabbi_present_own_absent_any": dab_any & ~own_any,
    }
    return pd.DataFrame(cat)


def ab_imbalance(c, label, min_n=4):
    """Binomial test of A share within an orthogroup vs the genome-wide A share
    (genes in orthogroups), separately for own and Dabbi; BH within each.
    Only orthogroups with A+B >= min_n in that accession are tested (n is ancillary
    to the direction under the null; smaller n cannot reach FDR significance)."""
    res = pd.DataFrame(index=c.index)
    for acc, a, b in (("own", "EtefOwnA", "EtefOwnB"), ("dabbi", "EtefDabbiA", "EtefDabbiB")):
        p0 = c[a].sum() / (c[a].sum() + c[b].sum())
        n = c[a] + c[b]
        test = n >= min_n
        pv = pd.Series(np.nan, index=c.index)
        pv[test] = [binomtest(int(x), int(m), p0).pvalue for x, m in zip(c[a][test], n[test])]
        q = pd.Series(np.nan, index=c.index)
        q[test] = bh(pv[test].values)
        res[f"{acc}_A"], res[f"{acc}_B"] = c[a], c[b]
        res[f"{acc}_p0A"] = p0
        res[f"{acc}_p"], res[f"{acc}_q"] = pv, q
        res[f"{acc}_dir"] = np.where(c[a] / n.replace(0, np.nan) > p0, "A", "B")
    sig = (res.own_q < 0.05) & (res.dabbi_q < 0.05)
    res["consistent_sig"] = sig & (res.own_dir == res.dabbi_dir)
    res["discordant_sig"] = sig & (res.own_dir != res.dabbi_dir)
    # descriptive (no test): |A-B| >= 3 in both accessions, same sign
    d_own = c.EtefOwnA - c.EtefOwnB
    d_dab = c.EtefDabbiA - c.EtefDabbiB
    res["descr_diff3_same_sign"] = (d_own.abs() >= 3) & (d_dab.abs() >= 3) & (np.sign(d_own) == np.sign(d_dab))
    res["set"] = label
    return res


def pfam_labels(mem, gmap, pfam):
    tx = dict(zip(gmap.gene, gmap.transcript))
    pf = collections.defaultdict(set)
    desc = {}
    for r in pfam.itertuples(index=False):
        pf[r.transcript].add(r.pfam)
        ipr = f" [{r.ipr} {r.ipr_desc}]" if isinstance(r.ipr, str) and r.ipr not in ("-", "") else ""
        desc[r.pfam] = f"{r.pfam_desc}{ipr}"
    lab = {}
    for og, row in mem.iterrows():
        genes = row.EtefOwnA + row.EtefOwnB
        cnt = collections.Counter(p for g in genes for p in pf.get(tx.get(g, ""), ()))
        if cnt:
            top = cnt.most_common(2)
            lab[og] = "; ".join(f"{p} {desc[p]} ({k}/{len(genes)})" for p, k in top)
        else:
            lab[og] = ""
    return pd.Series(lab)


def main():
    res, gmap_p, flags_p, pfam_p, outdir = sys.argv[1:6]
    os.makedirs(outdir, exist_ok=True)
    gmap = pd.read_csv(gmap_p, sep="\t", dtype=str)
    flags = pd.read_csv(flags_p, sep="\t", dtype={"gene": str})
    pfam = pd.read_csv(pfam_p, sep="\t", header=None,
                       names=["transcript", "pfam", "pfam_desc", "ipr", "ipr_desc"], dtype=str)
    mem = load_members(res)
    c = counts_from(mem)
    summary = {}

    # proteome-level assignment
    n_total = gmap.groupby("set").size()
    rows = []
    for s in ALL:
        in_og = int(c[s].sum())
        rows.append({"set": s, "genes": int(n_total[s]), "in_orthogroups": in_og,
                     "pct_in_orthogroups": round(100 * in_og / n_total[s], 2),
                     "in_species_specific_OG": int(c.loc[(c[s] > 0) & (c.drop(columns=s).sum(axis=1) == 0), s].sum())})
    pd.DataFrame(rows).to_csv(os.path.join(outdir, "per_proteome_assignment.tsv"), sep="\t", index=False)
    summary["per_proteome"] = rows
    summary["n_orthogroups"] = int(len(c))

    # flag sets
    drop_any = set(flags.loc[(flags.struct_flag_gene == 1) | (flags.frame_flag_gene == 1), "gene"])
    summary["flagged_own_genes_dropped_in_sensitivity"] = len(drop_any)
    fl_og = mem.apply(lambda r: sum(g in drop_any for g in r.EtefOwnA + r.EtefOwnB), axis=1)

    cat_main = categories(c)
    c_sens = counts_from(mem, frozenset(drop_any))
    cat_sens = categories(c_sens)
    cat_tab = pd.DataFrame({
        "orthogroups": cat_main.sum(),
        "orthogroups_flagged_excluded": cat_sens.sum(),
        "own_genes": [int(c.loc[cat_main[k], ["EtefOwnA", "EtefOwnB"]].sum().sum()) for k in cat_main],
        "dabbi_genes": [int(c.loc[cat_main[k], ["EtefDabbiA", "EtefDabbiB"]].sum().sum()) for k in cat_main],
        "OGs_containing_flagged_own_gene": [int((fl_og[cat_main[k]] > 0).sum()) for k in cat_main],
    })
    cat_tab.to_csv(os.path.join(outdir, "orthogroup_categories.tsv"), sep="\t")
    summary["categories"] = cat_tab.to_dict(orient="index")
    for lab, cc in (("main", cat_main), ("flag_excluded", cat_sens)):
        a, b = int(cc.A_specific.sum()), int(cc.B_specific.sum())
        bt = binomtest(a, a + b, 0.5) if a + b else None
        summary[f"A_vs_B_specific_{lab}"] = {"A": a, "B": b,
                                              "binom_p_vs_0.5": bt.pvalue if bt else None}

    member_out = c.copy()
    member_out.columns = [f"n_{x}" for x in c.columns]
    for k in ["core_all10", "eragrostis_specific", "tef_specific", "A_specific", "B_specific"]:
        member_out[k] = cat_main[k].astype(int)
    member_out["n_flagged_own_genes"] = fl_og
    member_out["pfam_top_own"] = pfam_labels(mem, gmap, pfam)
    member_out.to_csv(os.path.join(outdir, "orthogroup_counts_annotated.tsv"), sep="\t")

    # A/B copy imbalance
    imb = ab_imbalance(c, "main")
    imb_s = ab_imbalance(c_sens, "flag_excluded")
    imb["pfam_top_own"] = member_out.pfam_top_own
    imb["n_flagged_own_genes"] = fl_og
    imb["consistent_sig_flag_excluded"] = imb_s.consistent_sig
    sig = imb[imb.consistent_sig | imb.descr_diff3_same_sign].sort_values("own_p")
    sig.to_csv(os.path.join(outdir, "AB_copy_imbalance_consistent.tsv"), sep="\t")
    imb.to_csv(os.path.join(outdir, "AB_copy_imbalance_all.tsv"), sep="\t")
    summary["AB_imbalance"] = {
        "tested_own": int(imb.own_p.notna().sum()), "tested_dabbi": int(imb.dabbi_p.notna().sum()),
        "own_q<0.05": int((imb.own_q < 0.05).sum()), "dabbi_q<0.05": int((imb.dabbi_q < 0.05).sum()),
        "consistent": int(imb.consistent_sig.sum()),
        "consistent_A_biased": int((imb.consistent_sig & (imb.own_dir == "A")).sum()),
        "consistent_B_biased": int((imb.consistent_sig & (imb.own_dir == "B")).sum()),
        "discordant": int(imb.discordant_sig.sum()),
        "descr_absdiff3_both_same_sign": int(imb.descr_diff3_same_sign.sum()),
        "descr_absdiff3_A_more": int((imb.descr_diff3_same_sign & (imb.own_A > imb.own_B)).sum()),
        "descr_absdiff3_sign_test_p": binomtest(int((imb.descr_diff3_same_sign & (imb.own_A > imb.own_B)).sum()),
                                                int(imb.descr_diff3_same_sign.sum()), 0.5).pvalue,
        "descr_absdiff3_flag_excluded": int(imb_s.descr_diff3_same_sign.sum()),
        "descr_absdiff3_A_more_flag_excluded": int((imb_s.descr_diff3_same_sign & (imb_s.own_A > imb_s.own_B)).sum()),
        "consistent_flag_excluded": int(imb_s.consistent_sig.sum()),
        "consistent_in_both_main_and_flag_excluded": int((imb.consistent_sig & imb_s.consistent_sig).sum()),
        "p0A_own": float(imb.own_p0A.iloc[0]), "p0A_dabbi": float(imb.dabbi_p0A.iloc[0]),
    }

    # CAFE5 input: own A, own B + 6 PLAZA (Dabbi kept out; used for consistency only)
    cafe_cols = ["EtefOwnA", "EtefOwnB"] + OUT
    cf = c[cafe_cols]
    cf = cf[cf.sum(axis=1) > 0]
    with open(os.path.join(outdir, "cafe_gene_counts.tsv"), "w") as fh:
        fh.write("Desc\tFamily ID\t" + "\t".join(cafe_cols) + "\n")
        for og, r in cf.iterrows():
            fh.write("(null)\t" + og + "\t" + "\t".join(str(int(x)) for x in r) + "\n")
    summary["cafe_families"] = int(len(cf))
    summary["cafe_max_minus_min_ge70"] = int(((cf.max(axis=1) - cf.min(axis=1)) >= 70).sum())
    json.dump(summary, open(os.path.join(outdir, "summary.json"), "w"), indent=1, default=float)
    print(json.dumps(summary, indent=1, default=float))


if __name__ == "__main__":
    main()
