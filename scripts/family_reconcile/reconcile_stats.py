#!/usr/bin/env python3
"""A/B tests within locus classes for the family-to-locus crosswalk (reconcile.py output).

Every test: exact two-sided binomial A vs B (H0 A share 0.5) and a chromosome-block bootstrap
95% CI of the A share, resampling the 10 homoeologous chromosome pairs with replacement
(10,000 draws, seed 1; the pair of an OG is that of its ancestral-syntenic locus, else of its
retained copy). Outputs (analysis/family_reconcile/):
  class_tests.tsv           A/B per OG class, per accession, outgroup-present vs tef-only OGs
  counterpart_tests.tsv     A/B per OG class x counterpart status (rules frac80, fam90, anyaln*)
  correction_by_rule.tsv    outgroup-present OGs left after dropping those with an intact
                            counterpart in either accession, genome-wide incl. unplaced, per rule
  tiers.tsv                 nested confidence tiers down to confidently callable single-copy
                            ancestral-syntenic loci with no plausible counterpart (E5/E6)
  evidence_tests.tsv        A/B per OG class x counterpart evidence class (E1-E6, reconcile.py)
  independent_loci.tsv      ancestral-syntenic loci collapsed across OGs (copies within 10 genes)
  fractionation_crosscheck.tsv  fractionation locus class of the outgroup genes that anchor the
                            ancestral-syntenic copies (analysis/fractionation/loci)
Usage: reconcile_stats.py --og og_classes.tsv --copies copy_classes.tsv.gz --loci-dir DIR --outdir DIR
"""
from __future__ import annotations

import argparse
import os
from collections import defaultdict

import numpy as np
import pandas as pd
from scipy.stats import binomtest

RULES = ("frac80", "fam90", "anyaln80", "anyaln90")


def share_test(df, n_boot=10000, seed=1):
    a, b = int((df.sg == "A").sum()), int((df.sg == "B").sum())
    out = {"A": a, "B": b, "A_share": round(a / (a + b), 3) if a + b else np.nan}
    if a + b == 0:
        return dict(out, p_binom=np.nan, binom_lo=np.nan, binom_hi=np.nan, boot_lo=np.nan, boot_hi=np.nan)
    bt = binomtest(a, a + b, 0.5)
    ci = bt.proportion_ci()
    out.update(p_binom=float(f"{bt.pvalue:.3g}"), binom_lo=round(ci.low, 3), binom_hi=round(ci.high, 3))
    pa = df[df.sg == "A"].pair.astype(str).value_counts()
    pb = df[df.sg == "B"].pair.astype(str).value_counts()
    pr = sorted(set(pa.index) | set(pb.index))
    va = np.array([pa.get(p, 0) for p in pr])
    vb = np.array([pb.get(p, 0) for p in pr])
    idx = np.random.default_rng(seed).integers(0, len(pr), size=(n_boot, len(pr)))
    sa, sb = va[idx].sum(1), vb[idx].sum(1)
    ok = (sa + sb) > 0
    lo, hi = np.percentile(sa[ok] / (sa[ok] + sb[ok]), [2.5, 97.5])
    return dict(out, boot_lo=round(float(lo), 3), boot_hi=round(float(hi), 3))


def cluster_loci(copies, window=10):
    """Collapse ancestral copies of all OGs into loci: same chromosome, within `window` genes."""
    rows = []
    for (acc, c), d in copies.groupby(["acc", "chr"]):
        d = d.sort_values("rank")
        cur, last = [], None
        for _, r in d.iterrows():
            if last is not None and r["rank"] - last > window:
                rows.append(cur)
                cur = []
            cur.append(r)
            last = r["rank"]
        if cur:
            rows.append(cur)
    out = []
    for cl in rows:
        out.append({"acc": cl[0]["acc"], "chr": cl[0]["chr"], "sg": cl[0]["sg"], "pair": cl[0]["chr"][:-1],
                    "n_copies": len(cl), "n_ogs": len({r["og"] for r in cl}),
                    "ogs": ",".join(sorted({r["og"] for r in cl}))})
    return pd.DataFrame(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--og", required=True)
    ap.add_argument("--copies", required=True)
    ap.add_argument("--loci-dir", required=True)
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    og = pd.read_csv(a.og, sep="\t", dtype={"pair": str})
    cp = pd.read_csv(a.copies, sep="\t")

    # 1. class tests
    rows = []
    for acc in ("own", "dabbi"):
        for sub, m in (("outgroup_present", True), ("tef_only", False)):
            d = og[(og.acc == acc) & (og.outgroup == m)]
            rows.append(dict(acc=acc, subset=sub, og_class="all", **share_test(d)))
            for k, dd in d.groupby("og_class"):
                rows.append(dict(acc=acc, subset=sub, og_class=k, **share_test(dd)))
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "class_tests.tsv"), sep="\t", index=False)

    # 2. class x counterpart status
    rows = []
    for acc in ("own", "dabbi"):
        d = og[(og.acc == acc) & og.outgroup]
        for rule in RULES:
            for (k, st), dd in d.groupby(["og_class", f"counterpart_{rule}"]):
                rows.append(dict(acc=acc, rule=rule, og_class=k, counterpart=st, **share_test(dd)))
            for st, dd in d.groupby(f"counterpart_{rule}"):
                rows.append(dict(acc=acc, rule=rule, og_class="all", counterpart=st, **share_test(dd)))
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "counterpart_tests.tsv"), sep="\t", index=False)

    # wide per-OG table (own primary, Dabbi replicate)
    w = og[og.acc == "own"].merge(og[og.acc == "dabbi"], on=["og", "sg", "outgroup"], suffixes=("", "_dabbi"))
    w.to_csv(os.path.join(a.outdir, "og_classes_wide.tsv"), sep="\t", index=False)

    # 3. correction by rule (genome-wide incl. unplaced, either accession)
    rows = []
    d = w[w.outgroup]
    rows.append(dict(rule="family_check_as_published", note="other-subgenome chromosomes, top alignment, >=90%",
                     **share_test(d)))
    for rule in RULES:
        drop = d[f"counterpart_{rule}"].str.startswith("intact") | d[f"counterpart_{rule}_dabbi"].str.startswith("intact")
        rows.append(dict(rule=rule, note="drop OG if intact counterpart in either accession, genome-wide",
                         n_dropped=int(drop.sum()), **share_test(d[~drop])))
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "correction_by_rule.tsv"), sep="\t", index=False)

    # 4. nested tiers (outgroup-present OGs) and where the excess sits
    absent = ("E5_low_identity_only", "E6_none")
    tiers = [("T0 all outgroup-present OGs", d)]
    t1 = d[d.og_class == "ancestral"]
    tiers.append(("T1 own ancestral-syntenic (>=1 diploid outgroup ortholog, expected pair)", t1))
    t2 = t1[t1.single_copy & t1.single_copy_dabbi & ~t1.flagged]
    tiers.append(("T2 T1 + single copy in own and Dabbi, no flagged gene", t2))
    for e, x in t2.groupby("evidence"):
        tiers.append((f"T2/{e.split('_')[0]} T2 with own counterpart evidence {e}", x))
    t3o = t2[t2.evidence.isin(absent)]
    tiers.append(("T3own T2 + no plausible counterpart in own (E5/E6)", t3o))
    t3 = t3o[t3o.evidence_dabbi.isin(absent)]
    tiers.append(("T3 T2 + no plausible counterpart in own or Dabbi (E5/E6 both) = confidently callable absence", t3))
    tiers.append(("T3-fam90 T3 minus OGs with a fam90-intact (low-identity) hit in either accession",
                  t3[~t3.counterpart_fam90.str.startswith("intact") & ~t3.counterpart_fam90_dabbi.str.startswith("intact")]))
    tiers.append(("T4 T3 + no hit >= 50% coverage at all (E6 both)", t3[(t3.evidence == "E6_none") & (t3.evidence_dabbi == "E6_none")]))
    tiers.append(("T5 T3 + Dabbi copy also ancestral-syntenic (Oropetium anchors)", t3[t3.og_class_dabbi == "ancestral"]))
    tiers.append(("C1 T2 with own E1-E4 (counterpart annotated elsewhere or detected)", t2[~t2.evidence.isin(absent)]))
    rows = [dict(tier=n, **share_test(x)) for n, x in tiers]
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "tiers.tsv"), sep="\t", index=False)
    ev = []
    for acc_sfx in ("", "_dabbi"):
        for k, x in d.groupby(["og_class" + acc_sfx, "evidence" + acc_sfx]):
            ev.append(dict(acc="dabbi" if acc_sfx else "own", og_class=k[0], evidence=k[1], **share_test(x)))
    pd.DataFrame(ev).to_csv(os.path.join(a.outdir, "evidence_tests.tsv"), sep="\t", index=False)
    cols = ["og", "sg", "pair", "og_class", "og_class_dabbi", "evidence", "evidence_dabbi",
            "counterpart_frac80", "counterpart_fam90", "counterpart_frac80_dabbi", "counterpart_fam90_dabbi"]
    pd.concat([x[cols].assign(tier=n.split()[0]) for n, x in tiers[1:]]).to_csv(
        os.path.join(a.outdir, "tier_members.tsv"), sep="\t", index=False)

    # 5. independent ancestral loci
    anc = cp[(cp.locus_class == "ancestral") & cp.og.isin(d.og)]
    loci = cluster_loci(anc)
    rows = []
    for acc, x in loci.groupby("acc"):
        rows.append(dict(acc=acc, unit="ancestral loci (copies within 10 genes collapsed across OGs)", **share_test(x)))
        rows.append(dict(acc=acc, unit="ancestral copies", **share_test(anc[anc.acc == acc].assign(pair=lambda y: y.chr.str[:-1]))))
    pd.DataFrame(rows).to_csv(os.path.join(a.outdir, "independent_loci.tsv"), sep="\t", index=False)

    # 6. fractionation crosscheck for own ancestral copies
    lc = {}
    for sp in ("oth", "sbi", "osa", "ecu"):
        l = pd.read_csv(os.path.join(a.loci_dir, f"loci_{sp}.tsv.gz"), sep="\t")
        lc.update({(sp, g): (k, ag, bg) for g, k, ag, bg in zip(l.og_gene, l["class"], l.A_gene, l.B_gene)})
    rows = []
    own_anc = anc[anc.acc == "own"]
    tier_of = {}
    for n, x in tiers:
        for o in x.og:
            tier_of.setdefault(o, []).append(n.split()[0])
    for _, r in own_anc.iterrows():
        for an in str(r.ancestral_anchors).split(","):
            if ":" not in an:
                continue
            sp, g = an.split(":", 1)
            k, ag, bg = lc.get((sp, g), ("not_a_fractionation_locus", "", ""))
            rows.append({"og": r.og, "sg": r.sg, "gene": r.gene, "outgroup": sp, "og_gene": g, "frac_class": k,
                         "frac_A_gene": ag if isinstance(ag, str) else "", "frac_B_gene": bg if isinstance(bg, str) else "",
                         "tiers": ",".join(tier_of.get(r.og, []))})
    fx = pd.DataFrame(rows)
    fx.to_csv(os.path.join(a.outdir, "fractionation_crosscheck.tsv"), sep="\t", index=False)
    print(pd.read_csv(os.path.join(a.outdir, "tiers.tsv"), sep="\t").to_string(index=False))


if __name__ == "__main__":
    main()
