#!/usr/bin/env python3
"""Freeze the claim-driving gene sets for the gene-model evidence ledger (R2).

Written and run BEFORE any model evidence (junctions, coding, homology, Helixer,
mappability) is computed or read.  Membership comes only from the canonical claim
tables, so the evidence cannot influence which genes are scored.

Sets (one row per gene x set; a gene may be in several sets):
  PP2C_T2up   both tef copies of every conserved-T2-up triplet whose teffA carries
              IPR001932 (PPM-type phosphatase domain) -- the term the claim tests
              (conserved_drought.R annotates triplets by the A gene).
  WRKY_T3up   same, conserved-T3-up, IPR003657.
  HSF_T3up    same, conserved-T3-up, IPR000232.
  DIV447      both tef copies of all 447 subgenome-divergent conserved T3 triplets.
  HEB_text    pairs named in the integrated draft text/figures (CER1/Wax2 example).
  HEBtop20_<g>  per genotype g, P3_simple T3 (the only per-genotype HEB result):
              finite padj_T3 < 0.05, v2-lost pairs removed; 10 pairs with coef_T3 > 0
              (toward A) and 10 with coef_T3 < 0 (toward B), each ranked by padj_T3
              ascending, then |coef_T3| descending, then pair id.
  HEBbase_top20 pooled baseline HEB (heb_v3 P2; pooled over genotypes, so there is no
              per-genotype baseline): BH over p_vs_sim of the v2-retained tested pairs,
              clean == TRUE, q < 0.05, |A_frac_vs_sim - sim_frac| >= 0.10; 10 toward A
              and 10 toward B ranked by p_vs_sim, then |dev| descending, then pair id.
Controls are drawn later (draw_controls.py) because they are matched on mappability.
"""
import argparse
import csv
import sys
from pathlib import Path

TERMS = {"PP2C_T2up": ("T2", "IPR001932"), "WRKY_T3up": ("T3", "IPR003657"), "HSF_T3up": ("T3", "IPR000232")}
GENO = ("D", "P37", "P55")
TEXT_PAIRS = [("Teff1H8A_08380", "Teff1H8B_07980", "CER1/Wax2-like fatty acid hydroxylase, Results 6 text")]


def bh(pvals):
    n = len(pvals)
    order = sorted(range(n), key=lambda i: pvals[i])
    q = [0.0] * n
    prev = 1.0
    for rank in range(n, 0, -1):
        i = order[rank - 1]
        prev = min(prev, pvals[i] * n / rank)
        q[i] = prev
    return q


def read_pairs(path):
    with open(path) as fh:
        return {tuple(l.rstrip("\n").split("\t")[:2]) for l in fh if l.strip()}


def family_sets(cons_rows, annot):
    out = []
    for set_name, (tp, term) in TERMS.items():
        col = f"conserved_{tp}"
        for r in cons_rows:
            if r[col] == "up" and term in annot.get(r["teffA"], ()):
                key = f"{r['ecurv']}|{r['teffA']}|{r['teffB']}"
                out.append((set_name, r["teffA"], "A", key, r["teffB"], f"{term} on teffA; harvest_flag={r['harvest_flag']}"))
                out.append((set_name, r["teffB"], "B", key, r["teffA"], f"{term} on teffA; harvest_flag={r['harvest_flag']}"))
    return out


def div_set(rows):
    out = []
    for r in rows:
        key = f"{r['ecurv']}|{r['teffA']}|{r['teffB']}"
        note = f"HEB_shift={r['HEB_shift']}; closer={r['closer_to_curvula']}"
        out.append(("DIV447", r["teffA"], "A", key, r["teffB"], note))
        out.append(("DIV447", r["teffB"], "B", key, r["teffA"], note))
    return out


def fnum(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if v == v else None


def heb_top20(p3_rows, lost, g):
    rows = []
    for r in p3_rows:
        a, b = r["pair"].split("|")
        q, c = fnum(r["padj_T3"]), fnum(r["coef_T3"])
        if (a, b) in lost or q is None or c is None or q >= 0.05 or c == 0:
            continue
        rows.append((q, -abs(c), r["pair"], c))
    out = []
    for sign, lab in ((1, "toward_A"), (-1, "toward_B")):
        sel = sorted([x for x in rows if (x[3] > 0) == (sign > 0)])[:10]
        if len(sel) < 10:
            sys.exit(f"HEB top20 {g} {lab}: only {len(sel)} pairs")
        for rank, (q, _, pair, c) in enumerate(sel, 1):
            a, b = pair.split("|")
            note = f"{lab} rank {rank}; padj_T3={q:.3g}; coef_T3={c:+.3f}"
            out.append((f"HEBtop20_{g}", a, "A", pair, b, note))
            out.append((f"HEBtop20_{g}", b, "B", pair, a, note))
    return out


def heb_base(p2_rows, lost):
    rows = [r for r in p2_rows if tuple(r["pair"].split("|")) not in lost and fnum(r["p_vs_sim"]) is not None]
    q = bh([float(r["p_vs_sim"]) for r in rows])
    cand = []
    for r, qq in zip(rows, q):
        dev = float(r["A_frac_vs_sim"]) - float(r["sim_frac"])
        if r["clean"] == "TRUE" and qq < 0.05 and abs(dev) >= 0.10:
            cand.append((float(r["p_vs_sim"]), -abs(dev), r["pair"], dev, qq))
    out = []
    for lab, keep in (("toward_A", lambda d: d > 0), ("toward_B", lambda d: d < 0)):
        sel = sorted(x for x in cand if keep(x[3]))[:10]
        for rank, (p, _, pair, dev, qq) in enumerate(sel, 1):
            a, b = pair.split("|")
            note = f"{lab} rank {rank}; q={qq:.3g}; dev={dev:+.3f}"
            out.append(("HEBbase_top20", a, "A", pair, b, note))
            out.append(("HEBbase_top20", b, "B", pair, a, note))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=".")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = Path(a.root)
    annot = {}
    with open(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv") as fh:
        for l in fh:
            f = l.rstrip("\n").split("\t")
            annot.setdefault(f[0], set()).add(f[1])
    cons = list(csv.DictReader(open(R / "analysis/ecurv/conserved_drought_triplets.csv")))
    div = list(csv.DictReader(open(R / "analysis/ecurv/subgenome_divergent_conserved_T3.csv")))
    v1 = read_pairs(R / "analysis/genome_publication/rna_annotation_impact/inputs/jcvi_AB__AB_homoeolog_pairs.tsv")
    v2 = read_pairs(R / "analysis/synteny_v2/jcvi_AB_v2/AB_homoeolog_pairs.tsv")
    lost = v1 - v2
    rows = family_sets(cons, annot) + div_set(div)
    for a_, b_, note in TEXT_PAIRS:
        if (a_, b_) not in v1:
            sys.exit(f"text pair {a_}|{b_} not in v1 pair table")
        rows += [("HEB_text", a_, "A", f"{a_}|{b_}", b_, note), ("HEB_text", b_, "B", f"{a_}|{b_}", a_, note)]
    for g in GENO:
        p3 = list(csv.DictReader(open(R / f"analysis/heb_inputs/P3_simple_{g}.csv")))
        rows += heb_top20(p3, lost, g)
    rows += heb_base(list(csv.DictReader(open(R / "analysis/heb_inputs/P2_HEB_bias_corrected.csv"))), lost)
    with open(a.out, "w") as fh:
        fh.write("set\tgene\tcopy\tunit\tpartner\tselection_note\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")
    counts = {}
    for r in rows:
        counts[r[0]] = counts.get(r[0], 0) + 1
    print(f"v2-lost pairs excluded from HEB ranking: {len(lost)}")
    for k, v in counts.items():
        print(f"{k}\t{v} gene rows")
    print(f"distinct genes: {len({r[1] for r in rows})}")


if __name__ == "__main__":
    main()
