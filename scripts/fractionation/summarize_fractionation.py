#!/usr/bin/env python3
"""Bias tests for A-only vs B-only retention, with miniprot genomic evidence for losses.

Inputs: loci_<og>.tsv from classify_retention.py, intervals.tsv (make_gap_intervals.py +
positive controls), miniprot.gff (gap_miniprot.slurm), teff A/B BED.
Outputs (to --outdir): class_counts.tsv, bias_genomewide.tsv, bias_per_pair.tsv,
gap_evidence.tsv (per interval), consensus_genes.tsv, summary.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
from collections import Counter, defaultdict

from scipy.stats import binomtest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from classify_retention import read_bed  # noqa: E402

MIN_COV, MIN_ID, INTACT_COV = 0.5, 0.5, 0.8
SETS = ("all_syntenic_gaps", "genomically_confirmed", "strict_1to1_anchor", "strict_1to1_confirmed")


def bh(ps):
    n = len(ps)
    order = sorted(range(n), key=lambda i: ps[i])
    q, prev = [0.0] * n, 1.0
    for rank, i in reversed(list(enumerate(order, 1))):
        prev = min(prev, ps[i] * n / rank)
        q[i] = prev
    return q


def btest(a, b):
    n = a + b
    if n == 0:
        return dict(n=0, A_only=a, B_only=b, frac_A="", ci_lo="", ci_hi="", p="")
    t = binomtest(a, n, 0.5)
    ci = t.proportion_ci(method="exact")
    return dict(n=n, A_only=a, B_only=b, frac_A=round(a / n, 4),
                ci_lo=round(ci.low, 4), ci_hi=round(ci.high, 4), p=float(f"{t.pvalue:.3g}"))


def parse_miniprot(path):
    """interval_id -> list of hits (query, qcov, identity, frameshift, stop, tstart, tend)."""
    qlen, hits = {}, defaultdict(list)
    with open(path) as fh:
        for line in fh:
            if line.startswith("##PAF"):
                f = line.split("\t")
                qlen[f[1]] = int(f[2])
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "mRNA":
                continue
            at = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            q, qs, qe = at["Target"].split()[:3]
            cov = (int(qe) - int(qs) + 1) / qlen[q]
            hits[f[0]].append(dict(
                query=q, qcov=cov, identity=float(at.get("Identity", 0)),
                frameshift=int(at.get("Frameshift", 0)), stop=int(at.get("StopCodon", 0)),
                tstart=int(f[3]), tend=int(f[4])))
    return hits


def evidence(iv, hits, genes_by_chr):
    own = [h for h in hits.get(iv["interval_id"], []) if h["query"] == iv["query_gene"]]
    if not own:
        return "no_hit", None
    best = max(own, key=lambda h: h["qcov"] * h["identity"])
    if best["qcov"] < MIN_COV or best["identity"] < MIN_ID:
        return "weak_hit_only", best
    off = int(iv["start"])  # samtools region start = start+1 -> local 1 == genome start+1
    gs, ge = off + best["tstart"], off + best["tend"]
    chrom = iv["target_chr"].replace("HAP1_", "")
    overl = [g for g, s, e in genes_by_chr.get(chrom, []) if s < ge and e > gs]
    if overl:
        return "hit_overlaps_annotated_gene", {**best, "overlap": ",".join(overl)}
    if best["frameshift"] or best["stop"] or best["qcov"] < INTACT_COV:
        return "unannotated_disrupted_or_partial", best
    return "unannotated_intact", best


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", nargs="+", required=True)
    ap.add_argument("--intervals", help="omit (with --miniprot) to skip genomic evidence")
    ap.add_argument("--miniprot")
    ap.add_argument("--abed", required=True)
    ap.add_argument("--bbed", required=True)
    ap.add_argument("--pad", type=int, default=5000)
    ap.add_argument("--one2one", nargs="*", default=[],
                    help="og=fileA,fileB strict 1:1 anchor tables (outgroup gene, teff gene)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args(argv)
    a.one2one = {k: v.split(",") for k, v in (x.split("=", 1) for x in a.one2one)}
    os.makedirs(a.outdir, exist_ok=True)

    tbed = read_bed(a.abed)
    tbed.update(read_bed(a.bbed))
    genes_by_chr = defaultdict(list)
    for g, (c, _i, s, e) in tbed.items():
        genes_by_chr[c].append((g, s, e))

    hits = parse_miniprot(a.miniprot) if a.miniprot else {}
    ivs = list(csv.DictReader(open(a.intervals), delimiter="\t")) if a.intervals else []
    ev_by_key, ev_rows, ctl = {}, [], Counter()
    for iv in ivs:
        cat, best = evidence(iv, hits, genes_by_chr)
        if iv["interval_id"].startswith("ctl"):
            ctl[cat] += 1
            continue
        key = (iv["query_gene"], iv["target_chr"].replace("HAP1_", ""), int(iv["start"]), int(iv["end"]))
        ev_by_key[key] = cat
        ev_rows.append({**iv, "evidence": cat,
                        "qcov": round(best["qcov"], 3) if best else "",
                        "identity": round(best["identity"], 3) if best else "",
                        "frameshift": best["frameshift"] if best else "",
                        "stop": best["stop"] if best else "",
                        "overlap_gene": (best or {}).get("overlap", "")})
    with open(os.path.join(a.outdir, "gap_evidence.tsv"), "w") as fh:
        if not ev_rows:
            ev_rows = [{"interval_id": "none_searched"}]
        w = csv.DictWriter(fh, fieldnames=list(ev_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(ev_rows)

    confirmed = {"no_hit", "weak_hit_only", "unannotated_disrupted_or_partial"}
    counts, gw, pp, per_gene = [], [], [], defaultdict(dict)
    ev_counts = defaultdict(Counter)
    for path in a.loci:
        rows = list(csv.DictReader(open(path), delimiter="\t"))
        og = rows[0]["outgroup"]
        cc = Counter(r["class"] for r in rows)
        counts.append({"outgroup": og, "loci": len(rows), **{k: cc.get(k, 0) for k in
                       ("both", "A_only", "B_only", "neither", "unresolved", "ambiguous_pair")}})
        one = set()
        for f in a.one2one.get(og, []):
            one |= {"|".join(l.split()[:2]) for l in open(f)}
        tot = Counter()
        bypair = defaultdict(Counter)
        for r in rows:
            if r["class"] not in ("A_only", "B_only"):
                continue
            q = r["A_gene"] if r["class"] == "A_only" else r["B_gene"]
            lg, rg = tbed[r["gap_left_gene"]], tbed[r["gap_right_gene"]]
            key = (q, r["gap_chr"], max(0, min(lg[2], rg[2]) - a.pad), max(lg[3], rg[3]) + a.pad)
            cat = ev_by_key.get(key, "not_searched")
            ev_counts[(og, r["class"])][cat] += 1
            ok = cat in confirmed
            strict = f"{r['og_gene']}|{q}" in one
            sets = ["all_syntenic_gaps"] + ["genomically_confirmed"] * ok \
                + ["strict_1to1_anchor"] * strict + ["strict_1to1_confirmed"] * (strict and ok)
            for s in sets:
                tot[(s, r["class"])] += 1
                bypair[r["pair"]][(s, r["class"])] += 1
            per_gene[q][og] = (r["class"], ok)
        rows_pp = []
        for s in SETS:
            if (s.startswith("strict") and not one) or ("confirmed" in s and not ivs):
                continue
            gw.append({"outgroup": og, "set": s, **btest(tot[(s, "A_only")], tot[(s, "B_only")])})
            sub = [{"outgroup": og, "pair": f"{n}A/{n}B", "set": s,
                    **btest(bypair[n][(s, "A_only")], bypair[n][(s, "B_only")])}
                   for n in sorted(bypair, key=int)]
            tested = [r for r in sub if r["p"] != ""]
            for r, qv in zip(tested, bh([r["p"] for r in tested])):
                r["q_BH"] = float(f"{qv:.3g}")
            rows_pp.extend(sub)
        pp.extend(rows_pp)

    # consensus across the four PLAZA diploid outgroups (curvula/Dabbi excluded)
    plaza = {"oth", "zjn", "sbi", "osa"}
    cons = Counter()
    cons_rows = []
    for g, d in per_gene.items():
        calls = {og: v for og, v in d.items() if og in plaza}
        if len(calls) >= 2:
            cls = {v[0] for v in calls.values()}
            if len(cls) == 1:
                c = cls.pop()
                okc = all(v[1] for v in calls.values())
                cons[(c, okc)] += 1
                cons_rows.append((g, c, len(calls), okc))
    with open(os.path.join(a.outdir, "consensus_genes.tsv"), "w") as fh:
        fh.write("retained_gene\tclass\tn_plaza_outgroups\tgenomically_confirmed_all\n")
        for r in sorted(cons_rows):
            fh.write("\t".join(map(str, r)) + "\n")
    if cons_rows:
        gw.append({"outgroup": "consensus>=2_PLAZA", "set": "all_syntenic_gaps",
                   **btest(cons[("A_only", True)] + cons[("A_only", False)],
                           cons[("B_only", True)] + cons[("B_only", False)])})
        gw.append({"outgroup": "consensus>=2_PLAZA", "set": "genomically_confirmed",
                   **btest(cons[("A_only", True)], cons[("B_only", True)])})

    def dump(name, rows):
        with open(os.path.join(a.outdir, name), "w") as fh:
            keys = list(dict.fromkeys(k for r in rows for k in r))
            w = csv.DictWriter(fh, fieldnames=keys, delimiter="\t", restval="")
            w.writeheader()
            w.writerows(rows)
    dump("class_counts.tsv", counts)
    dump("bias_genomewide.tsv", gw)
    dump("bias_per_pair.tsv", pp)
    dump("gap_evidence_counts.tsv", [{"outgroup": k[0], "class": k[1], **v} for k, v in sorted(ev_counts.items())])
    json.dump({"positive_control_evidence": dict(ctl),
               "thresholds": {"min_qcov": MIN_COV, "min_identity": MIN_ID, "intact_qcov": INTACT_COV},
               "confirmed_categories": sorted(confirmed)},
              open(os.path.join(a.outdir, "summary.json"), "w"), indent=1)
    print("positive controls:", dict(ctl), file=sys.stderr)


if __name__ == "__main__":
    main()
