#!/usr/bin/env python3
"""Family-to-locus crosswalk for A-/B-specific orthogroups (2026-10-04).

Why: OrthoFinder finds more A-specific than B-specific orthogroups among those with an
outgroup member (201 vs 124 after the miniprot correction), while the syntenic fractionation
test (strict 1:1, flanked gaps) finds A-only and B-only losses balanced. The two count different
populations. This script places every retained tef copy of every A-/B-specific orthogroup on the
genome and classifies it, so the A/B imbalance can be tested within locus classes.

Per retained copy (own hap1, and Dabbi as replicate):
  misplaced    inside an end_placement terminal component judged misplaced (hap1) or a Dabbi
               candidate end zone (analysis/end_placement/README.md)
  te           used-transcript CDS >= 50% covered by TE (te_overlap.py)
  ancestral    anchored (jcvi lifted anchors) to an outgroup gene that is a member of the same
               orthogroup, on the homoeologous pair that the outgroup gene is expected on
               (pair of that outgroup gene in analysis/fractionation/loci, else of the nearest
               outgroup gene within 20 positions). Diploid outgroups only: oth, sbi, osa, ecu for
               hap1; oth for Dabbi (Dabbi has only oth/zjn MCScan runs; zjn is allotetraploid).
  tandem       another copy of the same OG in the same accession within 10 genes on the chromosome
  dispersed    single, not syntenic with an OG outgroup member on the expected pair
Copies within 10 genes are collapsed into loci (single linkage). Locus class priority:
  misplaced > te > ancestral > tandem (locus with >= 2 copies) > dispersed.
OG class (per accession), priority: misplaced (any locus) > ancestral (any) > te (all loci te or
mixed te/dispersed) > tandem (any) > dispersed. Unplaced: the OrthoFinder proteomes contain no
unplaced-scaffold genes (hap1 693 and Dabbi unplaced genes were excluded), so no retained copy can
be on unplaced sequence; the class is reported as structurally empty.

Missing counterpart (task 2): genome-wide miniprot hits of each retained copy against its own full
assembly (chromosomes + unplaced) are split into
  interval     other-subgenome chromosome, inside the expected syntenic interval: partners of the
               nearest left and right flanking genes (within 20 genes) that have a canonical 1:1
               homoeolog on the homoeologous chromosome, +/- 5 kb, span <= 2 Mb
  other_sub    other-subgenome chromosome, elsewhere
  unplaced     unplaced scaffold
Hits that overlap the query itself or another same-OG gene are ignored; same-subgenome hits are
not counterparts. Each location is scored with both original rules (see select()): frac80, the
fractionation rule (best = max coverage x identity; >= 50% coverage and identity to count; intact at
>= 80% coverage, no frameshift/stop) and fam90, the gene-family rule (top-scoring alignment; intact
at >= 90% coverage, no frameshift/stop); anyaln80/anyaln90 accept ANY reported alignment as a
sensitivity check for alignment-path dependence. A copy whose canonical 1:1 homoeolog exists, or
whose counterpart hit overlaps an annotated gene in the other subgenome, is 'annotated_elsewhere'
(the counterpart is annotated but was clustered into another orthogroup).
"""
from __future__ import annotations

import argparse
import gzip
import json
import os
import re
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict

import numpy as np
import pandas as pd
from scipy.stats import binomtest

TEF_SETS = {"own": ("EtefOwnA", "EtefOwnB"), "dabbi": ("EtefDabbiA", "EtefDabbiB")}
CHR = re.compile(r"(?:Teff1H)?(\d+)([AB])$")
TANDEM_WINDOW = 10
FLANK_SEARCH = 20
INTERVAL_PAD = 5000
INTERVAL_MAX = 2_000_000
TE_FRAC = 0.5
RULES = ("frac80", "fam90")
DABBI_ZONES = [("3B", 0, 53_000), ("5B", 24_131_000, 24_207_000)]  # end_placement rows 14/15


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def strip_id(g):
    return re.sub(r"\.mRNA\d+$", "", g)


def chrkey(seq):
    """'<n><A|B>' for an assembled chromosome, None for unplaced sequence."""
    seq = seq.replace("HAP1_", "")
    m = CHR.search(seq)
    return (m.group(1) + m.group(2)) if m else None


def seqkey(seq):
    """Chromosome key, or the bare unplaced-sequence name (for annotation lookups)."""
    return chrkey(seq) or seq.replace("HAP1_", "")


# ---------------------------------------------------------------- genome index
class GeneIndex:
    """Genes of one accession: gene -> (chr, rank, start, end); per-chromosome rank order."""

    def __init__(self, beds):
        rows = []
        for p in beds:
            with opn(p) as fh:
                for line in fh:
                    f = line.rstrip("\n").split("\t")
                    if len(f) < 4:
                        continue
                    c = seqkey(f[0])
                    rows.append((c, int(f[1]), int(f[2]), strip_id(f[3])))
        rows.sort()
        self.gene = {}
        self.order = defaultdict(list)
        for c, s, e, g in rows:
            self.gene[g] = (c, len(self.order[c]), s, e)
            self.order[c].append(g)
        self.starts = {c: [self.gene[g][2] for g in gs] for c, gs in self.order.items()}

    def overlapping(self, c, s, e):
        if c not in self.order:
            return []
        st = self.starts[c]
        i = bisect_right(st, e)
        out = []
        for j in range(max(0, i - 50), i):
            g = self.order[c][j]
            if self.gene[g][3] >= s:
                out.append(g)
        return out


def read_pairs(path):
    """Canonical 1:1 homoeolog pairs, both directions."""
    p = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            if len(f) >= 2:
                a, b = strip_id(f[0]), strip_id(f[1])
                p[a], p[b] = b, a
    return p


def read_anchors(path):
    """tef gene -> set of anchored outgroup genes (lifted anchors, all blocks)."""
    d = defaultdict(set)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split()
            if len(f) >= 2:
                d[strip_id(f[1])].add(f[0])
    return d


def read_obed(path):
    rows = []
    with opn(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 4:
                rows.append((f[0], int(f[1]), int(f[2]), f[3]))
    rows.sort()
    pos, idx = {}, defaultdict(int)
    for c, s, e, g in rows:
        pos[g] = (c, idx[c])
        idx[c] += 1
    return pos


def expected_pairs(loci_path, obed_path, window=FLANK_SEARCH):
    """outgroup gene -> expected homoeologous pair number (str), from fractionation loci."""
    lo = pd.read_csv(loci_path, sep="\t", dtype={"pair": str})
    direct = dict(zip(lo.og_gene, lo.pair))
    bychr = defaultdict(list)
    for c, i, p in zip(lo.og_chr, lo.og_idx, lo.pair):
        bychr[c].append((int(i), p))
    for c in bychr:
        bychr[c].sort()
    pos = read_obed(obed_path)

    def lookup(g):
        if g in direct:
            return direct[g]
        if g not in pos:
            return None
        c, i = pos[g]
        lst = bychr.get(c, [])
        idxs = [x for x, _ in lst]
        k = bisect_left(idxs, i)
        best = None
        for j in (k - 1, k):
            if 0 <= j < len(lst) and abs(lst[j][0] - i) <= window:
                if best is None or abs(lst[j][0] - i) < abs(best[0] - i):
                    best = lst[j]
        return best[1] if best else None

    return lookup


# ---------------------------------------------------------------- per-copy features
def tandem_clusters(copies, gi, window=TANDEM_WINDOW):
    """Single-linkage clusters of copies within `window` genes on the same chromosome."""
    by_chr = defaultdict(list)
    for g in copies:
        if g in gi.gene:
            c, r, _, _ = gi.gene[g]
            by_chr[c].append((r, g))
    clusters = []
    for c, lst in by_chr.items():
        lst.sort()
        cur = [lst[0][1]]
        for (r0, _), (r1, g1) in zip(lst, lst[1:]):
            if r1 - r0 <= window:
                cur.append(g1)
            else:
                clusters.append(cur)
                cur = [g1]
        clusters.append(cur)
    missing = [g for g in copies if g not in gi.gene]
    return clusters, missing


def expected_interval(g, gi, pairs, flank=FLANK_SEARCH):
    """Interval on the homoeologous chromosome between partners of the nearest flanking genes."""
    c, r, _, _ = gi.gene[g]
    target = c[:-1] + ("B" if c.endswith("A") else "A")
    order = gi.order[c]
    sides = []
    for step in (-1, 1):
        hit = None
        for k in range(1, flank + 1):
            j = r + step * k
            if not 0 <= j < len(order):
                break
            p = pairs.get(order[j])
            if p and p in gi.gene and gi.gene[p][0] == target:
                hit = gi.gene[p]
                break
        sides.append(hit)
    if not all(sides):
        return None
    s = min(h[2] for h in sides) - INTERVAL_PAD
    e = max(h[3] for h in sides) + INTERVAL_PAD
    if e - s > INTERVAL_MAX:
        return None
    return (target, max(0, s), e)


def read_hits(path):
    """miniprot --gff output -> query -> list of alignments.

    Each alignment = '##PAF' line (AS, fs, st, coordinates) + its mRNA line (Identity = exact aa
    matches / aligned aa, as used by the fractionation rule)."""
    hits = defaultdict(list)
    pending = None
    with open(path) as fh:
        for line in fh:
            if line.startswith("##PAF"):
                f = line.rstrip("\n").split("\t")[1:]
                tags = dict(t.split(":", 2)[0::2] for t in f[12:] if t.count(":") >= 2)
                qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
                pending = (f[0], {"t": f[5], "ts": int(f[7]), "te": int(f[8]), "cov": (qe - qs) / qlen,
                                  "AS": int(tags.get("AS", 0)), "fs": int(tags.get("fs", 0)),
                                  "st": int(tags.get("st", 0)), "ident": 0.0})
                continue
            if pending and not line.startswith("#"):
                f = line.split("\t")
                if len(f) >= 9 and f[2] == "mRNA":
                    at = dict(kv.split("=", 1) for kv in f[8].strip().split(";") if "=" in kv)
                    pending[1]["ident"] = float(at.get("Identity", 0))
                    hits[pending[0]].append(pending[1])
                    pending = None
    return hits


def classify_hits(q, sub, og_genes, gi, interval, hits):
    """All counterpart alignments of one retained copy, by location (same-subgenome hits and hits
    on same-OG genes are dropped)."""
    out = defaultdict(list)
    for h in hits.get(q, []):
        c = chrkey(h["t"])
        if c is None:
            loc = "unplaced"
        elif c[-1] == sub:
            continue  # same subgenome: paralog or self, not a counterpart
        elif interval and c == interval[0] and h["te"] >= interval[1] and h["ts"] <= interval[2]:
            loc = "interval"
        else:
            loc = "other_sub"
        ann = gi.overlapping(seqkey(h["t"]), h["ts"], h["te"])
        if any(a in og_genes for a in ann):
            continue
        out[loc].append(dict(h, annotated=bool(ann), ann_gene=ann[0] if ann else ""))
    return out


def select(alns, rule):
    """Pick the counterpart alignment the way each original pipeline did.

    fam90  (gene-family check, scripts/gene_families/absence_sample.py): the single reported
           (top-scoring) alignment; intact = cov >= 0.9, no frameshift, no stop; 'detected' =
           cov >= 0.5.
    frac80 (fractionation, scripts/fractionation/summarize_fractionation.py): the alignment with
           max cov x Identity; ignored (weak) if cov < 0.5 or Identity < 0.5; intact = cov >= 0.8,
           no frameshift, no stop.
    Returns (alignment or None, detected, intact)."""
    if not alns:
        return None, False, False
    if rule == "fam90":
        h = max(alns, key=lambda x: (x["AS"], x["cov"]))
        return h, h["cov"] >= 0.5, h["cov"] >= 0.9 and h["fs"] == 0 and h["st"] == 0
    h = max(alns, key=lambda x: x["cov"] * x["ident"])
    if h["cov"] < 0.5 or h["ident"] < 0.5:
        return h, False, False
    return h, True, h["cov"] >= 0.8 and h["fs"] == 0 and h["st"] == 0


EVIDENCE = ("E1_homoeolog_1to1_other_OG", "E2_interval_annotated", "E3_interval_unannotated",
            "E4_elsewhere_detected", "E5_low_identity_only", "E6_none")


def evidence_class(r):
    """Strongest counterpart evidence for one retained copy (mutually exclusive, E1 strongest).

    E1 canonical 1:1 homoeolog exists (annotated, clustered into another orthogroup)
    E2 frac80-detected hit (cov and identity >= 0.5) in the expected interval on an annotated gene
    E3 frac80-detected hit in the expected interval, unannotated (intact or disrupted/partial)
    E4 frac80-detected hit on the other subgenome outside the interval, or on unplaced sequence
    E5 only hits with >= 50% coverage but < 50% identity (fam90 'detected'; paralog-level)
    E6 no hit with >= 50% coverage"""
    if r["homoeolog_partner"]:
        return EVIDENCE[0]
    if r["interval_frac80_detected"]:
        return EVIDENCE[1] if r["interval_frac80_annotated"] else EVIDENCE[2]
    if r["other_sub_frac80_detected"] or r["unplaced_frac80_detected"]:
        return EVIDENCE[3]
    if any(r[f"{loc}_fam90_detected"] for loc in ("interval", "other_sub", "unplaced")):
        return EVIDENCE[4]
    return EVIDENCE[5]


def any_intact(alns, t):
    """Sensitivity: ANY reported alignment intact at coverage t (alignment-path dependence)."""
    return any(x["cov"] >= t and x["fs"] == 0 and x["st"] == 0 for x in alns)


# ---------------------------------------------------------------- main per-accession build
def build(acc, cfg, og_tab, og_members, out_members, te, flags):
    gi = GeneIndex(cfg["beds"])
    gi_all = GeneIndex(cfg["all_genes"]) if cfg.get("all_genes") else gi
    pairs = read_pairs(cfg["pairs"])
    anchors = {sp: (read_anchors(a), read_anchors(b)) for sp, (a, b) in cfg["anchors"].items()}
    expect = {sp: expected_pairs(*cfg["loci"][sp]) for sp in cfg["anchors"]}
    hits = read_hits(cfg["hits"])
    zones = list(DABBI_ZONES) if acc == "dabbi" else []
    if cfg.get("zones_file"):
        with open(cfg["zones_file"]) as fh:
            zones = [(f[0], int(f[1]), int(f[2])) for f in (l.split() for l in fh) if len(f) >= 3]
    copy_rows, og_rows = [], []
    for og, sg in zip(og_tab.og, og_tab.sg):
        set_name = TEF_SETS[acc][0 if sg == "A" else 1]
        copies = [strip_id(x) for x in og_members[og].get(set_name, [])]
        og_genes = set(copies)
        clusters, missing = tandem_clusters(copies, gi)
        loci = []
        for cl in clusters:
            lrows = []
            for g in cl:
                c, r, s, e = gi.gene[g]
                mis = any(c == zc and s < ze and e > zs for zc, zs, ze in zones)
                tf = te.get(g, np.nan)
                syn = []
                for sp, (aa, ab) in anchors.items():
                    for o in (aa if sg == "A" else ab).get(g, ()):
                        if o in out_members[og].get(sp, set()):
                            ep = expect[sp](o)
                            syn.append((sp, o, ep, ep == c[:-1]))
                anc = any(x[3] for x in syn)
                anc_sp = sorted({x[0] for x in syn if x[3]})
                interval = expected_interval(g, gi, pairs)
                q = f"{set_name}|{g}"
                ev = classify_hits(q, sg, og_genes, gi_all, interval, hits)
                partner = pairs.get(g)
                r_ = {"acc": acc, "og": og, "sg": sg, "gene": g, "chr": c, "rank": r, "start": s, "end": e,
                      "locus_size": len(cl), "misplaced": mis, "te_frac": tf,
                      "te": bool(tf >= TE_FRAC) if tf == tf else False,
                      "flagged": bool(flags.get(g, 0)), "syntenic_og_member": bool(syn),
                      "ancestral": anc, "ancestral_outgroups": ",".join(anc_sp),
                      "ancestral_anchors": ",".join(sorted(f"{x[0]}:{x[1]}" for x in syn if x[3])),
                      "offpair_only": bool(syn) and not anc,
                      "interval": f"{interval[0]}:{interval[1]}-{interval[2]}" if interval else "",
                      "homoeolog_partner": partner or ""}
                ann_hit = False
                for loc in ("interval", "other_sub", "unplaced"):
                    alns = ev.get(loc, [])
                    for rule in RULES:
                        h, det, ok = select(alns, rule)
                        r_[f"{loc}_{rule}_cov"] = round(h["cov"], 3) if h else 0.0
                        r_[f"{loc}_{rule}_ident"] = round(h["ident"], 3) if h else 0.0
                        r_[f"{loc}_{rule}_fs_st"] = (h["fs"] + h["st"]) if h else 0
                        r_[f"{loc}_{rule}_detected"] = det
                        r_[f"{loc}_{rule}_intact"] = ok
                        r_[f"{loc}_{rule}_annotated"] = bool(h and h["annotated"])
                        ann_hit |= bool(det and h["annotated"])
                    r_[f"{loc}_anyaln_intact90"] = any_intact(alns, 0.9)
                    r_[f"{loc}_anyaln_intact80"] = any_intact(alns, 0.8)
                r_["annotated_elsewhere"] = bool(partner) or ann_hit
                r_["evidence"] = evidence_class(r_)
                lrows.append(r_)
            if any(x["misplaced"] for x in lrows):
                lc = "misplaced"
            elif sum(x["te"] for x in lrows) * 2 > len(lrows):
                lc = "te"
            elif any(x["ancestral"] for x in lrows):
                lc = "ancestral"
            elif len(lrows) >= 2:
                lc = "tandem"
            else:
                lc = "dispersed"
            for x in lrows:
                x["locus_class"] = lc
            loci.append(lc)
            copy_rows.extend(lrows)
        lc = Counter(loci)
        if not loci:
            ogc = "unresolved"
        elif lc["misplaced"]:
            ogc = "misplaced"
        elif lc["ancestral"]:
            ogc = "ancestral"
        elif lc["te"] and not lc["tandem"]:
            ogc = "te"
        elif lc["tandem"]:
            ogc = "tandem"
        else:
            ogc = "dispersed"
        mine = [x for x in copy_rows if x["og"] == og]
        chrs = Counter(x["chr"][:-1] for x in mine if x["locus_class"] == "ancestral") or \
            Counter(x["chr"][:-1] for x in mine)
        row = {"acc": acc, "og": og, "sg": sg, "n_copies": len(copies), "n_missing_bed": len(missing),
               "n_loci": len(loci), "n_ancestral_loci": lc["ancestral"], "og_class": ogc,
               "pair": chrs.most_common(1)[0][0] if chrs else "",
               "single_copy": len(copies) == 1, "flagged": any(x["flagged"] for x in mine),
               "interval_defined": any(x["interval"] for x in mine),
               "annotated_elsewhere": any(x["annotated_elsewhere"] for x in mine),
               "homoeolog_partner": any(x["homoeolog_partner"] for x in mine),
               "evidence": min((x["evidence"] for x in mine), default=EVIDENCE[5])}
        for rule in RULES + ("anyaln80", "anyaln90"):
            def ok(x, loc):
                if rule.startswith("anyaln"):
                    return x[f"{loc}_anyaln_intact{rule[-2:]}"]
                return x[f"{loc}_{rule}_intact"]
            st = "none"
            if any(ok(x, "interval") for x in mine):
                st = "intact_in_interval"
            elif any(ok(x, "other_sub") for x in mine):
                st = "intact_other_sub_elsewhere"
            elif any(ok(x, "unplaced") for x in mine):
                st = "intact_unplaced_only"
            elif any(x[f"{loc}_{'frac80' if rule.endswith('80') else 'fam90'}_detected"]
                     for x in mine for loc in ("interval", "other_sub", "unplaced")):
                st = "disrupted_or_partial"
            row[f"counterpart_{rule}"] = st
        og_rows.append(row)
    return pd.DataFrame(copy_rows), pd.DataFrame(og_rows)


# ---------------------------------------------------------------- statistics
def share_test(df, n_boot=10000, seed=1):
    """Exact binomial A vs B (H0 0.5) and chromosome-pair block bootstrap CI of the A share."""
    a, b = int((df.sg == "A").sum()), int((df.sg == "B").sum())
    out = {"A": a, "B": b, "A_share": round(a / (a + b), 3) if a + b else np.nan,
           "p_binom": binomtest(a, a + b, 0.5).pvalue if a + b else np.nan}
    if a + b == 0:
        return dict(out, boot_lo=np.nan, boot_hi=np.nan)
    pa = df[df.sg == "A"].pair.value_counts()
    pb = df[df.sg == "B"].pair.value_counts()
    pr = sorted(set(pa.index) | set(pb.index))
    va = np.array([pa.get(p, 0) for p in pr])
    vb = np.array([pb.get(p, 0) for p in pr])
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(pr), size=(n_boot, len(pr)))
    sa, sb = va[idx].sum(1), vb[idx].sum(1)
    ok = (sa + sb) > 0
    sh = sa[ok] / (sa[ok] + sb[ok])
    lo, hi = np.percentile(sh, [2.5, 97.5])
    return dict(out, boot_lo=round(float(lo), 3), boot_hi=round(float(hi), 3), n_pairs=len(pr))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--config", required=True, help="JSON with input paths (see run_local.sh)")
    ap.add_argument("--outdir", required=True)
    a = ap.parse_args()
    cfg = json.load(open(a.config))
    os.makedirs(a.outdir, exist_ok=True)
    per = pd.read_csv(cfg["per_og"], sep="\t")
    per = per[~per["any"]]  # the 663 corrected A-/B-specific OGs (201+124 outgroup, 175+163 tef-only)
    ogt = pd.read_csv(cfg["orthogroups"], sep="\t", index_col=0).loc[per.og]
    og_members, out_members = {}, {}
    for og, r in ogt.iterrows():
        og_members[og] = {s: [x for x in str(r[s]).split(", ") if x and x != "nan"]
                          for s in ("EtefOwnA", "EtefOwnB", "EtefDabbiA", "EtefDabbiB")}
        out_members[og] = {s: {x for x in str(r[s]).split(", ") if x and x != "nan"}
                           for s in ("oth", "sbi", "osa", "ecu", "zjn", "sit")}
    te = {}
    for p in cfg["te"]:
        t = pd.read_csv(p, sep="\t")
        te.update(dict(zip(t.gene, t.te_frac)))
    fl = pd.read_csv(cfg["flags"], sep="\t")
    flags = dict(zip(fl.gene, (fl.struct_flag_gene + fl.frame_flag_gene) > 0))
    copies, ogs = [], []
    for acc in ("own", "dabbi"):
        c, o = build(acc, cfg[acc], per, og_members, out_members, te, flags)
        copies.append(c)
        ogs.append(o)
    copies = pd.concat(copies)
    ogs = pd.concat(ogs).merge(per[["og", "outgroup"]], on="og")
    copies.to_csv(os.path.join(a.outdir, "copy_classes.tsv.gz"), sep="\t", index=False)
    ogs.to_csv(os.path.join(a.outdir, "og_classes.tsv"), sep="\t", index=False)
    print(ogs.groupby(["acc", "outgroup", "og_class", "sg"]).size().unstack().fillna(0).astype(int))


if __name__ == "__main__":
    main()
