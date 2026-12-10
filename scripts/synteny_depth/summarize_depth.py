#!/usr/bin/env python3
"""Summarise jcvi `synteny depth --depthfile` outputs into histograms and a draft Fig. 2 panel.

Input: analysis/synteny_depth/raw/<label>/{<label>.<set>.depth.txt.gz, <sp>.bed}
Output: depth_histograms.tsv (every genome/subset x depth), depth_summary.tsv (modal depth per side),
        fig2_synteny_depth.png/pdf.
Denominator = every gene in the genome's BED (depth 0 = outside every block), as in opuntia S1.8.
"""
import argparse
import gzip
import sys
from collections import Counter
from pathlib import Path

PAIRS = [("tef", "oth"), ("tef", "zjn"), ("tef", "sbi"), ("tef", "osa"), ("tef", "ecurv")]
SELFS = ["tef", "dabbi", "oth", "sbi", "osa", "ecurv"]
NAMES = {"tef": "E. tef hap1", "dabbi": "E. tef Dabbi", "oth": "O. thomaeum", "zjn": "Z. japonica",
         "sbi": "S. bicolor", "osa": "O. sativa", "ecurv": "E. curvula"}


def read_bed(path):
    """Return {gene: seqid} in file order."""
    out = {}
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                raise ValueError(f"short BED row in {path}: {line!r}")
            out[f[3]] = f[0]
    return out


def read_depth(path):
    opener = gzip.open if str(path).endswith(".gz") else open
    d = {}
    with opener(path, "rt") as fh:
        for line in fh:
            g, v = line.rstrip("\n").split("\t")
            d[g] = int(v)
    return d


def subset_of(sp, seqid):
    """Genome subset used for stratified rows; None = no extra subset."""
    if sp == "tef":
        return "subgenome_" + seqid[-1]  # Teff1H1A / Teff1H1B
    if sp == "dabbi":
        return "subgenome_" + seqid[-1]  # 10A / 10B
    if sp == "ecurv":
        return "chromosomes" if not seqid.startswith("Contig") else "contigs"
    return None


def histogram(depths):
    """Counter of depth over genes; caps nothing."""
    return Counter(depths)


def modal_covered(hist):
    """Most frequent depth among depth >= 1 (ties -> smaller depth). None if nothing covered."""
    cov = {k: v for k, v in hist.items() if k >= 1}
    if not cov:
        return None
    return min(cov, key=lambda k: (-cov[k], k))


def side_rows(label, aset, sp, bed, depth):
    missing = [g for g in bed if g not in depth]
    if missing:
        raise ValueError(f"{label}/{sp}: {len(missing)} BED genes absent from depth file (e.g. {missing[0]})")
    groups = {"all": list(bed)}
    for g, s in bed.items():
        sub = subset_of(sp, s)
        if sub:
            groups.setdefault(sub, []).append(g)
    rows = []
    for sub, genes in groups.items():
        h = histogram(depth[g] for g in genes)
        n = len(genes)
        for k in sorted(h):
            rows.append((label, aset, sp, sub, k, h[k], h[k] / n))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="analysis/synteny_depth/raw")
    ap.add_argument("--out", default="analysis/synteny_depth")
    a = ap.parse_args(argv)
    raw, out = Path(a.raw), Path(a.out)
    hist_rows = []
    jobs = [(f"{x}_{y}", x, y) for x, y in PAIRS] + [(f"{s}_self", s, s) for s in SELFS]
    for label, x, y in jobs:
        for aset in ("lifted", "screened"):
            p = raw / label / f"{label}.{aset}.depth.txt.gz"
            if not p.exists():
                print(f"WARN missing {p}", file=sys.stderr)
                continue
            depth = read_depth(p)
            for sp in sorted({x, y}):
                bed = read_bed(raw / label / f"{sp}.bed.gz")
                hist_rows += side_rows(label, aset, sp, bed, depth)
    with open(out / "depth_histograms.tsv", "w") as fw:
        fw.write("comparison\tanchor_set\tgenome\tsubset\tdepth\tn_genes\tfraction\n")
        for r in hist_rows:
            fw.write("\t".join(map(str, r[:6])) + f"\t{r[6]:.4f}\n")
    # summary: per comparison/set/genome/subset
    agg = {}
    for lab, s, sp, sub, k, n, fr in hist_rows:
        agg.setdefault((lab, s, sp, sub), Counter())[k] = n
    with open(out / "depth_summary.tsv", "w") as fw:
        fw.write("comparison\tanchor_set\tgenome\tsubset\tn_genes\tfrac_d0\tfrac_d1\tfrac_d2\tfrac_d3\tfrac_d4plus\tmodal_depth_covered\n")
        for key, h in agg.items():
            n = sum(h.values())
            f = [h.get(i, 0) / n for i in range(4)] + [sum(v for k, v in h.items() if k >= 4) / n]
            fw.write("\t".join(map(str, key)) + f"\t{n}\t" + "\t".join(f"{v:.4f}" for v in f) + f"\t{modal_covered(h)}\n")
    plot(agg, out)


def plot(agg, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({"font.size": 8, "font.family": "DejaVu Sans"})
    cols = ["#d9d9d9", "#9ecae1", "#3182bd", "#08519c", "#08306b"]
    labs = ["0", "1", "2", "3", "≥4"]
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw={"width_ratios": [2, 1.25]})

    def fr(h):
        n = sum(h.values())
        return [h.get(i, 0) / n for i in range(4)] + [sum(v for k, v in h.items() if k >= 4) / n]

    bars = []
    for x, y in PAIRS:
        k = f"{x}_{y}"
        if (k, "lifted", y, "all") in agg:
            bars.append((f"{NAMES[y]} genes", fr(agg[(k, "lifted", y, "all")])))
            bars.append((f"tef genes vs {NAMES[y]}", fr(agg[(k, "lifted", x, "all")])))
    _stack(axes[0], bars, cols, labs, "A  tef hap1 (A+B) vs outgroup, both sides")
    sb = [(NAMES[s], fr(agg[(f"{s}_self", "lifted", s, "all")])) for s in SELFS if (f"{s}_self", "lifted", s, "all") in agg]
    _stack(axes[1], sb, cols, labs, "B  self (depth = other syntenic copies)")
    axes[1].legend(title="syntenic depth", frameon=False, bbox_to_anchor=(1.0, 1.0), loc="upper left", fontsize=7)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out / f"fig2_synteny_depth.{ext}", dpi=300)


def _stack(ax, bars, cols, labs, title):
    import numpy as np
    y = np.arange(len(bars))[::-1]
    left = np.zeros(len(bars))
    for i in range(5):
        v = np.array([b[1][i] for b in bars])
        ax.barh(y, v, left=left, color=cols[i], edgecolor="white", linewidth=0.4, label=labs[i])
        left += v
    ax.set_yticks(y)
    ax.set_yticklabels([b[0] for b in bars], fontsize=6.5)
    ax.set_xlim(0, 1)
    ax.set_xlabel("fraction of genes")
    ax.set_title(title, loc="left", fontsize=8)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


if __name__ == "__main__":
    main()
