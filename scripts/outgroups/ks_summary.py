#!/usr/bin/env python3
"""Summarise jcvi Ks results for the Fig. 2 panel and the independent A/B symmetry check.

Inputs (collected copies under analysis/outgroups/collected/<mode>/):
  <label>.ks              jcvi ks calc CSV (1.5.8: name,yn_ks,yn_ka,ng_ks,ng_ka; older: name,dS-yn,...); name = "geneA;geneB"
  <sp>_A_B.triplets.tsv   outgroup gene, A gene, B gene (A/B are a canonical homoeolog pair)
  <sp>.bed                outgroup gene BED (seqid in column 1)
Outputs: ks_summary.tsv, ks_pairs_long.tsv, ab_symmetry.tsv, ks_kde.png/pdf.
Rules: strict 1:1 anchors only (already applied upstream), Ks ceiling 2.0 applied here and reported,
yn00 dS used, failed values (<=0 or >=99) dropped. No label identity is inferred from an outgroup.
"""
import argparse
import csv
import json
import math
import random
from collections import defaultdict
from pathlib import Path

KS_CEILING = 2.0


def read_ks(path):
    """Return {(geneA, geneB): dS_yn} for valid values."""
    out = {}
    with open(path) as fh:
        rd = csv.DictReader(fh)
        col = next((c for c in ("yn_ks", "dS-yn") if rd.fieldnames and c in rd.fieldnames), None)
        if col is None or "name" not in (rd.fieldnames or []):
            raise ValueError(f"{path}: unexpected columns {rd.fieldnames}")
        for r in rd:
            try:
                ks = float(r[col])
            except (TypeError, ValueError):
                continue
            if not math.isfinite(ks) or ks <= 0 or ks >= 99:
                continue
            a, b = r["name"].split(";")[:2]
            out[(a, b)] = ks
    return out


def summarise(values, label):
    v = sorted(values)
    kept = [x for x in v if x <= KS_CEILING]
    rec = dict(label=label, n_valid=len(v), n_le_ceiling=len(kept), n_removed_by_ceiling=len(v) - len(kept))
    if kept:
        rec["median"] = round(kept[len(kept) // 2], 4)
        rec["q1"] = round(kept[len(kept) // 4], 4)
        rec["q3"] = round(kept[(3 * len(kept)) // 4], 4)
        rec["kde_mode"] = round(kde_mode(kept), 4)
    return rec


def kde_mode(x, bw=0.02, grid=400):
    lo, hi = 0.0, min(KS_CEILING, max(x))
    best, bestd = None, -1
    xs = x
    for i in range(grid + 1):
        g = lo + (hi - lo) * i / grid
        d = sum(math.exp(-0.5 * ((g - t) / bw) ** 2) for t in xs)
        if d > bestd:
            best, bestd = g, d
    return best


def bootstrap_ci(diffs, n_boot=2000, seed=1):
    rng = random.Random(seed)
    if not diffs:
        return (float("nan"), float("nan"))
    stats = []
    n = len(diffs)
    for _ in range(n_boot):
        s = [diffs[rng.randrange(n)] for _ in range(n)]
        s.sort()
        stats.append(s[n // 2])
    stats.sort()
    return (stats[int(0.025 * n_boot)], stats[int(0.975 * n_boot)])


def ab_symmetry(sp, ks_a, ks_b, triplets_path, bed_path):
    """Per-triplet dKs = Ks(sp-B) - Ks(sp-A); chromosome pairing table."""
    seq_of = {}
    with open(bed_path) as fh:
        for line in fh:
            c = line.rstrip("\n").split("\t")
            seq_of[c[3]] = c[0]
    per_chr = defaultdict(list)
    pairing = defaultdict(int)
    n_trip = n_both = 0
    with open(triplets_path) as fh:
        for line in fh:
            o, a, b = line.rstrip("\n").split("\t")[:3]
            n_trip += 1
            pairing[(seq_of.get(o, "?"), a.split("_")[0], b.split("_")[0])] += 1
            ka = ks_a.get((o, a)) or ks_a.get((a, o))
            kb = ks_b.get((o, b)) or ks_b.get((b, o))
            if ka is None or kb is None or ka > KS_CEILING or kb > KS_CEILING:
                continue
            n_both += 1
            per_chr[a.split("_")[0]].append(kb - ka)
    rows = []
    all_d = [d for v in per_chr.values() for d in v]
    for chrom in ["ALL"] + sorted(per_chr):
        d = sorted(all_d if chrom == "ALL" else per_chr[chrom])
        if not d:
            continue
        lo, hi = bootstrap_ci(d)
        rows.append(dict(outgroup=sp, A_chromosome=chrom, n=len(d), median_dKs_B_minus_A=round(d[len(d) // 2], 4),
                         ci95_low=round(lo, 4), ci95_high=round(hi, 4), frac_positive=round(sum(x > 0 for x in d) / len(d), 3)))
    # chromosome pairing: fraction of triplets whose A and B chromosomes are the homoeologous pair (same number, A vs B)
    consistent = sum(n for (o, a, b), n in pairing.items() if a[:-1] == b[:-1] and a.endswith("A") and b.endswith("B"))
    return rows, dict(outgroup=sp, triplets=n_trip, triplets_with_both_Ks=n_both,
                      triplets_on_homoeologous_chromosome_pair=consistent,
                      frac_consistent=round(consistent / n_trip, 4) if n_trip else None), pairing


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--collected", default="analysis/outgroups/collected")
    ap.add_argument("--out", default="analysis/outgroups")
    ap.add_argument("--no-plot", action="store_true")
    ap.add_argument("--exclude", action="append", default=[],
                    help="outgroup:seqid to drop from that outgroup's Ks and symmetry (e.g. oth:Chromosome_8, "
                         "PLAZA Oropetium Chromosome_8 CDS are not frame-consistent; quarantine Q17.5)")
    a = ap.parse_args()
    excl = {}
    for e in a.exclude:
        sp, seq = e.split(":", 1)
        excl.setdefault(sp, set()).add(seq)
    root, out = Path(a.collected), Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    series = {}  # label -> list of Ks
    ks_by_label = {}
    for mode_dir in sorted(root.iterdir()):
        if not mode_dir.is_dir():
            continue
        sp = mode_dir.name
        drop_genes = set()
        if sp in excl and (mode_dir / f"{sp}.bed").exists():
            with open(mode_dir / f"{sp}.bed") as fh:
                for line in fh:
                    c = line.split("\t")
                    if c[0] in excl[sp]:
                        drop_genes.add(c[3])
        for ks in sorted(mode_dir.glob("*.ks")):
            label = ks.stem
            d = read_ks(ks)
            if drop_genes:
                before = len(d)
                d = {k: v for k, v in d.items() if k[0] not in drop_genes and k[1] not in drop_genes}
                print(f"{label}: excluded {before - len(d)} pairs on {sorted(excl[sp])}")
            ks_by_label[label] = d
            series[label] = list(d.values())
    summary = [summarise(v, k) for k, v in series.items()]
    with open(out / "ks_summary.tsv", "w") as fh:
        fields = ["label", "n_valid", "n_le_ceiling", "n_removed_by_ceiling", "median", "q1", "q3", "kde_mode"]
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in summary:
            w.writerow({k: r.get(k, "") for k in fields})
    with open(out / "ks_pairs_long.tsv", "w") as fh:
        fh.write("label\tgene1\tgene2\tdS_yn\n")
        for label, d in ks_by_label.items():
            for (g1, g2), v in d.items():
                fh.write(f"{label}\t{g1}\t{g2}\t{v:.4f}\n")
    # symmetry for outgroups with triplets
    sym_rows, sym_sum, pairings = [], [], {}
    for mode_dir in sorted(root.iterdir()):
        sp = mode_dir.name
        trip = mode_dir / f"{sp}_A_B.triplets.tsv"
        bed = mode_dir / f"{sp}.bed"
        if trip.exists() and bed.exists() and f"{sp}_A" in ks_by_label and f"{sp}_B" in ks_by_label:
            rows, s, pairing = ab_symmetry(sp, ks_by_label[f"{sp}_A"], ks_by_label[f"{sp}_B"], trip, bed)
            sym_rows += rows
            sym_sum.append(s)
            pairings[sp] = {f"{o}|{a}|{b}": n for (o, a, b), n in sorted(pairing.items(), key=lambda x: -x[1])}
    if sym_rows:
        with open(out / "ab_symmetry.tsv", "w") as fh:
            w = csv.DictWriter(fh, fieldnames=list(sym_rows[0]), delimiter="\t")
            w.writeheader()
            w.writerows(sym_rows)
        (out / "ab_symmetry_summary.json").write_text(json.dumps(dict(summary=sym_sum, chromosome_pairing=pairings), indent=2) + "\n")
    print(json.dumps(summary, indent=1))
    print(json.dumps(sym_sum, indent=1))
    if not a.no_plot and series:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np
        from scipy.stats import gaussian_kde
        fig, ax = plt.subplots(figsize=(6.5, 4))
        xs = np.linspace(0, KS_CEILING, 400)
        for label, v in series.items():
            kept = np.array([x for x in v if x <= KS_CEILING])
            if len(kept) < 50:
                continue
            k = gaussian_kde(kept, bw_method=0.02 / max(kept.std(), 1e-6))
            ax.plot(xs, k(xs), label=f"{label} (n={len(kept):,})")
        ax.set_xlabel("Ks (yn00, strict 1:1 syntenic anchors, Ks ≤ 2)")
        ax.set_ylabel("density (KDE, bw 0.02)")
        ax.legend(fontsize=7, frameon=False)
        ax.spines[["top", "right"]].set_visible(False)
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(out / f"ks_kde.{ext}", dpi=200)
        print("wrote", out / "ks_kde.png")


if __name__ == "__main__":
    main()
