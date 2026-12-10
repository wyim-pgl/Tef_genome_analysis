#!/usr/bin/env python3
"""Do the 24 E. curvula condition/time labels agree with expression structure?

Marker sets are defined WITHOUT the curvula labels: curvula genes whose two tef homoeologs
(syntenic triplets, analysis/ecurv/triplets.tsv) are both drought-up (or both drought-down)
at padj < 0.05 and |LFC| >= 1 at T3 in all three tef genotypes (canonical tef DE,
analysis/rna_v2/de_simple_v2). Per library score = mean z(log2 CPM+1) of the up set minus the
down set. Also: correlation-based nearest group (genotype-free here: one species) and PCA.

Usage: expression_labels.py COUNTS TRIPLETS DE_DIR OUTDIR
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

LINES = ["D", "P37", "P55"]


def parse(name: str) -> dict:
    cond = "control" if name.startswith("EC_") else "drought"
    t = int(name.split("_")[1])
    return dict(lib=name, condition=cond, time=t, group=f"T{t}{'C' if cond == 'control' else 'D'}")


def tef_sets(triplets: pd.DataFrame, de_dir: Path, tp: str) -> tuple[list, list]:
    up = np.ones(len(triplets), bool)
    dn = np.ones(len(triplets), bool)
    for ln in LINES:
        de = pd.read_csv(de_dir / f"DE_simple_{ln}.csv", index_col=0)
        for col in ("teffA", "teffB"):
            l = de[f"lfc_{tp}"].reindex(triplets[col]).to_numpy()
            p = de[f"padj_{tp}"].reindex(triplets[col]).to_numpy()
            sig = np.nan_to_num(p, nan=1.0) < 0.05
            up &= sig & (np.nan_to_num(l) >= 1)
            dn &= sig & (np.nan_to_num(l) <= -1)
    return list(triplets.ecurv[up]), list(triplets.ecurv[dn])


def main(counts: str, trip: str, de_dir: str, outdir: str) -> None:
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    cts = pd.read_csv(counts, sep="\t", index_col=0)
    meta = pd.DataFrame([parse(c) for c in cts.columns]).set_index("lib")
    lc = np.log2(cts / cts.sum() * 1e6 + 1)
    expr = lc[(cts >= 10).sum(axis=1) >= 6]
    z = expr.sub(expr.mean(axis=1), axis=0).div(expr.std(axis=1).replace(0, np.nan), axis=0)
    trips = pd.read_csv(trip, sep="\t")
    rep = []
    rows = meta.copy()
    for tp in ("T3", "T2"):
        up, dn = tef_sets(trips, Path(de_dir), tp)
        up = [g for g in up if g in z.index]
        dn = [g for g in dn if g in z.index]
        rows[f"score_{tp}set"] = z.loc[up].mean() - z.loc[dn].mean()
        rep.append(f"tef-defined {tp} marker set (all 3 genotypes, both homoeologs): up {len(up)}, down {len(dn)} curvula genes")
    # nearest group by Pearson r on top-2000 variable genes, leave-self-out group means
    top = expr.loc[expr.var(axis=1).sort_values(ascending=False).index[:2000]]
    r = np.corrcoef(top.T.to_numpy())
    groups = sorted(meta.group.unique())
    near = []
    for i, lib in enumerate(top.columns):
        best = None
        for g in groups:
            idx = [j for j, l2 in enumerate(top.columns) if meta.loc[l2, "group"] == g and j != i]
            m = r[i, idx].mean()
            if best is None or m > best[1]:
                best = (g, m)
        near.append(best)
    rows["nearest_group"] = [b[0] for b in near]
    rows["nearest_group_r"] = [round(b[1], 4) for b in near]
    # PCA
    x = top.sub(top.mean(axis=1), axis=0).T.to_numpy()
    u, s, vt = np.linalg.svd(x, full_matrices=False)
    ve = s ** 2 / (s ** 2).sum()
    rows["PC1"], rows["PC2"] = u[:, 0] * s[0], u[:, 1] * s[1]
    rows.round(4).to_csv(out / "expression_labels.tsv", sep="\t")
    rep.append(f"PCA top-2000 variable genes: PC1 {ve[0]*100:.1f}%, PC2 {ve[1]*100:.1f}%")
    rep.append("\nT3-set score by group (mean [min, max]):")
    for g in groups:
        v = rows.loc[rows.group == g, "score_T3set"]
        rep.append(f"  {g}: {v.mean():+.2f} [{v.min():+.2f}, {v.max():+.2f}]  libs " +
                   ", ".join(f"{k}:{x:+.2f}" for k, x in v.items()))
    for t in range(4):
        d = rows.loc[(rows.time == t) & (rows.condition == "drought"), "score_T3set"]
        c = rows.loc[(rows.time == t) & (rows.condition == "control"), "score_T3set"]
        rep.append(f"  T{t}: min drought - max control = {d.min() - c.max():+.2f}; "
                   f"mean drought - mean control = {d.mean() - c.mean():+.2f}")
    ok = (rows.nearest_group == rows.group).sum()
    rep.append(f"\nnearest group = own label: {ok}/24")
    rep.append("mismatches: " + "; ".join(f"{k}->{v}" for k, v in
               rows.loc[rows.nearest_group != rows.group, "nearest_group"].items()))
    (out / "expression_labels_report.txt").write_text("\n".join(rep) + "\n")
    print("\n".join(rep))
    # figure
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    col = {"control": "#4477aa", "drought": "#cc6677"}
    for cond in ("control", "drought"):
        sub = rows[rows.condition == cond]
        ax[0].scatter(sub.time + (0.1 if cond == "drought" else -0.1), sub.score_T3set, c=col[cond],
                      label=cond, s=30)
    ax[0].set_xticks(range(4)); ax[0].set_xticklabels([f"T{t}" for t in range(4)])
    ax[0].set_ylabel("tef-defined T3 drought score (z, up - down)"); ax[0].legend(frameon=False)
    ax[0].set_title("Drought marker score per library")
    mk = {0: "o", 1: "s", 2: "^", 3: "D"}
    for (cond, t), sub in rows.groupby(["condition", "time"]):
        ax[1].scatter(sub.PC1, sub.PC2, c=col[cond], marker=mk[t], s=36, label=f"T{t} {cond}")
    ax[1].set_xlabel(f"PC1 ({ve[0]*100:.0f}%)"); ax[1].set_ylabel(f"PC2 ({ve[1]*100:.0f}%)")
    ax[1].legend(fontsize=7, frameon=False, ncol=2); ax[1].set_title("PCA, 2,000 most variable genes")
    for a in ax:
        a.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out / "fig_expression_labels.png", dpi=150)


if __name__ == "__main__":
    main(*sys.argv[1:5])
