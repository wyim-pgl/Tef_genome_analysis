#!/usr/bin/env python3
"""Fig. 3 (v5.2, 2026-11-23): genome comparison and subgenome origin.

Message: PI-494237 is collinear with the Dabbi reference; A and B each match E. curvula 1:1, split at Ks ~0.075, with no
biased gene loss.
  a  jcvi.graphics.karyotype: Dabbi reference / PI-494237 hap1 (A and B chromosomes coloured) / E. curvula 1-7;
     links coloured by hap1 subgenome; read-supported candidate inversions vs Dabbi drawn in ink on top
     (inputs built by scripts/make_jcvi_inputs.py)
  b  Ks KDE (yn00, strict 1:1 anchors), seaborn lineplot
  c  subgenome-bias summary, three small multiples sharing the outgroup axis: genome-wide dKs(B - A),
     outgroup genes at syntenic depth 2 in teff, A-only fraction of candidate syntenic absences (seaborn)
  d  retention of the A and B copy along Oropetium chromosomes: Oropetium loci classified by
     classify_retention.py (both / A-only / B-only / neither), sliding window of 100 loci, seaborn lineplot
The Dabbi dotplot and per-chromosome dKs moved to figures/v5/supp/figS2_dabbi_dks/.
Statistics not drawn go to ../outputs/caption_numbers.tsv and CAPTION_v5.md.

Run:  /home/wyim/miniconda3/envs/jcvi/bin/python scripts/make_jcvi_inputs.py
      /home/wyim/miniconda3/envs/jcvi/bin/python scripts/fig3_synteny_v5.py
"""
import importlib.util
import logging
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde

HERE = Path(__file__).resolve().parents[1]
INP, OUT = HERE / "inputs", HERE / "outputs"
sys.path.insert(0, str(HERE.parent))

from jcvi.graphics.karyotype import Karyotype  # noqa: E402  (import before set_theme: jcvi touches rcParams)

import matplotlib  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import PathPatch, Polygon, Patch  # noqa: E402
import seaborn as sns  # noqa: E402
import style_v5 as S  # noqa: E402

S.set_theme()
logging.getLogger("fontTools").setLevel(logging.WARNING)
plt.rcParams.update({"text.usetex": False, "mathtext.fontset": "custom", "mathtext.rm": "Arial",
                     "mathtext.it": "Arial:italic", "mathtext.bf": "Arial:bold"})

SPK = {"AB": "teff", "ecurv": "ecurv", "ecu": "ecurv", "oth": "oth", "sbi": "sbi", "osa": "osa", "zjn": "zjn"}
NAME = {"AB": "teff A–B", "ecurv": "E. curvula", "ecu": "E. curvula", "oth": "O. thomaeum", "sbi": "S. bicolor",
        "osa": "O. sativa", "zjn": "Z. japonica"}
COL = {k: S.SPECIES[v] for k, v in SPK.items()}
DASH = (0, (3, 1.5))
CAP = []


def cap(panel, key, value):
    CAP.append({"panel": panel, "key": key, "value": value})


def it(s):
    return r"$\it{" + s.replace(" ", r"\,") + "}$"


def tsv(name, **kw):
    return pd.read_csv(INP / name, sep="\t", **kw)


# ------------------------------------------------------------------------------------------------- a
def panel_a(fig, rect):
    root = fig.add_axes(rect)
    root.set_xlim(0, 1)
    root.set_ylim(0, 1)
    root.set_axis_off()
    cwd = os.getcwd()
    os.chdir(INP)                                            # jcvi_layout uses paths relative to inputs/
    try:
        K = Karyotype(fig, root, "jcvi_seqids", "jcvi_layout", generank=False, height=0.05, gap=0.008,
                      lw=0, plot_label=False, plot_circles=False, shadestyle="curve", chrstyle="rect")
    finally:
        os.chdir(cwd)
    hap1 = next(t for t in K.tracks if t.label == "H")
    hap2 = next(t for t in K.tracks if t.label == "K")
    b_ranges1 = [(hap1.offsets[s], hap1.offsets[s] + hap1.ratio * hap1.sizes[s]) for s in hap1.seqids
                 if s[1] == "B"]
    b_ranges2 = [(hap2.offsets[s], hap2.offsets[s] + hap2.ratio * hap2.sizes[s]) for s in hap2.seqids
                 if s[1] == "B"]
    for p in list(root.patches):
        if isinstance(p, PathPatch) and p.get_zorder() == 2:      # synteny shades
            if matplotlib.colors.to_hex(p.get_facecolor()).lower() == S.INK.lower():
                p.set_alpha(1)                                    # read-supported candidate inversion
                p.set_linewidth(1.0)
                p.set_zorder(4)
            else:
                p.set_alpha(0.32)
                p.set_linewidth(0)
        elif isinstance(p, Polygon) and p.get_fill():             # chromosome bodies
            xy = p.get_xy()
            xm, ym = xy[:, 0].mean(), xy[:, 1].mean()
            if abs(ym - hap1.y) < 0.04 and any(a <= xm <= b for a, b in b_ranges1):
                p.set_facecolor(S.SUB_B)
            elif abs(ym - hap2.y) < 0.04 and any(a <= xm <= b for a, b in b_ranges2):
                p.set_facecolor(S.SUB_B2)
    # read-supported candidate inversions (9 of 46 direction-reproducible): small ink triangles on the hap1 track
    inv = tsv("inv_read_supported.tsv")
    ix = [hap1.offsets[f"H{c[-1]}{int(c[:-1]):02d}"] + hap1.ratio * (s0 + e0) / 2
          for c, s0, e0 in zip(inv.hap1_chr, inv.hap1_start0, inv.hap1_end0)]
    root.scatter(ix, [hap1.y + 0.042] * len(ix), marker="v", s=15, color=S.INK, lw=0, zorder=6)
    root.legend([Line2D([], [], marker="v", ls="none", color=S.INK, ms=4)], ["read-supported candidate inversion"],
                loc="lower left", bbox_to_anchor=(0.0, 0.0), handletextpad=0.2, borderaxespad=0)
    inv.assign(x_root=ix).to_csv(OUT / "source_data_a_inversions.tsv", sep="\t", index=False)
    names = {"D": "Dabbi\nreference", "H": "PI-494237\nhap1", "K": "PI-494237\nhap2", "E": it("E. curvula")}
    rows = []
    for tr in K.tracks:
        for sid in tr.seqids:
            x0, w = tr.offsets[sid], tr.ratio * tr.sizes[sid]
            num = str(int(re.search(r"(\d+)", sid).group(1)))
            if tr.label not in ("H", "K"):   # hap1 & hap2 share the Dabbi chromosome order; numbers on Dabbi only
                dy = -0.05 if tr.label == "E" else 0.05
                root.text(x0 + w / 2, tr.y + dy, num, ha="center", va="top" if dy < 0 else "bottom")
            rows.append({"track": tr.label, "seqid": sid, "x0": x0, "width": w, "size_bp": tr.sizes[sid]})
        root.text(tr.xstart - 0.012, tr.y, names[tr.label], ha="right", va="center", linespacing=1.0)
    for g, col in (("A", S.SUB_A), ("B", S.SUB_B)):              # subgenome group labels on the hap1 track
        sids = [s for s in hap1.seqids if s[1] == g]
        x0 = hap1.offsets[sids[0]]
        x1 = hap1.offsets[sids[-1]] + hap1.ratio * hap1.sizes[sids[-1]]
        root.text((x0 + x1) / 2, 1.0, f"Subgenome {g}", ha="center", va="top", color=col, fontweight="bold")
    pd.DataFrame(rows).to_csv(OUT / "source_data_a_tracks.tsv", sep="\t", index=False)
    blk = []
    for i, j, blocks, _ in K.layout.edges:
        for a, b, c, d, score, ori, hl in blocks:
            blk.append({"edge": f"{K.tracks[i].label}-{K.tracks[j].label}", "query_start": a, "query_end": b,
                        "hap1_start": c, "hap1_end": d, "n_pairs": score, "orientation": ori,
                        "subgenome": "A" if hl in (S.SUB_A, S.SUB_A2) else "B"})
    pd.DataFrame(blk).to_csv(OUT / "source_data_a_blocks.tsv", sep="\t", index=False)
    for k, v in tsv("jcvi_build_summary.tsv").values:
        cap("a", k, v)
    cap("a", "AB_pairs", sum(1 for _ in open(INP / "AB_homoeolog_pairs.tsv")))
    cap("a", "curvula_A_1to1", sum(1 for _ in open(INP / "E_A.1to1.tsv")))
    cap("a", "curvula_B_1to1", sum(1 for _ in open(INP / "E_B.1to1.tsv")))
    return root


# ------------------------------------------------------------------------------------------------- d (retention)
WIN = 100   # Oropetium loci per sliding window


def panel_retention(ax1, ax2):
    """Retention of A and B copies in hap1 and hap2 along Oropetium chromosomes."""
    hap_files = [("hap1", "loci_oth_v2.tsv.gz"), ("hap2", "loci_oth_hap2_v2_2.tsv.gz")]
    raw = {h: tsv(fn) for h, fn in hap_files}
    # Align x-coordinates across hap1 and hap2 using O. thomaeum og_idx per chromosome
    all_chr = pd.concat([d.loc[d.og_chr.str.startswith("Chromosome_"), ["og_chr", "og_idx"]]
                         for d in raw.values()], ignore_index=True)
    all_chr["n"] = all_chr.og_chr.str.replace("Chromosome_", "").astype(int)
    chr_span = all_chr.groupby("n")["og_idx"].max().sort_index() + 1
    offsets, off, mids, seps = {}, 0, [], []
    for n, span in chr_span.items():
        offsets[n] = off
        mids.append((off + span / 2, str(n)))
        off += int(span)
        seps.append(off)

    proc, sd_parts = {}, []
    ymin = 1.0
    for hap, df0 in raw.items():
        lo = df0[df0.og_chr.str.startswith("Chromosome_") & df0["class"].isin(["both", "A_only", "B_only", "neither"])]
        lo = lo.assign(n=lo.og_chr.str.replace("Chromosome_", "").astype(int)).sort_values(["n", "og_idx"])
        lo["A"] = lo["class"].isin(["both", "A_only"]).astype(float)
        lo["B"] = lo["class"].isin(["both", "B_only"]).astype(float)
        parts = []
        for n, g in lo.groupby("n", sort=True):
            g = g.copy()
            g["x"] = offsets[n] + g["og_idx"].astype(float)
            for sg in ("A", "B"):
                g[f"ret_{sg}"] = g[sg].rolling(WIN, center=True, min_periods=WIN // 2).mean()
            parts.append(g)
        d = pd.concat(parts)
        ymin = min(ymin, float(d[["ret_A", "ret_B"]].min().min()))
        proc[hap] = d
        sd_parts.append(d[["og_gene", "og_chr", "og_idx", "class", "A", "B", "x", "ret_A", "ret_B"]]
                        .assign(haplotype=hap))
        allc = df0["class"].value_counts()
        pfx = "" if hap == "hap1" else "hap2_"
        cap("d", f"{pfx}loci_on_chromosomes_resolved", len(d))
        cap("d", f"{pfx}loci_total", int(allc.sum()))
        for c in ["both", "A_only", "B_only", "neither", "unresolved", "ambiguous_pair"]:
            cap("d", f"{pfx}class_{c}", int(allc.get(c, 0)))
        cap("d", f"{pfx}mean_retention_A", f"{d.A.mean():.3f}")
        cap("d", f"{pfx}mean_retention_B", f"{d.B.mean():.3f}")
        cap("d", f"{pfx}loci_on_contigs_excluded", int((~df0.og_chr.str.startswith("Chromosome_")).sum()))
    cap("d", "window_loci", WIN)

    lo_y = np.floor(ymin * 10) / 10
    yticks = np.round(np.arange(lo_y, 1.0001, 0.2 if lo_y < 0.5 else 0.1), 1)
    for ax, (hap, _fn) in zip((ax1, ax2), hap_files):
        d = proc[hap]
        pal = {"A": S.SUBHAP[("A", hap)], "B": S.SUBHAP[("B", hap)]}
        long = d.melt(id_vars=["x", "n"], value_vars=["ret_A", "ret_B"], var_name="subgenome", value_name="retention")
        long["subgenome"] = long.subgenome.str[-1]
        for n, g in long.groupby("n"):
            sns.lineplot(data=g, x="x", y="retention", hue="subgenome", palette=pal, lw=0.85, ax=ax, legend=False)
        for x in seps[:-1]:
            ax.axvline(x, color=S.LIGHT, lw=0.6, zorder=0)
        ax.set_xlim(0, off)
        ax.set_ylim(lo_y, 1.0)
        ax.set_yticks(yticks)
        ax.set_ylabel("")
        ax.set_xlabel("")
        ax.text(0.008, 0.08, hap, transform=ax.transAxes, ha="left", va="bottom", fontweight="bold")
        if ax is ax1:
            ax.set_xticks([m for m, _ in mids], [])
            ax.tick_params(axis="x", length=0)
        else:
            ax.set_xticks([m for m, _ in mids], [l for _, l in mids])
            ax.tick_params(axis="x", length=0)
            ax.set_xlabel(it("O. thomaeum") + " chromosome")

    ax1.legend(
        [Line2D([], [], color=S.SUBHAP[(sg, h)], lw=1.2) for h in ("hap1", "hap2") for sg in ("A", "B")],
        ["hap1 A", "hap1 B", "hap2 A", "hap2 B"],
        ncol=4, loc="lower right", bbox_to_anchor=(1.0, 1.02),
        borderaxespad=0.1, handlelength=1.2, columnspacing=1.0,
    )
    pd.concat(sd_parts, ignore_index=True).to_csv(
        OUT / "source_data_d.tsv.gz", sep="\t", index=False,
        compression={"method": "gzip", "compresslevel": 9, "mtime": 0})


# ------------------------------------------------------------------------------------------------- b (Ks)
def panel_ks(ax):
    ks = tsv("ks_pairs_long.tsv.gz")
    summ = tsv("ks_summary.tsv").set_index("label")
    spec = importlib.util.spec_from_file_location("ks_summary", INP / "ks_summary.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    ceil, bw = mod.KS_CEILING, mod.kde_mode.__defaults__[0]
    xs = np.linspace(0, ceil, 600)
    sd = []
    order = ["AB", "ecurv", "oth", "zjn", "sbi", "osa"]
    for base in order:
        subs = [("", "-")] if base == "AB" else [("_A", "-"), ("_B", DASH)]
        for sub, ls in subs:
            lab = base + sub
            v = ks.loc[(ks.label == lab) & (ks.dS_yn <= ceil), "dS_yn"].to_numpy()
            assert len(v) == int(summ.loc[lab, "n_le_ceiling"]), lab
            dens = gaussian_kde(v, bw_method=bw / v.std(ddof=1))(xs)
            sns.lineplot(x=xs, y=dens, color=COL[base], lw=1.6 if base == "AB" else 0.9, ls=ls, ax=ax,
                         zorder=5 if base == "AB" else 2)
            sd.append(pd.DataFrame({"series": lab, "Ks": xs, "density": dens}))
            cap("b", f"{lab}_n", len(v))
            cap("b", f"{lab}_kde_mode", summ.loc[lab, "kde_mode"])
    ax.set_xlim(0, ceil)
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Ks")
    ax.set_ylabel("Density")
    h = [Line2D([], [], color=COL[b], lw=1.2) for b in order]
    h[0] = Line2D([], [], color=COL["AB"], lw=1.6)
    labels = ["tef A–B"] + [it(NAME[b]) for b in order[1:]]
    leg1 = ax.legend(h, labels, loc="upper right", handlelength=1.6, labelspacing=0.25, borderaxespad=0)
    ax.add_artist(leg1)
    # line-style key (grey: a style, not a series)
    ax.legend([Line2D([], [], color=S.GREY, lw=1.0), Line2D([], [], color=S.GREY, lw=1.0, ls=DASH)],
              ["outgroup vs A", "outgroup vs B"], loc="upper right", bbox_to_anchor=(1.0, 0.5),
              handlelength=1.6, labelspacing=0.25, borderaxespad=0, labelcolor=S.GREY)
    ab = ks.loc[ks.label == "AB", "dS_yn"]
    cap("b", "AB_median_all_valid", f"{ab.median():.4f} (n = {len(ab)})")
    cap("b", "AB_median_le_ceiling", f"{ab[ab <= ceil].median():.4f} (n = {int((ab <= ceil).sum())})")
    cap("b", "ks_ceiling", ceil)
    cap("b", "kde_bandwidth_abs", bw)
    pd.concat(sd).to_csv(OUT / "source_data_b.tsv", sep="\t", index=False)


# ------------------------------------------------------------------------------------------------- c (bias summary)
ROWS = ["oth", "sbi", "osa", "zjn", "ecurv"]
YPOS = {sp: i for i, sp in enumerate(ROWS)}


def _rows(ax, labels):
    ax.set_yticks([YPOS[s] for s in ROWS], [NAME[s] for s in ROWS] if labels else [])
    if labels:
        for t in ax.get_yticklabels():
            t.set_style("italic")
    ax.set_ylim(max(YPOS.values()) + 0.6, -0.6)
    ax.tick_params(axis="y", length=0)


def panel_bias(ax1, ax2, ax3):
    # d1: genome-wide dKs(B - A) per outgroup
    sym = tsv("ab_symmetry.tsv")
    g = sym[sym.A_chromosome == "ALL"].set_index("outgroup")
    for sp in g.index:
        r = g.loc[sp]
        ax1.hlines(YPOS[sp], r.ci95_low, r.ci95_high, color=COL[sp], lw=1.0)
    sns.scatterplot(x=g.median_dKs_B_minus_A, y=[YPOS[s] for s in g.index], hue=g.index, palette=COL, s=22,
                    edgecolor=S.INK, linewidth=0.4, legend=False, ax=ax1, zorder=3)
    ax1.axvline(0, color=S.INK, lw=0.6, zorder=0)
    ax1.set_xlim(-0.004, 0.004)
    ax1.set_xticks([-0.003, 0, 0.003], ["−0.003", "0", "0.003"])
    ax1.set_xlabel("ΔKs (B − A)")
    ax1.set_ylabel("")
    _rows(ax1, True)
    g.reset_index().to_csv(OUT / "source_data_c1.tsv", sep="\t", index=False)
    # d2: outgroup genes with two syntenic copies in teff (depth 2)
    ds_all = tsv("depth_summary.tsv")
    ds = ds_all[(ds_all.anchor_set == "lifted") & (ds_all.subset == "all")]
    d2 = pd.DataFrame([{"outgroup": sp, **ds[(ds.comparison == f"tef_{sp}") & (ds.genome == sp)].iloc[0].to_dict()}
                       for sp in ROWS])
    for _, r in d2.iterrows():
        ax2.barh(YPOS[r.outgroup], r.frac_d2, height=0.62, color=COL[r.outgroup], **S.OUTLINE)
    ax2.set_xlim(0, 1)
    ax2.set_xticks([0, 0.5, 1])
    ax2.set_xlabel("Fraction at depth 2")
    _rows(ax2, False)
    d2.to_csv(OUT / "source_data_c2.tsv", sep="\t", index=False)
    # d3: A-only fraction of A-only + B-only candidate syntenic absences, three nested sets
    b = tsv("bias_genomewide.tsv")
    sets = [("all_syntenic_gaps", "All absences", "o"), ("strict_1to1_anchor", "Strict 1:1", "s"),
            ("strict_1to1_confirmed", "Strict 1:1, gap-confirmed", "D")]
    b = b[b.set.isin([s for s, _, _ in sets])].copy()
    b["sp"] = b.outgroup.map(SPK)
    b = b[b.sp.isin(ROWS)]
    b["y"] = b.sp.map(YPOS) + b.set.map({s: (j - 1) * 0.24 for j, (s, _, _) in enumerate(sets)})
    ax3.hlines(b.y, b.ci_lo, b.ci_hi, colors=b.sp.map(COL), lw=0.8)
    for j, (st, _, mk) in enumerate(sets):
        q = b[b.set == st]
        for sp in ROWS:
            r = q[q.sp == sp]
            sns.scatterplot(x=r.frac_A, y=r.y, marker=mk, s=12, color="white" if j == 0 else COL[sp],
                            edgecolor=COL[sp] if j == 0 else S.INK, linewidth=0.5 if j else 0.8, ax=ax3,
                            legend=False, zorder=3)
    ax3.axvline(0.5, color=S.INK, lw=0.6, zorder=0)
    ax3.set_xlim(0.42, 0.6)
    ax3.set_xticks([0.45, 0.5, 0.55])
    ax3.set_xlabel("A-only fraction")
    ax3.set_ylabel("")
    _rows(ax3, False)
    h = [Line2D([], [], marker=m, ls="none", color=S.GREY, mfc="white" if j == 0 else S.GREY, mec=S.GREY if j == 0
                else S.INK, mew=0.5, ms=4) for j, (_, _, m) in enumerate(sets)]
    ax3.legend(h, [n for _, n, _ in sets], loc="lower right", bbox_to_anchor=(1.0, 1.02), handletextpad=0.2,
               borderaxespad=0, labelspacing=0.2, ncol=1)
    b.drop(columns="sp").to_csv(OUT / "source_data_c3.tsv", sep="\t", index=False)
    # caption numbers
    for sp, r in g.iterrows():
        cap("c", f"dKs_{sp}", f"{r.median_dKs_B_minus_A:+.4f} [{r.ci95_low:.4f}, {r.ci95_high:.4f}], n = {r.n}")
    for _, r in d2.iterrows():
        cap("c", f"depth2_{r.outgroup}", f"{r.frac_d2:.1%} of {int(r.n_genes)}")
    e7 = ds_all[(ds_all.comparison == "tef_ecurv") & (ds_all.genome == "ecurv") & (ds_all.subset == "chromosomes")
                & (ds_all.anchor_set == "lifted")].iloc[0]
    cap("c", "depth2_ecurv_chromosomes1-7", f"{e7.frac_d2:.1%} of {int(e7.n_genes)}")
    for _, r in ds[ds.genome == "tef"].iterrows():
        cap("c", f"teff_depth1_in_{r.comparison[4:]}", f"{r.frac_d1:.1%} of {int(r.n_genes)}")
    for _, r in b.iterrows():
        cap("c", f"Aonly_{r.outgroup}_{r.set}", f"{r.frac_A:.3f} ({int(r.A_only)}/{int(r.n)}), "
                                              f"95% CI {r.ci_lo:.3f}–{r.ci_hi:.3f}, p = {r.p:g}")


def main():
    OUT.mkdir(exist_ok=True)
    W, H = 180, 206
    fig = S.figure(H)
    f = lambda x, y, w, h: [x / W, 1 - (y + h) / H, w / W, h / H]   # mm from top-left
    root_a = panel_a(fig, f(0, 3, 180, 68))
    yb = 84
    ax_b = fig.add_axes(f(14, yb, 50, 46))
    ax_c1 = fig.add_axes(f(100, yb + 10, 22, 36))
    ax_c2 = fig.add_axes(f(127, yb + 10, 22, 36))
    ax_c3 = fig.add_axes(f(154, yb + 10, 24, 36))
    ax_d1 = fig.add_axes(f(14, 150, 162, 19))
    ax_d2 = fig.add_axes(f(14, 173, 162, 19))
    panel_ks(ax_b)
    panel_bias(ax_c1, ax_c2, ax_c3)
    panel_retention(ax_d1, ax_d2)
    root_a.text(0.0, 1.0, "a", fontsize=S.FS + 1, fontweight="bold", va="top", transform=root_a.transAxes)
    S.letter(ax_b, "b", dx=-0.26, dy=1.02)
    fig.text(78 / W, 1 - (yb - 3) / H, "c", fontsize=S.FS + 1, fontweight="bold", va="top")
    S.letter(ax_d1, "d", dx=-0.075, dy=1.06)
    fig.text(3 / W, 1 - 171 / H, "Retention", fontsize=S.FS, rotation=90, va="center", ha="left")
    S.save(fig, OUT, "fig3_synteny_v5")
    pd.DataFrame(CAP).to_csv(OUT / "caption_numbers.tsv", sep="\t", index=False)
    print("wrote", OUT / "fig3_synteny_v5.png", "height_mm", H)


if __name__ == "__main__":
    main()
