#!/usr/bin/env python3
"""Expression identity of the two weak T3 drought libraries (P55_3_Rep3, P37_3_Rep1).

Local inputs only (tef hap1 counts, v2 per-genotype DE, marker / clock panels).
Writes analysis/replicate_qc/expression_*.tsv and expression_report.txt.

(1) nearest libraries / clustering on the 2,000 most variable genes (raw and genotype-centred)
(2) expression genotype check on genotype-diagnostic genes
(3) axes placed with leave-one-out centroids of the same genotype:
    stress  T3C -> T3D on the 20,412 D-selected T3 genes (amplitude reproduces Q27.6)
    age     T2C -> T3C on genes not DE at T2/T3 in any genotype (stress-independent time axis)
    mixture projection of the library's deviation onto the T3 and T2 drought responses
    clock   dawn - dusk clock-gene index and phase-rank rho of the deviation from T3C
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rqc  # noqa: E402

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/replicate_qc"
COUNTS = R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv"
EXCL = R / "scripts/v2_reruns/excluded_v2_genes.txt"
DE = R / "analysis/rna_v2/de_simple_v2"
GEN = ["D", "P37", "P55"]
FLAG = ["P55_3_Rep3", "P37_3_Rep1"]
# held out of expression-marker definition: the two weak libraries and the SNP-discordant library
HOLDOUT = FLAG + ["P37C_1_Rep3"]
AGE_MIN = 0.25
lines = []


def say(s=""):
    lines.append(str(s))
    print(s)


def load():
    cts = pd.read_csv(COUNTS, sep="\t", index_col=0)
    cts = cts.loc[~cts.index.isin(set(EXCL.read_text().split()))]
    cpm = cts / cts.sum() * 1e6
    lc = np.log2(cpm + 1).loc[cpm.mean(axis=1) >= 1]
    md = pd.DataFrame([dict(sample=c, **rqc.parse_sample(c)) for c in lc.columns]).set_index("sample")
    md["label"] = [rqc.group_label(c) for c in md.index]
    de = {g: pd.read_csv(DE / f"DE_simple_{g}.csv").set_index("gene") for g in GEN}
    return cts, lc, md, de


def sig(d, k):
    return set(d.index[(d[f"padj_{k}"] < 0.05) & (d[f"lfc_{k}"].abs() >= 1)])


def cols(md, g, lab, drop=()):
    return [s for s in md.index[(md.genotype == g) & (md.label == lab)] if s not in drop]


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    cts, lc, md, de = load()
    say(f"libraries {lc.shape[1]}, expressed genes (mean CPM >= 1, v2 exclusions removed) {lc.shape[0]:,}")

    # ---------------- (1) nearest neighbours and clustering ----------------
    var = lc.var(axis=1).sort_values(ascending=False).index[:2000]
    gc = lc.copy()
    for g in GEN:
        c = md.index[md.genotype == g]
        gc[c] = gc[c].sub(gc[c].mean(axis=1), axis=0)
    res_nn = []
    for tag, X in [("raw", lc.loc[var]), ("genotype_centred", gc.loc[var])]:
        r = np.corrcoef(X.T.values)
        rr = pd.DataFrame(r, index=X.columns, columns=X.columns)
        Z = linkage(squareform(1 - r, checks=False), "average")
        for k in (3, 6, 8):
            cl = pd.Series(fcluster(Z, k, "maxclust"), index=X.columns)
            for s in FLAG:
                mates = cl.index[(cl == cl[s]) & (cl.index != s)]
                comp = md.loc[mates, "genotype"].str.cat(md.loc[mates, "label"], sep=" ").value_counts()
                say(f"[{tag}] k={k} cluster of {s}: size {len(mates) + 1}; members: "
                    + ", ".join(f"{i} x{v}" for i, v in comp.items()))
        for s in FLAG + [x for x in md.index if md.loc[x, "time"] in ("T2", "T3")]:
            o = rr[s].drop(s).sort_values(ascending=False)
            grp = (md.genotype + "_" + md.label) if tag == "raw" else ("any_" + md.label)
            near, means = rqc.group_nearest(rr[s].drop(s).map(lambda v: 1 - v).to_dict(), grp.to_dict())
            res_nn.append(dict(space=tag, sample=s, label=(md.loc[s, "genotype"] if tag == "raw" else "any")
                               + "_" + md.loc[s, "label"],
                               nearest_group=near, nn1=o.index[0], r1=round(o.iloc[0], 4),
                               nn2=o.index[1], r2=round(o.iloc[1], 4), nn3=o.index[2], r3=round(o.iloc[2], 4),
                               **{f"d_{k}": round(v, 4) for k, v in sorted(means.items())
                                  if k.split("_")[1] in ("T2C", "T2D", "T3C", "T3D")}))
    nn = pd.DataFrame(res_nn).drop_duplicates(["space", "sample"])
    nn.to_csv(OUT / "expression_neighbours.tsv", sep="\t", index=False)
    say("\nnearest libraries / nearest group (mean 1 - r over the 2,000 most variable genes):")
    for s in FLAG:
        for _, x in nn[nn["sample"] == s].iterrows():
            say(f"  {x['space']:17s} {s}: nearest group {x['nearest_group']}; nn {x['nn1']} {x['r1']}, "
                f"{x['nn2']} {x['r2']}, {x['nn3']} {x['r3']}")
    # nearest-group accuracy for all T2/T3 libraries (genotype-centred)
    t = nn[nn.space == "genotype_centred"]
    acc = (t["nearest_group"] == t["label"]).mean()
    miss = t.loc[t["nearest_group"] != t["label"], ["sample", "nearest_group"]].values.tolist()
    say(f"  genotype-centred nearest group == label for T2/T3 libraries: {acc:.2f}; mismatches {miss}")
    # PCA (genotype-centred, variable genes) for the 36 T2/T3 libraries
    sub = md.index[md.time.isin(["T2", "T3"])]
    X = gc.loc[var, sub]
    X = X.sub(X.mean(axis=1), axis=0)
    u, sv, vt = np.linalg.svd(X.values, full_matrices=False)
    pcs = pd.DataFrame(vt[:4].T * sv[:4], index=sub, columns=["PC1", "PC2", "PC3", "PC4"])
    ve = sv ** 2 / (sv ** 2).sum()
    pcs = md.loc[sub, ["genotype", "label"]].join(pcs.round(2))
    pcs.to_csv(OUT / "expression_pca_T2T3.tsv", sep="\t")
    say(f"\nPCA, 36 T2/T3 libraries, genotype-centred, var. explained PC1-4 "
        + " / ".join(f"{v:.1%}" for v in ve[:4]))
    say(pcs.groupby("label")[["PC1", "PC2"]].agg(["mean", "min", "max"]).round(1).to_string())
    for s in FLAG:
        say(f"  {s}: PC1 {pcs.loc[s, 'PC1']}, PC2 {pcs.loc[s, 'PC2']}")

    # ---------------- (2) expression genotype check ----------------
    # genes with a large, consistent genotype difference in all non-flag libraries
    raw = lc
    others = [s for s in raw.columns if s not in HOLDOUT]
    gm = {g: raw[[s for s in others if md.loc[s, "genotype"] == g]] for g in GEN}
    diag = []
    for g in GEN:
        rest = [h for h in GEN if h != g]
        lo = gm[g].min(axis=1); hi = gm[g].max(axis=1)
        orest_hi = pd.concat([gm[h] for h in rest], axis=1).max(axis=1)
        orest_lo = pd.concat([gm[h] for h in rest], axis=1).min(axis=1)
        up = raw.index[(lo - orest_hi) >= 2]   # expressed only in g (all 24 vs all 48)
        dn = raw.index[(orest_lo - hi) >= 2]
        diag.append((g, list(up), list(dn)))
    rows = []
    say("\nexpression genotype markers (gene min in line >= other lines' max + 2 log2, or reverse; flagged libs held out):")
    for s in md.index:
        r = {"sample": s, "label_genotype": md.loc[s, "genotype"]}
        for g, up, dn in diag:
            # score: mean(up) - mean(dn) relative to the line's own non-flag range
            r[f"{g}_markers_up_n"] = len(up)
            r[f"{g}_up_frac_on"] = round(float((raw.loc[up, s] > (
                pd.concat([gm[h] for h in GEN if h != g], axis=1).loc[up].max(axis=1) + 1)).mean()), 3) if up else np.nan
            r[f"{g}_dn_frac_off"] = round(float((raw.loc[dn, s] < (
                pd.concat([gm[h] for h in GEN if h != g], axis=1).loc[dn].min(axis=1) - 1)).mean()), 3) if dn else np.nan
        scores = {g: np.nanmean([r[f"{g}_up_frac_on"], r[f"{g}_dn_frac_off"]]) for g in GEN}
        r["expr_genotype_call"] = max(scores, key=scores.get)
        r["expr_genotype_score"] = round(scores[r["expr_genotype_call"]], 3)
        rows.append(r)
    eg = pd.DataFrame(rows).set_index("sample")
    eg.to_csv(OUT / "expression_genotype.tsv", sep="\t")
    for g, up, dn in diag:
        say(f"  {g}: {len(up)} genes on only in {g}, {len(dn)} off only in {g}")
    say(f"  expression genotype call == label: {(eg.expr_genotype_call == eg.label_genotype).sum()} / {len(eg)}")
    say("  flagged: " + "; ".join(f"{s} -> {eg.loc[s, 'expr_genotype_call']} ({eg.loc[s, 'expr_genotype_score']}); "
                                   + ", ".join(f"{g} {eg.loc[s, g + '_up_frac_on']}/{eg.loc[s, g + '_dn_frac_off']}" for g in GEN)
                                   for s in HOLDOUT))

    # ---------------- (3) axes ----------------
    lcp = np.log2(cts / cts.sum() * 1e6 + 1)  # all genes, as the Q27.6 reconciliation
    dsel = sorted(sig(de["D"], "T3") & set(lcp.index))
    sgn = np.sign(de["D"].loc[dsel, "lfc_T3"]).values
    t23 = set().union(*[sig(de[g], k) for g in GEN for k in ("T2", "T3")])
    agegenes = [x for x in lc.index if x not in t23]
    # age genes: T2C vs T3C differ consistently in the controls of all three genotypes (Welch on genotype-centred)
    ctl = {g: (cols(md, g, "T2C"), cols(md, g, "T3C")) for g in GEN}
    dd = pd.concat([lc.loc[agegenes, ctl[g][1]].mean(axis=1) - lc.loc[agegenes, ctl[g][0]].mean(axis=1)
                    for g in GEN], axis=1)
    cons_age = dd.index[(np.sign(dd).abs().sum(axis=1) == 3) & (np.sign(dd).sum(axis=1).abs() == 3) &
                        (dd.abs().min(axis=1) >= AGE_MIN)]
    say(f"\nstress axis genes (D T3 DE): {len(dsel):,}; age axis genes (not DE at T2/T3 in any genotype, "
        f"T3C - T2C same sign and |diff| >= {AGE_MIN} in all three controls): {len(cons_age):,} of {len(agegenes):,}")
    ck = pd.read_csv(R / "analysis/clock_phase/clock_panel_lfc.csv")[["gene", "name", "phase_rank"]].drop_duplicates()
    ck = ck[ck.gene.isin(lc.index)]
    dawn = ck.loc[ck.phase_rank == 1, "gene"]; dusk = ck.loc[ck.phase_rank >= 5, "gene"]
    ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                      names=["gene", "id", "desc"], quoting=3)
    deh = [x for x in set(ann.loc[ann["id"] == "IPR000167", "gene"]) if x in lc.index]
    mk = pd.read_csv(R / "analysis/ecurv/teff_marker.keep.tsv", sep="\t", header=None)
    rb = [x for x in mk.loc[mk[1] == "RBCS", 0] if x in lc.index]
    rows = []
    for s in md.index[md.time.isin(["T2", "T3"])]:
        g, lab = md.loc[s, "genotype"], md.loc[s, "label"]
        t = lab[:2]
        c3 = cols(md, g, "T3C", (s,)); c2 = cols(md, g, "T2C", (s,))
        d3 = cols(md, g, "T3D", (s,)); d2 = cols(md, g, "T2D", (s,))
        ctrl_t = cols(md, g, t + "C", (s,))
        amp = rqc.sign_aligned_amplitude(lcp.loc[dsel, s], lcp.loc[dsel, ctrl_t].mean(axis=1), sgn)
        age = rqc.placement_on_axis(lc.loc[cons_age, s], lc.loc[cons_age, c2].mean(axis=1),
                                    lc.loc[cons_age, c3].mean(axis=1))
        resp3 = lcp.loc[dsel, d3].mean(axis=1) - lcp.loc[dsel, c3].mean(axis=1)
        resp2 = lcp.loc[dsel, d2].mean(axis=1) - lcp.loc[dsel, c2].mean(axis=1)
        k3, r3 = rqc.projection_fraction(lcp.loc[dsel, s], lcp.loc[dsel, c3].mean(axis=1), resp3)
        k2, r2 = rqc.projection_fraction(lcp.loc[dsel, s], lcp.loc[dsel, c3].mean(axis=1), resp2)
        dev = lc.loc[ck.gene, s] - lc.loc[ck.gene, c3].mean(axis=1)
        rho = stats.spearmanr(ck.phase_rank, dev)[0]
        rows.append(dict(sample=s, genotype=g, label=lab, amplitude_vs_own_time_ctrl=round(amp, 3),
                         age_T2C0_T3C1=round(age, 3), proj_T3resp_k=round(k3, 3), proj_T3resp_r=round(r3, 3),
                         proj_T2resp_k=round(k2, 3), proj_T2resp_r=round(r2, 3),
                         dawn_minus_dusk=round(float(lc.loc[dawn, s].mean() - lc.loc[dusk, s].mean()), 3),
                         clock_rho_vs_T3C=round(rho, 3),
                         dehydrin_vs_T3C=round(float((lc.loc[deh, s] - lc.loc[deh, c3].mean(axis=1)).mean()), 3),
                         RBCS_vs_T3C=round(float((lc.loc[rb, s] - lc.loc[rb, c3].mean(axis=1)).mean()), 3)))
    ax = pd.DataFrame(rows).set_index("sample")
    ax.to_csv(OUT / "expression_axes.tsv", sep="\t")
    say("\nper-library axes (leave-one-out same-genotype centroids):")
    say(ax.drop(columns=["genotype"]).to_string())
    say("\nage-axis placement by group (T2 should be ~0, T3 ~1):")
    say(ax.groupby("label")["age_T2C0_T3C1"].describe()[["count", "mean", "min", "max"]].round(2).to_string())
    mixture_test(cts, lcp, md, de, dsel)
    swap_scan(lcp, md, dsel)
    (OUT / "expression_report.txt").write_text("\n".join(lines) + "\n")


def swap_scan(lcp, md, dsel):
    """A two-way swap would leave a strong T3-drought profile under another label. Score every
    tef library: amplitude vs its own genotype x time control mean (leave-one-out) and r of the
    deviation with the other two genotypes' T3 drought response."""
    rows = []
    for s in md.index:
        g, t = md.loc[s, "genotype"], md.loc[s, "time"]
        oth = [h for h in GEN if h != g]
        r3 = np.mean([lcp.loc[dsel, cols(md, h, "T3D")].mean(axis=1) - lcp.loc[dsel, cols(md, h, "T3C")].mean(axis=1)
                      for h in oth], axis=0)
        dev = lcp.loc[dsel, s] - lcp.loc[dsel, cols(md, g, t + "C", (s,))].mean(axis=1)
        rows.append(dict(sample=s, label=md.loc[s, "label"], amplitude=round(float(np.mean(np.sign(r3) * dev)), 3),
                         r_T3resp=round(float(np.corrcoef(dev, r3)[0, 1]), 3)))
    sw = pd.DataFrame(rows).set_index("sample")
    sw.to_csv(OUT / "expression_swap_scan.tsv", sep="\t")
    strong = sw[(sw.amplitude > 1) | (sw.r_T3resp > 0.85)]
    say(f"\nswap scan (all 72 tef libraries): libraries with a strong T3-drought profile (amplitude > 1 or "
        f"r > 0.85): {', '.join(f'{i} ({x.label} {x.amplitude}/{x.r_T3resp})' for i, x in strong.iterrows())}")
    say("  max amplitude / r among non-T3D libraries: "
        f"{sw.loc[sw.label != 'T3D', 'amplitude'].max()} / {sw.loc[sw.label != 'T3D', 'r_T3resp'].max()} "
        f"({sw.loc[sw.label != 'T3D', 'r_T3resp'].idxmax()})")


def mixture_test(cts, lcp, md, de, dsel):
    """Is a weak library a T3 drought / T3 control mixture (contamination, pooled tissue) or a
    qualitatively milder (T2-like) response? Reference response vectors come from the OTHER two
    genotypes (all libraries), so neither the library nor its genotype-mates define them."""
    cpm = cts / cts.sum() * 1e6
    say("\nmixture test: deviation from own T3C mean, Pearson r with the other two genotypes' T3 and T2 "
        "drought responses (D-selected 20,412 genes); in-silico mixtures f * strong T3D + (1 - f) * T3C "
        "(control left out of the reference mean)")
    rows = []
    for s in FLAG:
        g = md.loc[s, "genotype"]
        oth = [h for h in GEN if h != g]
        r3 = np.mean([lcp.loc[dsel, cols(md, h, "T3D")].mean(axis=1) - lcp.loc[dsel, cols(md, h, "T3C")].mean(axis=1)
                      for h in oth], axis=0)
        r2 = np.mean([lcp.loc[dsel, cols(md, h, "T2D")].mean(axis=1) - lcp.loc[dsel, cols(md, h, "T2C")].mean(axis=1)
                      for h in oth], axis=0)
        c3 = cols(md, g, "T3C")
        strong = [x for x in cols(md, g, "T3D") if x not in FLAG]
        obs = lcp.loc[dsel, s] - lcp.loc[dsel, c3].mean(axis=1)
        sgn = np.sign(r3)
        rows.append(dict(sample=s, kind="observed", f=np.nan, donor="", control="",
                         amplitude=round(float(np.mean(sgn * obs)), 3),
                         r_T3resp=round(float(np.corrcoef(obs, r3)[0, 1]), 3),
                         r_T2resp=round(float(np.corrcoef(obs, r2)[0, 1]), 3)))
        for d in strong:
            for c in c3:
                rest = [x for x in c3 if x != c]
                for f in np.round(np.arange(0.0, 1.01, 0.05), 2):
                    m = rqc.mix_log_cpm(cpm.loc[dsel, d], cpm.loc[dsel, c], f)
                    dev = m - lcp.loc[dsel, rest].mean(axis=1).values
                    rows.append(dict(sample=s, kind="mixture", f=f, donor=d, control=c,
                                     amplitude=round(float(np.mean(sgn * dev)), 3),
                                     r_T3resp=round(float(np.corrcoef(dev, r3)[0, 1]), 3),
                                     r_T2resp=round(float(np.corrcoef(dev, r2)[0, 1]), 3)))
        # observed strong / T2 drought libraries of the same genotype as yardsticks
        for x in strong + cols(md, g, "T2D"):
            cc = cols(md, g, "T3C") if x in strong else cols(md, g, "T2C")
            dev = lcp.loc[dsel, x] - lcp.loc[dsel, cc].mean(axis=1)
            rows.append(dict(sample=x, kind="yardstick", f=np.nan, donor="", control="",
                             amplitude=round(float(np.mean(sgn * dev)), 3),
                             r_T3resp=round(float(np.corrcoef(dev, r3)[0, 1]), 3),
                             r_T2resp=round(float(np.corrcoef(dev, r2)[0, 1]), 3)))
    mx = pd.DataFrame(rows)
    mx.to_csv(OUT / "expression_mixture.tsv", sep="\t", index=False)
    for s in FLAG:
        o = mx[(mx["sample"] == s) & (mx.kind == "observed")].iloc[0]
        sim = mx[(mx["sample"] == s) & (mx.kind == "mixture")]
        near = sim.loc[(sim.amplitude - o.amplitude).abs() <= 0.1]
        say(f"  {s}: observed amplitude {o.amplitude}, r(T3 resp) {o.r_T3resp}, r(T2 resp) {o.r_T2resp}; "
            f"mixtures with amplitude within 0.1 (n {len(near)}, f {near.f.min()}-{near.f.max()}): "
            f"r(T3) {near.r_T3resp.min()}-{near.r_T3resp.max()}, r(T2) {near.r_T2resp.min()}-{near.r_T2resp.max()}")
    y = mx[mx.kind == "yardstick"].drop_duplicates("sample")
    say("  yardsticks (same genotype, own-time control mean):")
    for _, x in y.iterrows():
        say(f"    {x['sample']}: amplitude {x.amplitude}, r(T3) {x.r_T3resp}, r(T2) {x.r_T2resp}")


if __name__ == "__main__":
    main()
