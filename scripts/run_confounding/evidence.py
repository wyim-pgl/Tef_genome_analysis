#!/usr/bin/env python3
"""Is the P37 T2 drought-control signal plausibly run-driven? (run-confounding audit, 2026-10-05)

Local inputs only. Writes analysis/run_confounding/evidence.txt and per-sample tables.
(a) cross-genotype Spearman r of drought-control log2FC at T1/T2/T3
(b) stress-marker LFC (existing tables) + per-library marker index
(c) DE counts at T2 (v2 summary)
(d) clock panel at T2 (phase-LFC rho; per-library dawn-dusk index)
(e) per-library identity: genotype-centred log2CPM vs D/P55 time x condition centroids;
    replicate-pair distance same vs different flowcell; PCA association with flowcell/time/condition
"""
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/run_confounding"
COUNTS = R / "analysis/genome_publication/rna_annotation_impact/inputs/hap1_quant__teff_hap1_counts_s0.tsv"
EXCL = R / "scripts/v2_reruns/excluded_v2_genes.txt"
# Libraries excluded from every expression analysis (genotype mismatch; quarantine Q28.1, 2026-10-08)
EXCLUDED_LIBRARIES = ["P37C_1_Rep3"]
DE = R / "analysis/rna_v2/de_simple_v2"
GEN = ["D", "P37", "P55"]
NAME = re.compile(r"^(D|P37|P55|E)(C?)_(\d)_Rep(\d)$")
lines = []


def say(s=""):
    lines.append(s)
    print(s)


def meta(cols, fc):
    rows = []
    for c in cols:
        g, cc, t, r = NAME.match(c).groups()
        rows.append(dict(sample=c, genotype=g, cond="control" if cc else "drought", time=f"T{t}",
                         rep=int(r), flowcell=fc[c]))
    return pd.DataFrame(rows).set_index("sample")


def main():
    fc = pd.read_csv(R / "analysis/figures_final/inputs/run_ids.tsv", sep="\t").set_index("sample")["flowcell"]
    de = {g: pd.read_csv(DE / f"DE_simple_{g}.csv").set_index("gene") for g in GEN}

    # ---------- (a) cross-genotype LFC correlation ----------
    say("== (a) Spearman r of drought-control log2FC between genotypes (genes with finite padj in both) ==")
    say("pair      T1      T2      T3   | DE-union genes: T1     T2     T3")
    for a, b in [("D", "P55"), ("P37", "D"), ("P37", "P55")]:
        r_all, r_de = [], []
        for k in ["T1", "T2", "T3"]:
            x, y = de[a], de[b]
            idx = x.index.intersection(y.index)
            x, y = x.loc[idx], y.loc[idx]
            ok = x[f"padj_{k}"].notna() & y[f"padj_{k}"].notna()
            r_all.append(stats.spearmanr(x.loc[ok, f"lfc_{k}"], y.loc[ok, f"lfc_{k}"])[0])
            sig = ok & (((x[f"padj_{k}"] < 0.05) & (x[f"lfc_{k}"].abs() >= 1)) |
                        ((y[f"padj_{k}"] < 0.05) & (y[f"lfc_{k}"].abs() >= 1)))
            r_de.append(stats.spearmanr(x.loc[sig, f"lfc_{k}"], y.loc[sig, f"lfc_{k}"])[0])
        say(f"{a:>3}-{b:<4} " + " ".join(f"{v:6.3f}" for v in r_all) + "   |               " +
            " ".join(f"{v:6.3f}" for v in r_de))

    # ---------- (b) markers (existing tables) ----------
    say("\n== (b) marker median drought-control log2FC at T2 (analysis/ecurv/stress_marker_lfc.csv, marker_P5CS_RBCS_lfc.csv) ==")
    m1 = pd.read_csv(R / "analysis/ecurv/stress_marker_lfc.csv")
    m2 = pd.read_csv(R / "analysis/ecurv/marker_P5CS_RBCS_lfc.csv").drop(columns="n")
    mk = pd.concat([m1, m2])
    piv = mk.pivot_table(index="family", columns="line", values="T2")
    say(piv[["teff_D", "teff_P37", "teff_P55", "curvula"]].round(2).to_string())

    # ---------- (c) DE counts ----------
    say("\n== (c) DE (padj<0.05 & |LFC|>=1) by time, v2 ==")
    sm = pd.read_csv(DE / "DE_simple_summary.csv")
    say(sm.pivot(index="genotype", columns="term", values="n_lfc1").to_string())

    # ---------- (d) clock at T2 ----------
    say("\n== (d) clock panel: Spearman rho(phase rank, LFC) and CCA1/LHY LFC (analysis/clock_phase/clock_panel_lfc.csv) ==")
    ck = pd.read_csv(R / "analysis/clock_phase/clock_panel_lfc.csv")
    rho = ck.groupby(["genotype", "time"])["rho_phase"].first().unstack()
    cca = ck[ck["name"] == "CCA1/LHY"].groupby(["genotype", "time"])["lfc"].mean().unstack()
    say("rho_phase:\n" + rho.round(2).to_string())
    say("CCA1/LHY mean LFC (A,B):\n" + cca.round(2).to_string())

    # ---------- per-library data ----------
    cts = pd.read_csv(COUNTS, sep="\t", index_col=0)
    cts = cts.drop(columns=[c for c in EXCLUDED_LIBRARIES if c in cts.columns])
    excl = set(Path(EXCL).read_text().split())
    cts = cts.loc[~cts.index.isin(excl)]
    cts = cts.loc[(cts >= 10).sum(axis=1) >= 3]
    md = meta(cts.columns, fc)
    lc = np.log2(cts / cts.sum() * 1e6 + 1)
    expressed = (cts / cts.sum() * 1e6).mean(axis=1) >= 1
    lc = lc.loc[expressed]

    ann = pd.read_csv(R / "analysis/gene_model_evidence/inputs/hap1_annot.tsv", sep="\t", header=None,
                      names=["gene", "id", "desc"], quoting=3)
    deh = set(ann.loc[ann["id"] == "IPR000167", "gene"])
    mk = pd.read_csv(R / "analysis/ecurv/teff_marker.keep.tsv", sep="\t", header=None)
    p5 = set(mk.loc[mk[1] == "P5CS", 0]); rb = set(mk.loc[mk[1] == "RBCS", 0])
    dawn = set(ck.loc[ck["phase_rank"] == 1, "gene"]); dusk = set(ck.loc[ck["phase_rank"] >= 5, "gene"])

    def zidx(genes, grp):
        g = [x for x in genes if x in lc.index]
        z = lc.loc[g]
        out = pd.Series(index=lc.columns, dtype=float)
        for gg in GEN:  # z within genotype (24 libs)
            cols = md.index[md["genotype"] == gg]
            zz = z[cols].sub(z[cols].mean(axis=1), axis=0).div(z[cols].std(axis=1) + 1e-9, axis=0)
            out[cols] = zz.mean()
        return out, len(g)

    deh_i, nd = zidx(deh, None); p5_i, npp = zidx(p5, None); rb_i, nr = zidx(rb, None)
    dw_i, ndw = zidx(dawn, None); du_i, ndu = zidx(dusk, None)
    per = md.copy()
    per["dehydrin_z"] = deh_i; per["P5CS_z"] = p5_i; per["RBCS_z"] = rb_i; per["dawn_minus_dusk"] = dw_i - du_i

    # ---------- (e) identity vs D/P55 centroids ----------
    inf = set()
    for g in ["D", "P55"]:
        d = de[g]
        for k in ["T2", "T3"]:
            inf |= set(d.index[(d[f"padj_{k}"] < 0.05) & (d[f"lfc_{k}"].abs() >= 1)])
    inf = [x for x in inf if x in lc.index]
    cen = lc.loc[inf].copy()
    for g in GEN:
        cols = md.index[md["genotype"] == g]
        cen[cols] = cen[cols].sub(cen[cols].mean(axis=1), axis=0)
    say(f"\n== (e1) library identity: genotype-centred log2CPM over {len(inf)} D/P55 T2|T3 DE genes; "
        "Pearson r to time x condition centroids built from the OTHER two genotypes ==")
    rows = []
    for s in md.index:
        g = md.loc[s, "genotype"]
        ref = md[(md["genotype"] != g)]
        r = {}
        for (t, c), sub in ref.groupby(["time", "cond"]):
            r[f"{t}{'D' if c == 'drought' else 'C'}"] = np.corrcoef(cen[s], cen[sub.index].mean(axis=1))[0, 1]
        best = max(r, key=r.get)
        rows.append(dict(sample=s, **{k: round(v, 3) for k, v in r.items()}, best=best))
    ident = pd.DataFrame(rows).set_index("sample")
    per = per.join(ident)
    per["label"] = per["time"] + per["cond"].map({"drought": "D", "control": "C"})
    per["match"] = per["best"] == per["label"]
    say("accuracy (best centroid == label) by genotype: " +
        ", ".join(f"{g} {per.loc[per.genotype == g, 'match'].mean():.2f}" for g in GEN))
    say("accuracy at T2/T3 only: " + ", ".join(
        f"{g} {per.loc[(per.genotype == g) & per.time.isin(['T2', 'T3']), 'match'].mean():.2f}" for g in GEN))
    cols = ["flowcell", "dehydrin_z", "P5CS_z", "RBCS_z", "dawn_minus_dusk", "T1D", "T2C", "T2D", "T3C", "T3D", "best"]
    say("\nP37 T1-T3 and P55 T2 libraries (per-library marker z within genotype; centroid r):")
    sel = per[((per.genotype == "P37") & per.time.isin(["T1", "T2", "T3"])) |
              ((per.genotype == "P55") & (per.time == "T2"))]
    say(sel[cols].round(2).to_string())
    say("\nD and P55 T2/T3 drought libraries for comparison:")
    sel = per[per.genotype.isin(["D", "P55"]) & per.time.isin(["T2", "T3"]) & (per.cond == "drought")]
    say(sel[cols].round(2).to_string())

    # ---------- (e2) replicate pairs: same vs different flowcell ----------
    say("\n== (e2) within-group replicate distance (1 - Pearson, log2CPM, expressed genes) ==")
    pr = []
    for (g, t, c), sub in md.groupby(["genotype", "time", "cond"]):
        ss = list(sub.index)
        for i in range(len(ss)):
            for j in range(i + 1, len(ss)):
                d = 1 - np.corrcoef(lc[ss[i]], lc[ss[j]])[0, 1]
                pr.append(dict(group=f"{g}_{t}{c[0].upper()}", a=ss[i], b=ss[j], dist=d,
                               samefc=md.loc[ss[i], "flowcell"] == md.loc[ss[j], "flowcell"]))
    pr = pd.DataFrame(pr)
    same, diff = pr.loc[pr.samefc, "dist"], pr.loc[~pr.samefc, "dist"]
    u = stats.mannwhitneyu(diff, same, alternative="greater")
    say(f"same-flowcell pairs n={len(same)} median {same.median():.4f} (IQR {same.quantile(.25):.4f}-{same.quantile(.75):.4f}); "
        f"different-flowcell pairs n={len(diff)} median {diff.median():.4f}; one-sided MWU p={u.pvalue:.3g}")
    say("different-flowcell pairs, with percentile within the same-flowcell distribution:")
    for _, r in pr[~pr.samefc].iterrows():
        say(f"  {r.group:10s} {r.a:12s} {r.b:12s} {r.dist:.4f}  pct {100 * (same < r.dist).mean():5.1f}")
    # mixed groups: is the odd library the replicate outlier?
    pr.to_csv(OUT / "replicate_pairs.tsv", sep="\t", index=False)

    # ---------- (e3) PCA association ----------
    say(f"\n== (e3) PCA of genotype-centred log2CPM (top 5000 variable expressed genes, {lc.shape[1]} libs): R^2 of each PC ==")
    X = lc.copy()
    for g in GEN:
        cols_ = md.index[md["genotype"] == g]
        X[cols_] = X[cols_].sub(X[cols_].mean(axis=1), axis=0)
    X = X.loc[X.var(axis=1).sort_values(ascending=False).index[:5000]]
    Xc = X.T.values - X.T.values.mean(axis=0)
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    pcs = U[:, :6] * S[:6]
    ve = S ** 2 / (S ** 2).sum()

    def r2(y, f):
        dm = pd.get_dummies(f).values.astype(float)
        beta, *_ = np.linalg.lstsq(dm, y, rcond=None)
        return 1 - ((y - dm @ beta) ** 2).sum() / ((y - y.mean()) ** 2).sum()

    tc = md["time"] + md["cond"]
    say("PC  var%   time   flowcell  condition  time+cond  flowcell|time+cond(extra R2)")
    for i in range(6):
        y = pcs[:, i]
        base = r2(y, tc)
        both = r2(y, tc + md["flowcell"])
        say(f"PC{i + 1} {100 * ve[i]:5.1f}  {r2(y, md['time']):.2f}   {r2(y, md['flowcell']):.2f}      "
            f"{r2(y, md['cond']):.2f}       {base:.2f}       {both - base:+.2f}")
    pcdf = pd.DataFrame(pcs[:, :4], index=md.index, columns=["PC1", "PC2", "PC3", "PC4"])
    per = per.join(pcdf)
    per.round(4).to_csv(OUT / "per_library.tsv", sep="\t")
    say("\nP37 T2 libraries vs group means on PC1-PC4:")
    grp = per.groupby(["genotype", "label"])[["PC1", "PC2", "PC3", "PC4"]].mean()
    say(per.loc[(per.genotype == "P37") & (per.time == "T2"), ["flowcell", "PC1", "PC2", "PC3", "PC4"]].round(1).to_string())
    say(grp.loc[[(g, l) for g in GEN for l in ["T1D", "T2C", "T2D", "T3D"]]].round(1).to_string())

    # ---------- (f) curvula T3 drought replicates (E_3_Rep3 alone on HCKLKDSXY) ----------
    say("\n== (f) curvula T3 replicates: 1 - Pearson (log2CPM) and per-library deviation from control mean over curvula T3 DE genes ==")
    ec = pd.read_csv(OUT / "inputs/pronghorn__ecurv_quant__ecurv_counts_s0.tsv", sep="\t", index_col=0)
    ec = ec.loc[(ec >= 10).sum(axis=1) >= 3]
    cpm = ec / ec.sum() * 1e6
    le = np.log2(cpm + 1).loc[cpm.mean(axis=1) >= 1]
    g3 = ["E_3_Rep1", "E_3_Rep2", "E_3_Rep3", "EC_3_Rep1", "EC_3_Rep2", "EC_3_Rep3"]
    say(pd.DataFrame(1 - np.corrcoef(le[g3].T.values), index=g3, columns=g3).round(3).to_string())
    ed = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv").set_index("gene")
    s3 = ed.index[(ed["padj_T3"] < 0.05) & (ed["lfc_T3"].abs() >= 1)].intersection(le.index)
    ctl = le.loc[s3, g3[3:]].mean(axis=1)
    for x in g3[:3]:
        dv = le.loc[s3, x] - ctl
        say(f"  {x} ({fc[x]}): r(dev, LFC_T3) {np.corrcoef(dv, ed.loc[s3, 'lfc_T3'])[0, 1]:.3f}; mean |dev| {dv.abs().mean():.2f}")

    (OUT / "evidence.txt").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    sys.exit(main())
