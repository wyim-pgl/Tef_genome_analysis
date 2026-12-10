"""Genome-wide reference-divergence check of the tef DE results (71 libraries).

Usage: python -I analyze.py AGG_DIR JOINT_TSV_GZ COUNTS71_TSV OUT_DIR

AGG_DIR      per-genotype per-region outputs of agg_sites.py ({G}.{region}.genes.tsv / .sites.tsv.gz)
JOINT_TSV_GZ joint DESeq2 model table (p55_focus_rev2_71, joint_baseline.tsv.gz)
COUNTS71_TSV 71-library featureCounts matrix (teff_exclude_P37C_1_Rep3/q71)
Per-genotype DE tables are read from analysis/rna_v2/de_simple_v2/ (71-library primary).
"""
import glob
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats

REPO = "/mnt/f/scratch/develop/Teff"
MIN_COV = 300          # covered exon bp (pooled DP >= 10) for a divergence estimate
HOM_AF = 0.9
P37_EXCL_AF = 0.5      # drop a site if P37 itself carries the alt allele at AF >= 0.5
GENOS = ["D", "P37", "P55"]
TIMES = ["T2", "T3"]
COL = {"D": "#B8860B", "P37": "#4C72B0", "P55": "#2E8B57"}


def load_agg(agg):
    genes, sites = {}, {}
    for g in GENOS:
        genes[g] = pd.concat(pd.read_csv(f, sep="\t") for f in sorted(glob.glob(f"{agg}/{g}.*.genes.tsv")))
        sites[g] = pd.concat(
            pd.read_csv(f, sep="\t", header=None, names=["chrom", "pos", "ref", "alt", "dp", "alt_n", "genes"])
            for f in sorted(glob.glob(f"{agg}/{g}.*.sites.tsv.gz")))
        sites[g]["af"] = sites[g].alt_n / sites[g].dp
    return genes, sites


def divergence_table(genes, sites):
    p37_alt = sites["P37"][sites["P37"].af >= P37_EXCL_AF]
    p37_keys = set(zip(p37_alt.chrom, p37_alt.pos))
    out = None
    summary = []
    for g in GENOS:
        s = sites[g][sites[g].af >= HOM_AF]
        n_all = len(s)
        if g != "P37":
            s = s[[k not in p37_keys for k in zip(s.chrom, s.pos)]]
        cnt = s.assign(gene=s.genes.str.split(",")).explode("gene").groupby("gene").size()
        t = genes[g].set_index("gene")[["covered_bp", "n_homalt", "n_mixed"]].copy()
        t["n_homalt_filt"] = cnt.reindex(t.index).fillna(0).astype(int)
        t["div"] = np.where(t.covered_bp >= MIN_COV, t.n_homalt_filt / t.covered_bp * 1000, np.nan)
        t.columns = [f"{c}_{g}" for c in t.columns]
        out = t if out is None else out.join(t, how="outer")
        ok = t[f"div_{g}"].notna()
        summary.append(dict(genotype=g, homalt_sites_all=n_all, homalt_sites_kept=len(s),
                            genes_with_estimate=int(ok.sum()),
                            covered_bp_total=int(t.loc[ok, f"covered_bp_{g}"].sum()),
                            homalt_per_kb_overall=round(t.loc[ok, f"n_homalt_filt_{g}"].sum() /
                                                        t.loc[ok, f"covered_bp_{g}"].sum() * 1000, 4),
                            median_div=round(float(t.loc[ok, f"div_{g}"].median()), 4),
                            frac_genes_zero=round(float((t.loc[ok, f"div_{g}"] == 0).mean()), 4),
                            p90_div=round(float(t.loc[ok, f"div_{g}"].quantile(0.9)), 4)))
    return out, pd.DataFrame(summary)


def div_bins(x):
    """Bin 0 = no divergent site; bins 1-5 = quintiles of the non-zero values."""
    b = pd.Series(np.nan, index=x.index)
    b[x == 0] = 0
    nz = x[x > 0]
    b[nz.index] = pd.qcut(nz, 5, labels=False, duplicates="drop") + 1
    return b


def load_de():
    de = {}
    for g in GENOS:
        d = pd.read_csv(f"{REPO}/analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene")
        for k in TIMES:
            d[f"tested_{k}"] = d[f"padj_{k}"].notna()
            d[f"de_{k}"] = d[f"tested_{k}"] & (d[f"padj_{k}"] < 0.05) & (d[f"lfc_{k}"].abs() >= 1)
        de[g] = d
    return de


def per_genotype_tests(div, de):
    rows, bins_rows = [], []
    for g in ["D", "P55"]:
        x = div[f"div_{g}"]
        for k in TIMES:
            for target in [g, "P37"]:   # P37 = same genes, reads without divergence (control)
                d = de[target]
                m = d.join(x.rename("div"), how="inner")
                m = m[m[f"tested_{k}"] & m["div"].notna()].copy()
                m["bin"] = div_bins(m["div"])
                m["de"] = m[f"de_{k}"].astype(int)
                m["absl"] = m[f"lfc_{k}"].abs()
                m["l2bm"] = np.log2(m.baseMean + 1)
                m["ldiv"] = np.log2(m["div"] + 0.1)
                fit = smf.logit("de ~ ldiv + l2bm", data=m).fit(disp=0)
                rho, p_rho = stats.spearmanr(m["div"], m["absl"])
                hi = m["bin"] == m["bin"].max()
                lo = m["bin"] == 0
                rows.append(dict(div_of=g, de_of=target, time=k, n_genes=len(m),
                                 de_frac_all=round(m.de.mean(), 4),
                                 de_frac_div0=round(m.de[lo].mean(), 4),
                                 de_frac_top_quintile=round(m.de[hi].mean(), 4),
                                 OR_per_doubling_div=round(float(np.exp(fit.params["ldiv"])), 4),
                                 OR_lo=round(float(np.exp(fit.conf_int().loc["ldiv", 0])), 4),
                                 OR_hi=round(float(np.exp(fit.conf_int().loc["ldiv", 1])), 4),
                                 p_div=float(fit.pvalues["ldiv"]),
                                 spearman_absLFC_div=round(rho, 4), p_spearman=float(p_rho)))
                for b, sub in m.groupby("bin"):
                    bins_rows.append(dict(div_of=g, de_of=target, time=k, bin=int(b), n=len(sub),
                                          div_median=round(sub["div"].median(), 3),
                                          de_frac=round(sub.de.mean(), 4),
                                          median_lfc=round(sub[f"lfc_{k}"].median(), 4),
                                          median_absLFC=round(sub.absl.median(), 4),
                                          up_frac_of_de=round(float((sub[f"lfc_{k}"][sub.de == 1] > 0).mean()), 4)
                                          if sub.de.sum() else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(bins_rows)


def concordance_tests(div, de):
    """|LFC_g - LFC_P37| and DE agreement as a function of g's divergence (genes tested in both)."""
    rows, brow = [], []
    for g in ["D", "P55"]:
        for k in TIMES:
            m = de[g][[f"lfc_{k}", f"de_{k}", f"tested_{k}", "baseMean"]].join(
                de["P37"][[f"lfc_{k}", f"de_{k}", f"tested_{k}"]], rsuffix="_p37").join(div[f"div_{g}"].rename("div"))
            m = m[m[f"tested_{k}"] & m[f"tested_{k}_p37"] & m["div"].notna()].copy()
            m["bin"] = div_bins(m["div"])
            m["dl"] = (m[f"lfc_{k}"] - m[f"lfc_{k}_p37"]).abs()
            rho, p = stats.spearmanr(m["div"], m["dl"])
            r_lo = stats.pearsonr(m.loc[m.bin == 0, f"lfc_{k}"], m.loc[m.bin == 0, f"lfc_{k}_p37"])[0]
            top = m.bin == m.bin.max()
            r_hi = stats.pearsonr(m.loc[top, f"lfc_{k}"], m.loc[top, f"lfc_{k}_p37"])[0]
            either = m[f"de_{k}"] | m[f"de_{k}_p37"]
            rows.append(dict(genotype=g, time=k, n=len(m), spearman_absdiff_div=round(rho, 4), p=p,
                             pearson_lfc_vs_P37_div0=round(r_lo, 4), pearson_lfc_vs_P37_topquintile=round(r_hi, 4)))
            for b, sub in m.groupby("bin"):
                e = sub[f"de_{k}"] | sub[f"de_{k}_p37"]
                brow.append(dict(genotype=g, time=k, bin=int(b), n=len(sub),
                                 median_abs_lfc_diff=round(sub.dl.median(), 4),
                                 pearson_lfc=round(stats.pearsonr(sub[f"lfc_{k}"], sub[f"lfc_{k}_p37"])[0], 4),
                                 de_jaccard=round(float((sub[f"de_{k}"] & sub[f"de_{k}_p37"]).sum() / e.sum()), 4)
                                 if e.sum() else np.nan))
    return pd.DataFrame(rows), pd.DataFrame(brow)


def interaction_tests(div, joint):
    rows, brow = [], []
    j = joint.set_index("gene").join(div[["div_D", "div_P55"]])
    defs = {"a": ("P55 - D", j[["div_D", "div_P55"]].max(axis=1, skipna=False)),
            "b": ("P55 - P37", j["div_P55"]),
            "c": ("P55 - mean(D,P37)", j[["div_D", "div_P55"]].max(axis=1, skipna=False))}
    for c, (lab, x) in defs.items():
        for k in TIMES:
            m = j[[f"lfc_{c}_{k}", f"padj_{c}_{k}", "baseMean", "div_D", "div_P55"]].copy()
            m["div"] = x
            m = m[m[f"padj_{c}_{k}"].notna() & m["div"].notna()].copy()
            m["sig"] = (m[f"padj_{c}_{k}"] < 0.05).astype(int)
            m["bin"] = div_bins(m["div"])
            m["l2bm"] = np.log2(m.baseMean + 1)
            m["ldiv"] = np.log2(m["div"] + 0.1)
            fit = smf.logit("sig ~ ldiv + l2bm", data=m).fit(disp=0)
            # signed: does P55's excess divergence predict a negative P55-minus-other effect?
            ref_div = m["div_D"] if c == "a" else (0 if c == "b" else m["div_D"] / 2)
            ddiv = m["div_P55"] - ref_div
            rho, p = stats.spearmanr(ddiv, m[f"lfc_{c}_{k}"])
            rows.append(dict(contrast=c, label=lab, time=k, n=len(m), n_sig=int(m.sig.sum()),
                             sig_frac_div0=round(m.sig[m.bin == 0].mean(), 5),
                             sig_frac_top_quintile=round(m.sig[m.bin == m.bin.max()].mean(), 5),
                             OR_per_doubling_div=round(float(np.exp(fit.params["ldiv"])), 4),
                             OR_lo=round(float(np.exp(fit.conf_int().loc["ldiv", 0])), 4),
                             OR_hi=round(float(np.exp(fit.conf_int().loc["ldiv", 1])), 4),
                             p_div=float(fit.pvalues["ldiv"]),
                             spearman_lfc_vs_delta_div=round(rho, 4), p_spearman=p))
            for b, sub in m.groupby("bin"):
                brow.append(dict(contrast=c, time=k, bin=int(b), n=len(sub), n_sig=int(sub.sig.sum()),
                                 sig_frac=round(sub.sig.mean(), 5),
                                 median_lfc=round(sub[f"lfc_{c}_{k}"].median(), 4)))
    return pd.DataFrame(rows), pd.DataFrame(brow)


def positive_control(div, counts_path):
    """Control-library expression of D or P55 relative to P37 versus divergence.
    Reference bias, if present, lowers apparent expression of divergent genes in D/P55 relative to P37."""
    cnt = pd.read_csv(counts_path, sep="\t", index_col=0)
    cnt = cnt.loc[:, [c for c in cnt.columns if c.split("_")[0] in ("DC", "P37C", "P55C", "D", "P37", "P55")]]
    keep = (cnt >= 10).sum(axis=1) >= 3
    cnt = cnt[keep]
    lg = np.log(cnt.replace(0, np.nan))
    gm = lg.mean(axis=1)
    ok = gm.notna()
    sf = np.exp((lg[ok].sub(gm[ok], axis=0)).median())
    norm = cnt / sf
    ctl = {g: norm[[c for c in norm.columns if c.split("_")[0] == g + "C"]].mean(axis=1) for g in GENOS}
    rows, brow = [], []
    for g in ["D", "P55"]:
        m = pd.DataFrame({"l2r": np.log2((ctl[g] + 1) / (ctl["P37"] + 1)),
                          "mean": (ctl[g] + ctl["P37"]) / 2}).join(div[f"div_{g}"].rename("div"))
        m = m[(m["mean"] >= 10) & m["div"].notna()].copy()
        m["bin"] = div_bins(m["div"])
        rho, p = stats.spearmanr(m["div"], m["l2r"])
        rows.append(dict(genotype=g, n=len(m), spearman_l2r_div=round(rho, 4), p=p,
                         median_l2r_div0=round(m.l2r[m.bin == 0].median(), 4),
                         median_l2r_top=round(m.l2r[m.bin == m.bin.max()].median(), 4)))
        for b, sub in m.groupby("bin"):
            brow.append(dict(genotype=g, bin=int(b), n=len(sub), div_median=round(sub["div"].median(), 3),
                             median_l2r=round(sub.l2r.median(), 4),
                             q25=round(sub.l2r.quantile(0.25), 4), q75=round(sub.l2r.quantile(0.75), 4)))
    return pd.DataFrame(rows), pd.DataFrame(brow)


def figures(out, star, divt, bins, conc_b, inter_b, pc_b):
    fig, ax = plt.subplots(2, 3, figsize=(13.5, 8))
    # a: STAR unique and mismatch
    star = star.assign(geno=star.library.str.extract(r"^(D|P37|P55)")[0])
    for i, g in enumerate(GENOS):
        s = star[star.geno == g]
        ax[0, 0].scatter(np.full(len(s), i) + np.random.default_rng(1).uniform(-.15, .15, len(s)),
                         s.unique_pct, color=COL[g], s=14)
        ax[0, 0].hlines(s.unique_pct.median(), i - .3, i + .3, color="k")
    ax[0, 0].set_xticks(range(3), GENOS)
    ax[0, 0].set_ylabel("STAR uniquely mapped reads (%)")
    ax2 = ax[0, 0].twinx()
    ax2.plot(range(3), [star[star.geno == g].mismatch_rate_pct.median() for g in GENOS], "k^--", ms=7)
    ax2.set_ylabel("median mismatch rate per base (%) (triangles)")
    ax[0, 0].set_title("a  Mapping, 71 libraries (dots unique %, ▲ mismatch)", loc="left", fontsize=10)
    # b: divergence distribution
    for g in GENOS:
        x = divt[f"div_{g}"].dropna()
        ax[0, 1].hist(np.log10(x[x > 0]), bins=40, histtype="step", color=COL[g], lw=1.5,
                      label=f"{g}: {(x == 0).mean():.0%} of {len(x):,} genes have 0")
    ax[0, 1].set_xlabel("log10 hom-alt SNVs per kb covered exon (genes with >= 1)")
    ax[0, 1].set_ylabel("genes")
    ax[0, 1].legend(fontsize=8)
    ax[0, 1].set_title("b  Per-gene divergence from the P37 hap1 reference", loc="left", fontsize=10)
    # c,d: DE fraction by divergence bin
    for j, k in enumerate(TIMES):
        a = ax[0, 2] if j == 0 else ax[1, 0]
        for g, ls in [("D", "-"), ("P55", "-")]:
            own = bins[(bins.div_of == g) & (bins.de_of == g) & (bins.time == k)]
            ctl = bins[(bins.div_of == g) & (bins.de_of == "P37") & (bins.time == k)]
            a.plot(own.bin, own.de_frac, "o-", color=COL[g], label=f"{g} DE, binned by {g} divergence")
            a.plot(ctl.bin, ctl.de_frac, "s--", color=COL[g], alpha=.6, label=f"P37 DE, same genes")
        a.set_xticks(range(6), ["0", "Q1", "Q2", "Q3", "Q4", "Q5"])
        a.set_xlabel("divergence bin (0 = none; Q1-Q5 of non-zero)")
        a.set_ylabel(f"fraction DE at {k} (padj<0.05, |LFC|>=1)")
        a.set_title(f"{'c' if j == 0 else 'd'}  Drought-control DE vs divergence, {k}", loc="left", fontsize=10)
        a.legend(fontsize=7)
    # e: interaction
    for c, mk in [("a", "o"), ("b", "s"), ("c", "^")]:
        for k, ls in [("T3", "-"), ("T2", ":")]:
            s = inter_b[(inter_b.contrast == c) & (inter_b.time == k)]
            ax[1, 1].plot(s.bin, s.sig_frac, marker=mk, ls=ls, label=f"{c} {k}")
    ax[1, 1].set_xticks(range(6), ["0", "Q1", "Q2", "Q3", "Q4", "Q5"])
    ax[1, 1].set_xlabel("divergence bin (a, c: max of D, P55; b: P55)")
    ax[1, 1].set_ylabel("fraction padj < 0.05")
    ax[1, 1].set_title("e  Genotype x drought contrasts vs divergence", loc="left", fontsize=10)
    ax[1, 1].legend(fontsize=7, ncol=2)
    # f: positive control
    for g in ["D", "P55"]:
        s = pc_b[pc_b.genotype == g]
        ax[1, 2].errorbar(s.bin + (0.08 if g == "P55" else -0.08), s.median_l2r,
                          yerr=[s.median_l2r - s.q25, s.q75 - s.median_l2r], fmt="o-", color=COL[g],
                          capsize=2, label=f"{g}C / P37C")
    ax[1, 2].axhline(0, color="grey", lw=.8)
    ax[1, 2].set_xticks(range(6), ["0", "Q1", "Q2", "Q3", "Q4", "Q5"])
    ax[1, 2].set_xlabel("divergence bin of D or P55")
    ax[1, 2].set_ylabel("log2 control expression ratio vs P37 (median, IQR)")
    ax[1, 2].set_title("f  Control level vs P37 (bias-sensitive)", loc="left", fontsize=10)
    ax[1, 2].legend(fontsize=8)
    fig.tight_layout()
    fig.savefig(f"{out}/fig_refbias_genomewide.png", dpi=200)
    # concordance figure
    fig, ax = plt.subplots(1, 2, figsize=(10, 4))
    for g in ["D", "P55"]:
        for k, ls in [("T2", ":"), ("T3", "-")]:
            s = conc_b[(conc_b.genotype == g) & (conc_b.time == k)]
            ax[0].plot(s.bin, s.pearson_lfc, marker="o", ls=ls, color=COL[g], label=f"{g} vs P37 {k}")
            ax[1].plot(s.bin, s.de_jaccard, marker="o", ls=ls, color=COL[g], label=f"{g} vs P37 {k}")
    for a, yl in zip(ax, ["Pearson r of drought LFC with P37", "Jaccard of DE calls with P37"]):
        a.set_xticks(range(6), ["0", "Q1", "Q2", "Q3", "Q4", "Q5"])
        a.set_xlabel("divergence bin of D or P55")
        a.set_ylabel(yl)
        a.legend(fontsize=8)
    ax[0].set_title("a  LFC agreement with the reference accession", loc="left", fontsize=10)
    ax[1].set_title("b  DE-call agreement with the reference accession", loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(f"{out}/fig_refbias_concordance.png", dpi=200)


def main():
    agg, joint_path, counts_path, out = sys.argv[1:5]
    os.makedirs(out, exist_ok=True)
    genes, sites = load_agg(agg)
    divt, dsum = divergence_table(genes, sites)
    divt.index.name = "gene"
    divt.round(5).to_csv(f"{out}/gene_divergence.tsv.gz", sep="\t")
    dsum.to_csv(f"{out}/divergence_summary.tsv", sep="\t", index=False)
    de = load_de()
    pg, bins = per_genotype_tests(divt, de)
    pg.to_csv(f"{out}/de_vs_divergence_tests.tsv", sep="\t", index=False)
    bins.to_csv(f"{out}/de_vs_divergence_bins.tsv", sep="\t", index=False)
    conc, conc_b = concordance_tests(divt, de)
    conc.to_csv(f"{out}/lfc_concordance_tests.tsv", sep="\t", index=False)
    conc_b.to_csv(f"{out}/lfc_concordance_bins.tsv", sep="\t", index=False)
    joint = pd.read_csv(joint_path, sep="\t")
    it, it_b = interaction_tests(divt, joint)
    it.to_csv(f"{out}/interaction_vs_divergence_tests.tsv", sep="\t", index=False)
    it_b.to_csv(f"{out}/interaction_vs_divergence_bins.tsv", sep="\t", index=False)
    pc, pc_b = positive_control(divt, counts_path)
    pc.to_csv(f"{out}/positive_control_tests.tsv", sep="\t", index=False)
    pc_b.to_csv(f"{out}/positive_control_bins.tsv", sep="\t", index=False)
    star = pd.read_csv(f"{out}/star_mapping_71.tsv", sep="\t")
    figures(out, star, divt, bins, conc_b, it_b, pc_b)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 30)
    for name, t in [("divergence", dsum), ("DE vs div", pg), ("concordance", conc),
                    ("interaction", it), ("positive control", pc)]:
        print("==", name)
        print(t.to_string(index=False))


if __name__ == "__main__":
    main()
