#!/usr/bin/env python3
"""Before -> after values for the P37C_1_Rep3 exclusion (Q28.1).

"before" = the 72-library canonical outputs kept in analysis/exclude_P37C_1_Rep3/inclusive72/ (sensitivity);
"after"  = the canonical outputs now in analysis/ (71 libraries, primary). Every value is recomputed from the
saved tables with the same code on both sides, so a change is attributable to the exclusion (plus, where the
manuscript value was v1, the v1 -> v2 switch; see README §3).
Writes analysis/exclude_P37C_1_Rep3/before_after_computed.tsv (claim, metric, before, after, source).
"""
import gzip
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, spearmanr

R = Path(__file__).resolve().parents[2]
SNAP = R / "analysis/exclude_P37C_1_Rep3/inclusive72"
OUT = R / "analysis/exclude_P37C_1_Rep3/before_after_computed.tsv"
GEN = ["D", "P37", "P55"]


def path(rel, old):
    if not old:
        return R / rel
    p = SNAP / rel
    return p if p.exists() else Path(str(p) + ".gz")


def text(rel, old):
    p = path(rel, old)
    return gzip.open(p, "rt").read() if p.suffix == ".gz" else p.read_text()


def csv(rel, old, **kw):
    return pd.read_csv(io.StringIO(text(rel, old)), **kw)


def f(x, d=1):
    return f"{x:,.{d}f}" if isinstance(x, float) else f"{x:,}" if isinstance(x, (int, np.integer)) else str(x)


def lost_pairs():
    v1 = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/jcvi_AB__AB_homoeolog_pairs.tsv", sep="\t", header=None)
    v2 = pd.read_csv(R / "analysis/synteny_v2/jcvi_AB_v2/AB_homoeolog_pairs.tsv", sep="\t", header=None)
    return set(v1[0] + "|" + v1[1]) - set(v2[0] + "|" + v2[1])


def metrics(old):
    m = {}
    put = lambda claim, key, val, src: m.__setitem__((claim, key), (val, src))
    de = {g: csv(f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv", old) for g in GEN}
    src = "analysis/rna_v2/de_simple_v2/"
    put("—", "genes passing the expression filter (tested universe)", f(len(de["D"])), src)
    for g in GEN:
        x = de[g]
        for k in ["T0", "T1", "T2", "T3"]:
            p, l = x[f"padj_{k}"], x[f"lfc_{k}"]
            s = (p < 0.05) & (l.abs() >= 1)
            claim = {"T0": "C4", "T1": "D2/D3", "T2": "D2", "T3": "D1"}[k]
            put(claim, f"{g} {k} DE padj<0.05 & |LFC|>=1 (up/down)", f"{int(s.sum()):,} ({int((s & (l > 0)).sum()):,}/{int((s & (l < 0)).sum()):,})", src)
            put(claim, f"{g} {k} finite padj (tested)", f(int(p.notna().sum())), src)
            if k == "T0":
                n = int((p < 0.05).sum())
                put("C4", f"{g} T0 padj<0.05 (any LFC), % of finite padj", f"{n:,} / {int(p.notna().sum()):,} ({100 * n / p.notna().sum():.1f}%)", src)
        cc = x[[f"lfc_T{k}" for k in range(4)]][x[[f"padj_T{k}" for k in range(4)]].notna().all(axis=1)]
        put("C5", f"{g} Spearman r(T0,T1) of DE simple-effect LFC", f"{spearmanr(cc.lfc_T0, cc.lfc_T1)[0]:+.3f}", src + " (complete cases, as de_simple_v2.R)")
    p37 = de["P37"]
    st = p37[(p37.padj_T0 < 0.05) & (p37.padj_T1 < 0.05) & (np.sign(p37.lfc_T0) == np.sign(p37.lfc_T1))]
    put("T10/Q28.1", "P37 genes sig at T0 and T1 with the same sign (the '1,423' definition)", f(len(st)), src)

    # clock-phase rho (check3)
    c3 = csv("analysis/v09_reviewer_checks/check3_clock_phase_rho.tsv", old, sep="\t")
    for g in GEN:
        for k in ["T0", "T1", "T2", "T3"]:
            r = c3[(c3.line == g) & (c3.time == k)].iloc[0]
            put("C3", f"{g} {k} clock phase-rank vs LFC rho (p)", f"{r.rho:+.2f} ({r.p:.2g})", "analysis/v09_reviewer_checks/check3_clock_phase_rho.tsv")
    t23 = c3[c3.line.isin(GEN) & c3.time.isin(["T2", "T3"])]
    put("C3", "tef T2/T3 clock rho range (max p)", f"{t23.rho.min():+.2f} to {t23.rho.max():+.2f} (p <= {t23.p.max():.3f})", "check3")

    # sensitivity (D5, D2 rough)
    s2 = csv("analysis/sens_t2_diel/sens_T2_diel.csv", old)
    for _, r in s2.iterrows():
        put("D5/D2", f"{r.genotype} {r.time} excl harvest-sensitive set % change",
            f"{r.excl_harvest_set:,} ({100 * (r.excl_harvest_set - r['all']) / r['all']:+.1f}%)", "analysis/sens_t2_diel/sens_T2_diel.csv")
        put("D2", f"{r.genotype} {r.time} rough artefact-adjusted % change",
            f"{r.rough_adjusted:,} ({100 * (r.rough_adjusted - r['all']) / r['all']:+.1f}%)", "analysis/sens_t2_diel/sens_T2_diel.csv")
    put("D5", "harvest-sensitive set (union of T0 DE)", f(len(text("analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt", old).split())), "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt")
    sp = csv("analysis/sens_p37/sensitivity_P37_signature.csv", old)
    for _, r in sp[(sp.analysis == "DE") & (sp.time == "T3")].iterrows():
        put("D5", f"{r.genotype} T3 DE excl 1,423-gene diel set", f"{r.excl_n:,} ({100 * (r.excl_n - r.all_n) / r.all_n:+.1f}%)", "analysis/sens_p37/sensitivity_P37_signature.csv")

    # t8 (D4)
    t8 = csv("analysis/t8_de_scale/t8_diagnostics.csv", old)
    for _, r in t8.iterrows():
        put("D4", f"{r.genotype} T3 lfcThreshold=1 / TMM refit / dispersion median (v1 style)",
            f"{r.n_lfcThr1:,} / {r.n_TMM:,} ({100 * (r.n_TMM - r.n_filter) / r.n_filter:+.1f}%) / {r.disp_median}", "analysis/t8_de_scale/t8_diagnostics.csv")

    # T1 lean (D3, F6) from followups_report
    fr = text("analysis/ecurv/followups_report.txt", old)
    for g in GEN:
        mm = re.search(rf"  {g} +all T3-DE: median lean ([+-][\d.]+) \(([\d.]+)% >0\) vs non-DE background ([+-][\d.]+) \(([\d.]+)%\) \| Wilcoxon p (\S+)", fr)
        put("D3", f"{g} T1 lean of T3-DE genes vs background (Wilcoxon p)", f"{mm.group(2)}% vs {mm.group(4)}% (p {mm.group(5)})", "analysis/ecurv/followups_report.txt")
    mm = re.search(r"curvula +median lean ([+-][\d.]+), ([\d.]+)% leaning", fr)
    if mm:
        put("F6", "curvula T1 lean within conserved T3 triplets", f"{mm.group(2)}%", "analysis/ecurv/followups_report.txt")
    bgn = {}
    for g in GEN:
        x = de[g]
        t3 = (x.padj_T3 < 0.05) & (x.lfc_T3.abs() >= 1)
        bgn[g] = int((x.padj_T3.notna() & (x.padj_T3 >= 0.05) & x.lfc_T1.notna()).sum())
    put("D3", "background n (T3 padj >= 0.05, finite T1 LFC) D / P37 / P55", " / ".join(f(bgn[g]) for g in GEN), src)

    # HEB pooled + control-only (check7, v2-lost removed)
    c7 = csv("analysis/v09_reviewer_checks/check7_baseline_heb.tsv", old, sep="\t")
    for _, r in c7.iterrows():
        put("E1", f"{r.variant} {r.pairs} |dev|>={r.dev_thr:.2f}: toward A / n (tested, biased)",
            f"{r.toward_A:,}/{r.n:,} = {r.pct_A:.2f}% [{r.ci_lo:.2f}, {r.ci_hi:.2f}], binom P {r.binom_p:.2g} (tested {r.tested:,}, biased {r.biased:,})",
            "analysis/v09_reviewer_checks/check7_baseline_heb.tsv")
    # E3/E4/E6 P3 simple effects (v2-lost removed)
    lost = lost_pairs()
    for g in GEN:
        d = csv(f"analysis/heb_inputs/P3_simple_{g}.csv", old)
        d = d[~d.pair.isin(lost) & d.p_T0.notna()]
        for k in ["T0", "T1", "T2", "T3"]:
            sg = d[f"padj_{k}"] < 0.05
            put("E3/E4", f"{g} {k} ratio-shifted pairs (% of tested), toward A",
                f"{int(sg.sum()):,} ({100 * sg.mean():.1f}%) of {len(d):,}; toward A {100 * (d.loc[sg, f'coef_{k}'] > 0).mean():.1f}%", "analysis/heb_inputs/P3_simple_*.csv")
        put("E4", f"{g} Spearman r(T0,T1) of P3 coefficients", f"{spearmanr(d.coef_T0, d.coef_T1)[0]:+.4f}", "analysis/heb_inputs/P3_simple_*.csv")
        dd = csv(f"analysis/heb_inputs/P3_simple_{g}.csv", old)
        s = dd[(dd.padj_T3 < 0.05) & dd.coef_T3.notna()].coef_T3.values
        rng = np.random.default_rng(20261005)
        b = [np.median(rng.choice(s, len(s))) for _ in range(1000)]
        lo, hi = np.percentile(b, [2.5, 97.5])
        put("E6", f"{g} median T3 logit change [boot 95% CI], frac>0, median |change|",
            f"{np.median(s):+.2f} [{lo:+.2f}, {hi:+.2f}], {np.mean(s > 0):.3f}, {np.median(abs(s)):.2f}", "v0.6_log E6 code on P3_simple_*.csv")
    c4b = csv("analysis/v09_reviewer_checks/check4b_e3_dropoff.tsv", old, sep="\t")
    c4a = csv("analysis/v09_reviewer_checks/check4a_e3_noharvest.tsv", old, sep="\t")
    allA = pd.concat([c4a.pct_A, c4b.pct_A])
    put("E3", "toward-A range across no-harvest-flag and off-flowcell refits",
        f"{allA.min():.1f}-{allA.max():.1f}%", "check4a/check4b")
    pp = c4b[c4b.variant.str.startswith("P37_drop_P37_3")]
    put("E3", "P37 T3 shifted pairs when one drought replicate is dropped", f"{pp.n_sig.min():,}-{pp.n_sig.max():,}", "check4b")
    for _, r in c4b.iterrows():
        put("E3", f"check4b {r.variant} T3 shifted (toward A)", f"{r.n_sig:,} of {r.tested:,} ({r.pct_A:.1f}% A)", "check4b")
    # E5 threshold table
    th = csv("analysis/figures_draft/t7_heb_threshold_sensitivity.tsv", old, sep="\t")
    cl = th[th.subset == "clean"]
    put("E5", "clean-pair toward-A range over |dev| 0-0.25 (pairs at 0 / 0.25)",
        f"{100 * cl.share_toward_A.min():.1f}-{100 * cl.share_toward_A.max():.1f}% ({cl.pairs.iloc[0]:,} -> {cl.pairs.iloc[-1]:,})", "analysis/figures_draft/t7_heb_threshold_sensitivity.tsv")
    # E7 atlas definition
    sp7 = csv("analysis/t5_same_definition/sig_pooled_pctB.csv", old)
    for st in ["all", "matched"]:
        x = sp7[(sp7.set == st) & sp7.scope.isin(["control_all12", "control_noT0C"])]
        put("E7", f"atlas definition, well-watered scopes, {st} pairs: %B range; pair-boot CI range",
            f"{x.pct_B.min():.2f}-{x.pct_B.max():.2f}%; {x.pairboot_lo.min():.2f}-{x.pairboot_hi.max():.2f}", "analysis/t5_same_definition/sig_pooled_pctB.csv")
    tl = csv("analysis/t5_same_definition/sign_tally_pctB.csv", old)
    r = tl[(tl.source == "ours") & (tl.metric == "tpm") & (tl.set == "matched") & (tl.scope == "control_all12")].iloc[0]
    put("E7", "mean-TPM sign tally, matched pairs, control_all12", f"{r.pct_B:.2f}% B [{r.pairboot_lo:.2f}, {r.pairboot_hi:.2f}]", "analysis/t5_same_definition/sign_tally_pctB.csv")
    r = tl[(tl.source == "ours") & (tl.metric == "tpm") & (tl.set == "all") & (tl.scope == "control_all12")].iloc[0]
    put("E7", "mean-TPM sign tally, all pairs, control_all12", f"{r.pct_B:.2f}% B", "analysis/t5_same_definition/sign_tally_pctB.csv")
    pg = csv("analysis/t5_same_definition/sig_per_group.csv", old)
    r = pg[(pg.variant == "V1_lib_copy") & (pg.set == "all") & (pg.group == "P37C_T1")]
    if len(r):
        put("E7", "P37C_T1 group: significant calls (% B), V1 all pairs", f"{int(r.sig.iloc[0]):,} ({r.pct_B.iloc[0]:.2f}%)", "sig_per_group.csv")

    # cross-species (F2) and F7
    cs = csv("analysis/ecurv/cross_species_triplets.csv", old)
    for _, r in cs[cs.time.isin(["T2", "T3"])].iterrows():
        put("F2", f"{r.genotype} {r.time} rho E~A / E~B (n triplets)", f"{r.r_EA:.3f} / {r.r_EB:.3f} (n {r.n:,})", "analysis/ecurv/cross_species_triplets.csv")
    t3 = cs[cs.time == "T3"]
    for _, r in t3.iterrows():
        n = int(r.n_closer_test); k = int(round(r.frac_A_closer * n)); bt = binomtest(k, n)
        ci = bt.proportion_ci()
        put("F7", f"{r.genotype} curvula-like copy = A at T3", f"{100 * r.frac_A_closer:.1f}% (n {n:,}; binom P {bt.pvalue:.3g}; CI {100 * ci.low:.1f}-{100 * ci.high:.1f})", "analysis/ecurv/cross_species_triplets.csv")
    c1 = csv("analysis/v09_reviewer_checks/check1_cross_species_rho.tsv", old, sep="\t")
    put("F2", "rho E~A without E_3_Rep3, D / P37 / P55", " / ".join(f"{v:.3f}" for v in c1.rho_EA_without), "check1")
    c2 = csv("analysis/v09_reviewer_checks/check2_tef_tef_rho.tsv", old, sep="\t")
    tt = c2[~c2.pair.str.startswith("curvula") & c2.pair.str.contains("-")]
    put("F2", "tef-tef rho range (n triplets)", f"{tt[['rho_A', 'rho_B']].min().min():.2f}-{tt[['rho_A', 'rho_B']].max().max():.2f} (n {tt.n.iloc[0]:,})", "check2")
    c9 = csv("analysis/v09_reviewer_checks/check9_loo_T3.tsv", old, sep="\t")
    tef = c9[c9.line.isin(GEN)]; cur = c9[c9.line == "curvula"]
    put("F2", "rho E~A D across curvula single omissions", f"{cur.rhoEA_D.min():.2f}-{cur.rhoEA_D.max():.2f}", "check9")
    put("F3/F10", "T3 conserved across tef / curvula single omissions", f"{tef.n.min():,}-{tef.n.max():,} / {cur.n.min():,}-{cur.n.max():,}", "check9")
    w = c9.iloc[1:]
    put("F10", "LOO: WRKY all-triplet lost (padj>=0.05) in n of 24 (range)", f"{int((w.IPR003657_up_all >= 0.05).sum())} ({w.IPR003657_up_all[w.IPR003657_up_all >= 0.05].min():.3f}-{w.IPR003657_up_all.max():.2f})", "check9")
    put("F10", "LOO: HSF all-triplet max padj / photosynthesis max padj", f"{w.IPR000232_up_all.max():.3g} / {w['GO:0015979_down_all'].max():.3g}", "check9")
    put("F3", "T3 conserved with / without E_3_Rep3", f"{int(c1.shape[0] and csv('analysis/v09_reviewer_checks/check1_conserved_T3.tsv', old, sep=chr(9)).n.iloc[0]):,} / {int(csv('analysis/v09_reviewer_checks/check1_conserved_T3.tsv', old, sep=chr(9)).n.iloc[1]):,}", "check1")
    c5 = csv("analysis/v09_reviewer_checks/check5_closer_null.tsv", old, sep="\t")
    put("F7", "permutation null mean range; P37 perm P", f"{c5.null_mean.min():.1f}-{c5.null_mean.max():.1f}%; {c5[c5.genotype == 'P37'].p_perm.iloc[0]:.3f}", "check5")
    c6 = csv("analysis/v09_reviewer_checks/check6_c6_retention.tsv", old, sep="\t")
    for _, r in c6.iterrows():
        put("C6", f"{r.genotype} T2 fcadj: baseline -> fcadj, same-sign retained", f"{r.baseline:,} -> {r.fcadj:,}; {r.overlap_same_sign:,} ({r.overlap_pct:.1f}%)", "check6")

    # conserved sets and enrichments (robustness_terms + robustness.txt)
    rb = text("analysis/run_confounding/robustness.txt", old)
    for lab in ["baseline >=2 of D,P37,P55", "D and P55 both (P37 T2 excluded)"]:
        for k in ["T2", "T3"]:
            mm = re.search(re.escape(lab) + rf"\s+{k}: conserved\s+(\d+) \(up (\d+) / down (\d+)\); flagged (\d+); no-flag (\d+) \(up (\d+) / down (\d+)\)", rb)
            if mm:
                put("F3/F10", f"{lab} {k}: conserved (up/down); flagged; no-flag (up/down)",
                    f"{mm.group(1)} ({mm.group(2)}/{mm.group(3)}); {mm.group(4)}; {mm.group(5)} ({mm.group(6)}/{mm.group(7)})", "analysis/run_confounding/robustness.txt")
    mm = re.search(r"overlap baseline vs D&P55-only: (\d+) shared; (\d+) baseline-only", rb)
    put("F10", "T2 baseline-only triplets (need P37)", mm.group(2), "robustness.txt")
    tr = csv("analysis/run_confounding/robustness_terms.tsv", old, sep="\t")
    def term(var, t, d, bg, tid):
        x = tr[(tr.variant == var) & (tr.time == t) & (tr.dir == d) & (tr.bg == bg) & (tr.term == tid)]
        return f"x{x.fold.iloc[0]:.1f} padj {x.padj.iloc[0]:.2g} (k {x.k.iloc[0]}/n {x.n.iloc[0]}, N {x.N.iloc[0]:,})" if len(x) else "n/a"
    for var in ["baseline >=2 of D,P37,P55", "D and P55 both (P37 T2 excluded)"]:
        for bg in ["all", "noHarvestFlag"]:
            put("F4/F10", f"{var} T2 up {bg} PPM IPR001932", term(var, "T2", "up", bg, "IPR001932"), "robustness_terms.tsv")
    for bg in ["all", "noHarvestFlag"]:
        for tid, nm in [("IPR003657", "WRKY"), ("IPR000232", "HSF")]:
            put("F4/F8", f"baseline T3 up {bg} {nm}", term("baseline >=2 of D,P37,P55", "T3", "up", bg, tid), "robustness_terms.tsv")
        put("F4", f"baseline T3 down {bg} photosynthesis GO:0015979", term("baseline >=2 of D,P37,P55", "T3", "down", bg, "GO:0015979"), "robustness_terms.tsv")
    for var in tr.variant.unique():
        if var.startswith("D and P55") and "T3" in set(tr[tr.variant == var].time):
            put("F10", f"{var} T3 up all WRKY", term(var, "T3", "up", "all", "IPR003657"), "robustness_terms.tsv")
    # all conserved enrichment csvs: focal T2/T3 terms (P37-inclusive set, conserved_drought.R)
    for lab in ["T2_up_all", "T2_up_noHarvestFlag", "T3_up_all", "T3_up_noHarvestFlag"]:
        e = csv(f"analysis/ecurv/conserved_enrich_{lab}.csv", old)
        for tid in ["IPR001932", "IPR003657", "IPR000232", "IPR003441", "IPR017930"]:
            x = e[e.id == tid]
            if len(x):
                put("F4/F8/F9", f"conserved_enrich_{lab} {tid}", f"x{x.fold.iloc[0]:.1f} padj {x.padj.iloc[0]:.2g}", f"analysis/ecurv/conserved_enrich_{lab}.csv")
    cr = text("analysis/ecurv/conserved_report.txt", old)
    mm = re.search(r"tested in curvula and all genotypes: (\d+) \| harvest-flagged: (\d+)", cr)
    put("F3/F4", "triplets tested in curvula and all genotypes; harvest-flagged", f"{int(mm.group(1)):,}; {int(mm.group(2)):,} (no-flag bg {int(mm.group(1)) - int(mm.group(2)):,})", "analysis/ecurv/conserved_report.txt")
    # divergent (F5) and gene-model sensitivity (F7 Holm, GM6)
    sv = csv("analysis/gene_model_evidence/sensitivity.tsv", old, sep="\t")
    for _, r in sv.iterrows():
        if r.claim.startswith(("447 divergent", "F7")):
            put("F5/F7/GM6", f"{r.claim} [{r.variant}]", f"{r.k}/{r.n} = {r.effect} (CI {r.ci95}; p {r.p}; Holm {r.padj})", "analysis/gene_model_evidence/sensitivity.tsv")
    fu = re.search(r"conserved T3 triplets: (\d+) \| with HEB test in >=2 genotypes: (\d+) \| ratio shift in >=2 genotypes, same direction: (\d+)", fr)
    put("F5", "conserved T3; HEB-testable; divergent", f"{fu.group(1)}; {fu.group(2)}; {fu.group(3)}", "analysis/ecurv/followups_report.txt")
    dv = text("analysis/ecurv/divergent_report.txt", old).splitlines()[0]
    put("F5", "divergent enrichment", dv.strip(), "analysis/ecurv/divergent_report.txt")
    # markers (D6) from stress_index_report: dehydrin T3 range
    si = text("analysis/ecurv/stress_index_report.txt", old)
    blk = si.split("dehydrin")[1].split("\n\n")[0] if "dehydrin" in si else ""
    v = [float(x) for x in re.findall(r"T3 ([+-][\d.]+)", blk)]
    if v:
        put("D6", "dehydrin median T3 LFC range (4 lines)", f"{min(v):+.2f} to {max(v):+.2f}", "analysis/ecurv/stress_index_report.txt")
    return m


def main():
    a, b = metrics(True), metrics(False)
    rows = []
    for k in list(dict.fromkeys(list(a) + list(b))):
        ov, ns = a.get(k, ("—", ""))[0], b.get(k, ("—", ""))
        rows.append(dict(claim=k[0], metric=k[1], before_72=ov, after_71=ns[0], changed="yes" if ov != ns[0] else "", source=ns[1]))
    df = pd.DataFrame(rows)
    df.to_csv(OUT, sep="\t", index=False)
    print(f"{len(df)} metrics, {int((df.changed == 'yes').sum())} changed -> {OUT.relative_to(R)}")


if __name__ == "__main__":
    main()
