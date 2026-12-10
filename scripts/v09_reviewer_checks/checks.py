#!/usr/bin/env python3
"""v0.9 Reviewer-2/3 checks (2026-10-05). Writes analysis/v09_reviewer_checks/.

Checks (numbering = analysis/v09_reviewer_checks/README.md):
 1 cross-species rho and conserved T3 set without E_3_Rep3      6 C6 P37 T2 retention arithmetic
 2 tef-tef T3 rho on the same triplets                           7 baseline HEB, control libraries only (R output)
 3 clock-phase rho T0-T3, tef + curvula                          8 T2 enrichment with T2-specific backgrounds
 4 A:B ratio-shift (E3) robustness (4a here, 4b R output)        9 T3 leave-one-library-out stability
 5 expression-matched null for P(A closer) (F7)
Inputs are local only. DESeq2/GLM refits: refit_v09.R, heb_v09.R (same folder).
"""
import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest, hypergeom, spearmanr

R = Path(__file__).resolve().parents[2]
OUT = R / "analysis/v09_reviewer_checks"
GEN = ["D", "P37", "P55"]
K = ["T0", "T1", "T2", "T3"]

_spec = importlib.util.spec_from_file_location("robustness", R / "scripts/run_confounding/robustness.py")
rob = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(rob)

# clock panel, identical to scripts/hap1_pipeline/clock_phase.R (fixed before looking at expression)
PANEL = [("Teff1H8A_17610", "CCA1/LHY", 1), ("Teff1H8B_16760", "CCA1/LHY", 1), ("Teff1H4A_12950", "PRR73", 2),
         ("Teff1H4B_12970", "PRR73", 2), ("Teff1H5A_00120", "PRR37", 3), ("Teff1H5B_00370", "PRR37", 3),
         ("Teff1H2A_21120", "PRR95", 4), ("Teff1H2B_19230", "PRR95", 4), ("Teff1H6A_04470", "PRR59-like", 4),
         ("Teff1H6B_03330", "PRR59-like", 4), ("Teff1H1A_13410", "TOC1/PRR1", 5), ("Teff1H1B_13370", "TOC1/PRR1", 5),
         ("Teff1H3A_11740", "GI", 5), ("Teff1H3B_11400", "GI", 5), ("Teff1H3A_19880", "ELF3", 6),
         ("Teff1H3B_19970", "ELF3", 6), ("Teff1H3A_44970", "LUX", 6), ("Teff1H3B_44330", "LUX", 6),
         ("Teff1H6A_18520", "ELF4-like", 6), ("Teff1H6B_16300", "ELF4-like", 6)]

log = []


def say(s=""):
    log.append(s)
    print(s)


# ---------------------------------------------------------------- pure helpers (tested)
def sig(p, l):
    """padj < 0.05 and |LFC| >= 1 (project DE rule); NA -> False."""
    return p.notna() & (p < 0.05) & (l.abs() >= 1)


def aligned(tri, tab, col):
    return tab[col].reindex(tri).to_numpy(dtype=float)


def tested_all_three(le, pe, la, pa, lb, pb):
    """ecurv_de_compare.R `ok`: finite LFC and non-NA padj for curvula, A and B."""
    ok = np.isfinite(le) & np.isfinite(la) & np.isfinite(lb)
    return ok & ~np.isnan(pe) & ~np.isnan(pa) & ~np.isnan(pb)


def closer_a(le, la, lb):
    return np.abs(la - le) < np.abs(lb - le)


def retention(sig_base, sig_new, lfc_base, lfc_new):
    """(count ratio, same-sign overlap share) of baseline DE calls; robustness.py defines 'retained' as the latter."""
    nb = int(sig_base.sum())
    same = sig_base & sig_new & (np.sign(lfc_base) == np.sign(lfc_new))
    return int(sig_new.sum()) / nb, int(same.sum()) / nb


def matched_null(a_high, high_closer, bins, n_perm=10000, seed=1):
    """Null for P(A closer) given only expression asymmetry.

    Each triplet has: a_high (A copy has the higher baseMean) and high_closer (the higher-expressed copy is the
    one closer to curvula). Observed A-closer = (a_high == high_closer). Under the null, which copy is closer
    depends on expression, not subgenome: permute high_closer among triplets within expression bins.
    Returns (array of null A-closer shares, observed share)."""
    rng = np.random.default_rng(seed)
    a_high = np.asarray(a_high, bool); hc = np.asarray(high_closer, bool); bins = np.asarray(bins)
    obs = float(np.mean(a_high == hc))
    groups = [np.flatnonzero(bins == b) for b in np.unique(bins)]
    null = np.empty(n_perm)
    perm = hc.copy()
    for i in range(n_perm):
        for g in groups:
            perm[g] = rng.permutation(hc[g])
        null[i] = np.mean(a_high == perm)
    return null, obs


def enrich_counts(bg_genes, set_genes, ann, ids):
    """One-sided hypergeometric as robustness.enrich, returning k, n, K, N, fold, p, padj (BH over terms K>=5)."""
    bgg, sg = set(bg_genes), set(set_genes) & set(bg_genes)
    N, n = len(bgg), len(sg)
    a = ann[ann["gene"].isin(bgg)]
    terms = a.groupby("id")["gene"].apply(set)
    terms = terms[terms.apply(len) >= 5]
    Kt = terms.apply(len)
    kt = terms.apply(lambda x: len(x & sg))
    p = pd.Series(hypergeom.sf(kt - 1, N, Kt, n), index=terms.index)
    padj = pd.Series(rob.bh(p.values), index=terms.index)
    out = {}
    for i in ids:
        k_, K_ = int(kt.get(i, 0)), int(Kt.get(i, 0))
        out[i] = dict(k=k_, n=n, K=K_, N=N, fold=(k_ / n) / (K_ / N) if n and K_ else np.nan,
                      p=float(p.get(i, np.nan)), padj=float(padj.get(i, np.nan)))
    return out


# ---------------------------------------------------------------- data
def load():
    tri, ann, harvT = rob.load()
    ec0 = pd.read_csv(R / "analysis/ecurv/DE_simple_Ecurvula.csv").set_index("gene")
    td0 = {g: pd.read_csv(R / f"analysis/rna_v2/de_simple_v2/DE_simple_{g}.csv").set_index("gene") for g in GEN}
    return tri, ann, harvT, ec0, td0


def t0_flag(ec):
    """Curvula baseline flag: genes DE at T0 (padj < 0.05, |LFC| >= 1)."""
    return set(ec.index[(ec["padj_T0"] < 0.05) & (ec["lfc_T0"].abs() >= 1)])


def conserved_count(tri, ann, harvT, ec, td, k, terms=None, flag_ec=None):
    """Conserved set via robustness.conserved (>=2 of 3 genotypes, curvula sig, T3-tested universe).

    The curvula T0 flag comes from flag_ec (default: ec itself, i.e. recomputed from the refit, as in
    run_confounding/robustness.py). Dropping a T3 library still moves T0 padj through shared size factors
    and dispersions, so the two conventions give different no-flag sets (Q26.5)."""
    ec_flag = t0_flag(ec if flag_ec is None else flag_ec)
    cons, le, tested, flag = rob.conserved(tri, ec, td, k, GEN, 2, harvT, ec_flag)
    res = dict(n=int(cons.sum()), up=int((cons & (le > 0)).sum()), down=int((cons & (le < 0)).sum()),
               noflag=int((cons & ~flag).sum()))
    for d, s in [("up", cons & (le > 0)), ("down", cons & (le < 0))]:
        for bgname, ss, bg in [("all", s, tested), ("noflag", s & ~flag, tested & ~flag)]:
            for t in (terms or {}).get(d, []):
                e = enrich_counts(tri["teffA"][bg], tri["teffA"][ss], ann, [t])[t]
                res[f"{t}_{d}_{bgname}"] = e["padj"]
    return res


def cross_rho(tri, ec, td):
    rows = []
    for g in GEN:
        t = td[g]
        la, pa = aligned(tri["teffA"], t, "lfc_T3"), aligned(tri["teffA"], t, "padj_T3")
        lb, pb = aligned(tri["teffB"], t, "lfc_T3"), aligned(tri["teffB"], t, "padj_T3")
        le, pe = aligned(tri["ecurv"], ec, "lfc_T3"), aligned(tri["ecurv"], ec, "padj_T3")
        ok = tested_all_three(le, pe, la, pa, lb, pb)
        rows.append(dict(genotype=g, n=int(ok.sum()), rho_EA=spearmanr(le[ok], la[ok])[0],
                         rho_EB=spearmanr(le[ok], lb[ok])[0]))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- checks
def check1_2(tri, ann, harvT, ec0, td0):
    ecd = pd.read_csv(OUT / "refit/DE_dropE33_Ecurvula.csv").set_index("gene")
    say("== check 1: cross-species T3 rho and conserved T3 set, with / without E_3_Rep3 ==")
    say(f"curvula T3 DE (padj<0.05 & |LFC|>=1): baseline {int(sig(ec0['padj_T3'], ec0['lfc_T3']).sum())} -> "
        f"drop E_3_Rep3 only {int(sig(ecd['padj_T3'], ecd['lfc_T3']).sum())}")
    a, b = cross_rho(tri, ec0, td0), cross_rho(tri, ecd, td0)
    m = a.merge(b, on="genotype", suffixes=("_with", "_without"))
    for _, r in m.iterrows():
        say(f"  {r.genotype:4s} with E_3_Rep3: n {r.n_with} rho E~A {r.rho_EA_with:.3f} E~B {r.rho_EB_with:.3f} | "
            f"without: n {r.n_without} rho E~A {r.rho_EA_without:.3f} E~B {r.rho_EB_without:.3f}")
    m.to_csv(OUT / "check1_cross_species_rho.tsv", sep="\t", index=False)
    T = {"up": ["IPR003657", "IPR000232"], "down": ["GO:0015979"]}
    rows = []
    for lab, ec in [("with E_3_Rep3", ec0), ("without E_3_Rep3", ecd)]:
        c = conserved_count(tri, ann, harvT, ec, td0, "T3", T)
        rows.append(dict(variant=lab, **c))
        say(f"  conserved T3 {lab}: {c['n']} (up {c['up']} / down {c['down']}; no-flag {c['noflag']}); "
            f"WRKY padj all {c['IPR003657_up_all']:.2g} / no-flag {c['IPR003657_up_noflag']:.2g}; "
            f"HSF {c['IPR000232_up_all']:.2g} / {c['IPR000232_up_noflag']:.2g}; "
            f"photosynthesis {c['GO:0015979_down_all']:.2g} / {c['GO:0015979_down_noflag']:.2g}")
    pd.DataFrame(rows).to_csv(OUT / "check1_conserved_T3.tsv", sep="\t", index=False)

    say("\n== check 2: tef-tef T3 rho on the same triplets (tested in curvula + all three genotypes) ==")
    le, pe = aligned(tri["ecurv"], ec0, "lfc_T3"), aligned(tri["ecurv"], ec0, "padj_T3")
    L, ok = {}, np.ones(len(tri), bool)
    for g in GEN:
        for c in "AB":
            L[g, c] = aligned(tri[f"teff{c}"], td0[g], "lfc_T3")
            ok &= np.isfinite(L[g, c]) & ~np.isnan(aligned(tri[f"teff{c}"], td0[g], "padj_T3"))
    ok &= np.isfinite(le) & ~np.isnan(pe)
    say(f"  common triplets: {int(ok.sum())}")
    rows = []
    for g1, g2 in [("D", "P37"), ("D", "P55"), ("P37", "P55")]:
        rA = spearmanr(L[g1, "A"][ok], L[g2, "A"][ok])[0]
        rB = spearmanr(L[g1, "B"][ok], L[g2, "B"][ok])[0]
        rP = spearmanr(np.r_[L[g1, "A"][ok], L[g1, "B"][ok]], np.r_[L[g2, "A"][ok], L[g2, "B"][ok]])[0]
        rows.append(dict(pair=f"{g1}-{g2}", n=int(ok.sum()), rho_A=rA, rho_B=rB, rho_pooled=rP))
        say(f"  {g1}-{g2}: A {rA:.3f}  B {rB:.3f}  pooled {rP:.3f}")
    for g in GEN:
        rA = spearmanr(le[ok], L[g, "A"][ok])[0]; rB = spearmanr(le[ok], L[g, "B"][ok])[0]
        rows.append(dict(pair=f"curvula-{g}", n=int(ok.sum()), rho_A=rA, rho_B=rB, rho_pooled=np.nan))
        say(f"  curvula-{g} (same triplets): A {rA:.3f}  B {rB:.3f}")
    for g in GEN:
        r = spearmanr(L[g, "A"][ok], L[g, "B"][ok])[0]
        rows.append(dict(pair=f"{g} A-B", n=int(ok.sum()), rho_A=r, rho_B=np.nan, rho_pooled=np.nan))
        say(f"  within {g}, A vs B copy: {r:.3f}")
    pd.DataFrame(rows).to_csv(OUT / "check2_tef_tef_rho.tsv", sep="\t", index=False)


def check3(tri, ec0, td0):
    say("\n== check 3: clock phase rank vs drought-control LFC (20-gene C3 panel; curvula via triplets) ==")
    pn = pd.DataFrame(PANEL, columns=["gene", "name", "phase"])
    m = pd.concat([tri[["ecurv", "teffA"]].rename(columns={"teffA": "gene"}),
                   tri[["ecurv", "teffB"]].rename(columns={"teffB": "gene"})])
    cp = pn.merge(m, on="gene").drop_duplicates("ecurv")
    say(f"  curvula panel: {len(cp)} genes ({', '.join(cp['name'] + ':' + cp['phase'].astype(str))})")
    rows = []
    for g, tab, genes, ph in [(g, td0[g], pn["gene"], pn["phase"]) for g in GEN] + [("curvula", ec0, cp["ecurv"], cp["phase"])]:
        cells = []
        for k in K:
            l = tab[f"lfc_{k}"].reindex(genes).to_numpy(float); okk = np.isfinite(l)
            rho, p = spearmanr(ph.to_numpy()[okk], l[okk])
            rows.append(dict(line=g, time=k, n=int(okk.sum()), rho=rho, p=p))
            cells.append(f"{k} {rho:+.2f} (p {p:.1g}, n {okk.sum()})")
        say(f"  {g:8s} " + " | ".join(cells))
    pd.DataFrame(rows).to_csv(OUT / "check3_clock_phase_rho.tsv", sep="\t", index=False)


def check4a():
    say("\n== check 4a: E3 T3 ratio shifts, excluding harvest-sensitive genes (D5 set, 6,152) ==")
    harv = set((R / "analysis/sens_t2_diel/harvest_sensitive_T0DE_union.txt").read_text().split())
    v1 = pd.read_csv(R / "analysis/genome_publication/rna_annotation_impact/inputs/jcvi_AB__AB_homoeolog_pairs.tsv", sep="\t", header=None)
    v2 = pd.read_csv(R / "analysis/synteny_v2/jcvi_AB_v2/AB_homoeolog_pairs.tsv", sep="\t", header=None)
    lost = set(v1[0] + "|" + v1[1]) - set(v2[0] + "|" + v2[1])
    rows = []
    for g in GEN:
        d = pd.read_csv(R / f"analysis/heb_inputs/P3_simple_{g}.csv")
        d = d[~d["pair"].isin(lost) & d["p_T0"].notna()]
        ab = d["pair"].str.split("|", expand=True)
        flag = ab[0].isin(harv) | ab[1].isin(harv)
        for lab, s in [("all (E3)", np.ones(len(d), bool)), ("no harvest-flag", ~flag.to_numpy())]:
            x = d[s]; sg = x["padj_T3"] < 0.05; tA = int((x.loc[sg, "coef_T3"] > 0).sum()); n = int(sg.sum())
            ci = binomtest(tA, n).proportion_ci() if n else None
            rows.append(dict(genotype=g, set=lab, tested=len(x), n_sig=n, pct_sig=100 * n / len(x), toward_A=tA,
                             pct_A=100 * tA / n, ci_lo=100 * ci.low, ci_hi=100 * ci.high))
            say(f"  {g:4s} {lab:16s} tested {len(x):5d} | T3 sig {n:5d} ({100 * n / len(x):.1f}%) | toward A {tA} "
                f"({100 * tA / n:.1f}%, CI {100 * ci.low:.1f}-{100 * ci.high:.1f})")
    pd.DataFrame(rows).to_csv(OUT / "check4a_e3_noharvest.tsv", sep="\t", index=False)
    say("  (BH as in the original files; exclusion is a subset, not a re-adjustment)")
    return lost


def check4b_7(lost):
    hd = OUT / "heb"
    if not (hd / "check4b_p3_dropoff.csv").exists():
        say("\n[check 4b/7: heb_v09.R output missing]")
        return
    say("\n== check 4b: E3 T3 after dropping off-flowcell libraries (GLM refit; v2-lost pairs removed) ==")
    rows = []
    for f in sorted(hd.glob("P3_T3_*.csv")):
        d = pd.read_csv(f); d = d[~d["pair"].isin(lost) & d["p_T3"].notna()]
        sg = d["padj_T3"] < 0.05; n = int(sg.sum()); tA = int((d.loc[sg, "coef_T3"] > 0).sum())
        ci = binomtest(tA, n).proportion_ci()
        lab = f.stem.replace("P3_T3_", "")
        rows.append(dict(variant=lab, tested=len(d), n_sig=n, pct_sig=100 * n / len(d), toward_A=tA, pct_A=100 * tA / n,
                         ci_lo=100 * ci.low, ci_hi=100 * ci.high))
        say(f"  {lab:28s} tested {len(d):5d} | T3 sig {n:5d} ({100 * n / len(d):.1f}%) | toward A {100 * tA / n:.1f}% "
            f"(CI {100 * ci.low:.1f}-{100 * ci.high:.1f})")
    pd.DataFrame(rows).to_csv(OUT / "check4b_e3_dropoff.tsv", sep="\t", index=False)

    say("\n== check 7: baseline HEB (P2, simulation null), pooled vs control-only (v2-lost pairs removed) ==")
    rows = []
    # variant labels carry the number of libraries used (pooled71 / control35 / control_noT0_26 since the
    # P37C_1_Rep3 exclusion, Q28.1; pooled72 / control36 / control_noT0_27 before); read them from heb_v09.R
    for lab in pd.read_csv(hd / "check7_baseline_heb.csv")["variant"].drop_duplicates():
        d = pd.read_csv(hd / f"P2_{lab}.csv"); d = d[~d["pair"].isin(lost) & d["p"].notna()]
        for sub in ["all", "clean"]:
            x = d if sub == "all" else d[d["clean"]]
            b = x["padj"] < 0.05
            for thr in [0.0, 0.10]:
                kk = b & ((x["A_frac"] - x["sim_frac"]).abs() >= thr)
                tA = int((x.loc[kk, "A_frac"] > x.loc[kk, "sim_frac"]).sum()); n = int(kk.sum())
                ci = binomtest(tA, n).proportion_ci()
                rows.append(dict(variant=lab, pairs=sub, dev_thr=thr, tested=len(x), biased=int(b.sum()), n=n, toward_A=tA,
                                 pct_A=100 * tA / n, ci_lo=100 * ci.low, ci_hi=100 * ci.high, binom_p=binomtest(tA, n).pvalue))
                say(f"  {lab:16s} {sub:5s} |dev|>={thr:.2f}: tested {len(x):5d} biased {int(b.sum()):5d} | {tA}/{n} toward A "
                    f"{100 * tA / n:.2f}% (CI {100 * ci.low:.2f}-{100 * ci.high:.2f}; binom p {binomtest(tA, n).pvalue:.2g})")
    pd.DataFrame(rows).to_csv(OUT / "check7_baseline_heb.tsv", sep="\t", index=False)


def check5(tri, ec0, td0):
    say("\n== check 5: expression-matched null for P(A copy closer to curvula), T3 (F7) ==")
    rows = []
    le, pe = aligned(tri["ecurv"], ec0, "lfc_T3"), aligned(tri["ecurv"], ec0, "padj_T3")
    for g in GEN:
        t = td0[g]
        la, pa = aligned(tri["teffA"], t, "lfc_T3"), aligned(tri["teffA"], t, "padj_T3")
        lb, pb = aligned(tri["teffB"], t, "lfc_T3"), aligned(tri["teffB"], t, "padj_T3")
        mA, mB = aligned(tri["teffA"], t, "baseMean"), aligned(tri["teffB"], t, "baseMean")
        ok = tested_all_three(le, pe, la, pa, lb, pb)
        s = lambda p, l: (p < 0.05) & (np.abs(l) >= 1)
        s3 = ok & s(pe, le) & (s(pa, la) | s(pb, lb))
        ca = closer_a(le, la, lb)[s3]
        lr = np.log2((mA[s3] + 1) / (mB[s3] + 1))
        a_high = lr > 0
        high_closer = ca == a_high
        # bins: deciles of |log2 A/B| x tertiles of mean log expression
        absq = pd.qcut(np.abs(lr), 10, labels=False, duplicates="drop")
        lvl = pd.qcut(np.log2((mA[s3] + mB[s3]) / 2 + 1), 3, labels=False, duplicates="drop")
        bins = absq * 3 + lvl
        null, obs = matched_null(a_high, high_closer, bins)
        bt = binomtest(int(ca.sum()), len(ca))
        lo, hi = np.percentile(null, [2.5, 97.5])
        pemp = (1 + np.sum(np.abs(null - null.mean()) >= abs(obs - null.mean()))) / (1 + len(null))
        rows.append(dict(genotype=g, n=len(ca), obs_pct_A=100 * obs, A_higher_pct=100 * a_high.mean(),
                         higher_copy_closer_pct=100 * high_closer.mean(), null_mean=100 * null.mean(),
                         null_lo=100 * lo, null_hi=100 * hi, p_perm=pemp, binom_p_vs_50=bt.pvalue))
        say(f"  {g:4s} n {len(ca)} | observed A closer {100 * obs:.1f}% | A copy higher-expressed {100 * a_high.mean():.1f}%, "
            f"higher-expressed copy closer {100 * high_closer.mean():.1f}% | matched null mean {100 * null.mean():.1f}% "
            f"[95% {100 * lo:.1f}, {100 * hi:.1f}], perm p {pemp:.2g}; binom vs 50% p {bt.pvalue:.2g}")
    pd.DataFrame(rows).to_csv(OUT / "check5_closer_null.tsv", sep="\t", index=False)


def check6(td0):
    say("\n== check 6: C6 flowcell-adjusted retention arithmetic (T2) ==")
    f = pd.read_csv(R / "analysis/run_confounding/refit/DE_fcadj_teff72.csv").set_index("gene")
    rows = []
    for g in GEN:
        a = td0[g]; idx = a.index.intersection(f.index); a2 = a.loc[idx]
        lf, pf = f.loc[idx, f"lfc_{g}_T2"], f.loc[idx, f"padj_{g}_T2"]
        sa, sb = sig(a2["padj_T2"], a2["lfc_T2"]), sig(pf, lf)
        ratio, ov = retention(sa, sb, a2["lfc_T2"], lf)
        rows.append(dict(genotype=g, baseline=int(sa.sum()), fcadj=int(sb.sum()), count_ratio_pct=100 * ratio,
                         overlap_same_sign=int((sa & sb & (np.sign(a2['lfc_T2']) == np.sign(lf))).sum()), overlap_pct=100 * ov))
        say(f"  {g:4s} T2: baseline {int(sa.sum())} -> fcadj {int(sb.sum())}: count ratio {100 * ratio:.1f}% | "
            f"baseline calls still DE same sign {rows[-1]['overlap_same_sign']} = {100 * ov:.1f}%")
    pd.DataFrame(rows).to_csv(OUT / "check6_c6_retention.tsv", sep="\t", index=False)


def check8(tri, ann, harvT, ec0, td0):
    say("\n== check 8: T2 conserved-set enrichment under three backgrounds ==")
    E = ec0.reindex(tri["ecurv"]).reset_index(drop=True)
    def testable(k):
        t = E[f"padj_{k}"].notna()
        for g in GEN:
            A = td0[g].reindex(tri["teffA"]).reset_index(drop=True); B = td0[g].reindex(tri["teffB"]).reset_index(drop=True)
            t &= A[f"padj_{k}"].notna() | B[f"padj_{k}"].notna()
        return t.to_numpy()
    t2, t3 = testable("T2"), testable("T3")
    ec_flag = set(ec0.index[(ec0["padj_T0"] < 0.05) & (ec0["lfc_T0"].abs() >= 1)])
    cons, le, _, flag = rob.conserved(tri, ec0, td0, "T2", GEN, 2, harvT, ec_flag)   # cons is already & T3-testable
    # conserved without the T3-testable restriction, so a T2 background can contain T2-only triplets
    le_s = sig(E["padj_T2"], E["lfc_T2"]).to_numpy(); hits = np.zeros(len(tri), int)
    for g in GEN:
        A = td0[g].reindex(tri["teffA"]).reset_index(drop=True); B = td0[g].reindex(tri["teffB"]).reset_index(drop=True)
        h = (sig(A["padj_T2"], A["lfc_T2"]) & (np.sign(A["lfc_T2"]) == np.sign(E["lfc_T2"]))) | \
            (sig(B["padj_T2"], B["lfc_T2"]) & (np.sign(B["lfc_T2"]) == np.sign(E["lfc_T2"])))
        hits += h.fillna(False).to_numpy().astype(int)
    cons_any = le_s & (hits >= 2)
    say(f"  universes: T3-testable (current) {t3.sum()} | T2-testable {t2.sum()} | T2&T3 {(t2 & t3).sum()}; "
        f"conserved T2 within each: {(cons_any & t3).sum()} / {(cons_any & t2).sum()} / {(cons_any & t2 & t3).sum()} "
        f"(check: robustness baseline {cons.sum()})")
    ids = {"IPR001932": "PPM", "IPR003657": "WRKY", "IPR000232": "HSF", "IPR003441": "NAC"}
    rows = []
    for bgname, bg in [("T3-testable (current)", t3), ("T2-testable", t2), ("T2 & T3", t2 & t3)]:
        for d, dirmask in [("up", le > 0), ("down", le < 0)]:
            for fl, keep in [("all", np.ones(len(tri), bool)), ("noflag", ~flag)]:
                s = cons_any & bg & dirmask & keep
                res = enrich_counts(tri["teffA"][bg & keep], tri["teffA"][s], ann, list(ids))
                for i, r in res.items():
                    rows.append(dict(background=bgname, dir=d, flag=fl, term=i, name=ids[i], **r))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "check8_t2_enrichment_backgrounds.tsv", sep="\t", index=False)
    for _, r in df[(df["dir"] == "up")].iterrows():
        say(f"  {r.background:22s} {r.flag:6s} up {r['name']:4s} k {r.k}/n {r.n} | K {r.K}/N {r.N} x{r.fold:.1f} p {r.p:.2g} padj {r.padj:.2g}")


def check9(tri, ann, harvT, ec0, td0):
    d = OUT / "refit/loo"
    files = sorted(d.glob("T3_drop_*.csv"))
    say(f"\n== check 9: T3 leave-one-library-out ({len(files)} of 24 refits) ==")
    T = {"up": ["IPR003657", "IPR000232"], "down": ["GO:0015979"]}
    rho0 = cross_rho(tri, ec0, td0).set_index("genotype")["rho_EA"].add_prefix("rhoEA_").to_dict()
    # LOO files hold only lfc_T3/padj_T3, so the curvula T0 flag stays at baseline (flag_ec=ec0) for every
    # row; check1 recomputes it from the refit. Same T3 values, different no-flag sets (Q26.5).
    rows = [dict(lib="baseline", **rho0, **conserved_count(tri, ann, harvT, ec0, td0, "T3", T))]
    for f in files:
        lib = f.stem.replace("T3_drop_", "")
        x = pd.read_csv(f).set_index("gene")
        g = "curvula" if lib.startswith("E") else lib.split("_")[0].rstrip("C")
        if g == "curvula":
            ec = ec0.copy(); ec[["lfc_T3", "padj_T3"]] = x[["lfc_T3", "padj_T3"]].reindex(ec.index); td = td0
        else:
            t = td0[g].copy(); t[["lfc_T3", "padj_T3"]] = x[["lfc_T3", "padj_T3"]].reindex(t.index)
            td = {**td0, g: t}; ec = ec0
        de = int(sig(x["padj_T3"], x["lfc_T3"]).sum())
        rho = cross_rho(tri, ec, td).set_index("genotype")["rho_EA"].add_prefix("rhoEA_").to_dict()
        rows.append(dict(lib=lib, line=g, T3_DE=de, **rho, **conserved_count(tri, ann, harvT, ec, td, "T3", T, flag_ec=ec0)))
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "check9_loo_T3.tsv", sep="\t", index=False)
    cols = ["n", "rhoEA_D", "rhoEA_P37", "rhoEA_P55", "IPR003657_up_all", "IPR003657_up_noflag", "IPR000232_up_all", "IPR000232_up_noflag",
            "GO:0015979_down_all", "GO:0015979_down_noflag"]
    b = df.iloc[0]
    say("  baseline: " + ", ".join(f"{c} {b[c]:.4g}" for c in cols))
    for grp, sub in [("all", df.iloc[1:])] + [(g, df.iloc[1:][df.iloc[1:]["line"] == g]) for g in GEN + ["curvula"]]:
        if len(sub):
            say(f"  {grp:8s} ({len(sub)} refits): " + ", ".join(
                f"{c} {sub[c].min():.4g}-{sub[c].max():.4g} [{sub.loc[sub[c].idxmax() if c.startswith(('IPR', 'GO')) else sub[c].idxmin(), 'lib']}]"
                for c in cols))
    for _, r in df.iloc[1:].iterrows():
        say(f"    {r.lib:11s} T3 DE {int(r.T3_DE):6d} conserved {int(r.n):5d} rhoEA D/P37/P55 {r.rhoEA_D:.2f}/{r.rhoEA_P37:.2f}/{r.rhoEA_P55:.2f} | WRKY {r.IPR003657_up_all:.2g}/{r.IPR003657_up_noflag:.2g} "
            f"HSF {r.IPR000232_up_all:.2g}/{r.IPR000232_up_noflag:.2g} PS {r['GO:0015979_down_all']:.2g}/{r['GO:0015979_down_noflag']:.2g}")


def main(which):
    tri, ann, harvT, ec0, td0 = load()
    if "1" in which: check1_2(tri, ann, harvT, ec0, td0)
    if "3" in which: check3(tri, ec0, td0)
    lost = check4a() if "4" in which else None
    if "4" in which: check4b_7(lost)
    if "5" in which: check5(tri, ec0, td0)
    if "6" in which: check6(td0)
    if "8" in which: check8(tri, ann, harvT, ec0, td0)
    if "9" in which: check9(tri, ann, harvT, ec0, td0)
    (OUT / f"checks_report_{''.join(which)}.txt").write_text("\n".join(log) + "\n")


if __name__ == "__main__":
    main(sys.argv[1:] or ["1", "3", "4", "5", "6", "8", "9"])
