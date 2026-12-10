"""Shared functions for the P37 x E. curvula gene-level analysis (analysis/p37_curvula_genes/PLAN.md).

Pure functions only (no file paths), so that tests/test_p37_curvula_genes.py can exercise them.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

GENOTYPES = ("D", "P37", "P55")
SIG_PADJ = 0.05
SIG_LFC = 1.0


# ---------------------------------------------------------------- significance and hits
def is_sig(padj, lfc, padj_cut: float = SIG_PADJ, lfc_cut: float = SIG_LFC) -> np.ndarray:
    """padj < 0.05 and |LFC| >= 1; NA is not significant (conserved_drought.R `sig`)."""
    p = np.asarray(padj, dtype=float)
    l = np.asarray(lfc, dtype=float)
    with np.errstate(invalid="ignore"):
        return (~np.isnan(p)) & (p < padj_cut) & (np.abs(l) >= lfc_cut)


def triplet_table(tri: pd.DataFrame, ec: pd.DataFrame, tde: dict, times=("T2", "T3")) -> pd.DataFrame:
    """One row per triplet with curvula and per-genotype A/B LFC and padj columns.

    tri: columns ecurv, teffA, teffB. ec: curvula DE (gene, lfc_Tk, padj_Tk, ...).
    tde: {genotype: DE frame with gene, baseMean, lfc_Tk, padj_Tk}.
    """
    out = tri[["ecurv", "teffA", "teffB"]].copy().reset_index(drop=True)
    e = ec.set_index("gene")
    for k in times:
        out[f"E_lfc_{k}"] = e[f"lfc_{k}"].reindex(out["ecurv"]).to_numpy()
        out[f"E_padj_{k}"] = e[f"padj_{k}"].reindex(out["ecurv"]).to_numpy()
    if "baseMean" in e.columns:
        out["E_baseMean"] = e["baseMean"].reindex(out["ecurv"]).to_numpy()
    for g, d in tde.items():
        d = d.set_index("gene")
        for h, col in (("A", "teffA"), ("B", "teffB")):
            for k in times:
                if f"lfc_{k}" in d.columns:
                    out[f"{g}_{h}_lfc_{k}"] = d[f"lfc_{k}"].reindex(out[col]).to_numpy()
                    out[f"{g}_{h}_padj_{k}"] = d[f"padj_{k}"].reindex(out[col]).to_numpy()
            if "baseMean" in d.columns:
                out[f"{g}_{h}_baseMean"] = d["baseMean"].reindex(out[col]).to_numpy()
    return out


def tested_mask(t: pd.DataFrame, genotypes=GENOTYPES, k: str = "T3") -> np.ndarray:
    """Curvula padj not NA and, in every genotype, A or B padj not NA (conserved_drought.R)."""
    m = ~np.isnan(t[f"E_padj_{k}"].to_numpy(float))
    for g in genotypes:
        a = ~np.isnan(t[f"{g}_A_padj_{k}"].to_numpy(float))
        b = ~np.isnan(t[f"{g}_B_padj_{k}"].to_numpy(float))
        m &= a | b
    return m


def homeolog_hits(t: pd.DataFrame, g: str, k: str):
    """Per-triplet booleans: curvula sig, A same-sign sig, B same-sign sig, A-or-B sig any sign."""
    le = t[f"E_lfc_{k}"].to_numpy(float)
    se = is_sig(t[f"E_padj_{k}"], le)
    out = {"E_sig": se}
    anyg = np.zeros(len(t), bool)
    for h in ("A", "B"):
        l = t[f"{g}_{h}_lfc_{k}"].to_numpy(float)
        s = is_sig(t[f"{g}_{h}_padj_{k}"], l)
        with np.errstate(invalid="ignore"):
            out[f"{h}_same"] = s & (np.sign(l) == np.sign(le))
        anyg |= s
    out["any_sig"] = anyg
    out["hit"] = se & (out["A_same"] | out["B_same"])
    return out


def overlap_class(hits: dict) -> np.ndarray:
    """Label each triplet by which genotypes share the curvula response (hits: genotype -> bool)."""
    d, p37, p55 = (np.asarray(hits[g], bool) for g in GENOTYPES)
    lab = np.full(d.shape, "none", dtype=object)
    lab[p37 & ~d & ~p55] = "P37_only"
    lab[p37 & d & ~p55] = "P37+D"
    lab[p37 & ~d & p55] = "P37+P55"
    lab[p37 & d & p55] = "all_three"
    lab[~p37 & d & ~p55] = "D_only"
    lab[~p37 & ~d & p55] = "P55_only"
    lab[~p37 & d & p55] = "D+P55"
    return lab


def strongest_lfc(t: pd.DataFrame, g: str, k: str) -> np.ndarray:
    """LFC of the homeolog with the larger |LFC| (NaN-safe)."""
    a = t[f"{g}_A_lfc_{k}"].to_numpy(float)
    b = t[f"{g}_B_lfc_{k}"].to_numpy(float)
    aa = np.where(np.isnan(a), -1, np.abs(a))
    bb = np.where(np.isnan(b), -1, np.abs(b))
    return np.where(aa >= bb, a, b)


def min_padj(t: pd.DataFrame, g: str, k: str) -> np.ndarray:
    a = t[f"{g}_A_padj_{k}"].to_numpy(float)
    b = t[f"{g}_B_padj_{k}"].to_numpy(float)
    return np.fmin(a, b)


# ---------------------------------------------------------------- nulls
def decile(x) -> np.ndarray:
    """Decile index 0-9 of x (rank based; NaN -> 0)."""
    x = np.asarray(x, float)
    x = np.where(np.isnan(x), -np.inf, x)
    r = pd.Series(x).rank(method="first").to_numpy()
    return np.minimum((10 * (r - 1) / len(x)).astype(int), 9)


def stratified_permutation(labels: np.ndarray, strata: np.ndarray, rng: np.random.Generator) -> np.ndarray:
    """Permute labels within strata."""
    out = labels.copy()
    for s in np.unique(strata):
        idx = np.flatnonzero(strata == s)
        out[idx] = labels[rng.permutation(idx)]
    return out


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg; NaN stays NaN."""
    p = np.asarray(p, float)
    out = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / np.arange(1, n + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    q = np.empty(n)
    q[order] = np.minimum(ranked, 1.0)
    out[ok] = q
    return out


# ---------------------------------------------------------------- tandem arrays
def call_arrays(genes: pd.DataFrame, max_gene_gap: int | None = 10, max_bp_gap: int | None = None,
                all_genes: pd.DataFrame | None = None) -> pd.Series:
    """Tandem arrays: genes of the same `key` on the same chromosome, linked when consecutive members
    are <= max_gene_gap gene positions apart (positions = rank by start among ALL genes on that
    chromosome) or, with max_bp_gap, when the gap between consecutive members is <= max_bp_gap bp.
    Arrays are single-linkage runs with >= 2 genes. Returns array id per row ('' = not in an array).

    genes: columns gene, chrom, start, end, key (one row per gene x key).
    all_genes: optional table (gene, chrom, start) of every annotated gene in the genome; gene positions are
    ranked over it (default: over `genes` itself, which is only correct when `genes` holds all genes).
    """
    g = genes.copy()
    g["_orig"] = genes.index
    src = all_genes if all_genes is not None else g
    pos = (src.drop_duplicates("gene")[["gene", "chrom", "start"]]
           .sort_values(["chrom", "start", "gene"]))
    pos["idx"] = pos.groupby("chrom").cumcount()
    g = g.merge(pos[["gene", "idx"]], on="gene", how="left")
    g = g.sort_values(["chrom", "key", "idx"]).reset_index(drop=True)
    arr = np.full(len(g), "", dtype=object)
    for (chrom, key), sub in g.groupby(["chrom", "key"], sort=False):
        if len(sub) < 2:
            continue
        rows = sub.index.to_numpy()
        idx = sub["idx"].to_numpy()
        st = sub["start"].to_numpy()
        en = sub["end"].to_numpy()
        run = [0]
        runs = []
        for i in range(1, len(sub)):
            if max_bp_gap is not None:
                linked = (st[i] - en[run[-1]]) <= max_bp_gap
            else:
                linked = (idx[i] - idx[run[-1]]) <= max_gene_gap
            if linked:
                run.append(i)
            else:
                runs.append(run)
                run = [i]
        runs.append(run)
        for r in runs:
            if len(r) >= 2:
                aid = f"{chrom}:{key}:{idx[r[0]]}"
                arr[rows[r]] = aid
    res = pd.Series(arr, index=g["_orig"].to_numpy())
    return res.reindex(genes.index)


def parse_orthogroups(lines, sets=None) -> pd.DataFrame:
    """OrthoFinder Orthogroups.tsv lines -> long frame (og, set, gene)."""
    it = iter(lines)
    header = next(it).rstrip("\n").split("\t")
    rows = []
    for line in it:
        f = line.rstrip("\n").split("\t")
        og = f[0]
        for name, cell in zip(header[1:], f[1:]):
            if sets is not None and name not in sets:
                continue
            if cell.strip():
                for gene in cell.split(", "):
                    rows.append((og, name, gene.strip()))
    return pd.DataFrame(rows, columns=["og", "set", "gene"])


# ---------------------------------------------------------------- 2x2 helpers
def odds_ratio_ci(a: int, b: int, c: int, d: int, z: float = 1.959964):
    """Haldane-corrected OR and Wald 95% CI for [[a, b], [c, d]]."""
    a, b, c, d = (x + 0.5 for x in (a, b, c, d))
    o = (a * d) / (b * c)
    se = np.sqrt(1 / a + 1 / b + 1 / c + 1 / d)
    return o, float(np.exp(np.log(o) - z * se)), float(np.exp(np.log(o) + z * se))


def cmh(tables):
    """Mantel-Haenszel common OR and CMH chi-square p (no continuity correction) over 2x2 tables."""
    from scipy.stats import chi2
    num = den = 0.0
    s_a = s_e = s_v = 0.0
    for a, b, c, d in tables:
        n = a + b + c + d
        if n < 2:
            continue
        num += a * d / n
        den += b * c / n
        r1, c1 = a + b, a + c
        s_a += a
        s_e += r1 * c1 / n
        s_v += r1 * (n - r1) * c1 * (n - c1) / (n * n * (n - 1))
    or_mh = num / den if den > 0 else np.inf
    stat = (s_a - s_e) ** 2 / s_v if s_v > 0 else np.nan
    return or_mh, float(chi2.sf(stat, 1)) if not np.isnan(stat) else np.nan


# ---------------------------------------------------------------- multi-mapping
def multimap_share(unique, fraction) -> np.ndarray:
    """(fraction - unique) / fraction; NaN where fraction == 0. Fraction counts include unique ones."""
    u = np.asarray(unique, float)
    f = np.asarray(fraction, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(f > 0, (f - u) / f, np.nan)


def size_factors(counts: np.ndarray) -> np.ndarray:
    """DESeq2 median-of-ratios size factors (genes with any zero excluded from the geometric mean)."""
    c = np.asarray(counts, float)
    keep = (c > 0).all(axis=1)
    lg = np.log(c[keep])
    ref = lg.mean(axis=1)
    return np.exp(np.median(lg - ref[:, None], axis=0))


def parse_library(name: str):
    import re
    m = re.match(r"^(D|P37|P55|E)(C?)_([0-3])_Rep([123])$", name)
    if not m:
        return None
    return dict(library=name, genotype=m.group(1), condition="control" if m.group(2) else "drought",
                time=int(m.group(3)), rep=int(m.group(4)))
