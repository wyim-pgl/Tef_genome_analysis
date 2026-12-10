"""Pure helpers for the T3 weak-replicate audit (P55_3_Rep3, P37_3_Rep1).

No I/O beyond parsing strings handed in; tested in tests/test_replicate_qc.py.
"""
import re
from collections import defaultdict

import numpy as np

NAME = re.compile(r"^(D|P37|P55|E)(C?)_(\d)_Rep(\d)$")


def parse_sample(name):
    """'P55C_3_Rep2' -> dict(genotype='P55', cond='control', time='T3', rep=2)."""
    m = NAME.match(name)
    if not m:
        raise ValueError(f"unrecognised library name: {name}")
    g, c, t, r = m.groups()
    return dict(genotype=g, cond="control" if c else "drought", time=f"T{t}", rep=int(r))


def group_label(name):
    """Short time x condition label, e.g. 'T3D' / 'T3C'."""
    p = parse_sample(name)
    return p["time"] + ("C" if p["cond"] == "control" else "D")


# ---------------------------------------------------------------- annotation
def merge_intervals(iv):
    """Merge [(start, end), ...] (1-based closed) into sorted non-overlapping intervals."""
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return [tuple(x) for x in out]


def parse_gtf_exons(lines):
    """GTF lines -> {transcript_id: dict(gene, chrom, strand, exons=[(s, e), ...])}."""
    tx = {}
    for ln in lines:
        if not ln.strip() or ln.startswith("#"):
            continue
        f = ln.rstrip("\n").split("\t")
        if len(f) < 9 or f[2] != "exon":
            continue
        t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
        g = re.search(r'gene_id "([^"]+)"', f[8]).group(1)
        d = tx.setdefault(t, dict(gene=g, chrom=f[0], strand=f[6], exons=[]))
        d["exons"].append((int(f[3]), int(f[4])))
    for d in tx.values():
        d["exons"] = merge_intervals(d["exons"])
    return tx


def longest_transcript(tx):
    """{tid: info} -> {gene: info of its longest (exonic length) transcript}."""
    best = {}
    for t, d in tx.items():
        ln = sum(e - s + 1 for s, e in d["exons"])
        if d["gene"] not in best or ln > best[d["gene"]][0]:
            best[d["gene"]] = (ln, dict(d, tid=t))
    return {g: v[1] for g, v in best.items()}


def transcript_bins(exons, strand, nbins):
    """Split a transcript (merged exons, genomic order) into nbins equal transcript-length bins
    ordered 5'->3'. Returns [(bin_index, start, end), ...] genomic pieces (1-based closed);
    a bin may span several pieces. Requires transcript length >= nbins."""
    pos = []  # transcript coordinate -> genomic, as run-length pieces
    order = exons if strand == "+" else list(reversed(exons))
    total = sum(e - s + 1 for s, e in exons)
    if total < nbins:
        raise ValueError("transcript shorter than the number of bins")
    edges = [round(total * i / nbins) for i in range(nbins + 1)]
    tpos = 0
    for s, e in order:
        ln = e - s + 1
        for b in range(nbins):
            lo, hi = max(edges[b], tpos), min(edges[b + 1], tpos + ln)
            if lo >= hi:
                continue
            a, z = lo - tpos, hi - tpos  # offsets within exon in transcript direction
            if strand == "+":
                pos.append((b, s + a, s + z - 1))
            else:
                pos.append((b, e - z + 1, e - a))
        tpos += ln
    return pos


# ---------------------------------------------------------------- QC logs
def parse_star_log(text):
    """STAR Log.final.out -> {field: value} with % and numbers converted to float."""
    out = {}
    for ln in text.splitlines():
        if "|" not in ln:
            continue
        k, v = (x.strip() for x in ln.split("|", 1))
        v = v.rstrip("%")
        try:
            out[k] = float(v)
        except ValueError:
            out[k] = v
    return out


def parse_fc_summary(text):
    """featureCounts .summary (one BAM) -> {status: count}."""
    out = {}
    for ln in text.splitlines()[1:]:
        f = ln.split("\t")
        if len(f) >= 2 and f[1].strip():
            out[f[0]] = int(f[1])
    return out


# ---------------------------------------------------------------- genotypes
def ad_genotype(ref, alt, min_dp=10, het_lo=0.2, het_hi=0.8):
    """Allele depths -> 0 (hom ref), 1 (het), 2 (hom alt) or None (depth < min_dp)."""
    dp = ref + alt
    if dp < min_dp:
        return None
    f = alt / dp
    if f < het_lo:
        return 0
    if f > het_hi:
        return 2
    return 1


def parse_vcf_ad(lines, min_dp=10, min_qual=30.0):
    """Biallelic SNV records with FORMAT AD -> (samples, sites, genotype matrix, alt fraction matrix).
    Genotype matrix: list of lists with 0/1/2/None per sample."""
    samples, sites, gts, afs = None, [], [], []
    for ln in lines:
        if ln.startswith("##"):
            continue
        f = ln.rstrip("\n").split("\t")
        if ln.startswith("#CHROM"):
            samples = f[9:]
            continue
        if len(f[3]) != 1 or len(f[4]) != 1 or f[4] == ".":
            continue
        if f[5] != "." and float(f[5]) < min_qual:
            continue
        keys = f[8].split(":")
        if "AD" not in keys:
            continue
        i = keys.index("AD")
        row, arow = [], []
        for s in f[9:]:
            v = s.split(":")
            ad = v[i].split(",") if i < len(v) else ["."]
            if "." in ad or len(ad) < 2:
                row.append(None); arow.append(np.nan); continue
            r, a = int(ad[0]), int(ad[1])
            row.append(ad_genotype(r, a, min_dp))
            arow.append(a / (r + a) if r + a >= min_dp else np.nan)
        sites.append((f[0], int(f[1])))
        gts.append(row)
        afs.append(arow)
    return samples, sites, gts, afs


def pairwise_concordance(gts, min_sites=50):
    """Genotype matrix (sites x samples, 0/1/2/None) -> (n_shared, concordance) matrices.
    Only sites where at least one of the two samples is non-hom-ref are counted, so that the
    reference-like background does not inflate concordance."""
    g = np.array([[np.nan if x is None else x for x in r] for r in gts], dtype=float)
    k = g.shape[1]
    n = np.zeros((k, k), dtype=int)
    c = np.full((k, k), np.nan)
    for i in range(k):
        for j in range(k):
            ok = ~np.isnan(g[:, i]) & ~np.isnan(g[:, j]) & ((g[:, i] > 0) | (g[:, j] > 0))
            n[i, j] = int(ok.sum())
            if n[i, j] >= min_sites:
                c[i, j] = float((g[ok, i] == g[ok, j]).mean())
    return n, c


def consensus(gts, cols, min_called=2, min_agree=1.0):
    """Per-site consensus genotype over sample indices `cols`: the most common genotype if it is
    carried by >= min_agree of >= min_called called samples, else None."""
    g = np.array([[np.nan if r[i] is None else r[i] for i in cols] for r in gts], dtype=float)
    if g.size == 0:
        return [None] * len(gts)
    cnt = np.stack([(g == k).sum(axis=1) for k in (0, 1, 2)], axis=1)
    n = cnt.sum(axis=1)
    top = cnt.argmax(axis=1)
    ok = (n >= min_called) & (cnt.max(axis=1) >= min_agree * np.maximum(n, 1))
    return [int(t) if o else None for t, o in zip(top, ok)]


def diagnostic_match(gts, sample_idx, line_cons):
    """At sites where line consensuses are all called and not all equal (line-diagnostic),
    fraction of the sample's called genotypes that equal each line's consensus.
    line_cons: {line: consensus list}. Returns {line: (n, frac)}."""
    lines = list(line_cons)
    res = {ln: [0, 0] for ln in lines}
    for k, r in enumerate(gts):
        x = r[sample_idx]
        cons = [line_cons[ln][k] for ln in lines]
        if x is None or any(c is None for c in cons) or len(set(cons)) == 1:
            continue
        for ln, cv in zip(lines, cons):
            res[ln][0] += 1
            res[ln][1] += int(x == cv)
    return {ln: (n, (m / n if n else float("nan"))) for ln, (n, m) in res.items()}


# ---------------------------------------------------------------- expression
def sign_aligned_amplitude(lib, ctrl_mean, sign):
    """Mean over genes of sign * (lib - ctrl_mean)  (log scale vectors)."""
    lib, ctrl_mean, sign = map(np.asarray, (lib, ctrl_mean, sign))
    return float(np.mean(sign * (lib - ctrl_mean)))


def projection_fraction(lib, ctrl_mean, resp):
    """Least-squares scale k in (lib - ctrl_mean) ~ k * resp (no intercept): the fraction of a
    reference response vector that a library shows. A control-drought mixture of fraction f
    gives k ~ f with the residual small; a qualitatively different profile gives low r."""
    d = np.asarray(lib) - np.asarray(ctrl_mean)
    resp = np.asarray(resp)
    k = float(d @ resp / (resp @ resp))
    r = float(np.corrcoef(d, resp)[0, 1])
    return k, r


def placement_on_axis(lib, a_mean, b_mean):
    """Position of a library on the line from centroid a (0) to centroid b (1):
    projection of (lib - a) on (b - a)."""
    lib, a_mean, b_mean = map(np.asarray, (lib, a_mean, b_mean))
    ax = b_mean - a_mean
    return float((lib - a_mean) @ ax / (ax @ ax))


def group_nearest(dist_row, labels, exclude=None):
    """Return the label of the group with the smallest mean distance, and the means.
    dist_row: {sample: distance}; labels: {sample: group}."""
    acc = defaultdict(list)
    for s, d in dist_row.items():
        if exclude and s in exclude:
            continue
        acc[labels[s]].append(d)
    means = {g: float(np.mean(v)) for g, v in acc.items()}
    return min(means, key=means.get), means


def mix_log_cpm(cpm_a, cpm_b, f):
    """log2(CPM + 1) of an in-silico mixture: fraction f of library a, 1 - f of library b."""
    return np.log2(f * np.asarray(cpm_a, dtype=float) + (1 - f) * np.asarray(cpm_b, dtype=float) + 1)


def mixture_weights(af, refs):
    """Non-negative least squares of a library's alt-allele fractions on line reference allele
    fractions (columns of refs), sites with any NaN dropped. Returns (weights normalised to sum 1,
    raw weight sum, RMS residual, n sites). A pure line gives ~(1, 0, 0) with a small residual;
    a two-line mixture gives intermediate weights; an unrelated genotype leaves a large residual."""
    from scipy.optimize import nnls
    af = np.asarray(af, dtype=float); refs = np.asarray(refs, dtype=float)
    ok = ~np.isnan(af) & ~np.isnan(refs).any(axis=1)
    w, _ = nnls(refs[ok], af[ok])
    res = af[ok] - refs[ok] @ w
    tot = float(w.sum())
    return (w / tot if tot > 0 else w), tot, float(np.sqrt(np.mean(res ** 2))), int(ok.sum())
