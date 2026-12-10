#!/usr/bin/env python3
"""Chromosome-interior Hi-C review of a curated assembly (candidates only; nothing is changed).

Two subcommands.

``extract``  full Hi-C pairs (end_placement ``pairs.tsv.gz``: chr1 pos1 mapq1 chr2 pos2 mapq2, v1 ids
             ``HAP1_Teff1H1A``) -> unique chromosome-chromosome pairs with both ends MAPQ >= 30, in v1
             coordinates, as ``pairs_v1.npz`` (c1 p1 c2 p2; chromosome index into ``chroms``).
             Dedup key = unordered (chr, pos) pair, as in ``v2_reruns/hic_lift_v2.py``.

``scan``     lift the v1 pairs through one or more crosswalks (base-exact; v1 -> v2 [-> v2.1]) and scan
             every chromosome for
               1. insulation dips: contacts across each 100-kb bin boundary in a w x w square
                  (w = 5 bins) vs the chromosome's own distance-decay expectation;
               2. junction orientation: for every AGP component, contacts of each outside flank with
                  the component's near end vs its far end (a flipped component contacts its far end);
               3. component partners: partner distribution of every component in 1-Mb bins genome-wide,
                  obs/exp against the genome-wide marginal (end_placement method); flagged when the
                  top bin lies > 2 Mb away (or on another chromosome) and beats the best own-neighbourhood
                  bin by >= 2x;
               4. focal off-diagonal cis spots at 500 kb (obs/exp >= 3x the surrounding donut and
                  >= 2 Mb from the diagonal).
             Run it on v1 (no crosswalk) as a positive control: the end_placement misplacements must be
             recovered there and disappear on the curated assembly.

The scan reports candidates with their evidence; it never edits an assembly.
"""
import argparse
import csv
import gzip
import json
import re
import sys
from pathlib import Path

import numpy as np

CHR_RX = re.compile(r'^(?:HAP[12]_)?Teff([12])H(\d+)([AB])$')
BIN = 100_000
BIG = 500_000
PBIN = 1_000_000


# ------------------------------------------------------------------ helpers
def chrom_key(name):
    m = CHR_RX.match(name)
    return (int(m.group(2)), m.group(3)) if m else None


def chrom_order(names):
    return sorted((n for n in names if chrom_key(n)), key=chrom_key)


def strip_prefix(name):
    return name[5:] if name.startswith(('HAP1_', 'HAP2_')) else name


def read_fai(path):
    with open(path) as fh:
        return {l.split('\t')[0]: int(l.split('\t')[1]) for l in fh if l.strip()}


def homoeolog(name):
    k = chrom_key(name)
    if not k:
        return None
    return re.sub(r'[AB]$', 'B' if k[1] == 'A' else 'A', name)


# ------------------------------------------------------------------ extract
def extract(pairs, out, mapq=30, max_lines=0):
    chroms, idx = [], {}
    c1l, p1l, c2l, p2l = [], [], [], []
    buf = [[], [], [], []]
    n = kept = 0
    opener = gzip.open if str(pairs).endswith('.gz') else open
    with opener(pairs, 'rt') as fh:
        for line in fh:
            n += 1
            if max_lines and n > max_lines:
                break
            s1, q1, m1, s2, q2, m2 = line.rstrip('\n').split('\t')
            if int(m1) < mapq or int(m2) < mapq:
                continue
            a, b = strip_prefix(s1), strip_prefix(s2)
            if not (chrom_key(a) and chrom_key(b)):
                continue
            for s in (a, b):
                if s not in idx:
                    idx[s] = len(chroms)
                    chroms.append(s)
            kept += 1
            buf[0].append(idx[a]); buf[1].append(int(q1)); buf[2].append(idx[b]); buf[3].append(int(q2))
            if len(buf[0]) >= 5_000_000:
                for L, B, t in zip((c1l, p1l, c2l, p2l), buf, (np.int8, np.int32, np.int8, np.int32)):
                    L.append(np.array(B, dtype=t))
                buf = [[], [], [], []]
    for L, B, t in zip((c1l, p1l, c2l, p2l), buf, (np.int8, np.int32, np.int8, np.int32)):
        L.append(np.array(B, dtype=t))
    c1, p1, c2, p2 = (np.concatenate(L) for L in (c1l, p1l, c2l, p2l))
    # canonical chromosome order
    order = chrom_order(chroms)
    remap = np.array([order.index(c) for c in chroms], dtype=np.int8)
    c1, c2 = remap[c1], remap[c2]
    c1, p1, c2, p2 = canonical(c1, p1, c2, p2)
    key = (c1.astype(np.int64) << 57) | (p1.astype(np.int64) << 31) | (c2.astype(np.int64) << 26)
    key = key ^ p2.astype(np.int64)  # p2 < 2**26, c2 < 32 -> distinct bit ranges
    _, first = np.unique(key, return_index=True)
    c1, p1, c2, p2 = c1[first], p1[first], c2[first], p2[first]
    np.savez(out, c1=c1, p1=p1, c2=c2, p2=p2, chroms=np.array(order))
    return dict(lines=n, both_mapq30_chr=kept, unique=int(c1.size))


def canonical(c1, p1, c2, p2):
    swap = (c1 > c2) | ((c1 == c2) & (p1 > p2))
    c1n = np.where(swap, c2, c1); c2n = np.where(swap, c1, c2)
    p1n = np.where(swap, p2, p1); p2n = np.where(swap, p1, p2)
    return c1n, p1n, c2n, p2n


# ------------------------------------------------------------------ lift
def load_crosswalk(path):
    """from-seq -> (starts0, ends0_excl, to_seq list, to_start1, to_end1, rel) for placed (genome) parts."""
    rows = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['v2_file'] != 'genome':
                continue
            rows.setdefault(r['v1_seq'], []).append(
                (int(r['v1_start']) - 1, int(r['v1_end']), r['v2_seq'], int(r['v2_start']), int(r['v2_end']), r['rel']))
    for v in rows.values():
        v.sort()
    return rows


def lift_arrays(names, c, p, xw, out_names):
    """Vectorised lift of (chrom index, 0-based pos) through crosswalk ``xw``.
    Returns new chrom index into ``out_names`` (-1 = not on an output chromosome) and position."""
    out_idx = {n: i for i, n in enumerate(out_names)}
    nc = np.full(c.shape, -1, dtype=np.int16)
    npos = np.zeros(p.shape, dtype=np.int64)
    for ci, name in enumerate(names):
        sel = np.nonzero(c == ci)[0]
        if sel.size == 0 or name not in xw:
            continue
        rows = xw[name]
        starts = np.array([r[0] for r in rows], dtype=np.int64)
        ends = np.array([r[1] for r in rows], dtype=np.int64)
        tgt = np.array([out_idx.get(r[2], -1) for r in rows], dtype=np.int16)
        a = np.array([r[3] for r in rows], dtype=np.int64)
        b = np.array([r[4] for r in rows], dtype=np.int64)
        fwd = np.array([r[5] == '+' for r in rows])
        pp = p[sel].astype(np.int64)
        i = np.searchsorted(starts, pp, side='right') - 1
        ok = (i >= 0)
        i = np.clip(i, 0, None)
        ok &= pp < ends[i]
        off = pp - starts[i]
        newp = np.where(fwd[i], a[i] - 1 + off, b[i] - 1 - off)
        nc[sel] = np.where(ok, tgt[i], -1)
        npos[sel] = np.where(ok, newp, 0)
    return nc, npos


# ------------------------------------------------------------------ components
def components_from_agp(path):
    comps = []
    with open(path) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            f = l.rstrip('\n').split('\t')
            if f[4] in 'NU':
                continue
            if not chrom_key(f[0]):
                continue
            comps.append(dict(seq=f[0], start0=int(f[1]) - 1, end0=int(f[2]), comp=f'{f[5]}:{f[6]}-{f[7]}({f[8]})'))
    return comps


def gaps_from_agp(path):
    gaps = {}
    with open(path) as fh:
        for l in fh:
            f = l.rstrip('\n').split('\t')
            if len(f) > 4 and f[4] in 'NU' and chrom_key(f[0]):
                gaps.setdefault(f[0], []).append((int(f[1]) - 1, int(f[2])))
    return gaps


def components_from_crosswalk_v1(path):
    """v1 components (v1 coordinates, ids without HAP prefix) and gaps from the v2 crosswalk."""
    comps, gaps = {}, {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if not chrom_key(r['v1_seq']):
                continue
            s0, e0 = int(r['v1_start']) - 1, int(r['v1_end'])
            if r['kind'] == 'N':
                gaps.setdefault(r['v1_seq'], []).append((s0, e0))
                continue
            k = (r['v1_seq'], r['v1_comp'])
            if k in comps:
                comps[k]['start0'] = min(comps[k]['start0'], s0)
                comps[k]['end0'] = max(comps[k]['end0'], e0)
            else:
                comps[k] = dict(seq=r['v1_seq'], start0=s0, end0=e0, comp=r['v1_comp'])
    return sorted(comps.values(), key=lambda d: (chrom_key(d['seq']), d['start0'])), gaps


# ------------------------------------------------------------------ cis analyses
def cis_positions(c1, p1, c2, p2, ci):
    m = (c1 == ci) & (c2 == ci)
    a, b = p1[m], p2[m]
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    o = np.argsort(lo, kind='stable')
    return lo[o], hi[o]


def count_block(lo, hi, a0, a1, b0, b1):
    """Pairs with one end in [a0,a1) and the other in [b0,b1); intervals must not overlap and a1 <= b0."""
    i0, i1 = np.searchsorted(lo, a0), np.searchsorted(lo, a1)
    h = hi[i0:i1]
    return int(((h >= b0) & (h < b1)).sum())


def binned(lo, hi, length, binw):
    n = -(-length // binw)
    m = np.zeros((n, n), dtype=np.int64)
    np.add.at(m, (lo // binw, hi // binw), 1)
    return m


def expected_by_distance(m, valid):
    n = m.shape[0]
    e = np.zeros(n)
    for d in range(n):
        i = np.arange(n - d)
        ok = valid[i] & valid[i + d]
        e[d] = m[i[ok], i[ok] + d].mean() if ok.any() else 0.0
    return e


def insulation(m, e, valid, w=5):
    n = m.shape[0]
    out = []
    for x in range(w, n - w + 1):
        rows = np.arange(x - w, x)
        cols = np.arange(x, x + w)
        if not (valid[rows].all() and valid[cols].all()):
            out.append((x, np.nan, np.nan, np.nan))
            continue
        obs = m[np.ix_(rows, cols)].sum()
        exp = sum(e[c - r] for r in rows for c in cols)
        out.append((x, obs, exp, np.log2((obs + 1) / (exp + 1))))
    return out


def orientation_scores(lo, hi, comps_on_chr, chr_len, max_w=100_000, min_len=20_000, decay=None):
    """Per component: left/right flank contacts with near end vs far end. With the chromosome's 100-kb
    distance expectation ``e``, the far block also gets obs/exp at its assembly distance (a flipped
    component's far block is enriched far above the decay; a mappability hole at the near end is not)."""
    res = []
    for k, c in enumerate(comps_on_chr):
        s, e = c['start0'], c['end0']
        L = e - s
        if L < min_len:
            continue
        w = min(max_w, L // 2)
        r = dict(c)
        r['w'] = w
        # left flank
        if s - w >= 0:
            r['L_near'] = count_block(lo, hi, s - w, s, s, s + w)
            r['L_far'] = count_block(lo, hi, s - w, s, e - w, e)
        if e + w <= chr_len:
            r['R_near'] = count_block(lo, hi, e - w, e, e, e + w)
            r['R_far'] = count_block(lo, hi, s, s + w, e, e + w)
        if decay is not None:
            d = min(len(decay) - 1, max(1, round(L / BIN)))
            exp_far = decay[d] * (w / BIN) ** 2
            for side in ('L', 'R'):
                if side + '_far' in r:
                    r[side + '_far_oe'] = round(r[side + '_far'] / exp_far, 2) if exp_far > 0 else float('inf')
        res.append(r)
    return res


def focal_spots(m, e, valid, min_dist=4, fold=3.0, min_count=30, donut=(1, 3)):
    n = m.shape[0]
    oe = np.full(m.shape, np.nan)
    for d in range(n):
        if e[d] <= 0:
            continue
        i = np.arange(n - d)
        oe[i, i + d] = m[i, i + d] / e[d]
    spots = []
    for i in range(n):
        for j in range(i + min_dist, n):
            if not (valid[i] and valid[j]) or m[i, j] < min_count or not np.isfinite(oe[i, j]):
                continue
            a0, a1 = max(0, i - donut[1]), min(n, i + donut[1] + 1)
            b0, b1 = max(0, j - donut[1]), min(n, j + donut[1] + 1)
            blk = oe[a0:a1, b0:b1].copy()
            ii, jj = np.meshgrid(np.arange(a0, a1), np.arange(b0, b1), indexing='ij')
            core = (np.abs(ii - i) <= donut[0]) & (np.abs(jj - j) <= donut[0])
            ring = blk[~core & np.isfinite(blk) & (jj > ii)]
            if ring.size < 8:
                continue
            bg = np.median(ring)
            if bg > 0 and oe[i, j] >= fold * bg:
                spots.append((i, j, int(m[i, j]), float(oe[i, j]), float(bg)))
    return spots


# ------------------------------------------------------------------ partner test
def partner_test(c1, p1, c2, p2, names, lengths, comps, min_len=10_000):
    """end_placement-style partner enrichment of every component (1-Mb bins, genome marginal)."""
    nb = [-(-lengths[n] // PBIN) for n in names]
    offs = np.concatenate([[0], np.cumsum(nb)])
    marg = np.zeros(offs[-1], dtype=np.int64)
    np.add.at(marg, offs[c1] + p1 // PBIN, 1)
    np.add.at(marg, offs[c2] + p2 // PBIN, 1)
    share = marg / marg.sum()
    # index ends by chromosome for fast region lookup
    ends_c = np.concatenate([c1, c2]); ends_p = np.concatenate([p1, p2])
    part_c = np.concatenate([c2, c1]); part_p = np.concatenate([p2, p1])
    out = []
    by_chr = {}
    for ci in range(len(names)):
        sel = np.nonzero(ends_c == ci)[0]
        o = np.argsort(ends_p[sel], kind='stable')
        by_chr[ci] = (ends_p[sel][o], sel[o])
    name_idx = {n: i for i, n in enumerate(names)}
    for c in comps:
        if c['end0'] - c['start0'] < min_len:
            continue
        ci = name_idx[c['seq']]
        pos, sel = by_chr[ci]
        i0, i1 = np.searchsorted(pos, c['start0']), np.searchsorted(pos, c['end0'])
        idx = sel[i0:i1]
        pc, pp = part_c[idx], part_p[idx]
        inside = (pc == ci) & (pp >= c['start0']) & (pp < c['end0'])
        pc, pp = pc[~inside], pp[~inside]
        tot = pc.size
        if tot < 20:
            out.append(dict(c, partners=int(tot), flag='low_count'))
            continue
        cnt = np.bincount(offs[pc] + pp // PBIN, minlength=offs[-1])
        oe = cnt / (tot * np.where(share > 0, share, np.nan))
        oe = np.nan_to_num(oe)
        own_lo = offs[ci] + max(0, (c['start0'] - PBIN)) // PBIN
        own_hi = offs[ci] + min(lengths[c['seq']] - 1, c['end0'] + PBIN) // PBIN
        own = oe[own_lo:own_hi + 1].max()
        far_lo = offs[ci] + max(0, (c['start0'] - 2 * PBIN)) // PBIN
        far_hi = offs[ci] + min(lengths[c['seq']] - 1, c['end0'] + 2 * PBIN) // PBIN
        mask = np.ones_like(oe, dtype=bool)
        mask[far_lo:far_hi + 1] = False
        cand = np.where(mask & (cnt >= 10), oe, 0.0)
        top = int(np.argmax(cand))
        tchr = int(np.searchsorted(offs, top, side='right') - 1)
        rec = dict(c, partners=int(tot), own_oe=round(float(own), 2), top_far_oe=round(float(cand[top]), 2),
                   top_far_pairs=int(cnt[top]), top_far_bin=f'{names[tchr]}:{top - offs[tchr]}-{top - offs[tchr] + 1}Mb')
        rec['flag'] = 'distant_partner' if cand[top] >= 2 * own and cand[top] >= 2 else ''
        rec['top_is_homoeolog'] = names[tchr] == homoeolog(c['seq'])
        out.append(rec)
    return out


# ------------------------------------------------------------------ scan driver
def scan(a):
    d = np.load(a.pairs)
    names = [str(x) for x in d['chroms']]
    c1, p1, c2, p2 = d['c1'].astype(np.int16), d['p1'].astype(np.int64), d['c2'].astype(np.int16), d['p2'].astype(np.int64)
    lengths = {strip_prefix(k): v for k, v in read_fai(a.fai).items()}
    out_names = chrom_order(lengths)
    assert out_names, "no chromosomes in fai"
    for xw_path in a.crosswalk:
        xw = load_crosswalk(xw_path)
        print('id samples: pairs', names[:2], '| crosswalk', sorted(xw)[:2], '| out', out_names[:2], file=sys.stderr)
        n1, q1 = lift_arrays(names, c1, p1, xw, out_names)
        n2, q2 = lift_arrays(names, c2, p2, xw, out_names)
        keep = (n1 >= 0) & (n2 >= 0)
        c1, p1, c2, p2 = n1[keep], q1[keep], n2[keep], q2[keep]
        names = out_names
    if not a.crosswalk:
        assert names == out_names, (names[:3], out_names[:3])
    if a.agp:
        comps = components_from_agp(a.agp)
        gaps = gaps_from_agp(a.agp)
    else:
        comps, gaps = components_from_crosswalk_v1(a.v1_components)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    qc = dict(pairs=int(c1.size), cis=int((c1 == c2).sum()))
    ins_rows, ori_rows, spot_rows = [], [], []
    mats = {}
    for ci, name in enumerate(names):
        lo, hi = cis_positions(c1, p1, c2, p2, ci)
        L = lengths[name]
        m = binned(lo, hi, L, BIN)
        cov = m.sum(0) + m.sum(1)
        valid = cov >= 0.2 * np.median(cov[cov > 0])
        e = expected_by_distance(m, valid)
        for x, obs, exp, l2 in insulation(m, e, valid, w=a.ins_w):
            ins_rows.append(dict(seq=name, boundary=x * BIN, obs=obs, exp=round(exp, 1) if exp == exp else exp,
                                 log2_oe=round(l2, 3) if l2 == l2 else l2))
        cc = [c for c in comps if c['seq'] == name]
        for r in orientation_scores(lo, hi, cc, L, decay=e):
            ori_rows.append(r)
        mb = binned(lo, hi, L, BIG)
        covb = mb.sum(0) + mb.sum(1)
        vb = covb >= 0.2 * np.median(covb[covb > 0])
        eb = expected_by_distance(mb, vb)
        for i, j, n, oe, bg in focal_spots(mb, eb, vb):
            spot_rows.append(dict(seq=name, bin_i=f'{i * 0.5:.1f}-{(i + 1) * 0.5:.1f}Mb', bin_j=f'{j * 0.5:.1f}-{(j + 1) * 0.5:.1f}Mb',
                                  pairs=n, oe=round(oe, 2), donut_oe=round(bg, 2), fold=round(oe / bg, 2)))
        mats[name] = m
    np.savez_compressed(out / 'cis_100kb.npz', **mats)
    part = partner_test(c1, p1, c2, p2, names, lengths, comps)
    write_tsv(out / 'insulation_100kb.tsv', ins_rows)
    write_tsv(out / 'orientation.tsv', ori_rows)
    write_tsv(out / 'focal_spots_500kb.tsv', spot_rows)
    write_tsv(out / 'component_partners.tsv', part)
    cands = candidates(ins_rows, ori_rows, part, spot_rows, gaps, lengths)
    write_tsv(out / 'candidates.tsv', cands)
    qc['n_candidates'] = len(cands)
    (out / 'qc.json').write_text(json.dumps(qc, indent=1))
    return qc


def write_tsv(path, rows):
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    with open(path, 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=keys or ['none'], delimiter='\t', extrasaction='ignore', lineterminator='\n')
        w.writeheader()
        for r in rows:
            w.writerow(r)


def orientation_flag(r, min_pairs=10, ratio=1.5, min_far_oe=5.0):
    """Sides whose flank contacts the component's far end more than its near end AND (when the decay
    expectation is available) the far block is >= min_far_oe x its distance expectation."""
    flags = []
    for side in ('L', 'R'):
        n, f = r.get(f'{side}_near'), r.get(f'{side}_far')
        if n is None:
            continue
        oe = r.get(f'{side}_far_oe')
        if f >= min_pairs and f >= ratio * max(n, 1) and (oe is None or oe >= min_far_oe):
            flags.append(side)
    return flags


def nearest_gap(gaps, seq, pos):
    g = gaps.get(seq, [])
    if not g:
        return None
    return min(abs((a + b) // 2 - pos) for a, b in g)


def candidates(ins_rows, ori_rows, part, spot_rows, gaps, lengths, z=-4.0, l2max=-1.0, edge=1_000_000):
    out = []
    # insulation: robust z per genome
    vals = np.array([r['log2_oe'] for r in ins_rows if r['log2_oe'] == r['log2_oe']])
    med = np.median(vals)
    mad = np.median(np.abs(vals - med)) * 1.4826
    flagged = [r for r in ins_rows if r['log2_oe'] == r['log2_oe'] and (r['log2_oe'] - med) / mad <= z and r['log2_oe'] <= l2max]
    # merge adjacent boundaries
    merged = []
    for r in flagged:
        if merged and merged[-1]['seq'] == r['seq'] and r['boundary'] - merged[-1]['end'] <= 2 * BIN:
            m = merged[-1]
            m['end'] = r['boundary']
            if r['log2_oe'] < m['min_log2_oe']:
                m['min_log2_oe'], m['at'] = r['log2_oe'], r['boundary']
        else:
            merged.append(dict(seq=r['seq'], start=r['boundary'], end=r['boundary'], min_log2_oe=r['log2_oe'], at=r['boundary']))
    for m in merged:
        g = nearest_gap(gaps, m['seq'], m['at'])
        out.append(dict(type='insulation_dip', seq=m['seq'], start=m['start'], end=m['end'],
                        evidence=f"log2(obs/exp) {m['min_log2_oe']:.2f} at {m['at'] / 1e6:.2f} Mb (robust z <= {z}); nearest AGP gap {g if g is not None else 'NA'} bp",
                        terminal=m['at'] < edge or m['at'] > lengths[m['seq']] - edge))
    for r in ori_rows:
        fl = orientation_flag(r)
        if fl:
            out.append(dict(type='orientation', seq=r['seq'], start=r['start0'], end=r['end0'],
                            evidence=f"{r['comp']} len {r['end0'] - r['start0']}; w {r['w']}; " +
                            '; '.join(f"{s} flank near/far {r.get(s + '_near')}/{r.get(s + '_far')} (far o/e {r.get(s + '_far_oe')})" for s in ('L', 'R') if s + '_near' in r) +
                            f"; flagged side(s) {''.join(fl)}",
                            terminal=r['start0'] < edge or r['end0'] > lengths[r['seq']] - edge))
    for r in part:
        if r.get('flag') == 'distant_partner':
            out.append(dict(type='distant_partner', seq=r['seq'], start=r['start0'], end=r['end0'],
                            evidence=f"{r['comp']} partners {r['partners']}; top far bin {r['top_far_bin']} o/e {r['top_far_oe']} ({r['top_far_pairs']} pairs) vs own {r['own_oe']}; homoeolog {r['top_is_homoeolog']}",
                            terminal=r['start0'] < edge or r['end0'] > lengths[r['seq']] - edge))
    for r in spot_rows:
        out.append(dict(type='focal_offdiag', seq=r['seq'], start=r['bin_i'], end=r['bin_j'],
                        evidence=f"pairs {r['pairs']} o/e {r['oe']} vs donut {r['donut_oe']} (x{r['fold']})", terminal=''))
    return out


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    e = sub.add_parser('extract')
    e.add_argument('--pairs', required=True)
    e.add_argument('--out', required=True)
    e.add_argument('--mapq', type=int, default=30)
    e.add_argument('--max-lines', type=int, default=0)
    s = sub.add_parser('scan')
    s.add_argument('--pairs', required=True, help='pairs_v1.npz from extract')
    s.add_argument('--crosswalk', action='append', default=[], help='v1->v2 (then v2->v2.1) crosswalk; none = scan v1')
    s.add_argument('--fai', required=True, help='fai of the scanned assembly')
    s.add_argument('--agp', help='AGP of the scanned assembly (v2/v2.1)')
    s.add_argument('--v1-components', help='v2 crosswalk, used for v1 components when scanning v1')
    s.add_argument('--ins-w', type=int, default=5)
    s.add_argument('--out', required=True)
    a = ap.parse_args(argv)
    if a.cmd == 'extract':
        print(json.dumps(extract(a.pairs, a.out, a.mapq, a.max_lines)))
    else:
        if not a.agp and not a.v1_components:
            ap.error('--agp or --v1-components required')
        print(json.dumps(scan(a)))


if __name__ == '__main__':
    main()
