#!/usr/bin/env python3
"""Targeted review of the three unexplained Hi-C insulation dips (assembly freeze, Codex final finding 1).

Loci (final assembly = hap1 v2 + hap2 v2.2): 6B ~1.2 Mb (both haplotypes), 3B ~7.7 Mb (hap2; hap1 shown as the
same-junction control), 10B ~19.2 Mb (both haplotypes). Nothing is edited; this collects evidence only.

``collect`` (remote, one haplotype per run) writes, per locus:
  * the whole-chromosome cis Hi-C matrix at 25 kb (unique MAPQ30 pairs, v1 -> final lift, exact dedup; the same
    ``pairs_v1_hap*.npz`` used by ``hic_interior.py``),
  * the genome-wide 1-Mb partner profile of the dip core and of two flanks (+ the genome-wide 1-Mb marginal),
  * per-25-kb tracks: Hi-C pair ends (MAPQ30 unique), Hi-C ends with MAPQ < 30 / all ends (raw pairs table),
    HiFi depth, HiFi MAPQ0 fraction, unique HiFi reads spanning the bin centre with >= 5 kb on each side
    (primary, MAPQ >= 20, edit distance <= 2 % of the aligned length, as Q24.4), HiFi reads with a >= 1-kb clip
    whose SA (MAPQ >= 20, >= 1 kb, <= 2 % divergence) lies > 100 kb away or on another chromosome,
    TRF bp (all; period >= 100), LTR-RT bp (LAI RepeatMasker .out), gene count,
  * minimap2 PAFs of the +-3 Mb window against the Dabbi chromosome, the other haplotype's chromosome and the
    own-haplotype homoeolog.
``plot`` (local) draws one panel per locus and writes ``metrics.json``.
"""
import argparse
import csv
import gzip
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hic_interior as H  # noqa: E402

BIN = 25_000
PB = 1_000_000
HALF = 3_000_000
MAX_DIV = 0.02
CIG = re.compile(r'(\d+)([MIDNSHP=X])')

LOCI = {  # final-assembly coordinates (bp); dip centre from insulation_100kb.tsv minima
    '1': {'6B': 1_200_000, '3B': 7_789_500, '10B': 19_250_000},
    '2': {'6B': 1_200_000, '3B': 7_767_900, '10B': 19_200_000},
}


def inverse_rows(xw_path):
    rows = []
    with open(xw_path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['v2_file'] != 'genome' or r['kind'] != 'W':
                continue
            rows.append((r['v2_seq'], int(r['v2_start']), int(r['v2_end']), r['v1_seq'], int(r['v1_start']),
                         int(r['v1_end']), r['rel']))
    return rows


def v1_to_final(seg, x):
    """seg = (fseq, f0, f1, v1seq, v0, v1e, rel); x = v1 1-based position inside the v1 range."""
    fseq, f0, f1, _, v0, v1e, rel = seg
    return f0 + (x - v0) if rel == '+' else f1 - (x - v0)


def window_segments(rows, seq, a, b):
    return [r for r in rows if r[0] == seq and r[2] >= a and r[1] <= b]


# ------------------------------------------------------------------ collect
def hic_part(a, names, c1, p1, c2, p2, lengths, out, loci):
    idx = {n: i for i, n in enumerate(names)}
    ends_c = np.concatenate([c1, c2]); ends_p = np.concatenate([p1, p2])
    part_c = np.concatenate([c2, c1]); part_p = np.concatenate([p2, p1])
    # genome marginal at 1 Mb
    marg = defaultdict(int)
    for ci, n in enumerate(names):
        pp = ends_p[ends_c == ci] // PB
        for b_, k in zip(*np.unique(pp, return_counts=True)):
            marg[(n, int(b_))] = int(k)
    with open(out / 'marginal_1Mb.tsv', 'w') as fh:
        fh.write('chrom\tbin\tends\n')
        for (n, b_), k in sorted(marg.items()):
            fh.write(f'{n}\t{b_}\t{k}\n')
    mats = {}
    prow = []
    for chrom_short, c in loci.items():
        name = f'Teff{a.hap}H{chrom_short}'
        ci = idx[name]
        L = lengths[name]
        lo, hi = H.cis_positions(c1, p1, c2, p2, ci)
        mats[name] = H.binned(lo, hi, L, BIN).astype(np.int32)
        regions = {'core': (c - 150_000, c + 150_000), 'left': (c - 1_000_000, c - 500_000),
                   'right': (c + 500_000, min(L, c + 1_000_000))}
        for rn, (r0, r1) in regions.items():
            sel = (ends_c == ci) & (ends_p >= r0) & (ends_p < r1)
            pc, pp = part_c[sel], part_p[sel] // PB
            key = pc.astype(np.int64) * 1000 + pp
            for k, n in zip(*np.unique(key, return_counts=True)):
                prow.append((chrom_short, rn, r0, r1, names[int(k // 1000)], int(k % 1000), int(n)))
    np.savez_compressed(out / 'cis_25kb.npz', **mats)
    with open(out / 'partners_1Mb.tsv', 'w') as fh:
        fh.write('locus\tregion\tstart0\tend0\tpartner_chrom\tpartner_bin\tpairs\n')
        for r in prow:
            fh.write('\t'.join(map(str, r)) + '\n')


def lowmapq_part(a, rows, lengths, out, loci):
    """Raw pairs table (v1 coords, prefixed ids): per 5-kb v1 bin, ends with MAPQ<30 and all ends."""
    want = {}
    for chrom_short, c in loci.items():
        name = f'Teff{a.hap}H{chrom_short}'
        segs = window_segments(rows, name, max(1, c - HALF), min(lengths[name], c + HALF))
        for s in segs:
            want.setdefault(s[3], []).append(s)
    cnt = defaultdict(lambda: [0, 0])
    pre = f'HAP{a.hap}_'
    with gzip.open(a.pairs_gz, 'rt') as fh:
        for line in fh:
            f = line.split('\t')
            for s, q, m in ((f[0], f[1], f[2]), (f[3], f[4], f[5])):
                s = s[len(pre):] if s.startswith(pre) else s
                if s in want:
                    k = (s, int(q) // 5000)
                    v = cnt[k]
                    v[1] += 1
                    if int(m) < 30:
                        v[0] += 1
    res = defaultdict(lambda: [0, 0])
    for (s, b5), (low, tot) in cnt.items():
        x = b5 * 5000 + 2500
        for seg in want[s]:
            if seg[4] <= x <= seg[5]:
                fx = v1_to_final(seg, x)
                res[(seg[0], (fx - 1) // BIN)][0] += low
                res[(seg[0], (fx - 1) // BIN)][1] += tot
                break
    with open(out / 'hic_lowmapq_25kb.tsv', 'w') as fh:
        fh.write('chrom\tbin\tends_mapq_lt30\tends_all\n')
        for (s, b_), (low, tot) in sorted(res.items()):
            fh.write(f'{s}\t{b_}\t{low}\t{tot}\n')


def hifi_part(a, rows, lengths, out, loci):
    import pysam
    bam = pysam.AlignmentFile(a.bam)
    pre = f'HAP{a.hap}_'
    out_rows = []
    for chrom_short, c in loci.items():
        name = f'Teff{a.hap}H{chrom_short}'
        L = lengths[name]
        w0, w1 = max(1, c - HALF), min(L, c + HALF)
        nb = (w1 - 1) // BIN - (w0 - 1) // BIN + 1
        b0 = (w0 - 1) // BIN
        depth = np.zeros(nb); mq0 = np.zeros(nb); span = np.zeros(nb); clipsa = np.zeros(nb)
        centres = (np.arange(nb) + b0) * BIN + BIN // 2
        for seg in window_segments(rows, name, w0, w1):
            fseq, f0, f1, v1s, v0, v1e, rel = seg
            for r in bam.fetch(pre + v1s, v0 - 1, v1e):
                if r.is_secondary or r.is_supplementary or r.is_unmapped:
                    continue
                rs, re_ = max(r.reference_start + 1, v0), min(r.reference_end, v1e)
                if re_ < rs:
                    continue
                xa, xb = sorted((v1_to_final(seg, rs), v1_to_final(seg, re_)))
                ia = max(0, int(np.searchsorted(centres, xa))); ib = int(np.searchsorted(centres, xb, side='right'))
                if ib <= ia:
                    pass
                else:
                    depth[ia:ib] += 1
                    if r.mapping_quality == 0:
                        mq0[ia:ib] += 1
                if r.mapping_quality >= 20:
                    alen = r.query_alignment_length
                    nm = r.get_tag('NM') if r.has_tag('NM') else 0
                    if alen > 0 and nm <= MAX_DIV * alen:
                        ja = int(np.searchsorted(centres, xa + 5000)); jb = int(np.searchsorted(centres, xb - 5000, side='right'))
                        if jb > ja:
                            span[ja:jb] += 1
                    # clipped >= 1 kb with a distant clean SA
                    ct = r.cigartuples or []
                    clips = []
                    if ct and ct[0][0] in (4, 5) and ct[0][1] >= 1000:
                        clips.append(r.reference_start + 1)
                    if ct and ct[-1][0] in (4, 5) and ct[-1][1] >= 1000:
                        clips.append(r.reference_end)
                    if clips and r.has_tag('SA'):
                        far = False
                        for ent in r.get_tag('SA').strip(';').split(';'):
                            rn, p, st, cg, mq, nm2 = ent.split(',')
                            al = sum(int(n_) for n_, o_ in CIG.findall(cg) if o_ in 'M=XI')
                            if int(mq) < 20 or al < 1000 or int(nm2) > MAX_DIV * al:
                                continue
                            if rn != r.reference_name or abs(int(p) - (r.reference_start + 1)) > 100_000:
                                far = True
                        if far:
                            for cp in clips:
                                if v0 <= cp <= v1e:
                                    fx = v1_to_final(seg, cp)
                                    k = (fx - 1) // BIN - b0
                                    if 0 <= k < nb:
                                        clipsa[k] += 1
        for k in range(nb):
            out_rows.append((name, b0 + k, int(depth[k]), int(mq0[k]), int(span[k]), int(clipsa[k])))
    with open(out / 'hifi_25kb.tsv', 'w') as fh:
        fh.write('chrom\tbin\tdepth\tmapq0\tspanning_unique_5kb\tclip_far_SA\n')
        for r in out_rows:
            fh.write('\t'.join(map(str, r)) + '\n')


def repeat_part(a, lengths, out, loci):
    names = {f'Teff{a.hap}H{k}' for k in loci}
    short = {f'h{a.hap}_{k}': f'Teff{a.hap}H{k}' for k in loci}
    trf_all = defaultdict(float); trf_sat = defaultdict(float); ltr = defaultdict(float); genes = defaultdict(int)

    def add(d, seq, s, e):
        s, e = int(s), int(e)
        b = (s - 1) // BIN
        while b * BIN < e:
            ov = min(e, (b + 1) * BIN) - max(s, b * BIN + 1) + 1
            if ov > 0:
                d[(seq, b)] += ov
            b += 1

    for sh, nm in short.items():
        p = Path(a.trf_dir) / f'{sh}.ngs'
        if not p.exists():
            print('missing TRF', p, file=sys.stderr)
            continue
        for line in open(p):
            if line.startswith('@'):
                continue
            f = line.split()
            add(trf_all, nm, f[0], f[1])
            if int(f[2]) >= 100:
                add(trf_sat, nm, f[0], f[1])
    for line in open(a.rm_out):
        f = line.split()
        if len(f) < 11 or f[4] not in short:
            continue
        if f[10].startswith('LTR'):
            add(ltr, short[f[4]], f[5], f[6])
    if a.bed:
        for line in open(a.bed):
            f = line.split('\t')
            if f[0] in names:
                genes[(f[0], int(f[1]) // BIN)] += 1
    with open(out / 'repeats_25kb.tsv', 'w') as fh:
        fh.write('chrom\tbin\ttrf_bp\ttrf_period100_bp\tltr_bp\tgenes\n')
        for nm in sorted(names):
            for b in range((lengths[nm] - 1) // BIN + 1):
                fh.write(f'{nm}\t{b}\t{int(trf_all[(nm, b)])}\t{int(trf_sat[(nm, b)])}\t{int(ltr[(nm, b)])}\t{genes[(nm, b)]}\n')


def synteny_part(a, lengths, out, loci):
    o = int(a.hap) % 2 + 1
    for chrom_short, c in loci.items():
        name = f'Teff{a.hap}H{chrom_short}'
        w0, w1 = max(1, c - HALF), min(lengths[name], c + HALF)
        win = out / f'win_{chrom_short}.fa'
        subprocess.run(f'{a.samtools} faidx {a.fasta} {name}:{w0}-{w1} > {win}', shell=True, check=True)
        homeo = name[:-1] + 'A'
        targets = {'dabbi': (a.dabbi, chrom_short, 'asm10'), f'hap{o}': (a.other_fasta, f'Teff{o}H{chrom_short}', 'asm10'),
                   'homoeolog': (a.fasta, homeo, 'asm20')}
        for tag, (fa, seq, preset) in targets.items():
            t = out / f'tgt_{chrom_short}_{tag}.fa'
            subprocess.run(f'{a.samtools} faidx {fa} {seq} > {t}', shell=True, check=True)
            subprocess.run(f'{a.minimap2} -t {a.threads} -cx {preset} --secondary=no {t} {win} > {out}/syn_{chrom_short}_{tag}.paf',
                           shell=True, check=True)
            t.unlink()
        win.unlink()


def collect(a):
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    loci = LOCI[a.hap]
    lengths = {H.strip_prefix(k): v for k, v in H.read_fai(a.fai).items()}
    rows = inverse_rows(a.crosswalk)
    steps = a.steps.split(',')
    if 'synteny' in steps:
        synteny_part(a, lengths, out, loci)
    if 'repeats' in steps:
        repeat_part(a, lengths, out, loci)
    if 'hifi' in steps:
        hifi_part(a, rows, lengths, out, loci)
    if 'hic' in steps:
        d = np.load(a.npz)
        names = [str(x) for x in d['chroms']]
        c1, p1, c2, p2 = d['c1'].astype(np.int16), d['p1'].astype(np.int64), d['c2'].astype(np.int16), d['p2'].astype(np.int64)
        outn = H.chrom_order(lengths)
        x = H.load_crosswalk(a.crosswalk)
        n1, q1 = H.lift_arrays(names, c1, p1, x, outn)
        n2, q2 = H.lift_arrays(names, c2, p2, x, outn)
        k = (n1 >= 0) & (n2 >= 0)
        hic_part(a, outn, n1[k], q1[k], n2[k], q2[k], lengths, out, loci)
    if 'lowmapq' in steps:
        lowmapq_part(a, rows, lengths, out, loci)
    (out / f'COMPLETE_{a.steps.replace(",", "_")}').write_text('done\n')


# ------------------------------------------------------------------ plot (local)
def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def agp_features(path, seq):
    """(gap starts, contig boundaries) on ``seq``; a boundary is a gap whose flanking components differ."""
    rows = [l.rstrip('\n').split('\t') for l in open(path) if l.strip() and not l.startswith('#')]
    rows = [r for r in rows if r[0] == seq]
    gaps, joins = [], []
    for k, r in enumerate(rows):
        if r[4] in 'NU':
            g = int(r[1])
            gaps.append(g)
            if 0 < k < len(rows) - 1:
                a_, b_ = rows[k - 1], rows[k + 1]
                same = a_[5] == b_[5] and a_[8] == b_[8] and a_[4] == 'W' and b_[4] == 'W'
                cont = same and ((a_[8] == '+' and 0 <= int(b_[6]) - int(a_[7]) <= 5000) or
                                 (a_[8] == '-' and 0 <= int(a_[6]) - int(b_[7]) <= 5000))
                if not cont:
                    joins.append((g, a_[5], b_[5]))
    return gaps, joins


def paf_blocks(path, w0, min_len=10_000):
    out = []
    for l in open(path):
        f = l.split('\t')
        if int(f[10]) < min_len:
            continue
        out.append(dict(q0=w0 + int(f[2]), q1=w0 + int(f[3]), strand=f[4], t=f[5], t0=int(f[7]), t1=int(f[8]),
                        mapq=int(f[11]), ident=int(f[9]) / max(1, int(f[10]))))
    return out


def collinear_across(blocks, c, flank=1_000_000):
    """Is there one block covering c (+-25 kb), or are the nearest left/right blocks collinear?"""
    span = [b for b in blocks if b['q0'] <= c - 25_000 and b['q1'] >= c + 25_000]
    if span:
        b = max(span, key=lambda x: x['q1'] - x['q0'])
        return dict(status='single block spans dip', block_q=(b['q0'], b['q1']), target=b['t'], strand=b['strand'])
    L = [b for b in blocks if c - flank <= b['q1'] <= c + 25_000]
    R = [b for b in blocks if c - 25_000 <= b['q0'] <= c + flank]
    if not L or not R:
        return dict(status='no flanking blocks', n_left=len(L), n_right=len(R))
    bl = max(L, key=lambda x: x['q1']); br = min(R, key=lambda x: x['q0'])
    ok = bl['t'] == br['t'] and bl['strand'] == br['strand']
    if ok:
        dq = br['q0'] - bl['q1']
        dt = (br['t0'] - bl['t1']) if bl['strand'] == '+' else (bl['t0'] - br['t1'])
        ok = -50_000 <= dt and abs(dt - dq) <= 500_000
    else:
        dq = dt = None
    return dict(status='collinear across dip' if ok else 'BREAK at dip', left=(bl['q1'], bl['t'], bl['t1'] if bl['strand'] == '+' else bl['t0'], bl['strand']),
                right=(br['q0'], br['t'], br['t0'] if br['strand'] == '+' else br['t1'], br['strand']), query_gap=dq, target_gap=dt)


def oe_matrix(m):
    full = m + m.T - np.diag(np.diag(m))
    cov = full.sum(0)
    valid = cov >= 0.2 * np.median(cov[cov > 0])
    e = H.expected_by_distance(np.triu(full), valid)
    n = full.shape[0]
    d = np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
    E = e[d]
    oe = np.where((E > 0) & valid[:, None] & valid[None, :], full / np.where(E > 0, E, 1), np.nan)
    return full, oe, valid, e


def cross_stat(full, e, valid, x, near=10, far=40):
    """Contacts between [x-far, x-near) and [x+near, x+far) (25-kb bins) vs expected; NaN if any bin invalid."""
    n = full.shape[0]
    if x - far < 0 or x + far > n:
        return np.nan
    r = np.arange(x - far, x - near); c = np.arange(x + near, x + far)
    if not (valid[r].mean() > 0.8 and valid[c].mean() > 0.8):
        return np.nan
    rr, cc = np.meshgrid(r, c, indexing='ij')
    ok = valid[rr] & valid[cc]
    return float(full[rr[ok], cc[ok]].sum() / e[(cc - rr)[ok]].sum())


def plot(a):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm, TwoSlopeNorm
    data = Path(a.data); out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    agp = {'1': a.agp1, '2': a.agp2}
    ins100 = {'1': read_tsv(a.ins1), '2': read_tsv(a.ins2)}
    # hap1 MCScan A/B anchors (gene level)
    bedA = {r[3]: (r[0], int(r[1])) for r in (l.split('\t') for l in open(a.subga))}
    bedB = {r[3]: (r[0], int(r[1])) for r in (l.split('\t') for l in open(a.subgb))}
    anchors = [(bedA[x], bedB[y]) for x, y in (l.split() for l in open(a.ab_pairs)) if x in bedA and y in bedB]
    metrics = {}
    for locus in ('6B', '3B', '10B'):
        fig = plt.figure(figsize=(15, 21))
        gs = fig.add_gridspec(11, 2, height_ratios=[5, 5, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 3.2, 3.2, 3.2], hspace=0.45, wspace=0.18, top=0.965, bottom=0.03)
        for col, hap in enumerate(('1', '2')):
            d = data / f'hap{hap}'
            name = f'Teff{hap}H{locus}'
            c = LOCI[hap][locus]
            mats = np.load(d / 'cis_25kb.npz')
            m = mats[name].astype(float)
            full, oe, valid, e = oe_matrix(m)
            n = full.shape[0]
            cb = c // BIN
            i0, i1 = max(0, cb - HALF // BIN), min(n, cb + HALF // BIN)
            w0 = i0 * BIN
            ext = [i0 * BIN / 1e6, i1 * BIN / 1e6, i1 * BIN / 1e6, i0 * BIN / 1e6]
            gaps, joins = agp_features(agp[hap], name)
            # trans level: inter-chromosomal pairs per bin-pair for this chromosome
            marg = read_tsv(d / 'marginal_1Mb.tsv')
            parts = read_tsv(d / 'partners_1Mb.tsv')
            # --- maps
            ax = fig.add_subplot(gs[0, col])
            sub = full[i0:i1, i0:i1]
            ax.imshow(sub + 1, cmap='Reds', norm=LogNorm(vmin=1, vmax=max(2, np.nanpercentile(sub, 99.5))), extent=ext, interpolation='none', aspect='auto')
            ax.set_title(f'hap{hap} {name}: Hi-C 25 kb (unique MAPQ30, unbalanced)', fontsize=9)
            ax2 = fig.add_subplot(gs[1, col])
            so = np.log2(oe[i0:i1, i0:i1])
            ax2.imshow(so, cmap='RdBu_r', norm=TwoSlopeNorm(0, -3, 3), extent=ext, interpolation='none', aspect='auto')
            ax2.set_title('log2 obs/exp (chromosome distance decay)', fontsize=9)
            for axx in (ax, ax2):
                axx.axvline(c / 1e6, color='k', lw=0.6, ls=':'); axx.axhline(c / 1e6, color='k', lw=0.6, ls=':')
                for g in gaps:
                    if ext[0] <= g / 1e6 <= ext[1]:
                        axx.plot([g / 1e6], [ext[3]], marker='v', color='0.4', ms=4, clip_on=False)
                for g, _, _ in joins:
                    if ext[0] <= g / 1e6 <= ext[1]:
                        axx.plot([g / 1e6], [ext[3]], marker='v', color='magenta', ms=7, clip_on=False)
                axx.set_xlabel('Mb', fontsize=8); axx.tick_params(labelsize=7)
            # --- tracks
            xs = (np.arange(i0, i1) * BIN + BIN / 2) / 1e6
            # 25-kb insulation (250-kb square)
            ins = np.full(i1 - i0, np.nan)
            for k, x in enumerate(range(i0, i1)):
                if x - 10 < 0 or x + 10 > n:
                    continue
                r = np.arange(x - 10, x); cc = np.arange(x, x + 10)
                if valid[r].mean() >= 0.8 and valid[cc].mean() >= 0.8:   # low-coverage bins are skipped, not fatal
                    rr, cc2 = np.meshgrid(r, cc, indexing='ij')
                    ok = valid[rr] & valid[cc2]
                    ob = full[rr[ok], cc2[ok]].sum(); ex = e[(cc2 - rr)[ok]].sum()
                    ins[k] = np.log2((ob + 1) / (ex + 1))
            cross = np.array([cross_stat(full, e, valid, x) for x in range(i0, i1)])
            trk = defaultdict(dict)
            for fn in ('hifi_25kb.tsv', 'repeats_25kb.tsv', 'hic_lowmapq_25kb.tsv'):
                if not (d / fn).exists():
                    print('missing', d / fn, file=sys.stderr)
                    continue
                for r in read_tsv(d / fn):
                    if r['chrom'] == name:
                        trk[int(r['bin'])].update({k: float(v) for k, v in r.items() if k not in ('chrom', 'bin')})
            def T(k):
                return np.array([trk.get(b, {}).get(k, np.nan) for b in range(i0, i1)])
            cov_hic = full[i0:i1].sum(1)
            lowfrac = T('ends_mapq_lt30') / T('ends_all')
            specs = [
                ('insulation\nlog2 o/e', [(ins, 'k', '25-kb bins, 250-kb square'), (np.log2(cross), 'tab:red', 'cross-dip 250 kb-1 Mb')], (-2.5, 1)),
                ('Hi-C ends\n(MAPQ30 cis)', [(cov_hic, 'tab:blue', None)], None),
                ('Hi-C ends\nMAPQ<30 frac', [(lowfrac, 'tab:purple', None)], (0, 1)),
                ('HiFi', [(T('depth'), '0.5', 'depth'), (T('spanning_unique_5kb'), 'tab:green', 'unique spanning +-5 kb, <=2% NM'), (T('clip_far_SA') * 5, 'tab:red', 'clip+far SA (x5)')], None),
                ('HiFi MAPQ0\nfrac', [(T('mapq0') / T('depth'), 'tab:orange', None)], (0, 1)),
                ('repeat bp\n/25 kb', [(T('ltr_bp'), 'tab:brown', 'LTR-RT'), (T('trf_bp'), 'tab:cyan', 'TRF'), (T('trf_period100_bp'), 'navy', 'TRF period>=100'), (T('genes') * 2500, 'tab:olive', 'genes x2500')], (0, 25_000)),
            ]
            for k, (lab, series, yl) in enumerate(specs):
                axt = fig.add_subplot(gs[2 + k, col])
                for y, colr, lb in series:
                    axt.plot(xs, y, color=colr, lw=0.8, label=lb)
                if yl:
                    axt.set_ylim(*yl)
                axt.axvline(c / 1e6, color='k', lw=0.6, ls=':')
                for g, _, _ in joins:
                    if ext[0] <= g / 1e6 <= ext[1]:
                        axt.axvline(g / 1e6, color='magenta', lw=0.8)
                axt.set_xlim(ext[0], ext[1]); axt.set_ylabel(lab, fontsize=7); axt.tick_params(labelsize=6)
                if any(s[2] for s in series):
                    axt.legend(fontsize=5, loc='lower left', ncol=4, frameon=False)
            # --- dotplots
            syn = {}
            o = '2' if hap == '1' else '1'
            for k, tag in enumerate(('dabbi', f'hap{o}', 'homoeolog')):
                axd = fig.add_subplot(gs[8 + k, col])
                pw0 = max(1, c - HALF)
                bl = paf_blocks(d / f'syn_{locus}_{tag}.paf', pw0 - 1, min_len=2000)
                for b in bl:
                    xs_ = [b['q0'] / 1e6, b['q1'] / 1e6]
                    ys_ = [b['t0'] / 1e6, b['t1'] / 1e6] if b['strand'] == '+' else [b['t1'] / 1e6, b['t0'] / 1e6]
                    axd.plot(xs_, ys_, color='tab:blue' if b['strand'] == '+' else 'tab:red', lw=1.2 if b['q1'] - b['q0'] >= 10_000 else 0.5)
                if tag == 'homoeolog' and hap == '1':
                    for (ca, pa), (cb_, pb) in anchors:
                        if cb_ == name and pw0 <= pb <= c + HALF and ca == name[:-1] + 'A':
                            axd.plot(pb / 1e6, pa / 1e6, 'k.', ms=2)
                axd.axvline(c / 1e6, color='k', lw=0.6, ls=':')
                for g, _, _ in joins:
                    if ext[0] <= g / 1e6 <= ext[1]:
                        axd.axvline(g / 1e6, color='magenta', lw=0.8)
                axd.set_xlim(ext[0], ext[1])
                tgt = {'dabbi': f'Dabbi {locus}', f'hap{o}': f'hap{o} Teff{o}H{locus}', 'homoeolog': f'{name[:-1]}A (homoeolog)'}[tag]
                axd.set_ylabel(f'{tgt} (Mb)', fontsize=7); axd.tick_params(labelsize=6)
                axd.set_title(f'minimap2 {"asm20" if tag == "homoeolog" else "asm10"}; blue +, red -' + ('; dots = MCScan A/B gene anchors' if tag == 'homoeolog' and hap == '1' else ''), fontsize=7)
                syn[tag] = collinear_across(paf_blocks(d / f'syn_{locus}_{tag}.paf', pw0 - 1, min_len=10_000 if tag != 'homoeolog' else 2_000), c)
            axd.set_xlabel(f'{name} (Mb)', fontsize=8)
            # --- metrics
            cbk = cb - i0
            near = slice(max(0, cbk - 8), cbk + 9)  # +-200 kb
            ins_min_k = int(np.nanargmin(ins[near])) + near.start
            chrom_cross = np.array([cross_stat(full, e, valid, x) for x in range(n)])
            dip_cross = float(np.nanmin(cross[near]))
            # trans level per bin pair relative to cis expectation at the cross distances
            tot_tr = sum(int(r['pairs']) for r in parts if r['locus'] == locus and r['partner_chrom'] != name)
            par = defaultdict(lambda: defaultdict(int))
            for r in parts:
                if r['locus'] == locus:
                    par[r['region']][(r['partner_chrom'], int(r['partner_bin']))] += int(r['pairs'])
            mg = {(r['chrom'], int(r['bin'])): int(r['ends']) for r in marg}
            G = sum(mg.values())
            part_sum = {}
            for rg, dd in par.items():
                tot = sum(dd.values())
                oe_ = {k: (v / tot) / (mg[k] / G) for k, v in dd.items() if mg.get(k, 0) > 0}
                own = {k: v for k, v in oe_.items() if k[0] == name and abs(k[1] * PB + PB / 2 - c) <= 1.5 * PB}
                far = {k: v for k, v in oe_.items() if not (k[0] == name and abs(k[1] * PB + PB / 2 - c) <= 2.5 * PB)}
                kf = max(far, key=far.get) if far else None
                part_sum[rg] = dict(pairs=tot, trans_frac=round(sum(v for k, v in dd.items() if k[0] != name) / tot, 3),
                                    best_own_oe=round(max(own.values()), 1) if own else None,
                                    top_far_bin=f'{kf[0]}:{kf[1]}-{kf[1] + 1}Mb' if kf else None, top_far_oe=round(far[kf], 1) if kf else None)
            # off-diagonal focal O/E at 100 kb within window, >= 500 kb from diagonal
            k4 = 4
            nn = (i1 - i0) // k4
            sub = full[i0:i0 + nn * k4, i0:i0 + nn * k4].reshape(nn, k4, nn, k4).sum((1, 3))
            fullc = full[: n // k4 * k4, : n // k4 * k4].reshape(n // k4, k4, n // k4, k4).sum((1, 3))
            vc = fullc.sum(0) >= 0.2 * np.median(fullc.sum(0)[fullc.sum(0) > 0])
            ec = H.expected_by_distance(np.triu(fullc), vc)
            dd_ = np.abs(np.subtract.outer(np.arange(fullc.shape[0]), np.arange(fullc.shape[0])))
            oec = np.where(vc[:, None] & vc[None, :] & (ec[dd_] > 0), fullc / np.where(ec[dd_] > 0, ec[dd_], 1), np.nan)
            far_mask = dd_ >= 5
            q999 = float(np.nanpercentile(oec[far_mask & (dd_ <= 60)], 99.9))
            j0 = i0 // k4
            winoe = oec[j0:j0 + nn, j0:j0 + nn]
            wmask = far_mask[j0:j0 + nn, j0:j0 + nn] & (dd_[j0:j0 + nn, j0:j0 + nn] <= 60)
            wmax = float(np.nanmax(np.where(wmask, winoe, np.nan)))
            lowcov = [int(b * BIN) for b in range(max(0, cb - 12), min(n, cb + 13)) if not valid[b]]
            hifi_near = {k: [trk.get(b, {}).get(k, np.nan) for b in range(cb - 8, cb + 9)] for k in ('spanning_unique_5kb', 'depth', 'clip_far_SA', 'mapq0')}
            dip_bins = [b for b in range(cb - 12, cb + 13)]
            metrics[f'hap{hap}_{locus}'] = dict(
                chrom=name, centre=c, hic_lowcov_bins_pm300kb=lowcov, window=[i0 * BIN, i1 * BIN],
                contig_joins_in_window=[(g, x, y) for g, x, y in joins if i0 * BIN <= g <= i1 * BIN],
                nearest_join_to_centre_bp=min([abs(g - c) for g, _, _ in joins], default=None),
                ins25_min=dict(pos=int((i0 + ins_min_k) * BIN), log2=round(float(ins[ins_min_k]), 2)),
                cross_dip_oe_min_pm200kb=round(dip_cross, 3),
                cross_oe_chrom_percentiles=dict(p1=round(float(np.nanpercentile(chrom_cross, 1)), 3), p5=round(float(np.nanpercentile(chrom_cross, 5)), 3), median=round(float(np.nanmedian(chrom_cross)), 3)),
                offdiag_100kb_max_oe_window=round(wmax, 2), offdiag_100kb_chrom_p999=round(q999, 2),
                partners=part_sum,
                hifi_pm200kb=dict(spanning_min=float(np.nanmin(hifi_near['spanning_unique_5kb'])), spanning_median_window=float(np.nanmedian(T('spanning_unique_5kb'))),
                                  depth_min=float(np.nanmin(hifi_near['depth'])), depth_median_window=float(np.nanmedian(T('depth'))),
                                  clip_far_SA_sum=float(np.nansum(hifi_near['clip_far_SA'])),
                                  clip_far_SA_window_bins_ge3=int(np.nansum(T('clip_far_SA') >= 3))),
                hic_lowmapq_frac_pm300kb=round(float(np.nansum([trk.get(b, {}).get('ends_mapq_lt30', 0) for b in dip_bins]) / max(1, np.nansum([trk.get(b, {}).get('ends_all', 0) for b in dip_bins]))), 3),
                hic_lowmapq_frac_window=round(float(np.nansum(T('ends_mapq_lt30')) / np.nansum(T('ends_all'))), 3),
                repeats_pm300kb=dict(ltr_frac=round(float(np.nansum([trk.get(b, {}).get('ltr_bp', 0) for b in dip_bins]) / (len(dip_bins) * BIN)), 3),
                                     trf_frac=round(float(np.nansum([trk.get(b, {}).get('trf_bp', 0) for b in dip_bins]) / (len(dip_bins) * BIN)), 4),
                                     trf_p100_frac=round(float(np.nansum([trk.get(b, {}).get('trf_period100_bp', 0) for b in dip_bins]) / (len(dip_bins) * BIN)), 4),
                                     genes=int(np.nansum([trk.get(b, {}).get('genes', 0) for b in dip_bins]))),
                repeats_window=dict(ltr_frac=round(float(np.nansum(T('ltr_bp')) / ((i1 - i0) * BIN)), 3), trf_frac=round(float(np.nansum(T('trf_bp')) / ((i1 - i0) * BIN)), 4),
                                    genes_per_600kb=round(float(np.nansum(T('genes')) / (i1 - i0) * 24), 1)),
                synteny=syn,
                ins100_flagged=[(r['boundary'], r['log2_oe']) for r in ins100[hap] if r['seq'] == name and abs(int(r['boundary']) - c) <= 600_000 and r['log2_oe'] not in ('', 'nan') and float(r['log2_oe']) <= -0.6],
            )
        fig.suptitle(f'Insulation dip {locus}: hap1 v2 (left) and hap2 v2.2 (right). Dotted = dip centre; magenta = contig join; grey ▼ = AGP gap', fontsize=11, y=0.985)
        fig.savefig(out / f'dip_{locus}.png', dpi=110, bbox_inches='tight')
        plt.close(fig)
    (out / 'metrics.json').write_text(json.dumps(metrics, indent=1, default=lambda x: x if not isinstance(x, np.generic) else x.item()))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    c = sub.add_parser('collect')
    for k in ('hap', 'npz', 'crosswalk', 'fai', 'fasta', 'other_fasta', 'dabbi', 'bam', 'pairs_gz', 'trf_dir',
              'rm_out', 'samtools', 'minimap2', 'out'):
        c.add_argument('--' + k.replace('_', '-'), dest=k, required=True)
    c.add_argument('--bed', default='')
    c.add_argument('--threads', default='4')
    c.add_argument('--steps', default='synteny,repeats,hifi,hic,lowmapq')
    p = sub.add_parser('plot')
    for k in ('data', 'agp1', 'agp2', 'ins1', 'ins2', 'ab_pairs', 'subga', 'subgb', 'out'):
        p.add_argument('--' + k.replace('_', '-'), dest=k, required=True)
    a = ap.parse_args(argv)
    if a.cmd == 'collect':
        collect(a)
    else:
        plot(a)


if __name__ == '__main__':
    main()
