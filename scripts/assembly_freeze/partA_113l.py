#!/usr/bin/env python3
"""Evidence tables for hap2 6B 5' contig h2tg000113l (Part A of the assembly freeze).

All coordinates are v1 hap2 (``HAP2_Teff2H6B``) unless stated; v2 = v1 for 1-71,557 (113l) and
v2 = v1 + 83,199 for the 29l core (the restored 29l head + 8-kb piece + two gaps sit in between).

Inputs (from partA_collect.sbatch): SAM text of the v1 HiFi BAM subsets, the Hi-C region pairs and the
1-Mb marginal, and the 2-kb tile PAFs.

Segments of 113l (from the tile alignments, ``tiles_vs_h2.paf``):
  F5 = 113l 1-20,000   identical to 29l core v2 545,662-565,662 (v1 462,463-482,463)
  U  = 113l 20,001-48,000 unique in hap2 (MAPQ 60; only hit is its own locus)
  F3 = 113l 48,001-71,557 identical to 29l core v2 ~565,868-581,483
The subcommands print TSV/JSON evidence; nothing is modified.
"""
import argparse
import gzip
import json
import re
from collections import Counter, defaultdict

CIG = re.compile(r'(\d+)([MIDNSHP=X])')
U = (20_001, 48_000)
L113 = 71_557
CORE_SHIFT = 83_199          # v2 = v1 + CORE_SHIFT on the 29l core


def parse_sam(path):
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as fh:
        for l in fh:
            if l.startswith('@'):
                continue
            f = l.rstrip('\n').split('\t')
            yield f


def aln(f):
    ops = [(int(n), o) for n, o in CIG.findall(f[5])]
    ref = sum(n for n, o in ops if o in 'MDN=X')
    lc = ops[0][0] if ops and ops[0][1] in 'SH' else 0
    rc = ops[-1][0] if ops and ops[-1][1] in 'SH' else 0
    big_del = [n for n, o in ops if o in 'DN' and n >= 1000]
    s = int(f[3])
    return dict(name=f[0], flag=int(f[1]), seq=f[2], start=s, end=s + ref - 1, mapq=int(f[4]), lclip=lc, rclip=rc,
                big_del=big_del, sa=next((t[5:] for t in f[11:] if t.startswith('SA:Z:')), ''), qseq=f[9])


def sa_list(sa):
    out = []
    for e in sa.strip(';').split(';'):
        if not e:
            continue
        r, p, st, cig, mq, nm = e.split(',')
        ref = sum(int(n) for n, o in CIG.findall(cig) if o in 'MDN=X')
        out.append(dict(seq=r, start=int(p), end=int(p) + ref - 1, strand=st, mapq=int(mq)))
    return out


def depth(alns, a, b, mapq=20):
    """Mean primary MAPQ>=mapq depth over [a,b] (1-based inclusive)."""
    cov = 0
    for x in alns:
        if x['flag'] & 0x904 or x['mapq'] < mapq:
            continue
        lo, hi = max(a, x['start']), min(b, x['end'])
        if hi >= lo:
            cov += hi - lo + 1
    return cov / (b - a + 1)


def spanning(alns, point, flank=5000, mapq=20):
    """Primary/supplementary MAPQ>=mapq alignments with >= flank aligned on both sides of point."""
    return sorted({x['name'] for x in alns if not x['flag'] & 0x104 and x['mapq'] >= mapq
                   and x['start'] <= point - flank and x['end'] >= point + flank})


def hifi(a):
    h2 = [aln(f) for f in parse_sam(a.h2_ends)] + [aln(f) for f in parse_sam(a.h2_int)]
    h1 = [aln(f) for f in parse_sam(a.h1_int)]
    on6b = [x for x in h2 if x['seq'] == 'HAP2_Teff2H6B']
    res = {}
    # 1. depth: unique core U vs 29l core flanks
    res['depth_U_113l'] = round(depth(on6b, *U), 2)
    res['depth_29l_core_v1_400-460kb'] = round(depth(on6b, 400_000, 460_000), 2)
    res['depth_29l_core_v1_500-560kb'] = round(depth(on6b, 500_000, 560_000), 2)
    res['depth_113l_F5_1-20kb'] = round(depth(on6b, 1, 20_000), 2)
    res['depth_29l_copy_of_flanks_v1_462-498kb'] = round(depth(on6b, 462_463, 498_284), 2)
    # 2. reads anchored >= 2 kb in U: where else do they align (SA, MAPQ>=20)?
    u_reads = {}
    for x in on6b:
        if x['flag'] & 0x4 or x['mapq'] < 20:
            continue
        ov = min(U[1], x['end']) - max(U[0], x['start']) + 1
        if ov >= 2000:
            u_reads[x['name']] = x
    sa_targets = Counter()
    joins = []
    for n, x in u_reads.items():
        for s in sa_list(x['sa']):
            if s['mapq'] < 20:
                continue
            if s['seq'] == 'HAP2_Teff2H6B' and s['start'] <= L113:
                continue
            key = f"{s['seq']}:{s['start'] // 10000 * 10}kb"
            sa_targets[key] += 1
            joins.append((n, x['start'], x['end'], s['seq'], s['start'], s['end'], s['strand']))
    res['U_reads_mapq20_anchor2kb'] = len(u_reads)
    res['U_reads_reaching_113l_start(<=1kb)'] = sum(1 for x in u_reads.values() if x['start'] <= 1000)
    res['U_reads_reaching_113l_end(>=70.5kb)'] = sum(1 for x in u_reads.values() if x['end'] >= L113 - 1000)
    res['U_reads_clip_ge1kb_at_113l_start'] = sum(1 for x in u_reads.values() if x['start'] <= 1000 and
                                                  (x['lclip'] if not x['flag'] & 16 else x['lclip']) >= 1000)
    res['U_reads_clip_ge1kb_at_113l_end'] = sum(1 for x in u_reads.values() if x['end'] >= L113 - 1000 and x['rclip'] >= 1000)
    res['U_read_SA_targets_outside_113l'] = dict(sa_targets.most_common(15))
    res['U_read_SA_examples'] = joins[:10]
    # 3. any read with alignments in both U and the 29l interior (primary in either place)
    names_29l = defaultdict(list)
    for x in on6b:
        if x['flag'] & 0x4 or x['mapq'] < 20:
            continue
        if 440_000 <= x['start'] <= 540_000 or 440_000 <= x['end'] <= 540_000:
            names_29l[x['name']].append((x['start'], x['end'], x['flag']))
    both = sorted(set(names_29l) & set(u_reads))
    res['reads_in_U_and_29l_v1_440-540kb'] = len(both)
    res['reads_in_U_and_29l_examples'] = [(n, (u_reads[n]['start'], u_reads[n]['end']), names_29l[n]) for n in both[:10]]
    # 4. deletion allele: continuous reads across the 29l collapse point (v1 ~482.5 kb) vs insertion allele
    for pt in (481_000, 482_500, 484_000):
        res[f'h2_29l_spanning_{pt}'] = len(spanning(on6b, pt))
    for pt in (30_000, 35_000, 40_000):
        res[f'h2_113l_spanning_{pt}'] = len(spanning(on6b, pt))
    # hap1: insertion allele is inside 30l at v1 hap1 6B 390,806-462,363 (v2 465,905-537,462; v2 = v1 + 75,099)
    on1 = [x for x in h1 if x['seq'] == 'HAP1_Teff1H6B']
    for v2pt in (495_000, 500_000, 505_000):
        res[f'h1_30l_spanning_v2_{v2pt}'] = len(spanning(on1, v2pt - 75_099))
    dels = [x for x in on1 if x['big_del'] and x['mapq'] >= 20]
    res['h1_reads_with_ge1kb_deletion_in_390-470kb'] = sum(1 for x in dels if 390_000 <= x['start'] <= 470_000 or 390_000 <= x['end'] <= 470_000)
    split = Counter()
    for x in on1:
        if x['mapq'] < 20 or x['flag'] & 0x4:
            continue
        if not (370_000 <= x['start'] <= 480_000):
            continue
        for s in sa_list(x['sa']):
            if s['seq'] == 'HAP1_Teff1H6B' and s['mapq'] >= 20 and 370_000 <= s['start'] <= 480_000 and abs(s['start'] - x['start']) > 20_000:
                split[x['name']] += 1
    res['h1_reads_split_within_6B_370-480kb_(>20kb_apart)'] = len(split)
    res['h1_depth_insertion_v2_480-520kb'] = round(depth(on1, 480_000 - 75_099, 520_000 - 75_099), 2)
    res['h1_depth_flank_v2_300-400kb'] = round(depth(on1, 300_000 - 75_099, 400_000 - 75_099), 2)
    return res


def tel_read_ends(a):
    """29l head telomere (v1 hap2 6A 5', head reversed at 6A 10,200-85,199 -> array at ~73.1-85.2 kb,
    TTTAGGG on +). Reads anchored >= 2 kb inside the head (left of the array) that reach the array."""
    h2 = [aln(f) for f in parse_sam(a.h2_ends)]
    s6a = [x for x in h2 if x['seq'] == 'HAP2_Teff2H6A' and not x['flag'] & 0x904 and x['mapq'] >= 20]
    out = Counter()
    arr = None
    # array location from the reference is passed in; default from the v2 sequence scan (12,076 bp)
    a0, a1 = a.array_start, a.array_end
    for x in s6a:
        if x['start'] <= a0 - 2000 and x['end'] >= a0:
            out['anchored_reaching_array'] += 1
            beyond = x['end'] - a0
            out['aligned_into_array_ge5kb'] += beyond >= 5000
            out['passes_array_end'] += x['end'] >= a1
            if x['rclip'] >= 1000:
                clip = x['qseq'][-x['rclip']:] if x['qseq'] != '*' else ''
                tf = 7 * (clip.count('TTTAGGG') + clip.count('CCCTAAA')) / max(1, len(clip))
                out['far_clip_ge1kb'] += 1
                out['far_clip_nontelomeric(<0.5)'] += tf < 0.5
    return dict(out)


def hic(a):
    """Partner profile of U (both ends MAPQ>=30, exact dedup) along v1 6B (50-kb bins), and 1-Mb genome
    partner obs/exp (end_placement normalisation) for U and for control segments of the 29l core."""
    marg = {}
    with open(a.marginal) as fh:
        next(fh)
        for l in fh:
            s, mb, e = l.split()
            marg[(s, int(mb))] = int(e)
    tot = sum(marg.values())
    segs = {
        'U_113l_20-48kb': ('HAP2_Teff2H6B', 20_000, 48_000),
        'ctl_29l_v1_200-228kb': ('HAP2_Teff2H6B', 200_000, 228_000),
        'ctl_29l_v1_300-328kb': ('HAP2_Teff2H6B', 300_000, 328_000),
        'ctl_29l_v1_520-548kb': ('HAP2_Teff2H6B', 520_000, 548_000),
        'ctl_29l_v1_90-118kb': ('HAP2_Teff2H6B', 90_000, 118_000),
    }
    seen = set()
    partners = defaultdict(list)
    op = gzip.open if a.pairs.endswith('.gz') else open
    with op(a.pairs, 'rt') as fh:
        for l in fh:
            s1, p1, m1, s2, p2, m2 = l.rstrip('\n').split('\t')
            p1, p2 = int(p1), int(p2)
            k = tuple(sorted([(s1, p1), (s2, p2)]))
            if k in seen:
                continue
            seen.add(k)
            for name, (sq, lo, hi) in segs.items():
                in1 = s1 == sq and lo <= p1 < hi
                in2 = s2 == sq and lo <= p2 < hi
                if in1 and in2:
                    continue
                if in1:
                    partners[name].append((s2, p2))
                elif in2:
                    partners[name].append((s1, p1))
    res = {}
    for name, ps in partners.items():
        n = len(ps)
        prof = Counter(p // 50_000 for s, p in ps if s == 'HAP2_Teff2H6B' and p < 1_000_000)
        mb = Counter((s, p // 1_000_000) for s, p in ps)
        oe = {k: v / (n * marg[k] / tot) for k, v in mb.items() if marg.get(k)}
        top = sorted(oe.items(), key=lambda kv: -kv[1])[:5]
        peak_bin = max(prof, key=prof.get) if prof else None
        res[name] = dict(partners=n,
                         cis_6B_lt1Mb=sum(prof.values()),
                         profile_50kb_v1=[prof.get(i, 0) for i in range(20)],
                         peak_50kb_bin_v1=f'{peak_bin * 50}-{peak_bin * 50 + 50} kb' if peak_bin is not None else None,
                         top_1Mb_oe=[(f'{s}:{b}Mb', round(v, 1), mb[(s, b)]) for (s, b), v in top])
    return res


def load_pairs(path, seq='HAP2_Teff2H6B', other=('HAP2_Teff2H6A', 10_200, 85_199)):
    """Deduplicated pairs (pos-only lists) involving ``seq`` < 1.1 Mb; partner on seq or on the 29l head
    (v1 6A 10,201-85,199, reversed). Returns cis pairs on seq and pairs between seq and the head."""
    seen = set()
    cis, head = [], []
    op = gzip.open if str(path).endswith('.gz') else open
    with op(path, 'rt') as fh:
        for l in fh:
            s1, p1, m1, s2, p2, m2 = l.rstrip('\n').split('\t')
            p1, p2 = int(p1), int(p2)
            k = (s1, p1, s2, p2) if (s1, p1) <= (s2, p2) else (s2, p2, s1, p1)
            if k in seen:
                continue
            seen.add(k)
            if s1 == seq and s2 == seq:
                cis.append((p1, p2))
            elif s1 == seq and s2 == other[0] and other[1] <= p2 < other[2]:
                head.append(p1)
            elif s2 == seq and s1 == other[0] and other[1] <= p1 < other[2]:
                head.append(p2)
    return cis, head


def hic_place(a):
    """Where along v1 6B does the unique core U (113l 20-48 kb) sit? Compare U's cis contact profile
    (20-kb bins, v1 6B 0-1.1 Mb, coverage-normalised) with the profile of every 28-kb window of the 29l
    core (known positions). Bins within 60 kb of either segment and the 113l contig itself are excluded."""
    import numpy as np
    cis, head = load_pairs(a.pairs)
    B, NB = 20_000, 55
    p = np.array(cis)
    ends = np.bincount(np.concatenate([p[:, 0], p[:, 1]]) // B, minlength=NB)[:NB].astype(float)
    def profile(lo, hi):
        m1 = (p[:, 0] >= lo) & (p[:, 0] < hi) & ~((p[:, 1] >= lo) & (p[:, 1] < hi))
        m2 = (p[:, 1] >= lo) & (p[:, 1] < hi) & ~((p[:, 0] >= lo) & (p[:, 0] < hi))
        part = np.concatenate([p[m1, 1], p[m2, 0]])
        part = part[part < NB * B]
        return np.bincount(part // B, minlength=NB)[:NB].astype(float)
    u = profile(*U)
    res = dict(U_cis_partners_lt1p1Mb=int(u.sum()), U_head_pairs=0)
    rows = []
    for lo in range(80_000, 1_000_000, 10_000):
        hi = lo + 28_000
        w = profile(lo, hi)
        mask = np.ones(NB, bool)
        mask[: 72_000 // B + 1] = False                       # 113l itself (and U)
        mask[max(0, (lo - 60_000) // B): (hi + 60_000) // B + 1] = False
        mask &= ends > 0.2 * np.median(ends[ends > 0])
        x, y = u[mask] / ends[mask], w[mask] / ends[mask]
        if x.sum() == 0 or y.sum() == 0:
            continue
        r = float(np.corrcoef(np.log1p(x * 1e3), np.log1p(y * 1e3))[0, 1])
        rows.append((lo, hi, r, int(w.sum())))
    rows.sort(key=lambda t: -t[2])
    res['best_windows_v1'] = [dict(v1=f'{lo}-{hi}', v2=f'{lo + CORE_SHIFT}-{hi + CORE_SHIFT}', r=round(r, 3), partners=n) for lo, hi, r, n in rows[:5]]
    res['worst_windows_v1'] = [dict(v1=f'{lo}-{hi}', r=round(r, 3)) for lo, hi, r, n in rows[-3:]]
    near = [r for lo, hi, r, n in rows if lo < 200_000]
    res['best_r_v1_lt200kb (next to the current v2 position)'] = round(max(near), 3) if near else None
    res['windows_tested'] = len(rows)
    # U <-> 29l head (v2 neighbours if 113l were at the 6B 5' end) vs 28-kb core windows at known distances
    hd = np.array(head)
    res['pairs_head_x_U'] = int(((hd >= U[0]) & (hd < U[1])).sum())
    for lo in (90_000, 200_000, 300_000, 460_000, 520_000, 700_000):
        res[f'pairs_head_x_v1_{lo}-{lo + 28_000}'] = int(((hd >= lo) & (hd < lo + 28_000)).sum())
    res['ends_U'] = int(((p[:, 0] >= U[0]) & (p[:, 0] < U[1])).sum() + ((p[:, 1] >= U[0]) & (p[:, 1] < U[1])).sum())
    return res


def hic_local(a):
    """end_placement-style local test at 100-kb scale: U's pairs to the proposed window (v1 6B 432.5-532.5 kb,
    centred on the 29l collapse at v1 482.5 kb) vs the current v2 neighbourhood (the 29l head, v1 6A
    10,201-85,199, plus v1 6B 71,658-96,657), each obs/exp against the window's own MAPQ-passing ends."""
    total = 0
    with open(a.marginal) as fh:
        next(fh)
        for l in fh:
            total += int(l.split()[2])
    wins = {'proposed_v1_6B_432.5-532.5kb': [('HAP2_Teff2H6B', 432_500, 532_500)],
            'current_head_plus_core_start': [('HAP2_Teff2H6A', 10_200, 85_199), ('HAP2_Teff2H6B', 71_657, 96_657)]}
    seen = set()
    ends = Counter()
    pairs = Counter()
    u_tot = 0
    def inwin(sq, p):
        return [k for k, ivs in wins.items() if any(sq == s and lo <= p < hi for s, lo, hi in ivs)]
    op = gzip.open if a.pairs.endswith('.gz') else open
    with op(a.pairs, 'rt') as fh:
        for l in fh:
            s1, p1, m1, s2, p2, m2 = l.rstrip('\n').split('\t')
            p1, p2 = int(p1), int(p2)
            k = (s1, p1, s2, p2) if (s1, p1) <= (s2, p2) else (s2, p2, s1, p1)
            if k in seen:
                continue
            seen.add(k)
            for sq, p in ((s1, p1), (s2, p2)):
                for w in inwin(sq, p):
                    ends[w] += 1
            u1 = s1 == 'HAP2_Teff2H6B' and U[0] <= p1 < U[1]
            u2 = s2 == 'HAP2_Teff2H6B' and U[0] <= p2 < U[1]
            if u1 == u2:
                continue
            u_tot += 1
            sq, p = (s2, p2) if u1 else (s1, p1)
            for w in inwin(sq, p):
                pairs[w] += 1
    res = dict(U_partner_pairs=u_tot, total_ends=total)
    for w in wins:
        exp = u_tot * ends[w] / total
        res[w] = dict(pairs=pairs[w], window_ends=ends[w], obs_exp=round(pairs[w] / exp, 1) if exp else None)
    return res


def main(argv=None):
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    h = sub.add_parser('hifi')
    h.add_argument('--h2-ends', required=True)
    h.add_argument('--h2-int', required=True)
    h.add_argument('--h1-int', required=True)
    t = sub.add_parser('tel')
    t.add_argument('--h2-ends', required=True)
    t.add_argument('--array-start', type=int, required=True)
    t.add_argument('--array-end', type=int, required=True)
    c = sub.add_parser('hic')
    c.add_argument('--pairs', required=True)
    c.add_argument('--marginal', required=True)
    pl = sub.add_parser('hicplace')
    pl.add_argument('--pairs', required=True)
    lo = sub.add_parser('hiclocal')
    lo.add_argument('--pairs', required=True)
    lo.add_argument('--marginal', required=True)
    a = ap.parse_args(argv)
    r = {'hiclocal': hic_local, 'hifi': hifi, 'tel': tel_read_ends, 'hic': hic, 'hicplace': hic_place}[a.cmd](a)
    print(json.dumps(r, indent=1))


if __name__ == '__main__':
    main()
