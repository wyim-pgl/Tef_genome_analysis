#!/usr/bin/env python3
"""Evidence lines for interior placement candidates (assembly freeze, v2.1 -> v2.2).

For each candidate piece (coordinates on the scanned assembly, 1-based inclusive) three independent
lines are evaluated, following ``analysis/end_placement`` (minimum standard):

  1. Hi-C (full library, unique MAPQ30 chromosome pairs, v1 -> v2 -> v2.1 lift, exact dedup):
     pairs from the piece to the proposed 1-Mb window and to each 1-Mb current flank (the core
     sequence next to the candidate cluster, cluster pieces excluded), each as obs/exp against that
     window's own pair-end count. Line met when proposed >= 5 pairs and obs/exp >= 2 x the best
     current flank. Rejection by Hi-C: best current flank obs/exp <= 0.5 x the top far bin.
  2. Unique HiFi (v1 BAM of the assembly reads; primary or supplementary MAPQ >= 20 records with >= 1 kb
     inside the piece; SA entries MAPQ >= 20, >= 1 kb aligned, edit distance <= 2 %, lifted v1 -> scanned assembly): reads with an SA in the
     proposed window +- 1 Mb (line met at >= 3) vs reads with an SA in the current flanks.
  3. Contig continuity: supplied from the AGP (raw contig neighbour of the piece), not computed here.

Each read and each Hi-C pair is used for one line only; continuity is assembly structure.
"""
import argparse
import csv
import json
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import hic_interior as H  # noqa: E402

CIG = re.compile(r'(\d+)([MIDNSHP=X])')
MB = 1_000_000
MAX_DIV = 0.02   # SA segments with > 2 % edit distance are repeat copies (HiFi reads are ~99.9 % accurate)


def load_pairs(npz, crosswalks, fai):
    d = np.load(npz)
    names = [str(x) for x in d['chroms']]
    c1, p1, c2, p2 = d['c1'].astype(np.int16), d['p1'].astype(np.int64), d['c2'].astype(np.int16), d['p2'].astype(np.int64)
    lengths = {H.strip_prefix(k): v for k, v in H.read_fai(fai).items()}
    out = H.chrom_order(lengths)
    for xw in crosswalks:
        x = H.load_crosswalk(xw)
        n1, q1 = H.lift_arrays(names, c1, p1, x, out)
        n2, q2 = H.lift_arrays(names, c2, p2, x, out)
        k = (n1 >= 0) & (n2 >= 0)
        c1, p1, c2, p2 = n1[k], q1[k], n2[k], q2[k]
        names = out
    return names, c1, p1, c2, p2


def hic_line(names, c1, p1, c2, p2, cand):
    idx = {n: i for i, n in enumerate(names)}
    ends_c = np.concatenate([c1, c2]); ends_p = np.concatenate([p1, p2])
    part_c = np.concatenate([c2, c1]); part_p = np.concatenate([p2, p1])
    total = ends_c.size

    def in_iv(cc, pp, seq, a, b):
        return (cc == idx[seq]) & (pp >= a - 1) & (pp < b)

    sel = np.zeros(total, bool)
    for seq, a, b in cand['pieces']:
        sel |= in_iv(ends_c, ends_p, seq, a, b)
    pc, pp = part_c[sel], part_p[sel]
    # exclude partners inside the candidate's own cluster zone (co-misplaced neighbours)
    zs, za, zb = cand['zone']
    keep = ~in_iv(pc, pp, zs, za, zb)
    pc, pp = pc[keep], pp[keep]
    n = int(pc.size)
    res = dict(piece_partner_pairs=n)
    wins = {'proposed': [cand['proposed']]}
    for i, f in enumerate(cand['flanks']):
        wins[f'current_flank{i + 1}'] = [f]
    for w, ivs in wins.items():
        seq, a, b = ivs[0]
        obs = int(in_iv(pc, pp, seq, a, b).sum())
        wends = int(in_iv(ends_c, ends_p, seq, a, b).sum())
        exp = n * wends / total
        res[w] = dict(window=f'{seq}:{a}-{b}', pairs=obs, window_ends=wends, obs_exp=round(obs / exp, 2) if exp else None)
    # top 1-Mb partner bin genome-wide (obs/exp)
    lengths_bins = {}
    best = (0, None, 0)
    for ci, name in enumerate(names):
        m = pc == ci
        if not m.any():
            continue
        cnt = np.bincount(pp[m] // MB)
        e = np.bincount(ends_p[ends_c == ci] // MB, minlength=cnt.size)[:cnt.size]
        for b_, (o, we) in enumerate(zip(cnt, e)):
            if o >= 5 and we:
                oe = o / (n * we / total)
                if oe > best[0]:
                    best = (oe, f'{name}:{b_}-{b_ + 1}Mb', int(o))
    res['top_bin'] = dict(bin=best[1], obs_exp=round(best[0], 2), pairs=best[2])
    flank_best = max((res[k]['obs_exp'] or 0) for k in res if k.startswith('current_flank'))
    prop = res['proposed']
    res['destination_line'] = bool(prop['pairs'] >= 5 and prop['obs_exp'] and prop['obs_exp'] >= 2 * max(flank_best, 1e-9))
    res['rejection_line'] = bool(best[0] and flank_best <= 0.5 * best[0])
    return res


def inverse_rows(xw_path):
    """scanned-assembly interval -> v1 intervals (only for crosswalks whose target is the scanned assembly)."""
    rows = []
    with open(xw_path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            if r['v2_file'] != 'genome':
                continue
            rows.append((r['v2_seq'], int(r['v2_start']), int(r['v2_end']), r['v1_seq'], int(r['v1_start']), int(r['v1_end']), r['rel']))
    return rows


def to_v1(rows, seq, a, b):
    out = []
    for s, x0, x1, v1s, y0, y1, rel in rows:
        if s != seq or x1 < a or x0 > b:
            continue
        lo, hi = max(a, x0), min(b, x1)
        if rel == '+':
            out.append((v1s, y0 + lo - x0, y0 + hi - x0))
        else:
            out.append((v1s, y1 - (hi - x0), y1 - (lo - x0)))
    return out


def lift_point(xws, seq, pos):
    """v1 (seq without prefix, 1-based) through the crosswalk chain."""
    for x in xws:
        rows = x.get(seq)
        if not rows:
            return None
        hit = None
        for s0, e0, ts, a, b, rel in rows:
            if s0 < pos <= e0:
                off = pos - 1 - s0
                hit = (ts, a + off if rel == '+' else b - off)
                break
        if hit is None:
            return None
        seq, pos = hit
    return seq, pos


def hifi_line(bam, samtools, prefix, v1_ivs, xws, cand):
    names_prop, names_flank, names_any = set(), set(), set()
    pseq, pa, pb = cand['proposed']
    for v1s, a, b in v1_ivs:
        reg = f'{prefix}{v1s}:{a}-{b}'
        out = subprocess.run([samtools, 'view', '-q', '20', '-F', '0x104', bam, reg], capture_output=True, text=True, check=True).stdout
        for l in out.splitlines():
            f = l.split('\t')
            ops = [(int(n), o) for n, o in CIG.findall(f[5])]
            ref = sum(n for n, o in ops if o in 'MDN=X')
            s = int(f[3]); e = s + ref - 1
            if min(e, b) - max(s, a) + 1 < 1000:
                continue
            sa = next((t[5:] for t in f[11:] if t.startswith('SA:Z:')), '')
            for ent in sa.strip(';').split(';'):
                if not ent:
                    continue
                r, p, st, cg, mq, nm = ent.split(',')
                if int(mq) < 20:
                    continue
                alen = sum(int(n_) for n_, o_ in CIG.findall(cg) if o_ in 'M=XI')
                if alen < 1000 or int(nm) > MAX_DIV * alen:
                    continue                      # divergent repeat hit, not the same molecule's locus
                lp = lift_point(xws, r[len(prefix):] if r.startswith(prefix) else r, int(p))
                if lp is None:
                    continue
                if any(lp[0] == s_ and a_ <= lp[1] <= b_ for s_, a_, b_ in cand['pieces']) or \
                        (lp[0] == cand['zone'][0] and cand['zone'][1] <= lp[1] <= cand['zone'][2]):
                    continue
                names_any.add(f[0])
                if lp[0] == pseq and pa - MB <= lp[1] <= pb + MB:
                    names_prop.add(f[0])
                if any(lp[0] == s_ and a_ - MB // 2 <= lp[1] <= b_ for s_, a_, b_ in cand['flanks']):
                    names_flank.add(f[0])
    return dict(reads_with_SA_outside=len(names_any), reads_SA_to_proposed_pm1Mb=len(names_prop),
                reads_SA_to_current_flanks=len(names_flank), destination_line=len(names_prop) >= 3,
                rejection_line=len(names_prop) >= 3 and len(names_flank) == 0)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--candidates', required=True, help='JSON list of candidates')
    ap.add_argument('--npz', required=True)
    ap.add_argument('--crosswalk', action='append', required=True, help='v1->v2 [then v2->v2.1]')
    ap.add_argument('--fai', required=True)
    ap.add_argument('--bam', required=True)
    ap.add_argument('--bam-prefix', required=True, help='HAP1_ or HAP2_')
    ap.add_argument('--samtools', default='samtools')
    ap.add_argument('--out', required=True)
    a = ap.parse_args(argv)
    cands = json.loads(Path(a.candidates).read_text())
    names, c1, p1, c2, p2 = load_pairs(a.npz, a.crosswalk, a.fai)
    xws = [H.load_crosswalk(x) for x in a.crosswalk]
    # inverse: scanned -> v1 by composing inverse rows of each step
    inv_steps = [inverse_rows(x) for x in a.crosswalk]
    res = {}
    for c in cands:
        ivs = [(s, x, y) for s, x, y in c['pieces']]
        for rows in reversed(inv_steps):
            ivs = [iv for s, x, y in ivs for iv in to_v1(rows, s, x, y)]
        r = dict(id=c['id'], pieces=c['pieces'], v1_intervals=ivs, proposed=c['proposed'], continuity=c.get('continuity', ''))
        r['hic'] = hic_line(names, c1, p1, c2, p2, c)
        r['hifi'] = hifi_line(a.bam, a.samtools, a.bam_prefix, ivs, xws, c)
        r['continuity_line'] = bool(c.get('continuity_destination'))
        r['continuity_rejects_current'] = bool(c.get('continuity_rejects_current'))
        dest = [r['hic']['destination_line'], r['hifi']['destination_line'], r['continuity_line']]
        rej = [r['hic']['rejection_line'] or r['hic']['destination_line'], r['hifi']['rejection_line'] or r['hifi']['destination_line'],
               r['continuity_rejects_current'] or r['continuity_line']]
        r['n_destination_lines'] = sum(dest)
        r['n_rejection_lines'] = sum(rej)
        r['verdict'] = 'relocate' if sum(dest) >= 2 else ('detach' if sum(rej) >= 2 else 'leave_flag')
        res[c['id']] = r
        print(c['id'], r['verdict'], 'dest', dest, 'rej', rej, file=sys.stderr)
    Path(a.out).write_text(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
