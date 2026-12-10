#!/usr/bin/env python3
"""Define candidate and control regions for the G7 end-placement test.

Read-only inputs (nothing in the assembly is modified):
  - AGP component table  analysis/genome_publication/agp_component_followup/components.tsv
    (hap1/hap2 AGP objects ChrNN == release chromosomes HAP{1,2}_Teff{1,2}HNN, same coordinates)
  - per-chromosome structure table analysis/genome_structure/per_chromosome.tsv
  - tidk 10-kb window tables (remote genome_structure struct/{h1,h2,db}/), passed with --tidk-dir

Output: one BED-like TSV (0-based half-open) with columns
  region_id  asm  seq  start  end  kind  candidate  note
kinds
  term_comp      AGP component inside a candidate terminal zone (hap1/hap2)
  tel_array      telomeric window run (>=100 copies/10 kb) inside a candidate end
  junction       AGP gap bounding a terminal zone (inner side) - HiFi span expected 0
  ctl_comp       random internal uncut component 25-150 kb, >3 Mb from either end
  ctl_tel_end    terminal 200 kb of a telomere-positive end
  ctl_gap        random internal gap, both neighbours >= 50 kb, >3 Mb from either end
  ctl_point      random position >= 100 kb inside a component of >= 1 Mb (HiFi span positive control)
"""
import argparse
import csv
import random
from pathlib import Path

SEED = 20261003
TEL_MIN = 100          # copies per 10-kb window, same threshold as genome_structure
CORE_MIN = 300_000     # first component >= this, scanning inward, is the chromosome core
ZONE_MAX = 700_000     # never look further than this from an end

ASM_PREFIX = {'1': ('h1', 'HAP1_Teff1H'), '2': ('h2', 'HAP2_Teff2H')}

# Candidates from analysis/genome_structure/README.md flags 2-4 (asm, chrom, end)
CANDIDATES = [
    ('h1', '2A', '5p'), ('h1', '2A', '3p'), ('h1', '5B', '5p'), ('h1', '7A', '5p'),
    ('h1', '9A', '5p'), ('h1', '9B', '5p'), ('h1', '9B', '3p'), ('h1', '10B', '5p'),
    ('h1', '10B', '3p'),   # terminal ~180 kb, no telomere (flag 4)
    ('h2', '4A', '3p'), ('h2', '4B', '3p'), ('h2', '6A', '5p'), ('h2', '10B', '5p'),
    ('db', '3B', '5p'), ('db', '5B', '3p'),
]


def read_components(path):
    """Return {(asm, chrom): [row,...]} sorted by begin; rows keep AGP 1-based coords."""
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            asm, prefix = ASM_PREFIX[r['hap']]
            chrom = r['object'].replace('Chr', '')
            rec = dict(begin=int(r['begin']), end=int(r['end']), comp=r['component'],
                       cat=r['category'], strand=r['strand'], seq=prefix + chrom)
            out.setdefault((asm, chrom), []).append(rec)
    for v in out.values():
        v.sort(key=lambda x: x['begin'])
    return out


def terminal_zone(rows, end):
    """Components distal to the first >= CORE_MIN component, scanning inward from `end`.

    Returns (zone_components, junction_gap) where junction_gap is the AGP gap between the
    zone and the core (None if the terminal component is itself the core).
    """
    seq = rows if end == '5p' else rows[::-1]
    zone, last_gap = [], None
    for r in seq:
        if r['cat'] == 'gap':
            last_gap = r
            continue
        if r['end'] - r['begin'] + 1 >= CORE_MIN:
            return zone, (last_gap if zone else None)
        zone.append(r)
    return zone, last_gap


def tel_arrays(tidk_rows, length, end, max_dist=ZONE_MAX):
    """Runs of consecutive >= TEL_MIN windows within max_dist of an end.

    tidk `window` is the window end (1-based inclusive end, 10 kb windows).
    Returns list of (start0, end0, fwd, rev) with counts summed over the run.
    """
    hits = []
    for w_end, fwd, rev in tidk_rows:
        w_start = max(0, w_end - 10_000)
        dist = w_start if end == '5p' else length - w_end
        if dist <= max_dist and fwd + rev >= TEL_MIN:
            hits.append((w_start, w_end, fwd, rev))
    hits.sort()
    runs = []
    for h in hits:
        if runs and h[0] <= runs[-1][1]:
            s, e, f, r = runs[-1]
            runs[-1] = (s, max(e, h[1]), f + h[2], r + h[3])
        else:
            runs.append(h)
    return runs


def read_tidk(path):
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            out.setdefault(r['id'], []).append(
                (int(r['window']), int(r['forward_repeat_number']), int(r['reverse_repeat_number'])))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--components', required=True)
    ap.add_argument('--per-chrom', required=True)
    ap.add_argument('--tidk-dir', required=True, help='dir with {h1,h2,db}.tidk_TTTAGGG_w10000_*.tsv')
    ap.add_argument('--out', required=True)
    a = ap.parse_args()

    comps = read_components(a.components)
    pc = {}
    with open(a.per_chrom) as fh:
        for r in csv.DictReader(fh, delimiter='\t'):
            pc[r['chrom']] = r      # chrom like h1_2A, db_3B
    tidk = {}
    for asm in ('h1', 'h2', 'db'):
        tidk.update(read_tidk(next(Path(a.tidk_dir).glob(f'{asm}.tidk_TTTAGGG_w10000_*.tsv'))))

    rows = []

    def add(rid, asm, seq, s0, e0, kind, cand, note=''):
        rows.append((rid, asm, seq, s0, e0, kind, cand, note))

    for asm, chrom, end in CANDIDATES:
        cid = f'{asm}_{chrom}_{end}'
        key = f'{asm}_{chrom}'
        L = int(pc[key]['length_bp'])
        seq = pc[key]['original_id'] if asm != 'db' else chrom
        for i, (s0, e0, f, r) in enumerate(tel_arrays(tidk.get(key, []), L, end)):
            orient = 'TTTAGGG' if f > r else 'CCCTAAA'
            ok = (orient == 'CCCTAAA') == (end == '5p')
            add(f'{cid}_tel{i}', asm, seq, s0, e0, 'tel_array', cid,
                f'fwd={f};rev={r};orient={orient};orient_ok={int(ok)}')
        if asm == 'db':
            continue  # no Dabbi AGP; gaps are derived remotely from N runs
        zone, gap = terminal_zone(comps[(asm, chrom)], end)
        for c in zone:
            add(f"{cid}_{c['comp']}", asm, seq, c['begin'] - 1, c['end'], 'term_comp', cid,
                f"strand={c['strand']}")
        if gap:
            add(f'{cid}_junction', asm, seq, gap['begin'] - 1, gap['end'], 'junction', cid)

    rng = random.Random(SEED)
    for asm in ('h1', 'h2'):
        ccomp, cgap, cpoint, cend = [], [], [], []
        for (a2, chrom), rr in comps.items():
            if a2 != asm or not chrom[0].isdigit():
                continue
            L = max(r['end'] for r in rr)
            seq = rr[0]['seq']
            for i, r in enumerate(rr):
                ln = r['end'] - r['begin'] + 1
                far = r['begin'] > 3_000_000 and r['end'] < L - 3_000_000
                if r['cat'] == 'uncut' and 25_000 <= ln <= 150_000 and far:
                    ccomp.append((seq, r['begin'] - 1, r['end'], r['comp']))
                if r['cat'] == 'gap' and far and 0 < i < len(rr) - 1:
                    nb = [rr[i - 1], rr[i + 1]]
                    if all(n['end'] - n['begin'] + 1 >= 50_000 for n in nb):
                        cgap.append((seq, r['begin'] - 1, r['end'], f"{nb[0]['comp']}|{nb[1]['comp']}"))
                if r['cat'] != 'gap' and ln >= 1_000_000:
                    p = rng.randint(r['begin'] + 100_000, r['end'] - 100_000)
                    cpoint.append((seq, p - 1, p, r['comp']))
            key = f'{asm}_{chrom}'
            for end, col in (('5p', 'telo5_copies'), ('3p', 'telo3_copies')):
                if int(pc[key][col]) >= TEL_MIN:
                    s0, e0 = (0, 200_000) if end == '5p' else (L - 200_000, L)
                    cend.append((seq, s0, e0, f'{key}_{end}'))
        for lst, kind, n in ((ccomp, 'ctl_comp', 15), (cgap, 'ctl_gap', 20),
                             (cpoint, 'ctl_point', 20), (cend, 'ctl_tel_end', 40)):
            lst.sort()
            pick = sorted(rng.sample(lst, min(n, len(lst))))
            for j, (seq, s0, e0, note) in enumerate(pick):
                add(f'{asm}_{kind}{j:02d}', asm, seq, s0, e0, kind, 'control', note)

    with open(a.out, 'w') as fh:
        fh.write('region_id\tasm\tseq\tstart\tend\tkind\tcandidate\tnote\n')
        for r in rows:
            fh.write('\t'.join(map(str, r)) + '\n')
    print(f'{len(rows)} regions -> {a.out}')


if __name__ == '__main__':
    main()
