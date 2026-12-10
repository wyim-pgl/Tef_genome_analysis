#!/usr/bin/env python3
"""Collect HiFi and Hi-C evidence per region into analysis tables.

Usage: summarize.py --results R --regions regions.tsv --out-dir analysis/end_placement
Inputs in R: hic_{hap1,hap2,pilot}.{contacts,bins,marginal}.tsv, hifi_{h1,h2,db}.*.tsv
Writes
  hic_partners.tsv   per region x dataset: pairs, top-3 partner 1-Mb bins (count, obs/exp),
                     own-chromosome share, and whether the top O/E bin lies on the own chromosome
                     within 2 Mb of the region (control sanity metric)
  hifi_span.tsv      spanning reads for telomere arrays, junction gaps and controls
  hifi_components.tsv  depth, reads with distant SA, boundary-clipped reads and their SA targets
  controls_check.tsv summary of the control sanity metrics
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

MIN_PAIRS_BIN = 5


def short(seq):
    return seq.replace('HAP1_Teff1H', 'h1:').replace('HAP2_Teff2H', 'h2:')


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


def hic_table(res, regions, ds):
    p = Path(res)
    if not (p / f'hic_{ds}.bins.tsv').exists():
        return []
    marg = {(r['seq'], int(r['mb'])): int(r['ends']) for r in read_tsv(p / f'hic_{ds}.marginal.tsv')} \
        if (p / f'hic_{ds}.marginal.tsv').exists() else {}
    mtot = sum(marg.values()) or 1
    bins = defaultdict(list)
    for r in read_tsv(p / f'hic_{ds}.bins.tsv'):
        bins[r['region_id']].append((r['partner_seq'], int(r['partner_mb']), int(r['pairs'])))
    out = []
    for rid, reg in regions.items():
        if rid not in bins:
            continue
        b = bins[rid]
        n = sum(x[2] for x in b)
        own = sum(x[2] for x in b if x[0] == reg['seq'])
        scored = []
        for seq, mb, c in b:
            e = n * marg.get((seq, mb), 0) / mtot
            scored.append((seq, mb, c, c / e if e else float('nan')))
        by_count = sorted(scored, key=lambda x: -x[2])[:3]
        by_oe = sorted([x for x in scored if x[2] >= MIN_PAIRS_BIN], key=lambda x: -x[3])[:3]
        s_mb, e_mb = int(reg['start']) // 1_000_000, (int(reg['end']) - 1) // 1_000_000
        top_local = bool(by_oe) and by_oe[0][0] == reg['seq'] and s_mb - 2 <= by_oe[0][1] <= e_mb + 2
        fmt = lambda xs: ' '.join(f'{short(s)}:{m}Mb({c},{oe:.1f}x)' for s, m, c, oe in xs) or '-'
        out.append(dict(region_id=rid, kind=reg['kind'], candidate=reg['candidate'], dataset=ds,
                        partner_pairs=n, own_chrom_frac=f'{own / n:.2f}' if n else 'NA',
                        top_by_count=fmt(by_count), top_by_obs_exp=fmt(by_oe),
                        top_oe_bin_local=int(top_local) if by_oe else 'NA'))
    return out


def write(path, rows):
    if not rows:
        return
    with open(path, 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--results', required=True)
    ap.add_argument('--regions', required=True)
    ap.add_argument('--out-dir', required=True)
    a = ap.parse_args()
    regions = {r['region_id']: r for r in read_tsv(a.regions)}
    res = Path(a.results)
    out = Path(a.out_dir)

    hic = []
    for ds, asm in (('hap1', 'h1'), ('hap2', 'h2'), ('hap1_interim', 'h1'), ('hap2_interim', 'h2'), ('pilot', 'h1')):
        sub = {k: v for k, v in regions.items() if v['asm'] == asm}
        hic += hic_table(res, sub, ds)
    write(out / 'hic_partners.tsv', hic)

    span, comp = [], []
    for asm in ('h1', 'h2', 'db'):
        f = res / f'hifi_{asm}.span.tsv'
        if not f.exists():
            continue
        tel = {}
        if (res / f'hifi_{asm}.tel.tsv').exists():
            for i, r in enumerate(read_tsv(res / f'hifi_{asm}.tel.tsv')):
                tel.setdefault(r['region_id'], []).append(r)
        for r in read_tsv(f):
            r = dict(asm=asm, **r)
            if r['kind'] == 'tel_array':
                base, j = r['region_id'].rsplit('_a', 1)
                t = tel[base][int(j)]
                r['note'] = f"{t['orient']} {t['tel_bp']} bp"
            else:
                r['note'] = ''
            span.append(r)
        dep = {r['region_id']: r['mean_depth'] for r in read_tsv(res / f'hifi_{asm}.depth.tsv')}
        sa = defaultdict(list)
        nreads = {}
        for r in read_tsv(res / f'hifi_{asm}.sa.tsv'):
            nreads[r['region_id']] = (r['n_reads'], r['n_reads_distant_sa'])
            if r['dest_seq'] != '-':
                sa[r['region_id']].append((short(r['dest_seq']), r['dest_mb'], int(r['n'])))
        bnd = defaultdict(dict)
        for r in read_tsv(res / f'hifi_{asm}.boundary.tsv'):
            bnd[r['region_id']][r['side']] = f"{r['n_clipped_reads']} clipped; SA near={r['sa_same_neighbourhood']}; far={r['sa_destinations']}"
        for rid, (n, nd) in nreads.items():
            top = sorted(sa[rid], key=lambda x: -x[2])[:3]
            comp.append(dict(asm=asm, region_id=rid, kind=regions[rid]['kind'] if rid in regions else '',
                             mean_depth=dep.get(rid, 'NA'), reads=n, reads_distant_sa=nd,
                             top_sa_dest=' '.join(f'{s}:{m}Mb({c})' for s, m, c in top) or '-',
                             left_boundary=bnd[rid].get('L', ''), right_boundary=bnd[rid].get('R', '')))
    write(out / 'hifi_span.tsv', span)
    write(out / 'hifi_components.tsv', comp)

    # control sanity summary
    chk = []
    for ds in ('hap1', 'hap2', 'hap1_interim', 'hap2_interim', 'pilot'):
        for kind in ('ctl_tel_end', 'ctl_comp'):
            rows = [r for r in hic if r['dataset'] == ds and r['kind'] == kind and r['top_oe_bin_local'] != 'NA']
            if rows:
                k = sum(int(r['top_oe_bin_local']) for r in rows)
                chk.append(dict(test=f'Hi-C {ds} {kind}: top O/E partner bin on own chromosome within 2 Mb',
                                n=len(rows), pass_n=k))
    for asm in ('h1', 'h2', 'db'):
        for kind in ('ctl_point', 'ctl_gap'):
            rows = [r for r in span if r['asm'] == asm and r['kind'] == kind]
            if rows:
                vals = sorted(int(r['spanning']) for r in rows)
                chk.append(dict(test=f'HiFi {asm} {kind}: spanning reads (min/median/max)', n=len(rows),
                                pass_n=f'{vals[0]}/{vals[len(vals) // 2]}/{vals[-1]}'))
        dv = sorted(float(r['mean_depth']) for r in comp if r['asm'] == asm and r['kind'] == 'ctl_comp')
        if dv:
            chk.append(dict(test=f'HiFi {asm} ctl_comp mean depth (min/median/max)', n=len(dv),
                            pass_n=f'{dv[0]:.1f}/{dv[len(dv) // 2]:.1f}/{dv[-1]:.1f}'))
        sv = [int(r['reads_distant_sa']) / max(1, int(r['reads'])) for r in comp
              if r['asm'] == asm and r['kind'] in ('ctl_comp', 'ctl_tel_end')]
        if sv:
            sv.sort()
            chk.append(dict(test=f'HiFi {asm} controls: fraction of reads with distant SA (min/median/max)',
                            n=len(sv), pass_n=f'{sv[0]:.3f}/{sv[len(sv) // 2]:.3f}/{sv[-1]:.3f}'))
    write(out / 'controls_check.tsv', chk)


if __name__ == '__main__':
    main()
