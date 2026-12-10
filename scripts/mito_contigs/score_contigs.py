#!/usr/bin/env python3
"""Per-contig evidence table for the mt-candidate unplaced contigs (analysis/mito_contigs).

Inputs (all paths given on the command line, no defaults):
  --fa        candidate contigs FASTA (v1 names, no HAP prefix)
  --mt-paf    candidates vs grass mitogenomes (minimap2 -x asm20 -c)
  --pt-paf    candidates vs E. tef plastome (minimap2 -x asm20 -c)
  --draft-paf candidates vs accepted teff mt draft (minimap2 -x asm5 -c)  [optional]
  --self-paf  candidates all-vs-all (minimap2 -x asm5 -X -c)
  --depth     samtools depth -a files (HAP{h}_ seqids), MAPQ>=0 then MAPQ>=20, per hap
  --cov-mq20  samtools coverage of the whole hap1 assembly at MAPQ>=20 (nuclear baseline)
  --geta      GETA transcript lines (GTF, HAP{h}_ seqids)
  --helixer   Helixer gene lines (GFF3, HAP1_ seqids)
  --mtgenes   blastn hits of reference mt CDS (outfmt 6 + qlen) on candidates [optional]
Thresholds are fixed constants below; they were written before scoring (README section 2).
"""
import argparse
import statistics
import sys
from collections import defaultdict

MT_MIN_BLOCK, MT_MIN_ID = 300, 0.80          # heterologous grass mt homology
PT_MIN_BLOCK, PT_MIN_ID = 300, 0.90          # plastid (MTPT) homology
DRAFT_MIN_BLOCK, DRAFT_MIN_ID = 1000, 0.99   # same-species draft
SELF_MIN_BLOCK, SELF_MIN_ID = 1000, 0.99     # redundancy among candidates
MITO_DRAFT_FRAC = 0.90                       # rule M
NUC_SEG_MIN = 5000                           # rule N: non-organellar segment length
NUC_DEPTH_LO, NUC_DEPTH_HI = 0.5, 1.5        # rule N: x nuclear median


def merge(iv):
    out = []
    for a, b in sorted(iv):
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def covered(iv):
    return sum(b - a for a, b in merge(iv))


def complement(iv, length):
    gaps, pos = [], 0
    for a, b in merge(iv):
        if a > pos:
            gaps.append((pos, a))
        pos = max(pos, b)
    if pos < length:
        gaps.append((pos, length))
    return gaps


def read_fa_lengths(path):
    lens, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                name = line[1:].split()[0]
                lens[name] = 0
            else:
                lens[name] += len(line.strip())
    return lens


def paf_intervals(path, min_block, min_id, symmetric=False):
    iv, best = defaultdict(list), defaultdict(float)
    tgt = defaultdict(set)
    if not path:
        return iv, best, tgt
    with open(path) as fh:
        for line in fh:
            f = line.rstrip('\n').split('\t')
            q, qs, qe, t, ts, te = f[0], int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8])
            nm, blk = int(f[9]), int(f[10])
            if q == t or blk < min_block or nm / blk < min_id:
                continue
            iv[q].append((qs, qe))
            best[q] = max(best[q], nm / blk)
            tgt[q].add(t)
            if symmetric:
                iv[t].append((ts, te))
                tgt[t].add(q)
    return iv, best, tgt


def strip(s):
    return s.split('_', 1)[1] if s.startswith(('HAP1_', 'HAP2_')) else s


def read_depth(paths):
    d = defaultdict(dict)
    for p in paths:
        with open(p) as fh:
            for line in fh:
                c, pos, dep = line.split('\t')
                d[strip(c)][int(pos) - 1] = int(dep)
    return d


def seg_median(dep, a, b):
    vals = [dep.get(i, 0) for i in range(a, b)]
    return statistics.median(vals) if vals else float('nan')


def main():
    ap = argparse.ArgumentParser()
    for k in ('fa', 'mt-paf', 'pt-paf', 'self-paf', 'cov-mq20', 'geta', 'helixer'):
        ap.add_argument('--' + k, required=True)
    ap.add_argument('--draft-paf')
    ap.add_argument('--mtgenes')
    ap.add_argument('--depth-q0', nargs='+', required=True)
    ap.add_argument('--depth-q20', nargs='+', required=True)
    a = ap.parse_args()

    lens = read_fa_lengths(a.fa)
    mt_iv, mt_best, mt_tgt = paf_intervals(a.mt_paf, MT_MIN_BLOCK, MT_MIN_ID)
    pt_iv, _, _ = paf_intervals(a.pt_paf, PT_MIN_BLOCK, PT_MIN_ID)
    dr_iv, dr_best, _ = paf_intervals(a.draft_paf, DRAFT_MIN_BLOCK, DRAFT_MIN_ID)
    sf_iv, _, sf_tgt = paf_intervals(a.self_paf, SELF_MIN_BLOCK, SELF_MIN_ID, symmetric=True)

    chrom_depth = []
    with open(a.cov_mq20) as fh:
        for line in fh:
            f = line.split('\t')
            if f[0].startswith('#') or 'un' in f[0].split('_', 1)[-1][:2]:
                continue
            chrom_depth.append(float(f[6]))
    d_nuc = statistics.median(chrom_depth)
    sys.stderr.write(f'nuclear median MAPQ>=20 depth = {d_nuc:.2f} over {len(chrom_depth)} chromosomes\n')

    dq0, dq20 = read_depth(a.depth_q0), read_depth(a.depth_q20)

    geta, hel = defaultdict(list), defaultdict(list)
    with open(a.geta) as fh:
        for line in fh:
            f = line.split('\t')
            geta[strip(f[0])].append((int(f[3]) - 1, int(f[4])))
    with open(a.helixer) as fh:
        for line in fh:
            f = line.split('\t')
            hel[strip(f[0])].append((int(f[3]) - 1, int(f[4])))

    # gene called on a contig when HSPs (>=85 % id) cover >=50 % of the reference CDS
    mtg = defaultdict(set)
    if a.mtgenes:
        qiv, qlen = defaultdict(list), {}
        with open(a.mtgenes) as fh:
            for line in fh:
                f = line.rstrip('\n').split('\t')
                gene, ctg, pid = f[0], f[1], float(f[2])
                qs, qe = sorted((int(f[6]), int(f[7])))
                qlen[gene] = int(f[12])
                if pid >= 85:
                    qiv[(gene, ctg)].append((qs - 1, qe))
        for (gene, ctg), v in qiv.items():
            if covered(v) >= 0.5 * qlen[gene]:
                mtg[ctg].add(gene)

    cols = ['seqid', 'length', 'mt_ref_frac', 'mt_ref_best_id', 'n_mt_refs_hit', 'pt_frac',
            'draft_frac', 'draft_best_id', 'self_redundant_frac', 'n_redundant_partners',
            'depth_q0_mean', 'depth_q20_mean', 'depth_q0_over_nuc',
            'nonorg_bp', 'longest_nonorg_seg', 'nonorg_seg_depth_q0', 'nonorg_seg_depth_q20',
            'geta_tx', 'geta_tx_in_mt', 'helixer_genes', 'mt_genes', 'class', 'reason']
    print('#nuclear_median_depth_q20\t%.2f' % d_nuc)
    print('\t'.join(cols))
    for c, L in lens.items():
        mtf = covered(mt_iv[c]) / L
        ptf = covered(pt_iv[c]) / L
        drf = covered(dr_iv[c]) / L if a.draft_paf else float('nan')
        sff = covered(sf_iv[c]) / L
        q0 = sum(dq0[c].values()) / L
        q20 = sum(dq20[c].values()) / L
        org = mt_iv[c] + pt_iv[c] + (dr_iv[c] if a.draft_paf else [])
        gaps = complement(org, L)
        nonorg = sum(b - x for x, b in gaps)
        lg = max(gaps, key=lambda g: g[1] - g[0]) if gaps else (0, 0)
        lg_len = lg[1] - lg[0]
        lg_q0 = seg_median(dq0[c], *lg) if lg_len else float('nan')
        lg_q20 = seg_median(dq20[c], *lg) if lg_len else float('nan')
        mt_merged = merge(mt_iv[c] + (dr_iv[c] if a.draft_paf else []))
        def inside(g):
            return any(x <= g[0] and g[1] <= y for x, y in mt_merged)
        g_in = sum(1 for g in geta[c] if inside(g))

        nuc_seg = (lg_len >= NUC_SEG_MIN and
                   NUC_DEPTH_LO * d_nuc <= lg_q0 <= NUC_DEPTH_HI * d_nuc)
        if nuc_seg:
            cls, why = 'NUCLEAR_NUMT', f'non-organellar segment {lg_len} bp at {lg_q0:.0f}x (nuclear range)'
        elif a.draft_paf and drf >= MITO_DRAFT_FRAC:
            cls, why = 'MITO', f'{drf:.1%} covered by high-depth teff mt draft at >=99% id'
        else:
            cls, why = 'UNDETERMINED', 'neither rule M nor rule N met'
        row = [c, L, f'{mtf:.3f}', f'{mt_best[c]:.4f}', len(mt_tgt[c]), f'{ptf:.3f}',
               f'{drf:.3f}', f'{dr_best[c]:.4f}', f'{sff:.3f}', len(sf_tgt[c]),
               f'{q0:.1f}', f'{q20:.1f}', f'{q0 / d_nuc:.2f}',
               nonorg, lg_len, f'{lg_q0:.1f}', f'{lg_q20:.1f}',
               len(geta[c]), g_in, len(hel[c]), ','.join(sorted(mtg[c])) or '-', cls, why]
        print('\t'.join(map(str, row)))


if __name__ == '__main__':
    main()
