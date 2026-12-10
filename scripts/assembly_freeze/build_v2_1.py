#!/usr/bin/env python3
"""Build assembly v2.1 from v2 by re-tiling chromosomes (Part A of the assembly freeze).

v2 files are read-only; every output goes to a new directory. A spec (JSON) lists, per changed
chromosome, the ordered v2 source segments of the new chromosome and the v2 intervals that are dropped:

  {"Teff2H6B": {"segments": [[71658, 566989], [21328, 56063], [566990, null]],
                "removed": [{"start": 1, "end": 21327, "class": "redundant", "copy_of": [545663, 566989]},
                            {"start": 56064, "end": 71557, "class": "redundant", "copy_of": [566990, 582483]},
                            {"start": 71558, "end": 71657, "class": "gap"}]}}

Segments are 1-based inclusive on the v2 chromosome, forward orientation; ``null`` = chromosome end.
Every v2 base must be in exactly one segment or one removed interval (checked). A ``redundant``
interval must be base-identical to its ``copy_of`` interval (checked), so no sequence is lost.

Outputs: v2.1 FASTA (+.fai), AGP (cut from the v2 AGP, raw contig coordinates kept), a v2 -> v2.1
crosswalk in the v2 crosswalk column format (so v1 -> v2 -> v2.1 lifts chain), the removed redundant
sequence FASTA, lifted GFF3 / GTF / BED files (features on redundant sequence go to ``.redundant_removed``
files with their copy-of coordinates), and validation.json.
"""
import argparse
import hashlib
import json
import re
import sys
from pathlib import Path

COMP = str.maketrans('ACGTNacgtn', 'TGCANtgcan')


# ------------------------------------------------------------------ io
def read_fasta(path):
    seqs, order, name, buf = {}, [], None, []
    with open(path) as fh:
        for l in fh:
            if l.startswith('>'):
                if name is not None:
                    seqs[name] = ''.join(buf)
                name, buf = l[1:].split()[0], []
                order.append(name)
            else:
                buf.append(l.strip())
    if name is not None:
        seqs[name] = ''.join(buf)
    return seqs, order


def write_fasta(path, seqs, order, width=60):
    with open(path, 'w') as fh, open(str(path) + '.fai', 'w') as fai:
        off = 0
        for n in order:
            s = seqs[n]
            h = f'>{n}\n'
            fh.write(h)
            off += len(h)
            fai.write(f'{n}\t{len(s)}\t{off}\t{width}\t{width + 1}\n')
            for i in range(0, len(s), width):
                line = s[i:i + width] + '\n'
                fh.write(line)
                off += len(line)


def read_agp(path):
    rows = []
    with open(path) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            rows.append(l.rstrip('\n').split('\t'))
    return rows


# ------------------------------------------------------------------ plan
def resolve(spec, lengths):
    """Fill chromosome ends and check that segments + removed tile each changed chromosome exactly once."""
    plan = {}
    for chrom, sp in spec.items():
        L = lengths[chrom]
        segs = [(a, L if b is None else b) for a, b in sp['segments']]
        rem = [dict(r) for r in sp.get('removed', [])]
        cover = sorted([(a, b) for a, b in segs] + [(r['start'], r['end']) for r in rem])
        pos = 1
        for a, b in cover:
            if a != pos or b < a:
                raise ValueError(f'{chrom}: tiling broken at {pos} (next interval {a}-{b})')
            pos = b + 1
        if pos != L + 1:
            raise ValueError(f'{chrom}: tiling ends at {pos - 1}, length {L}')
        # new coordinates of every segment
        out, n = [], 0
        for a, b in segs:
            out.append(dict(src_start=a, src_end=b, new_start=n + 1, new_end=n + (b - a + 1)))
            n += b - a + 1
        plan[chrom] = dict(segments=out, removed=rem, new_length=n)
    return plan


def map_pos(plan, chrom, p):
    """v2 (chrom, 1-based pos) -> ('genome', new_pos) | ('redundant', copy_pos_v2) | ('gap', None)."""
    if chrom not in plan:
        return ('genome', p)
    for s in plan[chrom]['segments']:
        if s['src_start'] <= p <= s['src_end']:
            return ('genome', s['new_start'] + p - s['src_start'])
    for r in plan[chrom]['removed']:
        if r['start'] <= p <= r['end']:
            if r['class'] == 'redundant':
                return ('redundant', r['copy_of'][0] + p - r['start'])
            return (r['class'], None)
    raise ValueError(f'{chrom}:{p} not tiled')


def map_interval(plan, chrom, a, b):
    """Map a feature [a,b]; both ends must fall in the same segment / removed interval."""
    fa, pa = map_pos(plan, chrom, a)
    fb, pb = map_pos(plan, chrom, b)
    if fa != fb or (pa is not None and pb - pa != b - a):
        raise ValueError(f'feature {chrom}:{a}-{b} crosses a v2.1 boundary ({fa}/{fb})')
    return fa, pa, pb


# ------------------------------------------------------------------ build
def build_sequences(seqs, plan):
    new = dict(seqs)
    checks = []
    for chrom, pl in plan.items():
        s = seqs[chrom]
        parts = [s[x['src_start'] - 1:x['src_end']] for x in pl['segments']]
        new[chrom] = ''.join(parts)
        assert len(new[chrom]) == pl['new_length']
        for r in pl['removed']:
            seg = s[r['start'] - 1:r['end']]
            if r['class'] == 'redundant':
                c0, c1 = r['copy_of']
                ok = seg.upper() == s[c0 - 1:c1].upper()
                checks.append(dict(chrom=chrom, removed=f"{r['start']}-{r['end']}", copy_of=f'{c0}-{c1}', identical=ok, length=len(seg)))
                if not ok:
                    raise ValueError(f'{chrom}:{r["start"]}-{r["end"]} is not identical to {c0}-{c1}')
            elif r['class'] == 'gap':
                if set(seg.upper()) != {'N'}:
                    raise ValueError(f'{chrom}:{r["start"]}-{r["end"]} removed as gap but is not all N')
    return new, checks


def cut_agp(agp_rows, plan):
    """Re-tile the v2 AGP of changed chromosomes along the new segments (raw coordinates kept)."""
    out = []
    for chrom in dict.fromkeys(r[0] for r in agp_rows):
        rows = [r for r in agp_rows if r[0] == chrom]
        if chrom not in plan:
            out.extend(rows)
            continue
        new = []
        for s in plan[chrom]['segments']:
            for r in rows:
                o0, o1 = int(r[1]), int(r[2])
                a, b = max(o0, s['src_start']), min(o1, s['src_end'])
                if a > b:
                    continue
                n0 = s['new_start'] + a - s['src_start']
                n1 = n0 + (b - a)
                if r[4] in 'NU':
                    new.append([chrom, str(n0), str(n1), '', r[4], str(b - a + 1)] + r[6:])
                else:
                    rb, re_, ori = int(r[6]), int(r[7]), r[8]
                    if ori == '-':
                        x0, x1 = re_ - (b - o0), re_ - (a - o0)
                    else:
                        x0, x1 = rb + (a - o0), rb + (b - o0)
                    new.append([chrom, str(n0), str(n1), '', 'W', r[5], str(x0), str(x1), ori])
        # merge adjacent W pieces of the same raw contig that became contiguous again
        merged = []
        for r in new:
            if (merged and r[4] == 'W' and merged[-1][4] == 'W' and merged[-1][5] == r[5] and merged[-1][8] == r[8] == '+'
                    and int(merged[-1][7]) + 1 == int(r[6]) and int(merged[-1][2]) + 1 == int(r[1])):
                merged[-1][2], merged[-1][7] = r[2], r[7]
            else:
                merged.append(r)
        for i, r in enumerate(merged, 1):
            r[3] = str(i)
        out.extend(merged)
    return out


def realise_agp(agp, raw):
    """Sequence of every AGP object from raw contigs (dict name -> seq)."""
    objs = {}
    for r in agp:
        if r[4] in 'NU':
            piece = 'N' * int(r[5])
        else:
            s = raw[r[5]][int(r[6]) - 1:int(r[7])]
            piece = s.translate(COMP)[::-1] if r[8] == '-' else s
        assert len(piece) == int(r[2]) - int(r[1]) + 1, r
        objs.setdefault(r[0], []).append(piece)
    return {k: ''.join(v) for k, v in objs.items()}


def raw_from_v2(agp_v2, seqs_v2):
    """Raw contig sequences recovered from the v2 FASTA through the v2 AGP (pieces only)."""
    raw = {}
    for r in agp_v2:
        if r[4] in 'NU':
            continue
        s = seqs_v2[r[0]][int(r[1]) - 1:int(r[2])]
        if r[8] == '-':
            s = s.translate(COMP)[::-1]
        d = raw.setdefault(r[5], {})
        d[int(r[6])] = s
    full = {}
    for name, pieces in raw.items():
        L = max(k + len(v) - 1 for k, v in pieces.items())
        buf = ['N'] * L
        for k, v in pieces.items():
            buf[k - 1:k - 1 + len(v)] = v
        full[name] = ''.join(buf)
    return full


def crosswalk_rows(plan, lengths):
    cols = ['v1_seq', 'v1_start', 'v1_end', 'kind', 'length', 'v1_comp', 'comp', 'raw_beg', 'raw_end',
            'v2_file', 'v2_seq', 'v2_start', 'v2_end', 'rel', 'status', 'action', 'note']
    rows = []
    for chrom, L in lengths.items():
        if chrom not in plan:
            rows.append(dict(v1_seq=chrom, v1_start=1, v1_end=L, kind='W', length=L, v2_file='genome', v2_seq=chrom,
                             v2_start=1, v2_end=L, rel='+', status='kept', action='none'))
            continue
        items = [(s['src_start'], s['src_end'], 'genome', s) for s in plan[chrom]['segments']] + \
                [(r['start'], r['end'], r['class'], r) for r in plan[chrom]['removed']]
        for a, b, cls, x in sorted(items, key=lambda t: t[0]):
            if cls == 'genome':
                rows.append(dict(v1_seq=chrom, v1_start=a, v1_end=b, kind='W', length=b - a + 1, v2_file='genome', v2_seq=chrom,
                                 v2_start=x['new_start'], v2_end=x['new_end'], rel='+',
                                 status='kept' if x['new_start'] == a else 'shifted', action='retile'))
            else:
                note = f"copy of v2 {chrom}:{x['copy_of'][0]}-{x['copy_of'][1]}" if cls == 'redundant' else ''
                rows.append(dict(v1_seq=chrom, v1_start=a, v1_end=b, kind='N' if cls == 'gap' else 'W', length=b - a + 1,
                                 v2_file='none' if cls == 'gap' else 'redundant_removed', v2_seq='', v2_start='', v2_end='',
                                 rel='', status=f'removed_{cls}', action='retile', note=note))
    return cols, rows


# ------------------------------------------------------------------ annotation lift
def lift_table(path, out, plan, seq_col, start_col, end_col, zero_based_start=False, prefix='', comment='#'):
    """Lift a tab-separated feature file. Returns counts; features on redundant sequence go to
    <out>.redundant_removed with a trailing copy-of column."""
    kept = red = 0
    with open(path) as fh, open(out, 'w') as fo, open(str(out) + '.redundant_removed', 'w') as fr:
        for l in fh:
            if l.startswith(comment) or not l.strip():
                fo.write(l)
                continue
            f = l.rstrip('\n').split('\t')
            seq = f[seq_col][len(prefix):] if prefix and f[seq_col].startswith(prefix) else f[seq_col]
            if seq not in plan:
                fo.write(l)
                kept += 1
                continue
            a = int(f[start_col]) + (1 if zero_based_start else 0)
            b = int(f[end_col])
            fate, pa, pb = map_interval(plan, seq, a, b)
            if fate == 'genome':
                f[start_col] = str(pa - (1 if zero_based_start else 0))
                f[end_col] = str(pb)
                fo.write('\t'.join(f) + '\n')
                kept += 1
            elif fate == 'redundant':
                fr.write('\t'.join(f) + f'\tcopy_of_v2={seq}:{pa}-{pb}\n')
                red += 1
            else:
                raise ValueError(f'feature on removed {fate}: {l.strip()}')
    return dict(kept=kept, redundant=red)


GENE_RX = re.compile(r'(?:^|;)ID=([^;]+)')


def redundant_gene_pairs(gff3_v2, plan):
    """For every gene on redundant sequence: the v2 genes overlapping its copy-of position, and whether
    one of them has the identical gene span, strand and exon/CDS layout. Sequence is identical by
    construction; the models may differ because each copy was annotated independently."""
    feats = []
    with open(gff3_v2) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            feats.append(l.rstrip('\n').split('\t'))
    genes = {}
    for f in feats:
        if f[2] == 'gene':
            genes[GENE_RX.search(f[8]).group(1)] = (f[0], int(f[3]), int(f[4]), f[6])
    layout = {}
    for f in feats:
        if f[2] in ('CDS', 'exon'):
            par = re.search(r'Parent=([^;]+)', f[8])
            gid = par.group(1).rsplit('.t', 1)[0] if par else None
            if gid in genes:
                g = genes[gid]
                layout.setdefault(gid, set()).add((f[2], int(f[3]) - g[1], int(f[4]) - g[1], f[6]))
    out = []
    for gid, (seq, a, b, st) in genes.items():
        if seq not in plan:
            continue
        fate, pa, pb = map_interval(plan, seq, a, b)
        if fate != 'redundant':
            continue
        over = [h for h, (s2, a2, b2, st2) in genes.items() if h != gid and s2 == seq and a2 <= pb and b2 >= pa]
        same = [h for h in over if genes[h][1:] == (pa, pb, st) and layout.get(h) == layout.get(gid)]
        out.append(dict(gene=gid, copy_of=f'{seq}:{pa}-{pb}', overlapping_v2_genes=over, identical_model=same[0] if same else None))
    return out


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for b in iter(lambda: fh.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--agp', required=True)
    ap.add_argument('--spec', required=True)
    ap.add_argument('--gff3', required=True)
    ap.add_argument('--gtf', required=True)
    ap.add_argument('--bed', nargs='*', default=[])
    ap.add_argument('--gtf-prefix', default='')
    ap.add_argument('--name', required=True, help='output basename, e.g. PI494237_hap2.v2_1')
    ap.add_argument('--out', required=True)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    spec = json.loads(Path(a.spec).read_text())
    seqs, order = read_fasta(a.fasta)
    lengths = {n: len(seqs[n]) for n in order}
    plan = resolve(spec, lengths)
    new, red_checks = build_sequences(seqs, plan)
    write_fasta(out / f'{a.name}.fa', new, order)
    # removed redundant sequence, kept for provenance
    with open(out / f'{a.name}.redundant_removed.fa', 'w') as fh:
        for chrom, pl in plan.items():
            for r in pl['removed']:
                if r['class'] == 'redundant':
                    s = seqs[chrom][r['start'] - 1:r['end']]
                    fh.write(f">{chrom}_v2_{r['start']}_{r['end']} copy_of_v2={chrom}:{r['copy_of'][0]}-{r['copy_of'][1]}\n")
                    for i in range(0, len(s), 60):
                        fh.write(s[i:i + 60] + '\n')
    agp_v2 = read_agp(a.agp)
    agp_new = cut_agp(agp_v2, plan)
    with open(out / f'{a.name}.agp', 'w') as fh:
        fh.write(f'##agp-version 2.1\n# {a.name}: re-tiled from {Path(a.agp).name} by build_v2_1.py\n')
        for r in agp_new:
            fh.write('\t'.join(r) + '\n')
    raw = raw_from_v2(agp_v2, seqs)
    realised = realise_agp(agp_new, raw)
    agp_ok = {n: realised.get(n) == new[n] for n in order}
    cols, xw = crosswalk_rows(plan, lengths)
    with open(out / f'{a.name}.crosswalk_from_v2.tsv', 'w') as fh:
        fh.write('\t'.join(cols) + '\n')
        for r in xw:
            fh.write('\t'.join(str(r.get(c, '')) for c in cols) + '\n')
    # base accounting: every v2 base exactly once; every placed base equals its source
    acct = dict(v2_bp=sum(lengths.values()), v21_bp=sum(len(new[n]) for n in order))
    for chrom, pl in plan.items():
        for s in pl['segments']:
            assert new[chrom][s['new_start'] - 1:s['new_end']] == seqs[chrom][s['src_start'] - 1:s['src_end']]
        rm = {}
        for r in pl['removed']:
            rm[r['class']] = rm.get(r['class'], 0) + r['end'] - r['start'] + 1
        acct[f'{chrom}_removed_bp'] = rm
    removed_bp = sum(r['end'] - r['start'] + 1 for pl in plan.values() for r in pl['removed'])
    acct['balanced'] = acct['v2_bp'] - removed_bp == acct['v21_bp']
    unchanged = all(new[n] == seqs[n] for n in order if n not in plan)
    lifts = {}
    lifts['gff3'] = lift_table(a.gff3, out / f'{a.name}.source_annotation.gff3', plan, 0, 3, 4)
    lifts['gtf'] = lift_table(a.gtf, out / f'{Path(a.gtf).name.replace(".v2.", ".v2_1.")}', plan, 0, 3, 4, prefix=a.gtf_prefix)
    for b in a.bed:
        lifts[Path(b).name] = lift_table(b, out / Path(b).name.replace('.v2.', '.v2_1.'), plan, 0, 1, 2, zero_based_start=True)
    pairs = redundant_gene_pairs(a.gff3, plan)
    val = dict(spec=spec, plan=plan, redundant_identity=red_checks, agp_realises_fasta=all(agp_ok.values()),
               agp_failures=[n for n, v in agp_ok.items() if not v], accounting=acct, other_sequences_unchanged=unchanged,
               lifts=lifts, redundant_genes=pairs,
               inputs={p: sha256(p) for p in [a.fasta, a.agp, a.gff3, a.gtf] + a.bed})
    val['PASS'] = bool(val['agp_realises_fasta'] and acct['balanced'] and unchanged and all(c['identical'] for c in red_checks))
    (out / 'validation.json').write_text(json.dumps(val, indent=1))
    print(json.dumps(dict(PASS=val['PASS'], accounting=acct, lifts=lifts, redundant_genes=val['redundant_genes']), indent=1))
    return 0 if val['PASS'] else 1


if __name__ == '__main__':
    sys.exit(main())
