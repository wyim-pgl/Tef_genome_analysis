#!/usr/bin/env python3
"""Build an assembly version from the previous one by re-laying out objects (v2.1 -> v2.2).

Spec (JSON):
  {"objects":  {"<new or existing object>": [["<src seq>", start, end, "+|-"], ["GAP", 100], ...]},
   "drop":     [["<src seq>", start, end, "gap"]],
   "notes":    {...}}
Coordinates are 1-based inclusive on the source assembly; "end": null = sequence end. Every base of every
source sequence that is touched (used in a part, dropped, or redefined as an object) must be used exactly
once (checked); dropped intervals must be all-N gaps. Untouched sequences are copied unchanged.
New gaps are 100-N ``U`` AGP rows (as in assembly_v2). Outputs as build_v2_1.py plus a crosswalk composed
from v1 (--chain v1->v2, v2->v2.1, ...) and a per-gene change table.
"""
import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build_v2_1 as B  # noqa: E402

COMP = B.COMP
XW_COLS = ['v1_seq', 'v1_start', 'v1_end', 'kind', 'length', 'v1_comp', 'comp', 'raw_beg', 'raw_end',
           'v2_file', 'v2_seq', 'v2_start', 'v2_end', 'rel', 'status', 'action', 'note']


def resolve(spec, lengths):
    parts = {}      # object -> list of dicts (part placed at new coordinates)
    touched = set()
    for obj, items in spec['objects'].items():
        n, out = 0, []
        for it in items:
            if it[0] == 'GAP':
                out.append(dict(kind='gap', length=int(it[1]), new_start=n + 1, new_end=n + int(it[1])))
                n += int(it[1])
                continue
            src, a, b, strand = it[:4]
            b = lengths[src] if b is None else b
            touched.add(src)
            out.append(dict(kind='seq', src=src, a=a, b=b, strand=strand, new_start=n + 1, new_end=n + b - a + 1,
                            moved=(len(it) > 4 and it[4] == 'moved') or src != obj or strand == '-'))
            n += b - a + 1
        parts[obj] = out
        if obj in lengths:
            touched.add(obj)
    drops = [dict(src=s, a=a, b=(lengths[s] if b is None else b), cls=c) for s, a, b, c in spec.get('drop', [])]
    for d in drops:
        touched.add(d['src'])
    for src in touched:
        ivs = sorted([(p['a'], p['b']) for ps in parts.values() for p in ps if p['kind'] == 'seq' and p['src'] == src] +
                     [(d['a'], d['b']) for d in drops if d['src'] == src])
        pos = 1
        for a, b in ivs:
            if a != pos or b < a:
                raise ValueError(f'{src}: tiling broken at {pos} (next {a}-{b})')
            pos = b + 1
        if pos != lengths[src] + 1:
            raise ValueError(f'{src}: tiling ends at {pos - 1}, length {lengths[src]}')
    return parts, drops, touched


def map_pos(parts, drops, touched, src, p):
    """source (src, p) -> (object, new_pos, strand) | ('drop', cls, None)."""
    if src not in touched:
        return (src, p, '+')
    for obj, ps in parts.items():
        for x in ps:
            if x['kind'] == 'seq' and x['src'] == src and x['a'] <= p <= x['b']:
                if x['strand'] == '+':
                    return (obj, x['new_start'] + p - x['a'], '+')
                return (obj, x['new_start'] + x['b'] - p, '-')
    for d in drops:
        if d['src'] == src and d['a'] <= p <= d['b']:
            return ('drop', d['cls'], None)
    raise ValueError(f'{src}:{p} untiled')


def map_feature(parts, drops, touched, src, a, b, strand):
    oa, pa, sa = map_pos(parts, drops, touched, src, a)
    ob, pb, sb = map_pos(parts, drops, touched, src, b)
    if oa != ob or sa != sb or abs(pb - pa) != b - a:
        raise ValueError(f'feature {src}:{a}-{b} crosses a part boundary')
    if oa == 'drop':
        raise ValueError(f'feature {src}:{a}-{b} on dropped {pa}')
    if sa == '-':
        pa, pb = pb, pa
        strand = {'+': '-', '-': '+'}.get(strand, strand)
    return oa, pa, pb, strand


def build_sequences(seqs, order, parts, touched):
    new = {}
    for obj, ps in parts.items():
        buf = []
        for x in ps:
            if x['kind'] == 'gap':
                buf.append('N' * x['length'])
            else:
                s = seqs[x['src']][x['a'] - 1:x['b']]
                buf.append(s if x['strand'] == '+' else s.translate(COMP)[::-1])
        new[obj] = ''.join(buf)
    out_order = [n for n in order if n in parts or n not in touched] + [o for o in parts if o not in order]
    for n in out_order:
        if n not in new:
            new[n] = seqs[n]
    return new, out_order


def cut_agp(agp, parts, touched, out_order):
    by = {}
    for r in agp:
        by.setdefault(r[0], []).append(r)
    out = []
    for obj in out_order:
        if obj not in parts:
            out.extend(by[obj])
            continue
        rows = []
        for x in parts[obj]:
            if x['kind'] == 'gap':
                rows.append([obj, '', '', '', 'U', str(x['length']), 'contig', 'yes', 'map'])
                continue
            pieces = []
            for r in by[x['src']]:
                o0, o1 = int(r[1]), int(r[2])
                a, b = max(o0, x['a']), min(o1, x['b'])
                if a > b:
                    continue
                if r[4] in 'NU':
                    pieces.append(['gap', b - a + 1, r])
                    continue
                rb, re_, ori = int(r[6]), int(r[7]), r[8]
                if ori == '-':
                    x0, x1 = re_ - (b - o0), re_ - (a - o0)
                else:
                    x0, x1 = rb + (a - o0), rb + (b - o0)
                pieces.append(['W', r[5], x0, x1, ori])
            if x['strand'] == '-':
                pieces = [[p[0], p[1], p[2]] if p[0] == 'gap' else ['W', p[1], p[2], p[3], '-' if p[4] == '+' else '+'] for p in reversed(pieces)]
            for p in pieces:
                if p[0] == 'gap':
                    rows.append([obj, '', '', '', p[2][4], str(p[1])] + p[2][6:])
                else:
                    rows.append([obj, '', '', '', 'W', p[1], str(p[2]), str(p[3]), p[4]])
        n = 0
        for i, r in enumerate(rows, 1):
            L = int(r[5]) if r[4] in 'NU' else int(r[7]) - int(r[6]) + 1
            r[1], r[2], r[3] = str(n + 1), str(n + L), str(i)
            n += L
        out.extend(rows)
    return out


def step_rows(parts, drops, touched, lengths):
    """Crosswalk rows source -> new for every source base (column names as the v2 crosswalk)."""
    rows = []
    for src, L in lengths.items():
        if src not in touched:
            rows.append(dict(v1_seq=src, v1_start=1, v1_end=L, kind='W', v2_file='genome', v2_seq=src, v2_start=1, v2_end=L, rel='+', status='kept'))
            continue
        items = [(x['a'], x['b'], obj, x) for obj, ps in parts.items() for x in ps if x['kind'] == 'seq' and x['src'] == src]
        items += [(d['a'], d['b'], None, d) for d in drops if d['src'] == src]
        for a, b, obj, x in sorted(items, key=lambda t: t[0]):
            if obj is None:
                rows.append(dict(v1_seq=src, v1_start=a, v1_end=b, kind='N', v2_file='none', v2_seq='', v2_start='', v2_end='', rel='', status=f"removed_{x['cls']}"))
            else:
                st = 'kept' if (obj == src and x['strand'] == '+' and x['new_start'] == a) else ('shifted' if obj == src and x['strand'] == '+' else 'moved')
                rows.append(dict(v1_seq=src, v1_start=a, v1_end=b, kind='W', v2_file='genome', v2_seq=obj, v2_start=x['new_start'],
                                 v2_end=x['new_end'], rel=x['strand'], status=st))
    return rows


def compose(first, second):
    """Compose crosswalk rows A->B with B->C into A->C (both lists of dicts with the v2 column names)."""
    idx = {}
    for r in second:
        idx.setdefault(r['v1_seq'], []).append(r)
    for v in idx.values():
        v.sort(key=lambda r: int(r['v1_start']))
    out = []
    for r in first:
        if r['v2_file'] != 'genome':
            out.append(dict(r))
            continue
        a, b, rel = int(r['v2_start']), int(r['v2_end']), r['rel']
        for s in idx.get(r['v2_seq'], []):
            c, d = int(s['v1_start']), int(s['v1_end'])
            lo, hi = max(a, c), min(b, d)
            if lo > hi:
                continue
            # source sub-interval of r that maps to [lo, hi]
            y0, y1 = int(r['v1_start']), int(r['v1_end'])
            if rel == '+':
                sa, sb = y0 + lo - a, y0 + hi - a
            else:
                sa, sb = y1 - (hi - a), y1 - (lo - a)
            n = dict(r)
            n.update(v1_start=sa, v1_end=sb, length=sb - sa + 1)
            if s['v2_file'] != 'genome':
                n.update(v2_file=s['v2_file'], v2_seq='', v2_start='', v2_end='', rel='', status=s['status'])
            else:
                t0, t1, r2 = int(s['v2_start']), int(s['v2_end']), s['rel']
                m0, m1 = (t0 + lo - c, t0 + hi - c) if r2 == '+' else (t1 - (hi - c), t1 - (lo - c))
                n.update(v2_seq=s['v2_seq'], v2_start=m0, v2_end=m1, rel='+' if rel == r2 else '-')
                if s['status'] == 'moved':
                    n['status'] = 'moved'
            out.append(n)
    return out


def read_xw(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter='\t'))


GID_GTF = __import__('re').compile(r'gene_id "([^"]+)"')
PAR = __import__('re').compile(r'(?:^|;)(?:ID|Parent)=([^;]+)')


def gene_of(f, kind):
    """Gene id of a GFF3 / GTF / BED line (transcript ids are <gene>.t<n>)."""
    if kind == 'gtf':
        m = GID_GTF.search(f[8])
        return m.group(1) if m else None
    if kind == 'bed':
        return f[3]
    m = PAR.findall(f[8])
    if not m:
        return None
    x = m[-1] if f[2] != 'gene' else m[0]
    return x.split('.t')[0] if f[2] != 'gene' else x


def crossing_genes(gff3, parts, drops, touched):
    """Genes whose span is not inside a single placed part (models across a broken join): withheld."""
    out = {}
    with open(gff3) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            f = l.rstrip('\n').split('\t')
            if f[2] != 'gene':
                continue
            try:
                map_feature(parts, drops, touched, f[0], int(f[3]), int(f[4]), f[6])
            except ValueError as e:
                out[gene_of(f, 'gff3')] = str(e)
    return out


def lift_table(path, out, parts, drops, touched, seq_col, start_col, end_col, strand_col=None, zero_based=False, prefix='', comment='#',
               withheld=None, kind='gff3'):
    n = moved = held = 0
    withheld = withheld or {}
    with open(path) as fh, open(out, 'w') as fo, open(str(out) + '.withheld', 'w') as fw:
        for l in fh:
            if l.startswith(comment) or not l.strip():
                fo.write(l)
                continue
            f = l.rstrip('\n').split('\t')
            if gene_of(f, kind) in withheld:
                fw.write(l)
                held += 1
                continue
            seq = f[seq_col][len(prefix):] if prefix and f[seq_col].startswith(prefix) else f[seq_col]
            a = int(f[start_col]) + (1 if zero_based else 0)
            b = int(f[end_col])
            st = f[strand_col] if strand_col is not None else '.'
            obj, pa, pb, st2 = map_feature(parts, drops, touched, seq, a, b, st)
            if (obj, pa, st2) != (seq, a, st):
                moved += 1
            f[seq_col] = (prefix + obj) if prefix and f[seq_col].startswith(prefix) else obj
            f[start_col] = str(pa - (1 if zero_based else 0))
            f[end_col] = str(pb)
            if strand_col is not None:
                f[strand_col] = st2
            fo.write('\t'.join(f) + '\n')
            n += 1
    return dict(lines=n, changed=moved, withheld_lines=held)


def part_of(parts, src, p):
    for obj, ps in parts.items():
        for x in ps:
            if x['kind'] == 'seq' and x['src'] == src and x['a'] <= p <= x['b']:
                return obj, x
    return None, None


def gene_changes(gff3, parts, drops, touched, withheld=None):
    withheld = withheld or {}
    rows = []
    with open(gff3) as fh:
        for l in fh:
            if l.startswith('#') or not l.strip():
                continue
            f = l.rstrip('\n').split('\t')
            if f[2] != 'gene':
                continue
            gid = B.GENE_RX.search(f[8]).group(1)
            a, b = int(f[3]), int(f[4])
            if gid in withheld:
                rows.append(dict(gene_id=gid, from_seq=f[0], from_start=a, from_end=b, from_strand=f[6], to_seq='', to_start='',
                                 to_end='', to_strand='', change='withheld_split_model'))
                continue
            obj, pa, pb, st = map_feature(parts, drops, touched, f[0], a, b, f[6])
            _, x = part_of(parts, f[0], a)
            if obj == f[0] and pa == a and st == f[6]:
                ch = 'unchanged'
            elif obj.startswith('un') and not f[0].startswith('un'):
                ch = 'detached'
            elif x is not None and x['moved']:
                ch = 'moved'
            else:
                ch = 'shifted'
            rows.append(dict(gene_id=gid, from_seq=f[0], from_start=a, from_end=b, from_strand=f[6], to_seq=obj, to_start=pa,
                             to_end=pb, to_strand=st, change=ch))
    return rows


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--fasta', required=True)
    ap.add_argument('--agp', required=True)
    ap.add_argument('--spec', required=True)
    ap.add_argument('--gff3', required=True)
    ap.add_argument('--gtf', required=True)
    ap.add_argument('--gtf-prefix', default='')
    ap.add_argument('--bed', nargs='*', default=[])
    ap.add_argument('--chain', nargs='*', default=[], help='earlier crosswalks, oldest first (v1->v2, v2->v2.1)')
    ap.add_argument('--name', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args(argv)
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=False)
    spec = json.loads(Path(a.spec).read_text())
    seqs, order = B.read_fasta(a.fasta)
    lengths = {n: len(seqs[n]) for n in order}
    parts, drops, touched = resolve(spec, lengths)
    for d in drops:
        if set(seqs[d['src']][d['a'] - 1:d['b']].upper()) != {'N'}:
            raise ValueError(f"drop {d} is not all N")
    new, out_order = build_sequences(seqs, order, parts, touched)
    B.write_fasta(out / f'{a.name}.fa', new, out_order)
    agp_old = B.read_agp(a.agp)
    agp_new = cut_agp(agp_old, parts, touched, out_order)
    with open(out / f'{a.name}.agp', 'w') as fh:
        fh.write(f'##agp-version 2.1\n# {a.name}: re-laid out from {Path(a.agp).name} by build_v2_2.py\n')
        for r in agp_new:
            fh.write('\t'.join(r) + '\n')
    raw = B.raw_from_v2(agp_old, seqs)
    realised = B.realise_agp(agp_new, raw)
    agp_fail = [n for n in out_order if realised.get(n) != new[n]]
    step = step_rows(parts, drops, touched, lengths)
    for name, rows in [('crosswalk_from_prev', step)] + ([('crosswalk_from_v1', None)] if a.chain else []):
        if rows is None:
            rows = read_xw(a.chain[0])
            for c in a.chain[1:]:
                rows = compose(rows, read_xw(c))
            rows = compose(rows, [{k: str(v) for k, v in r.items()} for r in step])
        with open(out / f'{a.name}.{name}.tsv', 'w') as fh:
            fh.write('\t'.join(XW_COLS) + '\n')
            for r in rows:
                fh.write('\t'.join(str(r.get(c, '')) for c in XW_COLS) + '\n')
    # accounting
    placed = sum(x['b'] - x['a'] + 1 for ps in parts.values() for x in ps if x['kind'] == 'seq')
    dropped = sum(d['b'] - d['a'] + 1 for d in drops)
    new_gaps = sum(x['length'] for ps in parts.values() for x in ps if x['kind'] == 'gap')
    src_touched = sum(lengths[s] for s in touched)
    acct = dict(prev_bp=sum(lengths.values()), new_bp=sum(len(new[n]) for n in out_order), touched_source_bp=src_touched,
                placed_bp=placed, dropped_gap_bp=dropped, new_gap_bp=new_gaps)
    acct['balanced'] = (placed + dropped == src_touched and acct['new_bp'] == acct['prev_bp'] - dropped + new_gaps)
    for obj, ps in parts.items():
        for x in ps:
            if x['kind'] == 'seq':
                s = seqs[x['src']][x['a'] - 1:x['b']]
                s = s if x['strand'] == '+' else s.translate(COMP)[::-1]
                assert new[obj][x['new_start'] - 1:x['new_end']] == s
    unchanged = all(new[n] == seqs[n] for n in out_order if n not in parts and n in seqs)
    wh = crossing_genes(a.gff3, parts, drops, touched)
    lifts = dict(gff3=lift_table(a.gff3, out / f'{a.name}.source_annotation.gff3', parts, drops, touched, 0, 3, 4, 6, withheld=wh),
                 gtf=lift_table(a.gtf, out / Path(a.gtf).name.replace('.v2_1.', '.v2_2.'), parts, drops, touched, 0, 3, 4, 6,
                                prefix=a.gtf_prefix, withheld=wh, kind='gtf'))
    for b in a.bed:
        lifts[Path(b).name] = lift_table(b, out / Path(b).name.replace('.v2_1.', '.v2_2.'), parts, drops, touched, 0, 1, 2, 5,
                                         zero_based=True, withheld=wh, kind='bed')
    gc = gene_changes(a.gff3, parts, drops, touched, wh)
    with open(out / 'gene_changes_from_prev.tsv', 'w') as fh:
        w = csv.DictWriter(fh, fieldnames=list(gc[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(gc)
    from collections import Counter
    val = dict(spec=spec, agp_realises_fasta=not agp_fail, agp_failures=agp_fail, accounting=acct, untouched_sequences_identical=unchanged,
               lifts=lifts, withheld_genes=wh, gene_change_counts=dict(Counter(r['change'] for r in gc)),
               inputs={p: B.sha256(p) for p in [a.fasta, a.agp, a.gff3, a.gtf] + a.bed + a.chain})
    val['PASS'] = bool(not agp_fail and acct['balanced'] and unchanged)
    (out / 'validation.json').write_text(json.dumps(val, indent=1))
    print(json.dumps(dict(PASS=val['PASS'], accounting=acct, lifts=lifts, genes=val['gene_change_counts']), indent=1))
    return 0 if val['PASS'] else 1


if __name__ == '__main__':
    sys.exit(main())
