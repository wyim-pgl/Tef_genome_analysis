#!/usr/bin/env python3
"""Validate minimap2 --eqx PAF; report union coverage, not validated variants."""
import argparse
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
import re

CHRS = {f'{i}{s}' for s in 'AB' for i in range(1, 11)}


def union_bp(intervals):
    total = 0
    right = 0
    for start, end in sorted(intervals):
        total += max(0, end - max(start, right))
        right = max(right, end)
    return total


def parse_paf(line, qlengths, tlengths):
    f = line.rstrip('\n').split('\t')
    if len(f) < 12:
        raise ValueError('PAF requires 12 fields')
    q, t, strand = f[0], f[5], f[4]
    ql, qs, qe, tl, ts, te, nm, bl, mq = map(int, [f[i] for i in [1, 2, 3, 6, 7, 8, 9, 10, 11]])
    if q not in qlengths or t not in tlengths or qlengths[q] != ql or tlengths[t] != tl:
        raise ValueError('unknown chromosome or incorrect sequence length')
    if not (0 <= qs < qe <= ql and 0 <= ts < te <= tl and 0 <= nm <= bl and bl > 0 and 0 <= mq <= 255 and strand in '+-'):
        raise ValueError('invalid PAF coordinates/counts/strand')
    tags = {}
    for tag in f[12:]:
        parts = tag.split(':', 2)
        if len(parts) != 3 or parts[0] in tags:
            raise ValueError('invalid/duplicate PAF tag')
        tags[parts[0]] = (parts[1], parts[2])
    if tags.get('tp') not in [('A', 'P'), ('A', 'S'), ('A', 'I'), ('A', 'i')]:
        raise ValueError('missing/unsupported tp classification')
    if 'cg' not in tags or tags['cg'][0] != 'Z':
        raise ValueError('missing CIGAR')
    cigar = tags['cg'][1]
    ops = re.findall(r'([1-9][0-9]*)([=XID])', cigar)
    if ''.join(n + op for n, op in ops) != cigar or not ops:
        raise ValueError('requires full --eqx CIGAR')
    counts = defaultdict(int)
    events = defaultdict(int)
    for n, op in ops:
        counts[op] += int(n)
        events[op] += 1
    if counts['='] + counts['X'] + counts['I'] != qe - qs or counts['='] + counts['X'] + counts['D'] != te - ts:
        raise ValueError('CIGAR coordinate consumption mismatch')
    # PAF matching bases and block length can exclude ambiguous bases. CIGAR
    # identity is not substituted for PAF nmatch/blocklen.
    relationship = 'exact_chr' if q == t else ('cross_chr_same_subgenome' if q[-1] == t[-1] else 'cross_subgenome')
    return dict(query=q, target=t, qstart=qs, qend=qe, tstart=ts, tend=te,
                strand=strand, primary=tags['tp'][1], mapq=mq, nmatch=nm, blocklen=bl,
                relationship=relationship, insertion_bp=counts['I'], deletion_bp=counts['D'],
                mismatch_bp=counts['X'], insertion_events=events['I'], deletion_events=events['D'])


def selected(r):
    return r['primary'] == 'P' and 20 <= r['mapq'] < 255 and r['blocklen'] >= 1000


def aggregate(rows):
    totals = {key: sum(r[key] for r in rows) for key in ['nmatch', 'blocklen', 'insertion_bp', 'deletion_bp', 'mismatch_bp', 'insertion_events', 'deletion_events']}
    totals['records'] = len(rows)
    totals['approx_alignment_identity'] = totals['nmatch'] / totals['blocklen'] if totals['blocklen'] else None
    return totals


def summarize(rows, qlengths, tlengths):
    strata = defaultdict(list)
    for r in rows:
        mq = r['mapq']
        key = (r['primary'], 'unknown255' if mq == 255 else 'ge20' if mq >= 20 else 'zero' if mq == 0 else '1to19',
               'ge1kb' if r['blocklen'] >= 1000 else 'lt1kb', r['strand'], r['relationship'])
        strata[key].append(r)
    coverage = []
    for scope, subset in [('all', rows), ('primary', [r for r in rows if r['primary'] == 'P']),
                          ('secondary', [r for r in rows if r['primary'] == 'S']),
                          ('inversion_tag', [r for r in rows if r['primary'] in ['I', 'i']]),
                          ('primary_mapq20_block1kb', [r for r in rows if selected(r)])]:
        for axis, lengths, start, end in [('query', qlengths, 'qstart', 'qend'), ('target', tlengths, 'tstart', 'tend')]:
            intervals = defaultdict(list)
            for r in subset:
                intervals[r[axis]].append((r[start], r[end]))
            for chromosome, length in lengths.items():
                covered = union_bp(intervals[chromosome])
                coverage.append(dict(scope=scope, axis=axis, chromosome=chromosome, length_bp=length,
                                     covered_bp=covered, uncovered_bp=length-covered, covered_fraction=covered/length))
    orientation = []
    for q in qlengths:
        exact = [r for r in rows if selected(r) and r['query'] == q and r['target'] == q]
        plus = union_bp([(r['qstart'], r['qend']) for r in exact if r['strand'] == '+'])
        minus = union_bp([(r['qstart'], r['qend']) for r in exact if r['strand'] == '-'])
        orientation.append(dict(chromosome=q, plus_union_bp=plus, minus_union_bp=minus,
                                dominant_strand='+' if plus > minus else '-' if minus > plus else 'undetermined'))
    return dict(totals=aggregate(rows), coverage=coverage, orientation=orientation,
                strata=[dict(zip(['primary', 'mapq_bin', 'block_bin', 'strand', 'relationship'], key), **aggregate(group)) for key, group in sorted(strata.items())])


def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1024*1024), b''):
            digest.update(chunk)
    return digest.hexdigest()


def write_tsv(path, rows, fields=None):
    with path.open('x') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields or list(rows[0]), delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--paf', type=Path, required=True)
    parser.add_argument('--lengths', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    lengths = defaultdict(dict)
    with args.lengths.open() as handle:
        for r in csv.DictReader(handle, delimiter='\t'):
            if r['chr'] in lengths[r['assembly']]:
                raise ValueError('duplicate chromosome length')
            lengths[r['assembly']][r['chr']] = int(r['length_bp'])
    ql, tl = lengths['PI494237_hap1'], lengths['Dabbi']
    if set(ql) != CHRS or set(tl) != CHRS or any(n <= 0 for n in list(ql.values())+list(tl.values())):
        raise ValueError('require exactly 20 known chromosomes on each side')
    rows = []
    with args.paf.open() as handle:
        for i, line in enumerate(handle, 1):
            try:
                rows.append(parse_paf(line, ql, tl))
            except ValueError as exc:
                raise ValueError(f'PAF line {i}: {exc}') from exc
    if not rows:
        raise ValueError('empty PAF')
    result = summarize(rows, ql, tl)
    args.out.mkdir(parents=True, exist_ok=False)
    for name in ['coverage', 'strata', 'orientation']:
        write_tsv(args.out / (name+'.tsv'), result.pop(name))
    candidates = [r for r in rows if selected(r) and (r['strand'] == '-' or r['relationship'] != 'exact_chr')]
    write_tsv(args.out/'alignment_candidates.tsv', candidates, list(rows[0]))
    result.update(paf_sha256=sha256(args.paf), lengths_sha256=sha256(args.lengths),
                  definitions={'coverage': '0-based half-open interval union, all known chromosome lengths retained including uncovered chromosomes; strand unions may overlap',
                  'identity': 'Sum PAF nmatch / sum PAF blocklen, approximate alignment identity, alignment-weighted and overlap-inclusive; NOT SNP divergence',
                  'indels': 'CIGAR I and D bases/events relative to target; may include overlapping alignment representations; NOT unique variants',
                  'candidates': 'Primary mapQ 20..254, block >=1000, reverse strand or non-exact chromosome. Alignment candidates only, not validated SV/PAV',
                  'strata': 'Disjoint bins preserve all low-quality and secondary records; tp I/i retained separately as inversion-tagged, not silently assigned P or S; mapQ255 means unavailable',
                  'syri': 'This PAF summary does not execute SyRI. Consult the separate SyRI job records and outputs for its current status.'})
    with (args.out/'summary.json').open('x') as handle:
        json.dump(result, handle, indent=2)
        handle.write('\n')


if __name__ == '__main__':
    main()
