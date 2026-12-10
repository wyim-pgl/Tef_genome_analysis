#!/usr/bin/env python3
"""Matched operational assembly metrics for any FASTA (Tsedey comparison).

Same definitions as assembly_stats.py: sequence = FASTA record (scaffold or chromosome);
gap-defined segment = maximal run between N runs of >= 10 bp (split at N{10,}); N runs are
reported at >= 1 bp and >= 10 bp. These are not original assembler contig statistics.

Usage:
  tsedey_assembly_metrics.py --out DIR --assembly LABEL FASTA[.gz] CHROM_REGEX ...
CHROM_REGEX selects chromosome records for the 'chromosomes' scope ('-' = none).
Writes DIR/summary.tsv (scopes all / chromosomes / non_chromosome) and
DIR/<label>.seq_md5.tsv (seqid, length, md5 of upper-case sequence).
"""
import argparse
import csv
import gzip
import hashlib
from pathlib import Path
import re

FIELDS = ['assembly', 'scope', 'sequences', 'length_bp', 'acgt_bp', 'n_bp', 'n_percent', 'gc_percent_of_acgt',
          'other_iupac_bp', 'seq_n50_bp', 'seq_l50', 'seq_n90_bp', 'longest_bp', 'sequences_ge_1kb',
          'n_runs_ge1', 'n_runs_ge10', 'gap10_segments', 'gap10_segment_n50_bp', 'gap10_segment_l50',
          'fasta', 'fasta_sha256']


def text_open(path):
    return gzip.open(path, 'rt', encoding='ascii') if str(path).endswith('.gz') else open(path, encoding='ascii')


def records(path):
    name, pieces = None, []
    with text_open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(pieces)
                header = line[1:].split()
                if not header:
                    raise ValueError('empty FASTA identifier')
                name, pieces = header[0], []
            elif line.strip():
                if name is None:
                    raise ValueError('sequence before header')
                pieces.append(''.join(line.split()).upper())
    if name is not None:
        yield name, ''.join(pieces)


def nx(lengths, fraction):
    lengths = sorted((x for x in lengths if x > 0), reverse=True)
    total, cumulative = sum(lengths), 0
    for count, length in enumerate(lengths, 1):
        cumulative += length
        if cumulative >= fraction * total:
            return length, count
    return 0, 0


def sha256(path):
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b''):
            digest.update(chunk)
    return digest.hexdigest()


def scan(path, label, chrom_regex, md5_out):
    rx = None if chrom_regex == '-' else re.compile(chrom_regex)
    acc = {s: dict(lengths=[], segments=[], acgt=0, n=0, gc=0, other=0, runs1=0, runs10=0)
           for s in ['all', 'chromosomes', 'non_chromosome']}
    seen = set()
    with md5_out.open('x') as md5h:
        md5h.write('seqid\tlength_bp\tmd5\n')
        for seqid, seq in records(path):
            if seqid in seen:
                raise ValueError(f'duplicate FASTA id {seqid}')
            seen.add(seqid)
            if not seq or re.search(r'[^ACGTRYSWKMBDHVN]', seq):
                raise ValueError(f'empty or non-IUPAC sequence {seqid}')
            md5h.write(f'{seqid}\t{len(seq)}\t{hashlib.md5(seq.encode()).hexdigest()}\n')
            segments, start = [], 0
            for gap in re.finditer(r'N{10,}', seq):
                if gap.start() > start:
                    segments.append(gap.start() - start)
                start = gap.end()
            if start < len(seq):
                segments.append(len(seq) - start)
            counts = {b: seq.count(b) for b in 'ACGTN'}
            stats = dict(acgt=counts['A'] + counts['C'] + counts['G'] + counts['T'], n=counts['N'],
                         gc=counts['G'] + counts['C'], runs1=len(re.findall(r'N+', seq)),
                         runs10=len(re.findall(r'N{10,}', seq)))
            stats['other'] = len(seq) - stats['acgt'] - stats['n']
            is_chrom = bool(rx and rx.fullmatch(seqid))
            for scope in ['all', 'chromosomes' if is_chrom else 'non_chromosome']:
                a = acc[scope]
                a['lengths'].append(len(seq))
                a['segments'].extend(segments)
                for key in ['acgt', 'n', 'gc', 'other', 'runs1', 'runs10']:
                    a[key] += stats[key]
    if not seen:
        raise ValueError('no FASTA records')
    digest = sha256(path)
    rows = []
    for scope, a in acc.items():
        if not a['lengths']:
            continue
        total = sum(a['lengths'])
        n50, l50 = nx(a['lengths'], 0.5)
        n90, _ = nx(a['lengths'], 0.9)
        s50, sl50 = nx(a['segments'], 0.5)
        rows.append(dict(assembly=label, scope=scope, sequences=len(a['lengths']), length_bp=total,
                         acgt_bp=a['acgt'], n_bp=a['n'], n_percent=f"{100 * a['n'] / total:.6f}",
                         gc_percent_of_acgt=f"{100 * a['gc'] / a['acgt']:.6f}", other_iupac_bp=a['other'],
                         seq_n50_bp=n50, seq_l50=l50, seq_n90_bp=n90, longest_bp=max(a['lengths']),
                         sequences_ge_1kb=sum(x >= 1000 for x in a['lengths']), n_runs_ge1=a['runs1'],
                         n_runs_ge10=a['runs10'], gap10_segments=len(a['segments']),
                         gap10_segment_n50_bp=s50, gap10_segment_l50=sl50, fasta=str(path), fasta_sha256=digest))
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--out', type=Path, required=True)
    p.add_argument('--assembly', nargs=3, action='append', metavar=('LABEL', 'FASTA', 'CHROM_REGEX'), required=True)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    rows = []
    for label, fasta, regex in args.assembly:
        rows.extend(scan(Path(fasta), label, regex, args.out / f'{label}.seq_md5.tsv'))
    with (args.out / 'summary.tsv').open('x') as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


if __name__ == '__main__':
    main()
