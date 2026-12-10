#!/usr/bin/env python3
"""Join cached JCVI anchors and directional best hits without realignment."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import re

FIELDS = ['query', 'target', 'query_chr', 'target_chr', 'query_mid_bp',
          'target_mid_bp', 'query_subgenome', 'target_subgenome',
          'same_subgenome', 'same_chr']
CHRS = [f'{n}{s}' for s in 'AB' for n in range(1, 11)]


def read_lengths(path, role):
    """Read seqkit ID/length table, selecting only hap1 or Dabbi chromosomes."""
    result, seen = {}, set()
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            fields = line.split()
            if len(fields) != 2 or not fields[1].isdigit() or int(fields[1]) <= 0:
                raise ValueError(f'{path}:{number}: invalid sequence length')
            seqid, length = fields
            if seqid in seen:
                raise ValueError(f'{path}:{number}: duplicate sequence ID {seqid}')
            seen.add(seqid)
            pattern = r'Teff1H(10|[1-9])([AB])' if role == 'query' else r'(10|[1-9])([AB])'
            match = re.fullmatch(pattern, seqid)
            if match:
                result[''.join(match.groups())] = int(length)
    return result


def read_bed(path, role, lengths=None):
    """BED is zero-based, half-open. Optional true lengths use normalized chr IDs."""
    if role not in ('query', 'target'):
        raise ValueError('role must be query or target')
    genes = {}
    with Path(path).open() as handle:
        for number, line in enumerate(handle, 1):
            if not line.strip() or line.startswith('#'):
                continue
            fields = line.split()
            where = f'{path}:{number}'
            if len(fields) < 4:
                raise ValueError(f'{where}: expected BED >=4 columns')
            chromosome, left, right, gene = fields[:4]
            pattern = r'Teff1H(10|[1-9])([AB])' if role == 'query' else r'(10|[1-9])([AB])'
            match = re.fullmatch(pattern, chromosome)
            if not match:
                raise ValueError(f'{where}: unknown chromosome {chromosome}')
            chromosome = ''.join(match.groups())
            id_pattern = (rf'Teff1H{chromosome}_\d+' if role == 'query'
                          else rf'Et_{chromosome}_\d+\.mRNA\d+')
            if not re.fullmatch(id_pattern, gene):
                raise ValueError(f'{where}: ID/chromosome mismatch: {gene}')
            if not re.fullmatch(r'\d+', left) or not re.fullmatch(r'\d+', right):
                raise ValueError(f'{where}: coordinates must be nonnegative integers')
            start, end = int(left), int(right)
            if start >= end or (lengths is not None and
                                (chromosome not in lengths or end > lengths[chromosome])):
                raise ValueError(f'{where}: coordinate bounds invalid: {start}, {end}')
            if gene in genes:
                raise ValueError(f'{where}: duplicate BED ID {gene}')
            genes[gene] = {'chr': chromosome, 'start': start, 'end': end,
                           'mid': (start + end) / 2, 'subgenome': chromosome[-1]}
    if not genes:
        raise ValueError(f'{path}: empty BED')
    return genes


def read_pairs(paths, query, target, best=False):
    """Deduplicate only exact anchor pairs, globally; best queries must be unique."""
    seen, seen_query = set(), set()
    rows, by_file = [], []
    missing_q = missing_t = raw = duplicates = 0
    for path in paths:
        file_raw = file_duplicates = 0
        with Path(path).open() as handle:
            for number, line in enumerate(handle, 1):
                if not line.strip() or line.startswith('#'):
                    continue
                fields = line.split()
                where = f'{path}:{number}'
                if len(fields) != (2 if best else 3):
                    raise ValueError(f'{where}: unexpected pair column count')
                if not best:
                    try:
                        score = float(fields[2])
                    except ValueError:
                        raise ValueError(f'{where}: invalid anchor score') from None
                    if not math.isfinite(score) or score < 0:
                        raise ValueError(f'{where}: invalid anchor score')
                q, t = fields[:2]
                raw += 1
                file_raw += 1
                missing_q += q not in query
                missing_t += t not in target
                if best and q in seen_query:
                    raise ValueError(f'{where}: duplicate best-hit query {q}')
                seen_query.add(q)
                if (q, t) in seen:
                    duplicates += 1
                    file_duplicates += 1
                    continue
                seen.add((q, t))
                if q not in query or t not in target:
                    continue
                a, b = query[q], target[t]
                rows.append(dict(zip(FIELDS, [q, t, a['chr'], b['chr'], a['mid'], b['mid'],
                    a['subgenome'], b['subgenome'], int(a['subgenome'] == b['subgenome']),
                    int(a['chr'] == b['chr'])])))
        by_file.append({'path': str(path), 'raw_rows': file_raw, 'duplicates_removed': file_duplicates})
    if missing_q or missing_t:
        raise ValueError(f'missing query endpoints={missing_q}; missing target endpoints={missing_t}')
    if not rows:
        raise ValueError('empty pair collection')
    return rows, {'raw_rows': raw, 'unique_pairs': len(rows), 'duplicates_removed': duplicates,
                  'missing_query_endpoints': missing_q, 'missing_target_endpoints': missing_t,
                  'files': by_file}


def write_tsv(path, rows, fields):
    with Path(path).open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t')
        writer.writeheader()
        writer.writerows(rows)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            digest.update(block)
    return digest.hexdigest()


def summarize(rows):
    result = []
    for subgenome in ['A', 'B', 'all']:
        subset = [r for r in rows if subgenome == 'all' or r['query_subgenome'] == subgenome]
        same = sum(r['same_subgenome'] for r in subset)
        exact = sum(r['same_chr'] for r in subset)
        result.append({'query_subgenome': subgenome, 'pairs': len(subset),
                       'unique_queries': len({r['query'] for r in subset}),
                       'unique_targets': len({r['target'] for r in subset}),
                       'same_subgenome': same, 'swapped_subgenome': len(subset) - same,
                       'same_chr': exact, 'different_chr': len(subset) - exact,
                       'same_subgenome_different_chr': same - exact})
    return result


def run(cache, out, own_lengths, dabbi_lengths):
    names = ['subgA.bed', 'subgB.bed', 'dabbi.bed', 'subgA.dabbi.anchors',
             'subgB.dabbi.anchors', 'best_A.tsv', 'best_B.tsv']
    inputs = {name: cache / name for name in names}
    inputs.update({'own_lengths': own_lengths, 'dabbi_lengths': dabbi_lengths})
    qlengths = read_lengths(own_lengths, 'query')
    tlengths = read_lengths(dabbi_lengths, 'target')
    if set(qlengths) != set(CHRS) or set(tlengths) != set(CHRS):
        raise ValueError('true lengths must include all 20 chromosomes per assembly')
    queries = []
    for subgenome in 'AB':
        bed = read_bed(inputs[f'subg{subgenome}.bed'], 'query', qlengths)
        if any(g['subgenome'] != subgenome for g in bed.values()):
            raise ValueError(f'subg{subgenome}.bed contains wrong subgenome')
        queries.append(bed)
    if set(queries[0]) & set(queries[1]):
        raise ValueError('duplicate IDs across query BED files')
    query = dict(queries[0], **queries[1])
    target = read_bed(inputs['dabbi.bed'], 'target', tlengths)
    anchors, anchor_stats = read_pairs([inputs[f'subg{s}.dabbi.anchors'] for s in 'AB'], query, target)
    best, best_stats = read_pairs([inputs[f'best_{s}.tsv'] for s in 'AB'], query, target, best=True)
    # Validate source-file membership in addition to endpoint existence.
    for subgenome in 'AB':
        for name in [f'subg{subgenome}.dabbi.anchors', f'best_{subgenome}.tsv']:
            with inputs[name].open() as handle:
                for line in handle:
                    if line.strip() and not line.startswith('#') and line.split()[0] not in queries['AB'.index(subgenome)]:
                        raise ValueError(f'{name}: query outside corresponding BED')
    out.mkdir(parents=True, exist_ok=True)
    write_tsv(out / 'anchors.tsv', anchors, FIELDS)
    write_tsv(out / 'best_hits.tsv', best, FIELDS)
    for name, rows in [('anchor_summary.tsv', anchors), ('best_hit_summary.tsv', best)]:
        summary = summarize(rows)
        write_tsv(out / name, summary, list(summary[0]))
    links = Counter((r['query_chr'], r['target_chr']) for r in anchors)
    link_rows = [{'query_chr': q, 'target_chr': t, 'anchor_pairs': links[q, t],
                  'same_subgenome': int(q[-1] == t[-1]), 'same_chr': int(q == t)}
                 for q in CHRS for t in CHRS]
    write_tsv(out / 'chromosome_links.tsv', link_rows, list(link_rows[0]))
    spans = []
    for assembly, genes in [('PI494237_hap1', query), ('Dabbi', target)]:
        for chromosome in CHRS:
            ends = [g['end'] for g in genes.values() if g['chr'] == chromosome]
            if not ends:
                raise ValueError(f'{assembly}: no BED genes on {chromosome}')
            spans.append({'assembly': assembly, 'chr': chromosome, 'bed_max_end_bp': max(ends),
                          'bed_genes': len(ends)})
    write_tsv(out / 'bed_gene_spans.tsv', spans, list(spans[0]))
    length_rows = [{'assembly': assembly, 'chr': chromosome, 'length_bp': lengths[chromosome]}
                   for assembly, lengths in [('PI494237_hap1', qlengths), ('Dabbi', tlengths)]
                   for chromosome in CHRS]
    write_tsv(out / 'chromosome_lengths.tsv', length_rows, list(length_rows[0]))
    metadata = {'inputs': {n: {'path': str(p.resolve()), 'bytes': p.stat().st_size,
                              'sha256': sha256(p)} for n, p in inputs.items()},
                'python': platform.python_version(), 'anchors': anchor_stats, 'best_hits': best_stats,
                'coordinate_system': 'BED 0-based half-open; midpoint=(start+end)/2',
                'bounds_validation': '0 <= start < end <= true FASTA sequence length; chromosome and gene ID agree',
                'chromosome_scope': '20 hap1 and 20 Dabbi chromosomes; hap2 and unplaced sequences excluded from chromosome plots',
                'deduplication': 'Exact query-target anchor pair globally; retain many-to-many links',
                'best_hit_definition': 'Directional single best hit per query, NOT reciprocal',
                'interpretation': 'Existing JCVI gene-synteny anchors; not strict orthologs or validated structural variants',
                'plot_policy': 'No downsampling; main exact-chromosome facets and supplementary all pairs in physical Mb with true chromosome boundaries; count matrix' }
    (out / 'metadata.json').write_text(json.dumps(metadata, indent=2) + '\n')
    print(json.dumps({'anchors': anchor_stats, 'best_hits': best_stats}, indent=2))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cache', type=Path, required=True)
    parser.add_argument('--out', type=Path, required=True)
    parser.add_argument('--own-lengths', type=Path, required=True)
    parser.add_argument('--dabbi-lengths', type=Path, required=True)
    args = parser.parse_args()
    run(args.cache, args.out, args.own_lengths, args.dabbi_lengths)
