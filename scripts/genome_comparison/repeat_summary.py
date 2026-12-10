#!/usr/bin/env python3
"""Union coverage of common-library detectable repeats, not TE expansion."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path


def parse_out(handle, lengths):
    for number, line in enumerate(handle, 1):
        f = line.split()
        if not f or f[0] in {'SW', 'score'} or line.strip().startswith('There were no repetitive sequences detected'):
            continue
        try:
            float(f[0])
            start, end = int(f[5]) - 1, int(f[6])
            if len(f) < 14 or f[4] not in lengths or not 0 <= start < end <= lengths[f[4]] or f[8] not in {'+', 'C'}:
                raise ValueError('invalid query bounds/strand')
            yield dict(seqid=f[4], start=start, end=end, strand='-' if f[8] == 'C' else '+',
                       repeat=f[9], classification=f[10], overlap_flag=f[-1] == '*')
        except (ValueError, IndexError) as exc:
            raise ValueError('invalid RepeatMasker row {}: {}'.format(number, line.strip())) from exc


def union_bp(intervals):
    total = 0
    right = -1
    for start, end in sorted(intervals):
        total += max(0, end - max(start, right))
        right = max(right, end)
    return total


def category(classification):
    root = classification.split('/')[0]
    if root in {'Simple_repeat', 'Low_complexity'}:
        return 'simple_low_complexity'
    if root in {'Unknown', 'Unclassified', 'Unspecified'}:
        return 'unclassified_candidate'
    if root in {'rRNA', 'tRNA', 'snRNA', 'scRNA', 'srpRNA', 'RNA'}:
        return 'small_RNA'
    if root in {'LTR', 'LINE', 'SINE', 'DNA', 'RC', 'Retroposon', 'PLE', 'Helitron', 'MITE'}:
        return 'interspersed'
    return 'other_repeat'


def summarize(rows, lengths):
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        for group in ['all', 'class:' + r['classification'], 'category:' + category(r['classification'])]:
            groups[group][r['seqid']].append((r['start'], r['end']))
    counts = {g: sum(union_bp(v) for v in chromosomes.values()) for g, chromosomes in groups.items()}
    denominator = sum(lengths.values())
    if denominator <= 0:
        raise ValueError('empty genome denominator')
    return dict(denominator_full_chr_bp=denominator, all_union_bp=counts.get('all', 0),
                all_fraction_full_chr=counts.get('all', 0) / denominator,
                by_class_union_bp={g[6:]: n for g, n in counts.items() if g.startswith('class:')},
                by_category_union_bp={g[9:]: n for g, n in counts.items() if g.startswith('category:')})


def fasta_lengths(path):
    lengths, acgt = {}, 0
    name = None
    with path.open() as handle:
        for line in handle:
            if line.startswith('>'):
                name = line[1:].split()[0]
                if name in lengths:
                    raise ValueError('duplicate FASTA ID')
                lengths[name] = 0
            else:
                seq = line.strip().upper()
                if not seq:
                    continue
                if name is None or set(seq) - set('ACGTRYSWKMBDHVN'):
                    raise ValueError('invalid FASTA')
                lengths[name] += len(seq)
                acgt += sum(seq.count(c) for c in 'ACGT')
    return lengths, acgt


def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as handle:
        for chunk in iter(lambda: handle.read(1048576), b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--fasta', type=Path, required=True)
    p.add_argument('--rm-out', type=Path, required=True)
    p.add_argument('--expected-sha256', required=True)
    p.add_argument('--output', type=Path, required=True)
    a = p.parse_args()
    digest = sha256(a.fasta)
    if digest != a.expected_sha256:
        raise ValueError('FASTA hash mismatch: partial or changed input')
    lengths, acgt = fasta_lengths(a.fasta)
    with a.rm_out.open() as handle:
        rows = list(parse_out(handle, lengths))
    result = summarize(rows, lengths)
    result.update(acgt_bp=acgt, acgt_fraction_full_chr=acgt / sum(lengths.values()), hit_records=len(rows),
                  fasta_sha256=digest, rm_out_sha256=sha256(a.rm_out), chromosome_lengths=lengths,
                  interpretation='Common-library detectable-repeat comparison; reference bias and incomplete family coverage preclude complete de novo TE landscape or proven TE expansion.',
                  coverage_policy='Query 1-based inclusive converted to 0-based half-open on both strands. Union within chromosomes, then sum chromosomes. Classes and categories can overlap and are nonadditive. All hits including overlap-flagged and unknown candidates retained. Full chromosome denominator includes Ns and all IUPAC bases; ACGT fraction is composition, not repeat fraction.')
    a.output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')


if __name__ == '__main__':
    main()
