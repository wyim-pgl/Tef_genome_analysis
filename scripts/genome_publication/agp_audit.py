#!/usr/bin/env python3
"""Read-only AGP sequence provenance audit. Stdlib only; emits metadata, never FASTA."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import resource
import signal
import sys
import time

CONVENTIONS = ('0based_inclusive', '0based_halfopen', '1based_inclusive')
COMPLEMENT = bytes.maketrans(b'ACGTRYSWKMBDHVN', b'TGCAYRSWMKVHDBN')


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def parse_agp(lines):
    objects = defaultdict(list)
    for number, line in enumerate(lines, 1):
        if not line.strip() or line.startswith('#'):
            continue
        f = line.split()
        if len(f) != 9:
            raise ValueError('AGP line {}: expected 9 fields'.format(number))
        name, begin, end, part, kind, comp, cb, ce, strand = f
        begin, end, part = int(begin), int(end), int(part)
        prior = objects[name]
        if begin != (prior[-1]['end'] + 1 if prior else 1) or end < begin or part != len(prior) + 1:
            raise ValueError('AGP object bounds or part order at line {}'.format(number))
        row = dict(begin=begin, end=end, part=part, kind=kind, component=comp, line=number)
        if kind in ('N', 'U'):
            if int(comp) != end - begin + 1 or int(comp) < 1:
                raise ValueError('AGP gap length at line {}'.format(number))
            row['gap'] = int(comp)
        else:
            if kind not in 'ADFGOPW' or strand not in ('+', '-'):
                raise ValueError('Unsupported component type/orientation at line {}'.format(number))
            cb, ce = int(cb), int(ce)
            if cb < 1 or ce < cb or ce - cb != end - begin:
                raise ValueError('AGP component bounds/length at line {}'.format(number))
            row.update(cb=cb, ce=ce, strand=strand)
        prior.append(row)
    if not objects:
        raise ValueError('Empty AGP')
    return dict(objects)


def pieces(rows, raw, convention):
    if convention not in CONVENTIONS:
        raise ValueError('Unknown cut convention')
    for r in rows:
        if r['kind'] in ('N', 'U'):
            yield b'N' * r['gap']
            continue
        ident = r['component']
        if ident in raw:
            seq = raw[ident]
        else:
            m = re.fullmatch(r'(.+)_(\d+)_(\d+)', ident)
            if not m or m[1] not in raw:
                raise ValueError('missing component: ' + ident)
            start, end = int(m[2]), int(m[3])
            if convention == '0based_inclusive':
                end += 1
            elif convention == '1based_inclusive':
                start -= 1
            source = raw[m[1]]
            if start < 0 or end <= start or end > len(source):
                raise ValueError('cut bounds: ' + ident)
            seq = source[start:end]
        if r['ce'] > len(seq):
            raise ValueError('component bounds: ' + ident)
        seq = seq[r['cb'] - 1:r['ce']]
        yield revcomp(seq) if r['strand'] == '-' else seq


def fasta(path, meta):
    """Stream records, hashing original file bytes in the same read pass."""
    before = path.stat()
    sha = hashlib.sha256()
    name, chunks, seen = None, [], set()
    with path.open('rb') as stream:
        for line in stream:
            sha.update(line)
            if line.startswith(b'>'):
                if name is not None:
                    yield name, b''.join(chunks)
                name = line[1:].split()[0].decode('ascii')
                if name in seen:
                    raise ValueError('Duplicate FASTA ID: ' + name)
                seen.add(name)
                chunks = []
            elif line.strip():
                if name is None:
                    raise ValueError('Sequence before FASTA header')
                seq = line.strip().upper()
                if re.search(b'[^ACGTRYSWKMBDHVN]', seq):
                    raise ValueError('Non-IUPAC FASTA sequence')
                chunks.append(seq)
    if name is not None:
        yield name, b''.join(chunks)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise ValueError('Source changed during read: ' + str(path))
    meta.update(path=str(path), bytes=before.st_size, mtime_ns=before.st_mtime_ns,
                sha256=sha.hexdigest(), records=len(seen))


def rename(ident, hap, preserve_zeros=False):
    m = re.fullmatch(r'Chr([1-9]|10)([AB])', ident)
    if m:
        return 'Teff{}H{}{}'.format(hap, m[1], m[2])
    m = re.fullmatch(r'h([12])tg(\d+)([lc])((?:_\d+_\d+)?)', ident)
    if m:
        return 'un{}h{}{}{}'.format(m[1], m[2] if preserve_zeros else int(m[2]), m[3], m[4])
    return None


def rename_audit(groups, final, preserve_zeros=False):
    targets = {n: (length, sha) for n, length, sha in final}
    if len(targets) != len(final):
        raise ValueError('Duplicate final IDs')
    candidates = defaultdict(list)
    for n, length, sha in final:
        candidates[length, sha].append(n)
    rows = []
    for hap, records in sorted(groups.items()):
        if len({r[0] for r in records}) != len(records):
            raise ValueError('Duplicate group IDs')
        for n, length, sha in records:
            target = rename(n, hap, preserve_zeros)
            status = ('unknown_name_rule' if target is None else
                      'missing_rule_target' if target not in targets else
                      'sequence_mismatch' if targets[target] != (length, sha) else 'verified_rule_exact')
            rows.append(dict(hap=hap, source=n, target=target, length=length, sha256=sha,
                             status=status, digest_candidates=sorted(candidates[length, sha])))
    counts = Counter(r['target'] for r in rows if r['target'] is not None)
    for r in rows:
        if r['target'] is not None and counts[r['target']] > 1:
            r['status'] = 'rule_target_collision'
    verified = {r['target'] for r in rows if r['status'] == 'verified_rule_exact'}
    return rows, sorted(set(targets) - verified)


def audit(root):
    result = dict(policy='Uppercase sequence SHA256; AGP object and component bounds are 1-based inclusive. Cut suffix conventions tested separately. No correction or sequence output. Naming rule is reconstructed, not evidence of a historical command.',
                  groups=[], sources={}, job_id=None, execution='single-process read-only NAS audit')
    for hap, roman in [(1, 'I'), (2, 'II')]:
        raw_path = root / 'assembly/teff_hifiasm' / ('teff.bp.hap{}.p_ctg.gfa.fasta'.format(hap))
        agp_path = root / 'teff_haploid' / ('group ' + roman) / 'groups.agp'
        target_path = agp_path.parent / ('groups{}.asm.fasta'.format(hap))
        raw_meta, target_meta = {}, {}
        raw = dict(fasta(raw_path, raw_meta))
        raw_meta.update(n_bases=sum(s.count(b'N') for s in raw.values()), bases=sum(map(len, raw.values())))
        result['sources'][str(raw_path)] = raw_meta
        data = agp_path.read_bytes()
        result['sources'][str(agp_path)] = dict(sha256=hashlib.sha256(data).hexdigest(), bytes=len(data))
        objects = parse_agp(data.decode('ascii').splitlines())
        target = [[n, len(s), hashlib.sha256(s).hexdigest()] for n, s in fasta(target_path, target_meta)]
        result['sources'][str(target_path)] = target_meta
        target_by_id = {n: (length, sha) for n, length, sha in target}
        rows = []
        for convention in CONVENTIONS:
            for name, parts in objects.items():
                h, length = hashlib.sha256(), 0
                row = dict(convention=convention, object=name, expected=target_by_id.get(name))
                try:
                    for seq in pieces(parts, raw, convention):
                        h.update(seq)
                        length += len(seq)
                    actual = (length, h.hexdigest())
                    row.update(length=length, sha256=h.hexdigest(), status='match' if actual == target_by_id.get(name) else 'mismatch')
                except ValueError as exc:
                    row.update(status='error', error=str(exc), partial_length=length)
                rows.append(row)
        result['groups'].append(dict(hap=hap, target_records=target, objects=rows,
            agp_missing_targets=sorted(set(target_by_id) - set(objects)),
            agp_extra_objects=sorted(set(objects) - set(target_by_id)),
            summary={c: dict(Counter(r['status'] for r in rows if r['convention'] == c)) for c in CONVENTIONS}))
        del raw
    final_meta = {}
    final = [[n, len(s), hashlib.sha256(s).hexdigest()] for n, s in fasta(root / 'final/genome.fasta', final_meta)]
    result['sources'][str(root / 'final/genome.fasta')] = final_meta
    result['final_records'] = final
    result['rename_rows'], result['unverified_final_ids'] = rename_audit({g['hap']: g['target_records'] for g in result['groups']}, final)
    result['rename_summary'] = dict(Counter(r['status'] for r in result['rename_rows']))
    result['source_code_sha256'] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest() if __file__ != '<stdin>' else None
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--root', type=Path, required=True)
    args = p.parse_args()
    # Explicit hard ceilings. No subprocesses, threads, scheduler or writes on NAS.
    resource.setrlimit(resource.RLIMIT_AS, (8 * 1024**3, 8 * 1024**3))
    resource.setrlimit(resource.RLIMIT_CPU, (3500, 3500))
    signal.alarm(3600)
    started = time.monotonic()
    result = audit(args.root)
    result['resources'] = dict(elapsed_seconds=time.monotonic() - started,
                               maxrss_kb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                               cpus=1, memory_limit_gb=8, wall_limit_seconds=3600)
    json.dump(result, sys.stdout, indent=2)
    print()


if __name__ == '__main__':
    main()
