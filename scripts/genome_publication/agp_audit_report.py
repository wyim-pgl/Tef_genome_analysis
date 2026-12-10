#!/usr/bin/env python3
"""Export metadata-sized tables from the completed read-only NAS AGP audit."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
from agp_audit import rename_audit


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path, rows, fields):
    with path.open('x') as stream:
        writer = csv.DictWriter(stream, fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows({k: json.dumps(v) if isinstance(v, (list, dict)) else v for k, v in r.items()} for r in rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit', type=Path, required=True)
    p.add_argument('--archive', type=Path, required=True)
    p.add_argument('--local-metadata', type=Path, required=True)
    args = p.parse_args()
    d = json.loads(args.audit.read_text())
    out = args.audit.parent
    selected_path = args.archive / 'selected_fasta_sequence_digests.json'
    final_path = args.archive / 'final_fasta_sequence_digests.json'
    selected = json.loads(selected_path.read_text())
    old_final = json.loads(final_path.read_text())
    groups = {g['hap']: g['target_records'] for g in d['groups']}
    checks = {'final_digest_archive_matches': sorted(old_final) == sorted(d['final_records'])}
    for hap, roman in [(1, 'I'), (2, 'II')]:
        source = '/volume1/data/others/John/Teff/teff_haploid/group {}/groups{}.asm.fasta'.format(roman, hap)
        checks['group{}_digest_archive_matches'.format(hap)] = sorted(selected[source]) == sorted(groups[hap])
        agp = args.archive / ('teff_haploid__group {}__groups.agp'.format(roman))
        remote = source.rsplit('/', 1)[0] + '/groups.agp'
        checks['group{}_agp_archive_matches'.format(hap)] = digest(agp) == d['sources'][remote]['sha256']
    local = json.loads(args.local_metadata.read_text())['inputs']['fasta']
    checks['final_matches_saved_local_box_hash'] = local['sha256'] == d['sources']['/volume1/data/others/John/Teff/final/genome.fasta']['sha256']
    checks['pooled_sequence_multiset_matches'] = Counter((n, s) for rs in groups.values() for _, n, s in rs) == Counter((n, s) for _, n, s in d['final_records'])
    if not all(checks.values()):
        raise ValueError('Archived evidence conflict: ' + json.dumps(checks))
    fields = ['hap', 'source', 'target', 'length', 'sha256', 'status', 'digest_candidates']
    rule_summaries = {}
    for preserve, label in [(False, 'strip_zeros'), (True, 'preserve_zeros')]:
        rows, extra = rename_audit(groups, d['final_records'], preserve_zeros=preserve)
        table(out / ('rename_' + label + '.tsv'), rows, fields)
        rule_summaries[label] = dict(statuses=dict(Counter(r['status'] for r in rows)), unverified_final_ids=extra)
        if preserve:
            table(out / 'verified_rename.tsv', [r for r in rows if r['status'] == 'verified_rule_exact'], fields)
            table(out / 'rename_conflicts.tsv', [r for r in rows if r['status'] != 'verified_rule_exact'], fields)
            table(out / 'digest_only_ambiguous.tsv', [r for r in rows if len(r['digest_candidates']) > 1], fields)
    objects = [dict(hap=g['hap'], **r) for g in d['groups'] for r in g['objects']]
    table(out / 'object_checksums.tsv', objects, ['hap', 'convention', 'object', 'status', 'length', 'sha256', 'expected', 'error', 'partial_length'])
    summary = dict(checks=checks, reconstruction={g['hap']: g['summary'] for g in d['groups']}, naming_rules=rule_summaries,
                   resources=d['resources'], job_id=None, historical_scaffolder_command='unknown',
                   conclusion='No tested uniform cut convention fully reconstructs either haplotype. Do not force correction. Preserve-zero direct naming is a tested rule, not a recovered historical command. Duplicate digest candidates remain recorded; assignments require the direct ID rule plus exact length and SHA256.',
                   local_box_link='Compared to saved local input hash, not a fresh local FASTA scan.',
                   evidence_sha256={str(x): digest(x) for x in [args.audit, selected_path, final_path, args.local_metadata, out / 'executed_nas_source.py', Path(__file__), Path(__file__).with_name('agp_audit.py')]})
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(json.dumps(dict(checks=checks, naming={k: v['statuses'] for k, v in rule_summaries.items()}), indent=2))


if __name__ == '__main__':
    main()
