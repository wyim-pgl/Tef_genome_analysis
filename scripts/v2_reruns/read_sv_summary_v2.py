#!/usr/bin/env python3
"""Run scripts/genome_comparison/read_sv_summary.py unchanged except for its frozen-count guard.

The v1 script refuses any candidate table without exactly 58 SyRI INV roots (the v1 forward run).
For v2 the guard is set to the v2 forward INV count given with --expected-inv; matching, strata and
summaries are executed from the original source text. Sniffles calls (HiFi on Dabbi) are unchanged
because the INV coordinates used are on the Dabbi (reference) axis.
Usage: read_sv_summary_v2.py --expected-inv N --vcf calls.vcf --candidates structural_candidates.tsv
       --direction directional_support.tsv --out DIR
"""
import argparse
from pathlib import Path

SRC = Path(__file__).resolve().parents[1] / 'genome_comparison' / 'read_sv_summary.py'
GUARD = "if len(inv) != 58 or len({r['event_id'] for r in inv}) != 58:"


def load(expected):
    text = SRC.read_text()
    assert text.count(GUARD) == 1, 'guard line not found; v1 script changed?'
    text = text.replace(GUARD, f"if len(inv) != {expected} or len({{r['event_id'] for r in inv}}) != {expected}:")
    text = text.replace('Expected 58 distinct frozen SyRI INV candidates', f'Expected {expected} distinct v2 SyRI INV candidates')
    ns = {'__name__': 'read_sv_summary_v2_exec'}
    exec(compile(text, str(SRC), 'exec'), ns)
    return ns['run']


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--expected-inv', type=int, required=True)
    for name in ['vcf', 'candidates', 'direction', 'out']:
        p.add_argument('--' + name, type=Path, required=True)
    a = p.parse_args()
    load(a.expected_inv)(a.vcf, a.candidates, a.direction, a.out)
