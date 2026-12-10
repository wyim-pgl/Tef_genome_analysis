"""Fail closed because upstream Merqury does not propagate every subprocess failure."""
import math
from pathlib import Path
import sys

prefix = Path(sys.argv[1])
log = prefix.parent / 'logs' / (prefix.name + '.spectra-cn.log')
assert log.is_file(), 'missing upstream execution log'
text = log.read_text()
assert not any(token in text for token in ('Execution halted', 'Error in', 'command not found')), 'upstream subprocess failed'
qv = Path(str(prefix) + '.qv').read_text().splitlines()
comp = Path(str(prefix) + '.completeness.stats').read_text().splitlines()
assert len(qv) == len(comp) == 3, 'require both haplotypes and combined output'
qv_counts, completeness = {}, {}
for line in qv:
    name, errors, total, quality, rate = line.split('\t')
    errors, total = int(errors), int(total)
    assert name.lower() not in qv_counts, 'duplicate QV assembly label'
    qv_counts[name.lower()] = (errors, total)
    assert 0 < errors <= total, 'zero-error QV requires manual review'
    expected_rate = 1 - (1 - errors / total) ** (1 / 21)
    assert math.isclose(float(rate), expected_rate, rel_tol=1e-4)
    assert math.isclose(float(quality), -10 * math.log10(expected_rate), rel_tol=1e-4)
for line in comp:
    name, scope, found, total, pct = line.split('\t')
    assert scope == 'all' and 0 <= int(found) <= int(total) and int(total) > 0
    assert math.isclose(float(pct), 100 * int(found) / int(total), rel_tol=1e-4)
    assert name.lower() not in completeness, 'duplicate completeness assembly label'
    completeness[name.lower()] = (int(found), int(total))
assert set(qv_counts) == set(completeness) and 'both' in qv_counts
individuals = [name for name in qv_counts if name != 'both']
assert len(individuals) == 2
assert qv_counts['both'] == tuple(sum(qv_counts[name][i] for name in individuals) for i in [0,1]), 'inconsistent combined QV counts'
assert len({v[1] for v in completeness.values()}) == 1, 'different trusted k-mer universes'
assert max(completeness[name][0] for name in individuals) <= completeness['both'][0] <= sum(completeness[name][0] for name in individuals), 'inconsistent union completeness'
for suffix in ('.spectra-cn.hist', '.spectra-asm.hist'):
    assert Path(str(prefix) + suffix).stat().st_size > 50
plots = list(prefix.parent.glob(prefix.name + '*.png')) + list(prefix.parent.glob(prefix.name + '*.pdf'))
assert len(plots) >= 4 and all(p.stat().st_size > 100 for p in plots), 'missing spectra plots'
print('Validated QV formula, completeness arithmetic, combined histograms and spectra plots')
