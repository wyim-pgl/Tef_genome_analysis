#!/usr/bin/env python3
"""Read-only shared RepeatMasker readiness inventory. Does not configure tools."""
import hashlib
import json
from pathlib import Path
import subprocess

root = Path('/data/gpfs/assoc/pgl/bin/REPET/RepeatMasker-4.1.0/RepeatMasker')
engine = Path('/data/gpfs/assoc/pgl/bin/REPET/rmblast-2.9.0-p2/bin')
trf = Path('/data/gpfs/home/wyim/scratch/bin/miniconda3/bin/trf')
report = {'root': str(root), 'files': {}, 'commands': []}
for p in [root / 'RepeatMasker', root / 'RepeatMaskerConfig.pm', *sorted((root / 'Libraries').glob('*')), *[engine / s for s in ['rmblastn', 'makeblastdb', 'dustmasker', 'blastdbcmd', 'blastdb_aliastool', 'blastn']], trf]:
    entry = {'is_file': p.is_file(), 'is_symlink': p.is_symlink()}
    if p.is_file():
        entry['bytes'] = p.stat().st_size
        h = hashlib.sha256()
        with p.open('rb') as handle:
            for b in iter(lambda: handle.read(1048576), b''):
                h.update(b)
        entry['sha256'] = h.hexdigest()
        if p.name.startswith('README'):
            entry['text'] = p.read_text(errors='replace')[:12000]
    report['files'][str(p)] = entry
for command in [[str(engine / 'rmblastn'), '-version'], [str(trf)], [str(root / 'util/queryRepeatDatabase.pl'), '-help']]:
    try:
        r = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, universal_newlines=True, timeout=30)
        report['commands'].append({'argv': command, 'returncode': r.returncode, 'output': r.stdout})
    except (OSError, subprocess.TimeoutExpired) as exc:
        report['commands'].append({'argv': command, 'error': str(exc)})
print(json.dumps(report, indent=2))
