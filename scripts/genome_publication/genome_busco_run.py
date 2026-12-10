#!/usr/bin/env python3
"""Prepare frozen DNA inputs and submit smoke-gated full-genome BUSCO jobs.
Run on Pronghorn with the existing busco5 Python. Never resumes/overwrites a run.
"""
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from datetime import datetime, timezone

BIN = Path('/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin')
BASE = Path.home() / 'scratch/data/Teff'
LINEAGE = BASE / 'busco_haps/busco_downloads/lineages/poales_odb10'

def digest(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

def fasta_stats(p):
    ids = set(); bases = 0
    with p.open() as f:
        for line in f:
            if line.startswith('>'):
                ident = line[1:].split()[0]
                assert ident not in ids, 'Duplicate FASTA ID'
                ids.add(ident)
            else:
                seq = line.strip().upper()
                assert ids and set(seq) <= set('ACGTRYSWKMBDHVN'), 'Invalid DNA'
                bases += len(seq)
    return len(ids), bases

def validate(out):
    from collections import defaultdict, Counter
    import re
    summaries = list(out.glob('short_summary.specific.*.txt'))
    assert len(summaries) == 1, summaries
    text = summaries[0].read_text()
    assert 'genome' in text.lower() and 'metaeuk' in text.lower(), text
    markers = defaultdict(set)
    table = out / 'run_poales_odb10/full_table.tsv'
    for line in table.read_text().splitlines():
        if line and not line.startswith('#'):
            marker, status = line.split('\t')[:2]
            markers[marker].add(status)
    expected = {p.stem for p in (LINEAGE / 'hmms').glob('*.hmm')}
    assert len(expected) == 4896 and set(markers) == expected
    assert all(len(s) == 1 for s in markers.values())
    counts = Counter(next(iter(s)) for s in markers.values())
    assert set(counts) <= {'Complete', 'Duplicated', 'Fragmented', 'Missing'}
    labels = {'Complete': 'Complete and single-copy BUSCOs', 'Duplicated': 'Complete and duplicated BUSCOs', 'Fragmented': 'Fragmented BUSCOs', 'Missing': 'Missing BUSCOs'}
    for status, label in labels.items():
        m = re.search(r'^\s*(\d+)\s+' + re.escape(label), text, re.M)
        assert m and int(m[1]) == counts[status], (status, counts, text)
    assert 'BUSCO analysis done' in (out / 'logs/busco.log').read_text()
    result = dict(status='validated', markers=len(markers), counts=dict(counts), summary_sha256=digest(summaries[0]), full_table_sha256=digest(table))
    (out / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'validate':
        validate(Path(sys.argv[2])); return
    os.environ['PATH'] = str(BIN) + ':' + os.environ['PATH']
    root = BASE / 'genome_publication_20260925/genome_busco' / datetime.now(timezone.utc).strftime('run_%Y%m%dT%H%M%SZ')
    root.mkdir(parents=True, exist_ok=False)
    (root / 'inputs').mkdir(); (root / 'logs').mkdir()
    # The launcher source is supplied on stdin; retain exactly what was executed.
    script = root / 'genome_busco_run.py'
    if '__BUSCO_SOURCE_FILE__' in os.environ:
        shutil.copyfile(os.environ['__BUSCO_SOURCE_FILE__'], script)
    else:
        raise RuntimeError('Source file path required for reproducible batch validation')
    versions = {}
    for tool, args in [('busco', ['--version']), ('metaeuk', ['version']), ('hmmsearch', ['-h'])]:
        exe = Path(shutil.which(tool))
        assert exe.parent == BIN
        r = subprocess.run([str(exe)] + args, check=True, text=True, capture_output=True)
        versions[tool] = dict(path=str(exe), sha256=digest(exe), output=r.stdout + r.stderr)
    help_text = subprocess.check_output(['busco', '--help'], text=True)
    assert all(s in help_text for s in ['geno or genome', '--metaeuk', '--offline', '--skip_bbtools', '--opt-out-run-stats'])
    (root / 'busco_help.txt').write_text(help_text)
    cfg = (LINEAGE / 'dataset.cfg').read_text()
    assert all(s in cfg for s in ['name=poales_odb10', 'creation_date=2024-01-08', 'number_of_BUSCOs=4896'])
    lineage_rows = [(str(p.relative_to(LINEAGE)), digest(p)) for p in sorted(LINEAGE.rglob('*')) if p.is_file()]
    manifest_text = ''.join(h + '  ' + n + '\n' for n, h in lineage_rows)
    (root / 'lineage.sha256').write_text(manifest_text)
    (root / 'dataset.cfg').write_text(cfg)
    genomes = []
    for name, source, expected in [('own_hap1_full', BASE / 'ref/HAP1.fa', (533, 581750545)), ('Dabbi_full', BASE / 'genome_comparison_remaining_20260924/inputs/Dabbi.toplevel.fa.gz', (874, 575076302))]:
        source_hash = digest(source)
        if name == 'Dabbi_full':
            assert source_hash == '002f82993aa5aa14b687368d1e5cdde0cc5afce25e94cb385d07c1c370821d2d'
        target = root / 'inputs' / (name + '.fa')
        opener = gzip.open if source.suffix == '.gz' else open
        with opener(source, 'rb') as src, target.open('xb') as dst:
            shutil.copyfileobj(src, dst)
        assert fasta_stats(target) == expected
        assert digest(source) == source_hash, 'Source changed during freezing'
        target.chmod(0o444)
        genomes.append(dict(name=name, source=str(source), source_sha256=source_hash, fasta=str(target), fasta_sha256=digest(target), sequences=expected[0], bases=expected[1]))
    # Fixed region chosen before observing any BUSCO result. Dependency test only.
    smoke = root / 'inputs/smoke_first_1Mb.fa'
    with Path(genomes[0]['fasta']).open() as src, smoke.open('x') as dst:
        dst.write('>smoke_first_1Mb\n'); n = 0
        next(src)
        for line in src:
            if line.startswith('>') or n >= 1000000:
                break
            seq = line.strip()[:1000000-n]; dst.write(seq + '\n'); n += len(seq)
    settings = dict(created_utc=datetime.now(timezone.utc).isoformat(), root=str(root), mode='genome', predictor='metaeuk', lineage=str(LINEAGE), lineage_manifest_sha256=digest(root / 'lineage.sha256'), versions=versions, inputs=genomes, smoke_sha256=digest(smoke), scope='Full primary hap1 and full Dabbi DNA, including unplaced. No hap2 or supplied annotation/proteins. Not directly comparable to old protein-mode BUSCO.', assembly_stats='skip_bbtools; full FASTA counts independently frozen above', resources='8 CPUs, 64G, 12h each; array 0-1%2; smoke same resources', thresholds='Unchanged BUSCO defaults; no result-driven tuning')
    (root / 'manifest.json').write_text(json.dumps(settings, indent=2) + '\n')
    common = f' --mode genome --metaeuk --offline --datasets_version odb10 --lineage_dataset {LINEAGE} --cpu 8 --skip_bbtools --opt-out-run-stats --out_path {root}'
    header = f'#!/bin/bash\nset -euo pipefail\nexport PATH={BIN}:$PATH\nunset BUSCO_CONFIG_FILE\ncd {root}\n'
    smoke_script = root / 'smoke.sbatch'
    smoke_script.write_text(header + f'busco -i {smoke} -o smoke' + common + f'\npython {script} validate {root}/smoke\n')
    array_script = root / 'full.sbatch'
    array_script.write_text(header + 'names=(own_hap1_full Dabbi_full)\nname=${names[$SLURM_ARRAY_TASK_ID]}\n' + f'busco -i {root}/inputs/${{name}}.fa -o $name' + common + f'\npython {script} validate {root}/$name\n')
    env = os.environ.copy()
    for k in list(env):
        if k.startswith('SBATCH_') or k in ['SLURM_ACCOUNT', 'BUSCO_CONFIG_FILE']:
            env.pop(k)
    args = ['sbatch', '--parsable', '--partition=cpu-s2-core-0', '--account=cpu-s2-pgl-0', '--cpus-per-task=8', '--mem=64G', '--time=12:00:00', '--nodes=1', '--ntasks=1', '--export=ALL', '--output=' + str(root / 'logs/%x_%A_%a.out'), '--error=' + str(root / 'logs/%x_%A_%a.err')]
    subprocess.run(args + ['--test-only', str(smoke_script)], check=True, env=env)
    jobs = dict(root=str(root), smoke_job=None, full_array_job=None, status='preflight_passed')
    def record():
        (root / 'jobs.json').write_text(json.dumps(jobs, indent=2) + '\n')
        print(json.dumps(jobs), flush=True)
    record()
    jobs['smoke_job'] = subprocess.check_output(args + ['--job-name=teff_busco_smoke', str(smoke_script)], text=True, env=env).strip().split(';')[0]
    jobs['status'] = 'smoke_submitted'; record()
    jobs['full_array_job'] = subprocess.check_output(args + ['--job-name=teff_genome_busco', '--array=0-1%2', '--dependency=afterok:' + jobs['smoke_job'], str(array_script)], text=True, env=env).strip().split(';')[0]
    jobs['status'] = 'full_array_submitted_afterok_smoke'; record()

if __name__ == '__main__':
    main()
