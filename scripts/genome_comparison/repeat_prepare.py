#!/usr/bin/env python3
"""Freeze hashes and make deterministic small genomic smoke inputs."""
from collections import Counter
import json
from pathlib import Path
from repeat_summary import sha256, fasta_lengths

root = Path.home() / 'scratch/data/Teff/genome_comparison_remaining_20260924'
out = root / 'repeats'
out.mkdir(exist_ok=True)
expected = {'Dabbi.chr.fa': 'd6216429d4cf33f54470ba255ae1d65e34bb7013ae595474ce81af1007425190',
            'PI494237_hap1.chr.fa': 'e3452bc02f26ec3b4c78642dc07d8d6c0660824f683a7702756463dd78d8811b',
            'PI494237.archival.EDTA.TElib.fa': 'ce9e6d249c548ce1885ac08b8a2490804a7a9f2d6f04a27fc751d551405d5430'}
manifest = {'inputs': {}, 'smoke': {}, 'source': 'nas:/volume1/data/others/John/Teff/final/repeat/genome_chr.fas.mod.EDTA.TElib.fa',
            'library_status': 'Archival EDTA-labelled automatically inferred teff library, not manually curated; original EDTA software version and discovery assembly release not yet established.',
            'interpretation': 'Common-library detectable-repeat comparison with discovery ascertainment bias toward PI494237. Incomplete family coverage and annotation uncertainty; not unbiased TE expansion or complete de novo TE landscape.'}
for name, expected_hash in expected.items():
    p = root / 'inputs' / name
    digest = sha256(p)
    if digest != expected_hash:
        raise ValueError('partial or changed input: ' + name)
    lengths, acgt = fasta_lengths(p)
    manifest['inputs'][name] = {'sha256': digest, 'bytes': p.stat().st_size, 'records': len(lengths), 'bp': sum(lengths.values()), 'acgt_bp': acgt}
    if name.endswith('.chr.fa'):
        seq, seqid = '', None
        with p.open() as handle:
            for line in handle:
                if line.startswith('>'):
                    if seqid is not None:
                        break
                    seqid = line[1:].split()[0]
                else:
                    seq += line.strip()
                    if len(seq) >= 200000:
                        break
        seq = seq[:200000]
        dest = out / (name + '.smoke.fa')
        dest.write_text('>' + seqid + '\n' + '\n'.join(seq[i:i+60] for i in range(0, len(seq), 60)) + '\n')
        manifest['smoke'][dest.name] = {'source': name, 'seqid': seqid, 'start_0based': 0, 'end_exclusive': len(seq), 'sha256': sha256(dest)}
lib = root / 'inputs/PI494237.archival.EDTA.TElib.fa'
classes = Counter()
with lib.open() as handle:
    for line in handle:
        if line.startswith('>'):
            header = line[1:].split()[0]
            if '#' not in header:
                raise ValueError('unclassified library header lacking #: ' + header)
            classes[header.split('#', 1)[1]] += 1
manifest['library_classification_records'] = dict(sorted(classes.items()))
manifest['settings'] = ['-e', 'rmblast', '-pa', '2', '-lib', str(lib), '-cutoff', '225', '-frag', '60000', '-gc', '40', '-no_is', '-a', '-gff']
manifest['settings_note'] = 'Default search sensitivity; fixed 40% GC scoring for both genomes; retain simple/low-complexity and small RNA; 2 batches x 4 RMBlast threads = 8 allocated CPUs. Local private libdir prevents shared library writes.'
(out / 'frozen_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print(json.dumps(manifest, indent=2))
