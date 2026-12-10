#!/usr/bin/env python3
"""Synthetic known-read insertion smoke; tests caller operation, not biological validity."""
import json
import random
import subprocess
import sys
from pathlib import Path
import pysam

out = Path(sys.argv[1]); out.mkdir(exist_ok=False)
rng = random.Random(73)
ref = ''.join(rng.choices('ACGT', k=30000))
insertion = ''.join(rng.choices('ACGT', k=200))
bam = out / 'known.bam'
with pysam.AlignmentFile(str(bam), 'wb', header={'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': 'synthetic', 'LN': len(ref)}]}) as h:
    for i in range(12):
        start = 2000 + i * 10
        left = 10000 - start
        a = pysam.AlignedSegment()
        a.query_name = f'known_ins_{i}'
        a.query_sequence = ref[start:10000] + insertion + ref[10000:18000]
        a.flag = 0; a.reference_id = 0; a.reference_start = start; a.mapping_quality = 60
        a.cigartuples = [(0, left), (1, 200), (0, 8000)]
        a.query_qualities = pysam.qualitystring_to_array('I' * len(a.query_sequence))
        a.set_tag('NM', 200)
        h.write(a)
pysam.index(str(bam))
cmd = [sys.argv[2], '--input', str(bam), '--vcf', str(out/'calls.vcf'), '--threads', '1', '--mapq', '20', '--minsupport', '3', '--minsvlen', '50', '--qc-output-all', '--output-rnames']
subprocess.run(cmd, check=True)
with pysam.VariantFile(str(out/'calls.vcf')) as v:
    hits = [r for r in v if r.info.get('SVTYPE') == 'INS' and abs(r.pos-10000) <= 2 and abs(r.info['SVLEN']) == 200]
assert len(hits) == 1, hits
r = hits[0]
assert r.info['SUPPORT'] == 12, str(r)
assert set(r.info['RNAMES']) == {f'known_ins_{i}' for i in range(12)}, str(r)
(out/'PASS.json').write_text(json.dumps({'test':'known 200bp insertion supported by exactly 12 named synthetic reads', 'support':r.info['SUPPORT'], 'filter':list(r.filter), 'command':cmd}, indent=2)+'\n')
