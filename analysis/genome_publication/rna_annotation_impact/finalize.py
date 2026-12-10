"""Execute verification and fingerprint this bounded output tree."""
from pathlib import Path
import subprocess,json,hashlib
O=Path(__file__).resolve().parent
r=subprocess.run(['python',str(O/'verify.py')],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
(O/'execution.log').write_bytes(r.stdout)
if r.returncode:raise SystemExit(r.returncode)
for p in O.glob('*.md'):
    assert '\u2014' not in p.read_text(),p
source_paths=[O.parents[2]/p for p in ['scripts/hap1_pipeline/quant_array.sh','scripts/hap1_pipeline/split_haplotypes.sh','analysis/ecurv/cross_species_triplets.csv']]
(O/'additional_source_hashes.json').write_text(json.dumps([dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest(),size=p.stat().st_size) for p in source_paths],indent=2)+'\n')
manifest=[]
for p in sorted(O.rglob('*')):
    if p.is_file() and p.name!='output_hashes.json' and '__pycache__' not in p.parts:
        manifest.append(dict(path=str(p.relative_to(O)),size=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(O/'output_hashes.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('Verified and hashed',len(manifest),'files')
