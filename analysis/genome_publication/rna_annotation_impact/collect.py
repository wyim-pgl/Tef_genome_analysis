"""Read-only SSH acquisition. Writes only this directory; no remote writes."""
from pathlib import Path
import subprocess, json, hashlib
O=Path(__file__).resolve().parent
I=O/'inputs'; I.mkdir(exist_ok=True)
base='/data/gpfs/home/wyim/scratch/data/Teff/'
paths=['ref/HAP1.gtf','hap1_quant/teff_hap1_counts_s0.tsv','hap1_quant/counts/D_0_Rep1.s0.log','hap1_test/index/genomeParameters.txt','jcvi_AB/AB_homoeolog_pairs.tsv','mcscan_ecurv/triplets.tsv','heb_v3/P2_HEB_bias_corrected.csv']
paths += ['%s/%s_%s.csv'%(directory,prefix,g) for directory,prefix in [('de_simple','DE_simple'),('heb_p3_did','P3_simple')] for g in ['D','P37','P55']]
manifest=[]
for p in paths:
    # cat is byte transport, not source inspection.
    data=subprocess.check_output(['ssh','pronghorn','cat '+base+p],stderr=subprocess.PIPE)
    f=I/p.replace('/','__'); f.write_bytes(data)
    manifest.append(dict(remote=base+p,local=str(f.relative_to(O)),size=len(data),sha256=hashlib.sha256(data).hexdigest()))
for name,cmd in [('featureCounts_help.txt','/data/gpfs/assoc/pgl/bin/conda/conda_envs/subread206/bin/featureCounts -h 2>&1; true'),('count_headers.txt',"/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python -c 'import glob; [(print(p),print(open(p).readline().strip())) for p in sorted(glob.glob(\""+base+"hap1_quant/counts/*.s0.txt\"))]'"),('remote_hashes.txt','sha256sum '+' '.join(base+p for p in paths))]:
    r=subprocess.run(['ssh','pronghorn',cmd],stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=True)
    (I/name).write_bytes(r.stdout)
(O/'input_manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('collected',len(paths),'files')
