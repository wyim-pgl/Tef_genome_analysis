"""Read-only remote stat inventory; no remote files are written."""
from pathlib import Path
import subprocess, json
O = Path(__file__).resolve().parent
CODE = r'''
import os,json,datetime
base=os.path.expanduser('~/scratch/data/Teff/hap1_quant/qc')
rows=[]
for g in ['P37','D','P55']:
 for t in range(4):
  for c in ['', 'C']:
   for rep in range(1,4):
    sample='%s%s_%d_Rep%d'%(g,c,t,rep)
    for suffix in ['SJ.out.tab','Log.out','Log.final.out']:
     p=os.path.join(base,sample+'.'+suffix)
     r=dict(sample=sample,genotype=g,time='T'+str(t),condition='well-watered' if c else 'drought',rep=rep,kind=suffix,path=p)
     try:
      st=os.stat(p);r.update(status='available',size=st.st_size,mtime_ns=st.st_mtime_ns)
     except FileNotFoundError:r.update(status='missing')
     rows.append(r)
print(json.dumps(dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),base=base,base_is_dir=os.path.isdir(base),files=rows),indent=2))
'''
if __name__ == '__main__':
 r=subprocess.run(['ssh','-o','BatchMode=yes','pronghorn','/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python -'],input=CODE,text=True,capture_output=True)
 (O/'inventory.stderr.txt').write_text(r.stderr)
 r.check_returncode()
 data=json.loads(r.stdout)
 (O/'inventory.json').write_text(json.dumps(data,indent=2)+'\n')
 print({k:sum(x['kind']==k and x['status']=='available' for x in data['files']) for k in ['SJ.out.tab','Log.out','Log.final.out']})
