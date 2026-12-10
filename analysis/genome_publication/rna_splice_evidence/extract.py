"""Stream target records and hashes from existing remote SJ/log files. No remote writes."""
from pathlib import Path
import subprocess,json,inspect
from splice import parse_sj
O=Path(__file__).resolve().parent

def main():
 inventory=json.loads((O/'inventory.json').read_text())
 targets=json.loads((O/'targets.json').read_text())
 code='import os,json,hashlib,datetime\n'+inspect.getsource(parse_sj)+'\n'
 code+='files='+repr(inventory['files'])+'\ntargets=set(tuple(x[:3]) for x in '+repr(targets)+')\n'
 code+=r'''
result=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=[],records=[],log_lines=[])
for entry in files:
 r=dict(entry);p=r['path']
 if r['status']!='available':result['files'].append(r);continue
 before=os.stat(p)
 if before.st_size!=r['size'] or before.st_mtime_ns!=r['mtime_ns']:raise ValueError('Changed since inventory: '+p)
 h=hashlib.sha256();n=0;matched=0;seen=set();seqids=set()
 with open(p,'rb') as f:
  for raw in f:
   h.update(raw);n+=1
   line=raw.decode('utf8').rstrip('\r\n')
   if r['kind']=='SJ.out.tab':
    sj=parse_sj(line);key=sj[:4];seqids.add(sj[0])
    if key in seen:raise ValueError('Duplicate SJ coordinate/strand: '+p)
    seen.add(key)
    if sj[:3] in targets:
     result['records'].append(dict(sample=r['sample'],sj=sj));matched+=1
   elif r['kind']=='Log.final.out' or any(x in line for x in ['version','Version','outSJfilter','alignSJ','sjdb','genomeDir','outFilterType','outSAMstrandField','outFileNamePrefix','ALL DONE','Started job','STAR --']):
    result['log_lines'].append(dict(sample=r['sample'],kind=r['kind'],line_number=n,text=line))
 after=os.stat(p)
 if (before.st_size,before.st_mtime_ns)!=(after.st_size,after.st_mtime_ns):raise ValueError('Changed during read: '+p)
 r.update(sha256=h.hexdigest(),lines=n,matched_records=matched,seqids=sorted(seqids))
 result['files'].append(r)
print(json.dumps(result,separators=(',',':')))
'''
 r=subprocess.run(['ssh','-o','BatchMode=yes','pronghorn','/data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python -'],input=code,text=True,capture_output=True)
 (O/'extraction.stderr.txt').write_text(r.stderr);r.check_returncode()
 data=json.loads(r.stdout)
 (O/'remote_manifest.json').write_text(json.dumps(dict(utc=data['utc'],files=data['files']),indent=2)+'\n')
 (O/'log_evidence.json').write_text(json.dumps(data['log_lines'],indent=2)+'\n')
 (O/'target_records.json').write_text(json.dumps(data['records'],separators=(',',':'))+'\n')
 print('matched records',len(data['records']),'SJ rows inspected',sum(x['lines'] for x in data['files'] if x['kind']=='SJ.out.tab'))

if __name__=='__main__':main()
