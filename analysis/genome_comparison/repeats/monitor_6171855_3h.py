#!/usr/bin/env python3
"""One read-only, bounded watch of existing RepeatMasker tasks; no job mutation."""
import datetime as dt
import json
from pathlib import Path
import shlex
import subprocess
import time

HERE = Path(__file__).resolve().parent
ROOT = '/data/gpfs/home/wyim/scratch/data/Teff/genome_comparison_remaining_20260924'
PY = '/data/gpfs/assoc/pgl/bin/conda/conda_envs/busco5/bin/python'
NAMES = ['Dabbi.chr.fa', 'PI494237_hap1.chr.fa']
LOG = HERE / 'monitor_6171855_3h.log'
STATUS = HERE / 'monitor_6171855_3h_status.json'

def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def command(args, timeout=180):
    result = subprocess.run(args, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=timeout)
    with LOG.open('a') as h:
        h.write(now() + ' ' + shlex.join(args) + '\n' + result.stdout + '\n')
    if result.returncode:
        raise RuntimeError('command exit ' + str(result.returncode))
    return result.stdout

def ssh(code):
    return command(['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=20', 'pronghorn', code])

probe = '''from pathlib import Path
import json
r=Path(%r)
x={}
for n in %r:
 p=r/'repeats'/('full_'+n)
 f=p/'RepeatMasker.log'
 with f.open('rb') as h:
  h.seek(max(0,f.stat().st_size-1800)); tail=h.read().decode(errors='replace')
 x[n]={'log_bytes':f.stat().st_size,'tail':tail,'validated_nonempty':(p/'validated.json').is_file() and (p/'validated.json').stat().st_size>0}
print(json.dumps(x))
''' % (ROOT, NAMES)

collect_probe = '''from pathlib import Path
import hashlib,json
r=Path(%r)
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''): h.update(b)
 return h.hexdigest()
m=json.loads((r/'repeats/frozen_manifest.json').read_text())
x={'inputs':{n:sha(r/'inputs'/n) for n in m['inputs']},'manifest':m,'scripts':{},'scheduler_logs':{}}
for p in (r/'repeats/scripts').glob('*'):
 if p.is_file(): x['scripts'][p.name]={'sha256':sha(p),'text':p.read_text()}
for p in r.glob('logs/*6171855*'):
 if p.is_file(): x['scheduler_logs'][p.name]=p.read_text(errors='replace')
print(json.dumps(x))
''' % ROOT

start = time.monotonic()
state = {'started_utc':now(), 'maximum_seconds':10800, 'interval_seconds':120, 'active':True, 'collected':{}, 'blocked':{}}
try:
    while True:
        try:
            accounting = ssh('sacct -j 6171855 --format=JobID,State,ExitCode,Elapsed,MaxRSS --parsable2')
            stamp = now()
            (HERE/'full_accounting_3h_latest.tsv').write_text(accounting)
            state.update(checked_utc=stamp, accounting=accounting)
            progress = ssh(PY + ' -c ' + shlex.quote(probe))
            state['progress_raw'] = progress
            for i,name in enumerate(NAMES):
                task = '6171855_' + str(i)
                rows = [line.split('|') for line in accounting.splitlines() if line.startswith(task+'.batch|')]
                if not rows or task in state['collected'] or task in state['blocked']:
                    continue
                row = rows[0]
                if row[1] == 'COMPLETED' and row[2] == '0:0':
                    dest = HERE/('full_'+name)
                    dest.mkdir(exist_ok=True)
                    command(['rsync','-rv','--inplace','--no-perms','--no-times','--include=*.out','--include=*.tbl','--include=validated.json','--include=RepeatMasker.log','--exclude=*','pronghorn:'+ROOT+'/repeats/full_'+name+'/',str(dest)+'/'])
                    evidence = ssh(PY+' -c '+shlex.quote(collect_probe))
                    (dest/'remote_evidence.json').write_text(evidence)
                    (dest/'scheduler_at_collection.tsv').write_text(accounting)
                    state['collected'][task] = now()
                elif row[1] not in ['RUNNING','PENDING','COMPLETING']:
                    state['blocked'][task] = row
            STATUS.write_text(json.dumps(state,indent=2)+'\n')
            print(stamp, 'collected', state['collected'], 'blocked',state['blocked'],flush=True)
            if len(state['collected']) + len(state['blocked']) == 2:
                state['stop_reason'] = 'Both tasks terminal and collected or blocked'
                break
        except Exception as exc:
            state['last_error'] = now()+' '+repr(exc)
            with LOG.open('a') as h: h.write(state['last_error']+'\n')
            STATUS.write_text(json.dumps(state,indent=2)+'\n')
        remaining = 10800 - (time.monotonic()-start)
        if remaining <= 0:
            state['stop_reason']='Three-hour bound reached'
            break
        time.sleep(min(120,remaining))
finally:
    state.update(active=False, ended_utc=now())
    STATUS.write_text(json.dumps(state,indent=2)+'\n')
print(json.dumps(state,indent=2),flush=True)
