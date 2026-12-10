from pathlib import Path
import subprocess,json,hashlib,datetime
O=Path(__file__).resolve().parent
script=(O/'core.py').read_text()+'\nCONFIG='+repr(json.loads((O/'config.json').read_text()))+'\n'+(O/'remote.py').read_text()
cmd=['ssh','pronghorn','srun --account=cpu-s1-pgl-0 --partition=cpu-s1-pgl-0 --cpus-per-task=2 --mem=4G --time=00:30:00 --job-name=teff_fragment_pilot --export=ALL,PYTHONDONTWRITEBYTECODE=1 /data/gpfs/assoc/pgl/bin/conda/conda_envs/wasp/bin/python -']
(O/'launch_metadata.json').write_text(json.dumps(dict(command=cmd,script_sha256=hashlib.sha256(script.encode()).hexdigest(),started_utc=datetime.datetime.now(datetime.timezone.utc).isoformat()),indent=2)+'\n')
r=subprocess.run(cmd,input=script,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=2100)
(O/'remote_stderr.txt').write_text(r.stderr)
(O/'result.json').write_text(r.stdout)
print('ssh_exit',r.returncode)
v=json.loads(r.stdout);print(v['status'],v.get('error'),v['total_query_records'],v['elapsed_seconds']);print([(s['sample'],s['status'],s.get('novel_qnames'),s.get('missing_mapped_mate_qnames'),s.get('unmapped_mate_qnames')) for s in v['samples']])
