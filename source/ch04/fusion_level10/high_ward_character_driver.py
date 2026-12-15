"""Resume an isolated character stage on its allocated compute node."""
import concurrent.futures, hashlib, json, os, subprocess, sys, time, traceback
from pathlib import Path
R=Path(__file__).resolve().parent

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def save(name,data):
 p=R/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(data,indent=2));t.replace(p)

def execute(script,*args):
 name='-'.join([script.removesuffix('.py'),*map(str,args)])
 with (R/(name+'.stdout')).open('wb') as out,(R/(name+'.stderr')).open('wb') as err:
  subprocess.run([sys.executable,str(R/script),*map(str,args)],stdout=out,stderr=err,check=True)

def group_run(group,cfg):
 p,f=group['P'],group['F'];path=R/('full-moment-ward-character-results/P%d-F%d.json'%(p,f))
 if path.exists():
  old=read(path)
  if old.get('Passed') and old.get('SourceHashes')==cfg['Sources']:return
 execute('full-moment-ward-character-worker.py',p,f)

def main():
 started=time.monotonic()
 try:
  cfg=read(R/'full-moment-ward-character-production-config.json')
  for name,h in cfg['Sources'].items():assert sha(R/name)==h
  seed=R/'full-moment-ward-seeds-result.json'
  if not seed.exists() or not read(seed).get('Passed'):
   execute('full-moment-ward-seeds.py')
  else:
   for rec in read(seed)['Seeds']:assert sha(R/rec['Path'])==rec['SHA256']
  workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
  save('character-driver-progress.json',dict(Stage='characters',Workers=workers,Groups=len(cfg['Groups'])))
  with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
   fs=[pool.submit(group_run,g,cfg) for g in cfg['Groups']]
   for i,future in enumerate(concurrent.futures.as_completed(fs),1):
    future.result();save('character-driver-progress.json',dict(Stage='characters',Workers=workers,Completed=i,Groups=len(fs),Seconds=time.monotonic()-started))
  execute('full-moment-ward-character-finalize.py')
  result=read(R/'full-moment-ward-character-result.json');assert result['Passed']
  save('character-driver-result.json',dict(Passed=True,JobID=os.environ.get('SLURM_JOB_ID'),
       SourceHashes=cfg['Sources'],Counts=result['MultiplierMultiplicitiesByFamily'],
       InventorySHA256=sha(R/'full-moment-ward-character-inventory.json'),
       Seconds=time.monotonic()-started,WardEquationsGenerated=False))
 except Exception:
  save('character-driver-result.json',dict(Passed=False,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise

if __name__=='__main__':main()
