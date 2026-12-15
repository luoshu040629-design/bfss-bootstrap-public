"""Generate missing source couplings on /tmp; relay all exact artifacts."""
import base64, concurrent.futures, hashlib, io, json, os, shutil, socket, subprocess, tempfile, time, zipfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
def emit(**d):print(json.dumps(d,separators=(',',':')),flush=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def run_batch(stage,index,tasks):
 cfg=stage/('batch-%02d.json'%index)
 cfg.write_text(json.dumps(dict(Stage=str(stage),DataRoot=os.environ['WARD_DATA_ROOT'],Tasks=tasks)))
 env=dict(os.environ);env.update(WARD_VERTEX_BATCH=str(cfg),SLURM_JOB_ID=os.environ['SLURM_JOB_ID']+'-v'+str(index))
 command=['bash','-lc','module load soft/mathematica/config && exec math -script "$WARD_VERTEX_PROGRAM"']
 env['WARD_VERTEX_PROGRAM']=str(HERE/'high_ward_vertices.wls')
 with (stage/('batch-%02d.stdout'%index)).open('wb') as out,(stage/('batch-%02d.stderr'%index)).open('wb') as err:
  p=subprocess.run(command,stdout=out,stderr=err,env=env)
 return index,p.returncode
def main():
 assert shutil.disk_usage(tempfile.gettempdir()).free>=8*1024**3
 stage=Path(os.environ['WARD_OUTPUT_ROOT']) if os.environ.get('WARD_OUTPUT_ROOT') else Path(tempfile.mkdtemp(prefix='su3-high-Ward-vertices-'))
 if os.environ.get('WARD_OUTPUT_ROOT'):
  assert stage.is_absolute() and stage.parent.name=='SU3-high-ward-continuation-20261209' and stage.resolve()==stage
 stage.mkdir(parents=True,exist_ok=True)
 for name in ('vertices','receipts','workers'):(stage/name).mkdir(exist_ok=True)
 R=Path(os.environ['WARD_DATA_ROOT']);common=R/'common-v2.wl'
 assert sha(common)==json.loads((HERE/'vertex-tasks.json').read_text())['CommonSHA256']
 # common-v2.wl locates GroupMath in the original project and all writes in
 # the explicitly overridden stage; it is copied beside this batch program.
 plan=json.loads((HERE/'vertex-tasks.json').read_text());all_tasks=plan['Tasks']
 cached=plan.get('ExistingArtifactDir')
 if cached:
  cached=Path(cached)
  assert cached.is_absolute() and cached.name.endswith('-complete')
  for task in all_tasks:
   rp=cached/'receipts'/(task['Key']+'.json')
   if not rp.is_file():continue
   rec=json.loads(rp.read_text());assert rec['Passed'] and rec['Exact'] and rec['Vertex']==task['Vertex']
   vp=cached/'vertices'/(rec['ID']+'.wxf');assert sha(vp)==rec['WXFSHA256']
   dest=stage/'vertices'/vp.name
   if dest.exists():assert sha(dest)==rec['WXFSHA256']
   else:shutil.copyfile(vp,dest)
   rec['Path']=str(dest);target=stage/'receipts'/rp.name
   if target.exists():assert json.loads(target.read_text())['WXFSHA256']==rec['WXFSHA256']
   else:target.write_text(json.dumps(rec,indent=2))
 tasks=[t for t in all_tasks if not (stage/'receipts'/(t['Key']+'.json')).is_file()]
 mem=dict(line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines())
 available=int(mem['MemAvailable'].split()[0])*1024
 workers=min(32,int(os.environ.get('SLURM_CPUS_PER_TASK','1')),max(0,(available-16*1024**3)//(8*1024**3)))
 assert workers>=1,'Need at least 32 GiB actual available RAM'
 groups=[[] for _ in range(workers)]
 for task in sorted(tasks,key=lambda t:t['Cost'],reverse=True):
  min(groups,key=lambda g:sum(t['Cost'] for t in g)).append(task)
 emit(Type='progress',Stage='vertex-batches-starting',Directory=str(stage),Workers=workers,
      Tasks=len(tasks),Host=socket.gethostname(),JobID=os.environ['SLURM_JOB_ID'])
 failures=[]
 with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
  fs=[pool.submit(run_batch,stage,i,g) for i,g in enumerate(groups) if g]
  for f in concurrent.futures.as_completed(fs):
   index,code=f.result();emit(Type='batch',Batch=index,ReturnCode=code)
   if code:failures.append(dict(Batch=index,ReturnCode=code))
 receipts=[]
 for task in all_tasks:
  p=stage/'receipts'/(task['Key']+'.json')
  if p.exists():receipts.append(json.loads(p.read_text()))
 result=dict(Passed=not failures and len(receipts)==len(all_tasks) and all(r.get('Passed') for r in receipts),
             Tasks=len(all_tasks),Receipts=receipts,Failures=failures,NodeLocalDirectory=str(stage))
 (stage/'vertex-stage-result.json').write_text(json.dumps(result,indent=2))
 # Preserve completed artifacts and failure diagnostics even for partial runs.
 buf=io.BytesIO();files=[]
 with zipfile.ZipFile(buf,'w',zipfile.ZIP_DEFLATED) as z:
  for p in sorted(stage.rglob('*')):
   if p.is_file():
    raw=p.read_bytes();name=str(p.relative_to(stage));z.writestr(name,raw)
    files.append(dict(Path=name,Bytes=len(raw),SHA256=hashlib.sha256(raw).hexdigest()))
 raw=buf.getvalue()
 for off in range(0,len(raw),24576):
  part=raw[off:off+24576];emit(Type='archive-chunk',Offset=off,Data=base64.b64encode(part).decode(),SHA256=hashlib.sha256(part).hexdigest())
 emit(Type='complete',Passed=result['Passed'],ArchiveBytes=len(raw),ArchiveSHA256=hashlib.sha256(raw).hexdigest(),Files=files,
      Result=dict(Tasks=len(all_tasks),Completed=len(receipts),Failures=failures,Directory=str(stage)))
 if not result['Passed']:raise RuntimeError('One or more exact vertex batches failed; diagnostics preserved')
if __name__=='__main__':main()
