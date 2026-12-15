"""One exact connected component, reusing the completed raw cache and pivots."""
import gzip,hashlib,json,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);START=time.monotonic()
def read(p):return json.loads(Path(p).read_text())
def sha(p):
 h=hashlib.sha256()
 with Path(p).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def main():
 sys.setrecursionlimit(50000)
 if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 import high_ward_sparse_joint as J
 cfg=read(os.environ['WARD_JOINT_COMPONENT_CONFIG']);cache=Path(cfg['CacheRoot']);manifest=read(cache/'cache-manifest.json')
 assert manifest['Passed'] and manifest['AllOriginalRowsAccountedIncludingExactZeroRows']
 assert sha(cache/'raw-joint-modular-plan.json')==manifest['PlanSHA256']
 assert sha(cache/'raw-joint-profile.json')==manifest['ProfileSHA256']
 assert sha(cache/'raw-joint-original-rows.jsonl.gz')==manifest['RawSHA256']
 rec=next(r for r in read(cache/'raw-joint-modular-plan.json')['Plans'] if r['Component']==cfg['Component'])
 indices=rec['InputIndices'];positions={j:i for i,j in enumerate(indices)};rows=[None]*len(indices);done=0
 progress('loading-cached-original-component-rows',Component=rec['Component'],Rows=len(indices))
 with gzip.open(cache/'raw-joint-original-rows.jsonl.gz','rt') as f:
  for i,line in enumerate(f):
   if i not in positions:continue
   rows[positions[i]]=J.parse(json.loads(line));done+=1
   if done%256==0:progress('loading-cached-original-component-rows',Component=rec['Component'],Completed=done,Rows=len(indices))
 assert done==len(indices) and all(row is not None for row in rows)
 workers=max(1,int(os.environ.get('SLURM_CPUS_PER_TASK','1')))
 def status(stage,**d):progress(stage,Component=rec['Component'],**d)
 try:basis,proof=J.exact_component(rows,rec['Columns'],rec['Plan'],workers,status)
 except ArithmeticError:
  from high_ward_q2_rref import exact_rref
  status('exact-fallback-with-all-original-component-rows');basis,proof=exact_rref(rows,threads=workers)
 assert proof['Passed'] and proof['AllInputRowsReplayed']
 target=S/('raw-joint-component-%03d.json.gz'%rec['Component'])
 with gzip.open(target,'wt',compresslevel=1) as f:json.dump(dict(Passed=True,Rows=[J.serial(row) for row in basis],Proof=proof),f,separators=(',',':'))
 save('result.json',dict(Passed=True,Component=rec['Component'],Rank=len(basis),AllInputRowsReplayed=True,InputRows=len(rows),
  CacheManifestSHA256=sha(cache/'cache-manifest.json'),BasisPath=target.name,BasisSHA256=sha(target),
  OriginalInputIndices=indices,OriginalColumns=rec['Columns'],NativeExactSourceSHA256=sha(HERE/'high_ward_sparse_joint.py'),
  ExistingMainWorkerNotChanged=True,NoScientificModelChanged=True,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
