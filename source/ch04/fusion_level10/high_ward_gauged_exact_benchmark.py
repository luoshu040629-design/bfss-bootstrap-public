"""Read an existing exact RHS cache; do not generate or promote equations."""
import hashlib,json,os,sqlite3,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic()
def read(path):return json.loads(Path(path).read_text())
def digest(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as stream:
  for data in iter(lambda:stream.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def save(name,data):
 path=S/name;temporary=path.with_name(path.name+'.tmp');temporary.write_text(json.dumps(data,separators=(',',':')));temporary.replace(path)
def progress(stage,**data):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**data))
def main():
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from flint import ctx
 from high_ward_native_q4 import NativeQ4
 from high_ward_crt_projection import MatrixPlan
 from high_ward_gauged_exact import solve,replay
 cfg=read(HERE/'general-task.json');label=cfg['ExactWorkerLabel'];assert label.startswith('general-priority-exact-313-')
 receipt=read(H/(label+'-submission.json'))
 if cfg.get('SharedCacheReceipt'):
  copy=read(H/cfg['SharedCacheReceipt']);assert copy['Passed'] and copy['SourceWorker']==label and copy['SourceCacheUnchanged']
  cache=Path(copy['CachePath']);assert H in cache.resolve().parents and digest(cache)==copy['SHA256']
 else:
  assert os.uname().nodename==receipt['Node']
  root=Path(receipt['OutputRoot']);assert root.parent==Path('/tmp') and root.name.startswith('su3-high-Ward-project-')
  cache=root/'exact-rhs-cache.sqlite3'
 assert cache.is_file()
 # The transferred closed cache has a verified checksum. Immutable mode
 # avoids SQLite trying to create WAL/SHM sidecars in compute-readonly HOME.
 uri='file:'+str(cache)+'?mode=ro'+('&immutable=1' if cfg.get('SharedCacheReceipt') else '')
 db=sqlite3.connect(uri,uri=True);metadata=json.loads(db.execute('SELECT identity FROM metadata WHERE id=1').fetchone()[0])
 assert metadata['Algorithm']=='native-Q4-all-original-RHS-v1' and metadata['Grade']==[3,1,3]
 count=len(metadata['Sources']);assert count==56
 ctx.threads=min(8,int(os.environ.get('SLURM_CPUS_PER_TASK','1')));Q=NativeQ4();results=[]
 proofs=metadata['TargetProofs'];selected=[]
 for proof in proofs:
  path=Path(proof['MinorPath']);assert H in path.resolve().parents and digest(path)==proof['MinorSHA256']
  minor=read(path);assert minor['Passed'] and minor['NonzeroMinorProvesExactIndependence']
  selected.append((minor['Dimension'],minor,proof))
 selected.sort(key=lambda t:t[0]);cases=[(item,count) for item in selected]
 for (order,minor,proof),columns in cases:
  progress('loading-exact-native-minor-and-cached-RHS',Order=order,ComplexColumns=columns)
  began=time.monotonic();matrix=[[Q.parse(q) for q in row['Coefficients']] for row in minor['CoefficientRows']]
  assert len(matrix)==order;rhs=[[] for _ in range(columns)]
  for row in minor['CoefficientRows']:
   key=json.dumps(tuple(tuple(p) for p in row['Monomial']),separators=(',',':'))
   record=db.execute('SELECT coefficients,sha256 FROM probes WHERE monomial=?',(key,)).fetchone();assert record is not None
   text,checksum=record;assert hashlib.sha256(text.encode()).hexdigest()==checksum
   values=json.loads(text);assert len(values)==count
   for i in range(columns):rhs[i].append(Q.parse(values[i]))
  plan=MatrixPlan(matrix,Q);assert plan.gauges is not None,'This bounded trial requires proved rational gauges'
  load_seconds=time.monotonic()-began
  progress('native-gauged-batched-Dixon-solve',Order=order,ComplexColumns=columns,CacheLoadAndPlanSeconds=load_seconds)
  solution,certificate=solve(plan,rhs,algorithm='dixon')
  progress('independent-complete-gauged-replay',Order=order,ComplexColumns=columns,SolveSeconds=certificate['SolveSeconds'])
  replay_started=time.monotonic();assert replay(plan,rhs,solution)
  results.append(dict(Order=order,ComplexSources=columns,Certificate=certificate,CacheLoadAndPlanSeconds=load_seconds,
   SecondFullReplaySeconds=time.monotonic()-replay_started,MinorSHA256=proof['MinorSHA256']))
  save('completed-native-solve-cases.json',dict(Passed=True,Cases=results))
 db.close()
 save('result.json',dict(Passed=True,Cases=results,ExactRHSWorker=label,ExactRHSCacheReadOnly=True,
  NoProbeRecomputed=True,AllFourFieldPartsRetained=True,AllOriginalProjectionEquationsReplayed=True,
  ExtraHoldoutPolicyUnchanged=True,NoScientificWorkerRestarted=True,ProductionPromoted=False,
  NoRawWardEquationPublished=True,FullLevel19ClosureClaimed=False,Threads=ctx.threads,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
