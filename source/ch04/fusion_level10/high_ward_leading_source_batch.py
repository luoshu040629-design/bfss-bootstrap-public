"""Screen leading spinor sources modulo a split prime, retaining conjugation."""
import hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();SOURCES=[];EXACT=[];FIELD=None;PLAN=None;POSITIONS={};CHECKED=False;REUSE={};NEW_CHANNELS=set()
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def evaluate(task):
 global CHECKED
 index,raw=task;mon=tuple(map(tuple,raw));row={};gate=None
 if index<PLAN.get('PriorProbeCount',0):
  path=H/(PLAN['PriorShardLabels'][index%len(PLAN['PriorShardLabels'])]+'-complete')/('probe-'+str(index).zfill(3)+'.json')
  assert sha(path)==REUSE[str(path)];old=read(path);assert old['Passed'] and old['Index']==index;row=dict(old['Rows'])
  channels=NEW_CHANNELS
 else:channels=range(len(SOURCES))
 for channel,source in enumerate(SOURCES):
  if channel not in channels:continue
  values=source.coefficients(PLAN['Alpha'],mon)
  if not CHECKED and any(any(q) for pair,q in values):
   reference=EXACT[channel].coefficients(PLAN['Alpha'],mon)
   assert dict(values)=={key:FIELD.parse(q) for key,q in reference if any(FIELD.parse(q))},'Modular physical-adjoint source coefficients differ from exact reference'
   CHECKED=True;gate=dict(Passed=True,Channel=channel,ExactNonzeroCoefficientPairs=len(values),BothConjugateEmbeddingsCompared=True)
  for key,q in values:
   column=POSITIONS.get((channel,)+key)
   if column is not None and q[0] and (index>=PLAN.get('PriorProbeCount',0) or column>=PLAN['PriorCandidateColumns']):row[column]=q[0]
 data=dict(Passed=True,Index=index,Rows=sorted(row.items()),ExactReferenceGate=gate)
 save('probe-'+str(index).zfill(3)+'.json',data)
 return dict(Index=index,Nonzeros=len(row),ExactReferenceGate=gate)
def main():
 global SOURCES,EXACT,FIELD,PLAN,POSITIONS,REUSE,NEW_CHANNELS
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 from high_ward_source_oracle import SourceOracle
 from high_ward_modular_left import FourSplitField,RecursiveModularOracle
 from finite_field import sqrt_mod
 cfg=read(HERE/'general-task.json');root=H/cfg.get('PlanRoot','general-leading-source-plan-v1-complete');receipt=read(root/'result.json');path=root/'leading-source-plan.json'
 assert receipt['Passed'] and sha(path)==receipt['PlanSHA256'];PLAN=read(path)
 p=PLAN['Prime'];FIELD=FourSplitField(p,sqrt_mod(2,p),sqrt_mod(-1,p))
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 E=GramTransport(k,W,CoefficientOracle(k,W),cache_directory=S/'action-cache');modular=RecursiveModularOracle(E.oracle,FIELD)
 for item in PLAN['Channels']:
  SOURCES.append(SourceOracle(modular,item['Channel'],E.vertices));EXACT.append(SourceOracle(E.oracle,item['Channel'],E.vertices))
 POSITIONS={(c['ChannelIndex'],c['LeftRow'],c['RightRow']):i for i,c in enumerate(PLAN['CandidateColumns'])}
 REUSE={r['Path']:r['SHA256'] for r in PLAN.get('ReuseProbeFiles',[])}
 NEW_CHANNELS={c['ChannelIndex'] for i,c in enumerate(PLAN['CandidateColumns']) if i>=PLAN.get('PriorCandidateColumns',0)}
 tasks=[(i,m) for i,m in enumerate(PLAN['Probes']) if i%cfg['Shards']==cfg['Index']]
 save('work-plan.json',dict(Passed=True,PlanSHA256=sha(path),Shard=cfg,TotalProbes=len(PLAN['Probes']),Assigned=[i for i,m in tasks],Prime=p))
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);done=[]
 with multiprocessing.get_context('fork').Pool(workers,maxtasksperchild=16) as pool:
  for result in pool.imap_unordered(evaluate,tasks,chunksize=1):
   done.append(result);save('progress.json',dict(Stage='modular-leading-source-screening',Completed=len(done),Total=len(tasks),Workers=workers,Seconds=time.monotonic()-START))
 assert any(d['ExactReferenceGate'] for d in done),'A nonzero model coefficient must be compared with the characteristic-zero backend'
 save('result.json',dict(Passed=True,Completed=done,Total=len(tasks),PlanSHA256=sha(path),Prime=p,Shards=cfg['Shards'],
   CandidateColumns=len(POSITIONS),ReusedCandidateColumns=PLAN.get('PriorCandidateColumns',0),SourcePruningCertified=False,NoWardProjectionPerformed=True,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
