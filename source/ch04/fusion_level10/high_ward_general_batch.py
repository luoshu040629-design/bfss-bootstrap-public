"""Produce Stage-A Gram Ward rows on disjoint representation-pair shards.

Each reduced action is shared by all row pairs needing it. The sharding
keeps a color/spin pair on one node so its action maps need not be rebuilt
on another node. Missing couplings are deferred explicitly, never zeroed.
No global coefficient minor is a dependency.
"""
import gc,hashlib,json,multiprocessing,os,sys,time,traceback
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));START=time.monotonic();ENGINE=None;PRIOR=None;ALLOW_COMPONENT=False


def read(p):return json.loads(p.read_text())
def save(p,d):
 t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def shard_tasks(plan,count,capacities=None,stage='A-existing-Gram'):
 from high_ward_multiplier_plan import spin_dimension
 groups=defaultdict(list)
 for stage_record in plan['Stages']:
  if stage_record['Stage']!=stage:continue
  for c in stage_record['Channels']:
   key=tuple(c['LeftColor']),tuple(c['LeftSpin']),tuple(c['RightSpin'])
   task=dict(c,SourceGrade=stage_record['Grade'],Tag=hashlib.sha256((c['LeftSector']+c['RightSector']).encode()).hexdigest()[:20])
   groups[key].append(task)
 capacities=capacities or [1]*count;assert len(capacities)==count and all(x>0 for x in capacities)
 buckets=[[] for _ in range(count)];costs=[0]*count
 weighted=[]
 for key,items in groups.items():
  cost=sum(c['SourceRows'] for c in items)*(spin_dimension(key[1])+spin_dimension(key[2]))
  weighted.append((cost,key,items))
 for cost,key,items in sorted(weighted,reverse=True):
  bucket=min(range(count),key=lambda i:(Fraction(costs[i],capacities[i]),i));buckets[bucket].extend(items);costs[bucket]+=cost
 assert sum(map(len,buckets))==sum(len(v) for v in groups.values())
 return buckets,costs


def initialize():
 global ENGINE
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 ENGINE=GramTransport(kernel,W,CoefficientOracle(kernel,W),cache_directory=S/'action-cache')


def produce(task):
 tag=task['Tag'];out=S/'pairs'/tag;out.mkdir(parents=True,exist_ok=True)
 def progress(stage,**data):save(out/'progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**data))
 ENGINE.progress=progress
 try:
  left=ENGINE.by_id[task['LeftSector']];right=ENGINE.by_id[task['RightSector']]
  if PRIOR is not None:
   path=PRIOR/'pairs'/tag/'raw-real-ward-rows.json'
   if path.exists():
    raw=read(path);assert raw['Passed']
    if 'Task' in raw:
     assert all(raw['Task'][key]==task[key] for key in ['LeftSector','RightSector','SourceGrade'])
    result=dict(Passed=True,Tag=tag,ReusedCompletedPair=True,RealRows=len(raw['Rows']),
     ExternalRawRows=str(path),ExternalRawRowsSHA256=hashlib.sha256(path.read_bytes()).hexdigest())
    save(out/'result.json',result);return result
  spec='spin',tuple(right['Spin']),(0,0,0,1),tuple(left['Spin'])
  vertex=ENGINE.vertices.get(spec)
  use_component=vertex is None or vertex not in ENGINE.available_vertices
  if use_component and PRIOR is None and not ALLOW_COMPONENT:
   result=dict(Passed=False,DeferredMissingCoupling=True,Spec=spec,Task=task)
   save(out/'deferred.json',result);return result
  # Previously accepted scalar pairs need no repeated symbolic expansion.
  if left['Color']==[0,0] and left['Spin']==[0,0,0,0] and right['Spin']==[0,0,0,1]:
   label='-'.join(map(str,left['Grade']))+'__'+'-'.join(map(str,right['Grade']))
   root=H/'scalar-gram-batch-v1-complete';path=root/label/'raw-real-ward-rows.json'
   if label=='4-0-0__3-0-1':path=H/'gram-reuse-pilot-v3-complete/raw-real-ward-rows.json'
   if path.exists():
    raw=read(path);assert raw['Passed'];save(out/'raw-real-ward-rows.json',raw)
    result=dict(Passed=True,Tag=tag,ReusedCompletedPair=True,RealRows=len(raw['Rows']))
    save(out/'result.json',result);return result
  progress('cached-reduced-actions',LeftSector=left['ID'],RightSector=right['ID'])
  maps=ENGINE.component_action_maps(left,right) if use_component else ENGINE.action_maps(left,right,workers=1)
  rows,proof=ENGINE.raw_rows(left,right,maps);real=ENGINE.real_rows(rows)
  save(out/'raw-real-ward-rows.json',dict(Passed=True,Rows=real,Task=task,
   AllActionPolynomialCoefficientsReplayed=maps['AllActionPolynomialCoefficientsReplayed'],
   ExactActionIdentityCertified=True,ProjectionMode=maps['ProjectionMode'],NoNewHighestWeightSpaceBuilt=True,
   SourceSectorComplete=False,**proof))
  result=dict(Passed=True,Tag=tag,RealRows=len(real),NoGlobalCoefficientMinorBuilt=True)
  save(out/'result.json',result);return result
 except Exception:
  result=dict(Passed=False,Tag=tag,Error=traceback.format_exc(),Task=task)
  save(out/'error.json',result);return result
 finally:
  # Keep the small exact action matrices; large component polynomials can
  # be regenerated from frozen rows without retaining every past sector.
  ENGINE.sym.polys.clear();gc.collect()


def main():
 global PRIOR,ALLOW_COMPONENT
 cfg=read(HERE/'general-task.json');plan=read(H/'incremental-reuse-plan-v1.json')
 if cfg.get('LowerContactAudit'):
  from high_ward_lower_contact_plan import build
  assert read(H/'general-component-gate-v1-complete/result.json')['Passed']
  plan=build(read(R/'projection-manifest.json'),plan);ALLOW_COMPONENT=True
  save(S/'lower-contact-source-plan.json',plan)
 if cfg.get('ReusePrior'):
  PRIOR=H/(cfg['ReusePrior']+'-complete')
  assert read(PRIOR/'result.json')['Passed']
  component_gate=read(H/'general-component-gate-v1-complete/result.json')
  assert component_gate['Passed'] and component_gate['AllCoordinatesMatchedExactly']
 assert plan['StandaloneHProduction']=='disabled-derived'
 paused=read(H/'legacy-preparation-paused-v1.json');assert paused['Passed'] and paused['CoordinatorStopped']
 for label in ['general-gram-spin-v3','general-gram-color-v3']:
  gate=read(H/(label+'-complete/result.json'));assert gate['Passed'] and gate['ScalarReferencePassed']
 buckets,costs=shard_tasks(plan,cfg['Shards'],cfg.get('Capacities'));tasks=buckets[cfg['Index']]
 expected=sum(len(s['Channels']) for s in plan['Stages'] if s['Stage']=='A-existing-Gram')
 if not cfg.get('LowerContactAudit'):assert expected==891
 assert sum(map(len,buckets))==expected
 save(S/'work-plan.json',dict(Passed=True,Shard=cfg,Tasks=tasks,AllStageAChannels=expected,EstimatedCosts=costs,LowerContactAudit=bool(cfg.get('LowerContactAudit'))))
 available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8,max(0,(available-16)//16));assert workers>=1
 completed=[];deferred=[];failed=[]
 initialize()
 from high_ward_general_gram_trial import scalar_reference
 scalar_reference(ENGINE)
 with multiprocessing.get_context('fork').Pool(workers,maxtasksperchild=12) as pool:
  for result in pool.imap_unordered(produce,tasks,chunksize=1):
   if result.get('Passed'):completed.append(result)
   elif result.get('DeferredMissingCoupling'):deferred.append(result)
   else:failed.append(result)
   save(S/'progress.json',dict(Stage='general-cached-row-Gram-transport',Shard=cfg['Index'],
    Completed=len(completed),Deferred=len(deferred),Failed=len(failed),Total=len(tasks),Workers=workers,
    Seconds=time.monotonic()-START))
 save(S/'result.json',dict(Passed=not failed,Shard=cfg['Index'],Total=len(tasks),Completed=completed,
  Deferred=deferred,Failures=failed,AllAvailableChannelsProduced=not failed,
  ReusedChannels=sum(r.get('ReusedCompletedPair',False) for r in completed),
  ShardSourceCoverageComplete=not failed and not deferred,NoGlobalCoefficientMinorBuilt=True,
  FullHighWardExtensionComplete=False,PhysicalDomainCertifiedUnconditionally=False,
  JointFiniteChartEliminationPending=True,NewSDPStarted=False,Seconds=time.monotonic()-START))
 if failed:raise RuntimeError('One or more exact action/projection checks failed; all diagnostics are archived')


if __name__=='__main__':main()
