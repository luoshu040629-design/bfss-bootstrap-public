"""Generate every remaining boundary channel without global scalar minors."""
import gc,hashlib,json,multiprocessing,os,sys,time,traceback
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();ENGINE=None

def read(p):return json.loads(p.read_text())
def save(p,d):
 t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)

def initialize():
 global ENGINE
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_general_gram import GramTransport
 kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 ENGINE=GramTransport(kernel,W,CoefficientOracle(kernel,W),cache_directory=S/'action-cache')

def produce(task):
 from high_ward_boundary_kernel import generate
 tag=task['Tag'];out=S/'pairs'/tag;out.mkdir(parents=True,exist_ok=True)
 def progress(stage,**data):save(out/'progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**data))
 ENGINE.progress=progress
 try:
  left=ENGINE.by_id[task['LeftSector']];right=ENGINE.by_id[task['RightSector']]
  result=generate(ENGINE,left,right);result['Task']=task
  save(out/'factorized-ward-kernel.json',result)
  receipt=dict(Passed=True,Tag=tag,SourceRows=task['SourceRows'],Components=len(result['Components']),
      KernelSHA256=hashlib.sha256((out/'factorized-ward-kernel.json').read_bytes()).hexdigest(),
      FactorizedBoundaryChannelGenerated=True,RawMomentWardRowsProduced=False)
  save(out/'result.json',receipt);return receipt
 except Exception:
  result=dict(Passed=False,Tag=tag,Error=traceback.format_exc(),Task=task);save(out/'error.json',result);return result
 finally:ENGINE.sym.polys.clear();gc.collect()

def main():
 from high_ward_general_batch import shard_tasks
 cfg=read(HERE/'general-task.json');plan=read(H/'incremental-reuse-plan-v1.json')
 assert read(H/'legacy-preparation-paused-v1.json')['CoordinatorStopped']
 gate=read(H/'boundary-kernel-gate-v3-complete/result.json');assert gate['Passed'] and gate['FullCanonicalProductChecksPassed']
 buckets,costs=shard_tasks(plan,cfg['Shards'],cfg.get('Capacities'),stage='B-boundary-action')
 assert sum(map(len,buckets))==1270
 tasks=buckets[cfg['Index']]
 save(S/'work-plan.json',dict(Passed=True,Shard=cfg,Tasks=tasks,AllRemainingChannels=1270,EstimatedCosts=costs))
 available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8,max(0,(available-16)//16));assert workers>=1
 initialize();completed=[];failed=[]
 save(S/'input-manifest.json',dict(Passed=True,InputHashes=dict(
    FrozenSources=read(HERE/'frozen-source-hashes.json'),
    BoundaryKernel=hashlib.sha256((HERE/'high_ward_boundary_kernel.py').read_bytes()).hexdigest(),
    Producer=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
    GeneralGramTransportFingerprint=ENGINE.cache_fingerprint,
    IncrementalReusePlan=hashlib.sha256((H/'incremental-reuse-plan-v1.json').read_bytes()).hexdigest()),
    FrozenDataRoot=str(R),AllQuantumStarContactsRetained=True,
    InvariantExpectationProjectionRequired=True,NoAuxiliaryMomentSetToZero=True,
    LegacyProjectionAutomaticRestartAllowed=False,ProjectedMomentRowsStillPending=True))
 with multiprocessing.get_context('fork').Pool(workers,maxtasksperchild=8) as pool:
  for result in pool.imap_unordered(produce,tasks,chunksize=1):
   (completed if result['Passed'] else failed).append(result)
   save(S/'progress.json',dict(Stage='boundary-factorized-channel-and-right-Gram-half',Shard=cfg['Index'],
       Completed=len(completed),Failed=len(failed),Total=len(tasks),Workers=workers,Seconds=time.monotonic()-START))
 save(S/'result.json',dict(Passed=not failed,Shard=cfg['Index'],Total=len(tasks),Completed=completed,Failures=failed,
    AllFactorizedBoundaryChannelsGenerated=not failed,ProjectedBoundaryWardRowsProduced=False,
    LeftBoundaryInvariantCoordinateProjectionPending=True,FullHighWardExtensionComplete=False,
    NewSDPStarted=False,Seconds=time.monotonic()-START))
 if failed:raise RuntimeError('Boundary kernel generation failed; diagnostics preserved')

if __name__=='__main__':main()
