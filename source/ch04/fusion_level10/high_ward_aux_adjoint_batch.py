"""Evaluate physical adjoints of the complete auxiliary basis on fixed probes."""
import hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();ORACLE=None;OPS=None;Q=None
def read(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,d):
 t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)

def evaluate(task):
 index,mon,extra=task
 adjoint=[ORACLE.leading_entry(block,right,left,mon) for block,left,right in OPS]
 original=[ORACLE.leading_entry(*op,mon) for op in OPS] if extra else None
 # Reversing the trace product must match the independent physical adjoint
 # on coefficient monomials, including the Grassmann reversal sign.
 before,phase=ORACLE.dagger_preimage(mon)
 for j in range(min(4,len(OPS))):
  expected=Q.mul(phase,Q.conj(ORACLE.leading_entry(*OPS[j],before)))
  assert expected==adjoint[j],'Physical auxiliary adjoint differs from swapped trace'
 result=dict(Passed=True,Index=index,Monomial=list(map(list,mon)),Extra=extra,
      Adjoint=[Q.serial(q) for q in adjoint],Original=[Q.serial(q) for q in original] if extra else None,
      IndependentAdjointChecks=min(4,len(OPS)))
 save(S/('probe-'+str(index).zfill(3)+'.json'),result);return dict(Index=index,Extra=extra,Passed=True)

def main():
 global ORACLE,OPS,Q
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_virtual_overlay import install
 root=H/'auxiliary-minor-v2-complete';receipt=read(root/'result.json');path=root/'auxiliary-minor.json'
 assert receipt['Passed'] and sha(path)==receipt['MinorSHA256']
 basis=read(path);assert basis['CompleteComplexAuxiliarySpace'] and basis['Dimension']==131
 kernel=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True));Q=kernel.legacy.S.Q
 overlay=install(kernel.symbols)
 from source.ch04.full_color_rotation import ward as W
 ORACLE=CoefficientOracle(kernel,W)
 OPS=[(r['Block'],r['Left'],r['Right']) for r in basis['Operators']]
 primary=[tuple(tuple(s) for s in r['Monomial']) for r in basis['CoefficientRows']]
 seen=set(primary);extra=[]
 for mon in primary:
  before,phase=ORACLE.dagger_preimage(mon)
  if before not in seen:seen.add(before);extra.append(before)
  if len(extra)==8:break
 assert len(extra)>=4,'Independent adjoint holdouts are required'
 probes=primary+extra;cfg=read(HERE/'general-task.json')
 tasks=[(i,m,i>=131) for i,m in enumerate(probes) if i%cfg['Shards']==cfg['Index']]
 fingerprint=hashlib.sha256(json.dumps(dict(Basis=sha(path),Probes=[list(map(list,m)) for m in probes],Overlay=overlay),sort_keys=True).encode()).hexdigest()
 save(S/'work-plan.json',dict(Passed=True,Shard=cfg,TotalProbes=len(probes),PrimaryProbes=131,
     ExtraProbes=len(extra),AssignedProbeIndices=[t[0] for t in tasks],InputFingerprint=fingerprint,
     BasisSHA256=sha(path),CodeSHA256=sha(Path(__file__))))
 available=int(next(s.split()[1] for s in Path('/proc/meminfo').read_text().splitlines() if s.startswith('MemAvailable:')))//1024**2
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8,max(0,(available-16)//12));assert workers>=1
 completed=[]
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for result in pool.imap_unordered(evaluate,tasks,chunksize=1):
   completed.append(result)
   save(S/'progress.json',dict(Stage='complete-auxiliary-physical-adjoint-probes',Completed=len(completed),
       Total=len(tasks),Workers=workers,Seconds=time.monotonic()-START))
 save(S/'result.json',dict(Passed=True,Completed=completed,Total=len(tasks),TotalProbes=len(probes),
     InputFingerprint=fingerprint,BasisSHA256=sha(path),ExtraProbes=len(extra),
     PhysicalAdjointAndCoefficientConjugationCompared=True,ComplexAuxiliaryDimension=131,
     AuxiliaryMomentsNeverSetToZero=True,RealificationAndJointEliminationPending=True,
     NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
