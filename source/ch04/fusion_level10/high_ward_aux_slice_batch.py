"""Evaluate complete auxiliary coordinates on a shared legacy physical-X slice."""
import hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
START=time.monotonic();ORACLE=None;OPS=None;Q=None
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def evaluate(task):
 i,fs=task;mon=((62,),(),tuple(fs))
 assert not any(ORACLE.weight(mon))
 values=[Q.serial(ORACLE.leading_entry(*op,mon)) for op in OPS]
 save('probe-'+str(i).zfill(3)+'.json',dict(Passed=True,Index=i,Monomial=list(map(list,mon)),Coefficients=values))
 return i
def main():
 global ORACLE,OPS,Q
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_aux_slice_plan import plan
 core,metas,basis,info=plan(R,H)
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_virtual_overlay import install
 kernel=load_frozen_q_sources(str(R),json.dumps(json.loads((HERE/'frozen-source-hashes.json').read_text()),sort_keys=True))
 Q=kernel.legacy.S.Q;install(kernel.symbols)
 from source.ch04.full_color_rotation import ward as W
 # Coordinate identification with the legacy physical slice is explicit.
 for kind in ['x','f']:
  for name in ['wt','bar','conj']:assert core.action[kind][name]==W.B.action()[kind][name]
 assert core.action['x']['bar'][62]==62
 ORACLE=CoefficientOracle(kernel,W);OPS=[(r['Block'],r['Left'],r['Right']) for r in basis['Operators']]
 cfg=json.loads((HERE/'general-task.json').read_text());tasks=[(i,fs) for i,fs in enumerate(info['Probes']) if i%cfg['Shards']==cfg['Index']]
 save('work-plan.json',dict(**info,Shard=cfg,AssignedProbeIndices=[t[0] for t in tasks]))
 workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);done=[]
 with multiprocessing.get_context('fork').Pool(workers) as pool:
  for index in pool.imap_unordered(evaluate,tasks,chunksize=1):
   done.append(index);save('progress.json',dict(Stage='old-auxiliary-slice-complete-chart-probes',Completed=len(done),Total=len(tasks),Workers=workers,Seconds=time.monotonic()-START))
 save('result.json',dict(Passed=True,Completed=sorted(done),Total=len(tasks),TotalProbes=len(info['Probes']),
  InputFingerprint=info['Fingerprint'],ComplexAuxiliaryDimension=131,AuxiliaryVariablesSetToZero=False,
  OldAdmittedCouplingsEmbedded=False,JointAuxiliaryEliminationComplete=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
