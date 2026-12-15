"""Compute complete exact coefficient rows in parallel with native Q4."""
import hashlib,json,multiprocessing,os,sys,time
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE));R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT']);H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'));O=None;OPS=None
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def evaluate(task):
 i,raw=task;mon=tuple(map(tuple,raw));values=[O.Q.serial(O.leading_entry(*op,mon)) for op in OPS]
 (S/('probe-'+str(i).zfill(5)+'.json')).write_text(json.dumps(dict(Passed=True,Index=i,Monomial=raw,Coefficients=values),separators=(',',':')))
 return i
def main():
 global O,OPS
 start=time.monotonic();sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 from high_ward_frozen_sources import load_frozen_q_sources
 from high_ward_coefficient_oracle import CoefficientOracle
 from high_ward_modular_left import RecursiveModularOracle
 from high_ward_native_q4 import regression
 cfg=read(HERE/'general-task.json');root=H/cfg['PlanRoot'];path=root/'parallel-minor-plan.json';receipt=read(root/'result.json');assert receipt['Passed'] and sha(path)==receipt['PlanSHA256'];plan=read(path)
 k=load_frozen_q_sources(str(R),json.dumps(read(HERE/'frozen-source-hashes.json'),sort_keys=True))
 from source.ch04.full_color_rotation import ward as W
 exact=CoefficientOracle(k,W);field,gate=regression(exact.Q);O=RecursiveModularOracle(exact,field);OPS=[(o['Block'],o['Left'],o['Right']) for o in plan['Operators']]
 prior=plan['PriorRows'];checks=0
 for i in (sorted(set([0,len(prior)//2,len(prior)-1])) if prior else []):
  mon=tuple(map(tuple,prior[i]['Monomial']));actual=[O.Q.serial(O.leading_entry(*op,mon)) for op in OPS]
  assert actual==prior[i]['Coefficients'],'Native Q4 differs from the archived exact coefficient row';checks+=len(OPS)
 if not prior:
  assert plan.get('DirectRepairedCaseOperators') and plan['Probes']
  for raw in plan['Probes'][:3]:
   mon=tuple(map(tuple,raw))
   for op in OPS[:8]:
    assert O.Q.serial(O.leading_entry(*op,mon))==exact.Q.serial(exact.leading_entry(*op,mon)),'Direct-case native/exact coefficient mismatch';checks+=1
 (S/'native-q4-regression.json').write_text(json.dumps(dict(**gate,ArchivedExactCoefficientsCompared=checks)))
 tasks=[(i,p) for i,p in enumerate(plan['Probes']) if i%cfg['Shards']==cfg['Index']];workers=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8);done=[]
 with multiprocessing.get_context('fork').Pool(workers,maxtasksperchild=16) as pool:
  for i in pool.imap_unordered(evaluate,tasks,chunksize=1):
   done.append(i);(S/'progress.json').write_text(json.dumps(dict(Stage='parallel-native-exact-coefficient-rows',Completed=len(done),Total=len(tasks),Workers=workers,Seconds=time.monotonic()-start)))
 (S/'result.json').write_text(json.dumps(dict(Passed=True,Completed=done,Total=len(tasks),PlanSHA256=sha(path),Grade=plan['Grade'],AllCoefficientRowsExact=True,Seconds=time.monotonic()-start)))
if __name__=='__main__':main()
