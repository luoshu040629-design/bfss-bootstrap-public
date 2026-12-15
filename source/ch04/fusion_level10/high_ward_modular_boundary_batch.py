"""One modular coefficient sweep serves all target grades and RHS products."""
import multiprocessing,time
try:
 from .high_ward_crt_projection import project_batch,InverseCache
 from .high_ward_modular_left import ModularBoundaryFactory
except ImportError:
 from high_ward_crt_projection import project_batch,InverseCache
 from high_ward_modular_left import ModularBoundaryFactory
FUNCTION=None

def evaluate(mon):return mon,list(FUNCTION.coefficient(mon))

def parallel_values(function,targets,workers,progress,label,on_result=None):
 global FUNCTION
 FUNCTION=function;values={};started=time.monotonic()
 with multiprocessing.get_context('fork').Pool(workers,maxtasksperchild=24) as pool:
  for mon,v in pool.imap_unordered(evaluate,targets,chunksize=1):
   values[mon]=v
   if on_result is not None:on_result(mon,v)
   if len(values)%16==0 or len(values)==len(targets):progress(label,Completed=len(values),Total=len(targets),Workers=workers,EvaluationSeconds=time.monotonic()-started)
 FUNCTION=None
 return values

def project(function,states,workers,progress,known_exact=None):
 targets=list(dict.fromkeys(m for s in states for m in s['Probes']+s['Extra']));count=function.left['ExpectedRows']*function.right['ExpectedRows']
 factory=ModularBoundaryFactory(function);exact_values=dict(known_exact or {});cache=InverseCache()
 def columns(values):return [[[values[mon][i] for mon in state['Probes']] for i in range(count)] for state in states]
 def provider(field):
  modular=factory(field)
  try:values=parallel_values(modular,targets,workers,progress,'evaluating-left-boundary-in-four-split-embeddings')
  finally:modular.O.clear()
  return columns(values)
 def exact_provider():
  missing=[m for m in targets if m not in exact_values]
  if missing:exact_values.update(parallel_values(function,missing,workers,progress,'exact-left-boundary-certificate-replay'))
  return columns(exact_values)
 solutions,proof=project_batch([s['Matrix'] for s in states],provider,exact_provider,function.Q,cache=cache,progress=progress)
 proof.update(SharedSweepAcrossTargetGrades=True,UniqueCoefficientProbes=len(targets),Products=count,Workers=workers,
   HeavyRecursiveRowArithmeticModular=True,CanonicalQuantumContactsRetained=True,FixedCanonicalContactFactorsRemainExact=True,
   ReusedExactCoefficientVectors=sum(m in (known_exact or {}) for m in targets),ExactCoefficientCertificateRequired=True)
 return exact_values,solutions,proof
