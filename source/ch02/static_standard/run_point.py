from pathlib import Path
import os,sys,json,hashlib
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np
from scipy import io
import finite_primal_solver as solver
import finite_dual_solver as dual_solver
P=Path(sys.argv[1]);inp=P/'finite-standard-input.json';model=json.loads(inp.read_text())
if 'SolverConfiguration' not in model:
 model['SolverConfiguration']='large-N-finite-N-standard-native-Gram';inp.write_text(json.dumps(model))
T=np.load(P/'parameterization.npz');A=io.mmread(P/'original-equality-double.mtx').tocsr();c=np.loadtxt(P/'constant.csv')
results=[]
for sense in ['min','max']:
 attempts=[]
 for form,tolerance in [('primal',1e-9),('primal',1e-10),('dual',1e-11),('free',1e-12)]:
  prefix=P/(sense+'-'+form+'-'+str(tolerance))
  try:
   d=solver.solve(inp,prefix,tolerance,10000,1e-12,form,sense)
   ar=np.load(prefix.with_suffix('.npz'));original=T['offset']+T['transfer']@ar['coordinates']
   d['OriginalMomentEqualityResidual']=float(np.max(abs(A@original+c)))
   d['OriginalMomentEqualityPass1e7']=d['OriginalMomentEqualityResidual']<1e-7
   d['FiniteNStandardPassed']=d['Status']=='native-primal-candidate-feasible'
   d['CertifiedOuterBound']=False
   d['PublicationClass']='numerical-candidate'
   d['SourceSHA256']=hashlib.sha256(inp.read_bytes()).hexdigest()
   prefix.with_suffix('.json').write_text(json.dumps(d,indent=2))
   attempts.append(d)
   print(model['Level'],model['X2'],sense,form,d['KPrimalCandidate'],d['FiniteNStandardPassed'],d['OriginalMomentEqualityResidual'],flush=True)
   if d['FiniteNStandardPassed']:break
  except Exception as ex:
   prefix.with_suffix('.error.txt').write_text(repr(ex));print('ATTEMPT_ERROR',sense,form,repr(ex),flush=True)
 accepted=[d for d in attempts if d['FiniteNStandardPassed']]
 d=(min(accepted,key=lambda d:d['KPrimalCandidate']) if sense=='min' else max(accepted,key=lambda d:d['KPrimalCandidate'])) if accepted else (attempts[-1] if attempts else dict(Status='solver-error',FiniteNStandardPassed=False))
 results.append(dict(direction=sense,**d))
 (P/'results.json').write_text(json.dumps(results,indent=2))
# A separate finite-N-style dual check; this does not change primal acceptance.
try:
 d=dual_solver.solve(inp,P/'lower-dual',1e-10,10000,1e-12,'lower','free')
 d['FiniteNDualStationarityTolerance']=1e-10;d['FiniteNDualPSDTolerance']=1e-12
 d['FiniteNDualCertificatePassed']=d['MOSEKSolutionStatus']=='solsta.optimal' and d['DualStationarityResidual']<=1e-10 and d['FullMinDualEigenvalue']>=-1e-12 and d['OriginCenterDifference']<1e-8 and d['RawPrimalObjectiveDifference']<1e-8
 d['OriginalCoordinateCertificateVerified']=False
 (P/'lower-dual-diagnostic.json').write_text(json.dumps(d,indent=2))
except Exception as ex:(P/'lower-dual-error.txt').write_text(repr(ex))
print('POINT_DONE',model['Level'],model['X2'],flush=True)
