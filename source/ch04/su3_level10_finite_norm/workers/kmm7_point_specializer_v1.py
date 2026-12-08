"""Reuse the verified finite-form basis and variable pencil at another exact x2.

Run with the cluster FLINT Python: specialize_finite_form_point.py --x2 0.550.
Only constants and the trace-cap constant are written for the new point.
This does not submit a solver or certify feasibility.
"""
import argparse,fcntl
from fractions import Fraction
from flint import arb,ctx
from finite_form_common_v3 import *
ctx.prec=1536

def scalar(q):return arb(q[0])+arb(2).sqrt()*arb(q[1])
def decimal(q):
 v=scalar(q);s=v.str(260,radius=False)
 assert (v-arb(s)).abs_upper()<(1+abs(v)).abs_upper()*arb('1e-250')
 return s
def loadgz(path,digest):
 p=Path(path);assert sha(p)==digest
 with gzip.open(p,'rt') as s:return json.load(s)

def parse_x2(text):return fmpq(str(Fraction(text)))

def specialize(x2):
 shared=read(U/'shared-point-model.json');base=read(U/'strictness-input.json')
 assert shared['Passed'] and shared['AllVariableCoefficientsReusable']
 assert sha(U/'chosen-inverse.json')==shared['CoordinateInverseSHA256']
 assert read(U/'coordinate-basis.json')['BasisSHA256']==shared['BasisSHA256']
 assert x2>0
 delta=27*x2-fmpq(shared['BaselineR2']);dq=(delta,fmpq(0))
 assert not delta or not shared['RequiresPromotionForOtherX2'], 'A real block needs complex promotion at this x2; refuse the unchanged layout.'
 # These directories contain no checkpoint or output from another x2.
 numerator,denominator=(str(x2)+'/1').split('/')[:2]
 root=Path(os.environ['SEVEN_POINT_ROOT']);root.mkdir(parents=True,exist_ok=True)
 with (root/'specialize.lock').open('a') as lock:
  fcntl.flock(lock,fcntl.LOCK_EX)
  target=root/'strictness-input.json'
  if target.exists():
   old=read(target);assert old['X2Exact']==str(x2)
   refreshed=False
   if old['SharedModelSHA256']!=sha(U/'shared-point-model.json'):
    assert shared.get('FullExportMetadataSHA256')==old['SharedModelSHA256']
    assert base.get('FullExportMetadataSHA256')==old['SharedBaseModelSHA256']
    assert not (root/'seed/manifest.json').exists() and not (root/'solve-v1/ready.json').exists()
    assert all(p['SharedVariablesSHA256']==b['SHA256'] for p,b in zip(old['BlockRecords'],base['BlockRecords']))
    archive=root/'strictness-input-with-block-traces.json'
    if archive.exists():assert sha(archive)==sha(target)
    else:os.link(str(target),str(archive))
    for rec in old['BlockRecords']:rec.pop('Trace',None)
    old.update(SharedModelSHA256=sha(U/'shared-point-model.json'),SharedBaseModelSHA256=sha(U/'strictness-input.json'),OmittedRepeatedPerBlockTraceCoefficients=True,FullPointMetadataPath=str(archive),FullPointMetadataSHA256=sha(archive))
    save(target,old);refreshed=True
   return dict(Passed=True,AlreadySpecialized=True,RefreshedMetadataAfterTraceCompaction=refreshed,Point=str(x2),ModelPath=str(target),ModelSHA256=sha(target))
  for folder in ['pencil','constants-native']:(root/folder).mkdir(exist_ok=True)
  trace=Z;records=[]
  for rec in base['BlockRecords'][:348]:
   bi=rec['BlockIndex'];old=loadgz(rec['ConstantsPath'],rec['ConstantsSHA256']);parameter=loadgz(rec['R2ParameterPath'],rec['R2ParameterSHA256'])
   assert old['Order']==parameter['Order']==rec['SolverOrder']
   values={(i,j):q2(q) for i,j,q in old['Entries']}
   for i,j,q in parameter['Entries']:accumulate(values,(i,j),mul(dq,q2(q)))
   if not delta:assert values=={(i,j):q2(q) for i,j,q in old['Entries']}
   for (i,j),q in values.items():
    if i==j:trace=add(trace,q)
   exact=root/'pencil'/('%03d.constants.json.gz'%bi)
   dumpgz(exact,dict(Block=bi,Order=rec['SolverOrder'],Entries=[[i,j,ser(q)] for (i,j),q in sorted(values.items())]))
   native=root/'constants-native'/('%03d.dat-s.gz'%bi)
   with gzip.open(native,'wt',compresslevel=1) as stream:
    for (i,j),q in sorted(values.items()):stream.write('0 %d %d %d %s\n'%(bi+1,i+1,j+1,decimal(neg(q))))
   new=dict(rec,SharedVariablesPath=rec['Path'],SharedVariablesSHA256=rec['SHA256'],ConstantsPath=str(exact),ConstantsSHA256=sha(exact),ConstantsNativePath=str(native),ConstantsNativeSHA256=sha(native),VariablePencilUnchanged=True)
   records.append(new)
  expected=add(q2(shared['TraceConstantBaseline']),mul(dq,q2(shared['TraceR2'])))
  assert trace==expected, 'The independently summed point trace disagrees with the R2 parameter bank.'
  cap=add((fmpq(base['TraceCap']),fmpq(0)),neg(trace))
  native=root/'constants-native/348.dat-s.gz'
  with gzip.open(native,'wt',compresslevel=1) as stream:stream.write('0 349 1 1 %s\n'%decimal(neg(cap)))
  rec=base['BlockRecords'][348];records.append(dict(rec,SharedVariablesPath=rec['Path'],SharedVariablesSHA256=rec['SHA256'],ConstantsNativePath=str(native),ConstantsNativeSHA256=sha(native),VariablePencilUnchanged=True))
  old_trace=read(U/'trace.json');point_trace={k:q2(q) for k,q in old_trace['Trace']};point_trace[0]=trace
  save(root/'trace.json',dict(Trace=[[k,ser(q)] for k,q in sorted(point_trace.items())],NativeRealifiedTrace=True))
  model=dict(base,Point=str(x2),X2Exact=str(x2),R2Exact=str(27*x2),PointRoot=str(root),BlockRecords=records,SharedModelSHA256=sha(U/'shared-point-model.json'),SharedBaseModelPath=str(U/'strictness-input.json'),SharedBaseModelSHA256=sha(U/'strictness-input.json'),SharedCoordinateInverseSHA256=shared['CoordinateInverseSHA256'],SharedVariablePencil=True,NativeInputRequiresAssembly=True,ExactTraceParameterCheckPassed=True,NumericalBoundCertified=False)
  model.pop('Seconds',None);save(target,model)
  return dict(Passed=True,Point=str(x2),R2Exact=str(27*x2),ModelPath=str(target),ModelSHA256=sha(target),SharedBasisAndInverse=True,SharedVariablePencil=True,NewConstantBlocks=len(records),ExactTraceParameterCheckPassed=True,OriginalFeasibilityCertified=False)

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--x2',required=True);a=p.parse_args();print(json.dumps(specialize(parse_x2(a.x2))))
