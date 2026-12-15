"""Reversible exact powers-of-two scaling of a complete exported SDP.

All 348 blocks contribute to one common variable scaling. Coefficients and
the physical objective transform together. Original pencils are immutable;
inverse maps are recorded for original-coordinate residual/PSD audits.
"""
import gzip,hashlib,json
from fractions import Fraction as F
from pathlib import Path
def read(path):return json.loads(Path(path).read_text())
def sha(path):
 h=hashlib.sha256()
 with Path(path).open('rb') as f:
  for data in iter(lambda:f.read(4*1024**2),b''):h.update(data)
 return h.hexdigest()
def entries(path):
 with gzip.open(path,'rt') as f:
  for line in f:yield json.loads(line)
def power2(e):return F(2**e) if e>=0 else F(1,2**(-e))
def ceil_log2(q):
 assert q>0
 n=q.numerator;d=q.denominator;e=n.bit_length()-d.bit_length()
 if power2(e)<q:e+=1
 assert power2(e)>=q and power2(e-1)<q
 return e
def magnitude(q):return abs(F(q[0]))+2*abs(F(q[1]))
def scale(q,e):return [str(F(v)*power2(e)) for v in q]
def derive_plan(manifest):
 assert manifest['Passed'] and manifest['CompletePSDExport'] and manifest['TotalPhysicalCones']==348
 assert manifest['AllOriginalRowsReplayedExactly'] and manifest['CommonKernelRecheckPerformed']
 n=manifest['Variables'];protected=set(manifest.get('ProtectedVariableIndices',[]));assert protected<=set(range(1,n+1))
 blocks=manifest['Blocks'];assert len(blocks)==348 and len({b['BlockIndex'] for b in blocks})==348
 norms=[F(0)]*(n+1);plans=[]
 for block in blocks:
  assert block['KernelCertificatePassed'] and block['CommonKernelRecheckPerformed']
  paths=block['ExactParts'];order=block['Order'];rowbounds=[F(0)]*order
  for rec in paths:
   assert sha(rec['Path'])==rec['SHA256']
   for i,j,row in entries(rec['Path']):
    assert 0<=i<=j<order
    bound=max((magnitude(q) for k,q in row),default=F(0))
    rowbounds[i]=max(rowbounds[i],bound);rowbounds[j]=max(rowbounds[j],bound)
  exponents=[-(ceil_log2(q)//2) if q else 0 for q in rowbounds]
  for rec in paths:
   for i,j,row in entries(rec['Path']):
    for k,q in row:
     assert 0<=k<=n
     norms[k]=max(norms[k],magnitude(q)*power2(exponents[i]+exponents[j]))
  plans.append(dict(BlockIndex=block['BlockIndex'],Order=order,RowPowersTwo=exponents,ExactParts=paths))
 columns=[0]+[0 if k in protected or not norms[k] else -ceil_log2(norms[k]) for k in range(1,n+1)]
 return dict(Passed=True,Variables=n,Blocks=plans,VariablePowersTwo=columns,ProtectedVariableIndices=sorted(protected),
  ExactRationalInvertibleScaling=True,PhysicalObjectivePreservedByExactCoefficientTransformation=True,
  Transformations=dict(OriginalVariables='q_k = 2^s_k y_k',ScaledGram="G'_b(y) = D_b G_b(S y) D_b",
   OriginalGram="G_b = D_b^-1 G'_b D_b^-1",OriginalDualMultiplier="Z_b = D_b Z'_b D_b",
   ScaledObjective="c'_k = 2^s_k c_k; objective constant unchanged"),
  PhysicalGapAndResidualsMustBeAuditedInOriginalCoordinates=True,ScalingImprovementMeasured=False)
def export(manifest_path,output):
 manifest_path=Path(manifest_path);manifest=read(manifest_path);plan=derive_plan(manifest);output=Path(output);output.mkdir(exist_ok=True,parents=True)
 from flint import ctx,arb
 from functools import lru_cache
 ctx.prec=1536;roots={}
 @lru_cache(maxsize=200000)
 def decimal(q):
  old=ctx.prec
  try:
   while True:
    roots.setdefault(ctx.prec,arb(2).sqrt());value=arb(q[0])+arb(q[1])*roots[ctx.prec]
    if value.rel_accuracy_bits()>=900:return value.str(260,radius=False)
    ctx.prec*=2
    if ctx.prec>32768:raise ArithmeticError('Insufficient relative coefficient accuracy')
  finally:ctx.prec=old
 outputs=[]
 for block in plan['Blocks']:
  exact=output/('block-%03d.exact.jsonl.gz'%block['BlockIndex']);native=output/('block-%03d.dat-s.gz'%block['BlockIndex']);d=block['RowPowersTwo']
  with gzip.open(exact,'wt',compresslevel=1) as ef,gzip.open(native,'wt',compresslevel=1) as nf:
   for rec in block['ExactParts']:
    for i,j,row in entries(rec['Path']):
     changed=[[k,scale(q,d[i]+d[j]+plan['VariablePowersTwo'][k])] for k,q in row]
     ef.write(json.dumps([i,j,changed],separators=(',',':'))+'\n')
     for k,q in changed:
      if not any(F(v) for v in q):continue
      if k==0:q=[str(-F(v)) for v in q]
      nf.write('%d %d %d %d %s\n'%(k,block['BlockIndex']+1,i+1,j+1,decimal(tuple(q))))
  outputs.append(dict(BlockIndex=block['BlockIndex'],Order=block['Order'],ExactPath=str(exact),ExactSHA256=sha(exact),NativePath=str(native),NativeSHA256=sha(native)))
 objective=[[k,scale(q,plan['VariablePowersTwo'][k])] for k,q in manifest['ObjectiveCoefficients']]
 result=dict(Passed=True,SourceManifestSHA256=sha(manifest_path),ScalingPlan=plan,Blocks=outputs,ObjectiveCoefficients=objective,
  CompletePSDExport=True,TotalPhysicalCones=348,Variables=manifest['Variables'],PrecisionBits=512,
  OriginalFilesUnchanged=True,NoConeDroppedWithoutExactKernelCertificate=True,NoDiscreteSymmetryFoldingAssumed=True,
  OriginalCoordinateAuditRequired=True,NumericSolverStarted=False)
 (output/'preconditioned-manifest.json').write_text(json.dumps(result,separators=(',',':')))
 return result
if __name__=='__main__':
 import argparse
 p=argparse.ArgumentParser();p.add_argument('manifest');p.add_argument('output');a=p.parse_args();result=export(a.manifest,a.output)
 print(json.dumps({k:v for k,v in result.items() if k not in ['Blocks','ScalingPlan','ObjectiveCoefficients']}))
