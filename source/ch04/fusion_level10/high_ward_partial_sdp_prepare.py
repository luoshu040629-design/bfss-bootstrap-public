"""Compose a verified partial Ward subset with the existing finite-form chart."""
import gc,gzip,hashlib,json,os,sys,time
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
HERE=Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
R=Path(os.environ['WARD_DATA_ROOT']);S=Path(os.environ['WARD_OUTPUT_ROOT'])
H=Path(__import__('os').environ.get('BFSS_SU3_WORKSPACE', 'generated/su3-high-ward'))
D=R/'full-generation-20261130/contact-repair-v2';FROOT=R/'finite-norm-sdp-20261204';U=FROOT/'finite-form-strictness-v2'
START=time.monotonic();A=None
def read(p):return json.loads(Path(p).read_text())
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def save(name,d):
 p=S/name;t=p.with_name(p.name+'.tmp');t.write_text(json.dumps(d,separators=(',',':')));t.replace(p)
def progress(stage,**d):save('progress.json',dict(Stage=stage,Seconds=time.monotonic()-START,**d))
def serial(row):return [[j,[str(x) for x in q]] for j,q in sorted(row.items())]
def dot(left,right):
 z=A.ZERO
 for j,q in right.items():
  if j in left:z=A.add(z,A.mul(left[j],q))
 return z
def inverse_small(matrix):
 n=len(matrix);work=[list(row)+[A.ONE if i==j else A.ZERO for j in range(n)] for i,row in enumerate(matrix)]
 for j in range(n):
  i=next(i for i in range(j,n) if work[i][j]!=A.ZERO);work[i],work[j]=work[j],work[i]
  scale=A.inv(work[j][j]);work[j]=[A.mul(scale,q) for q in work[j]]
  for i in range(n):
   if i==j:continue
   factor=work[i][j];work[i]=[A.add(x,(-A.mul(factor,y)[0],-A.mul(factor,y)[1])) for x,y in zip(work[i],work[j])]
 return [row[n:] for row in work]
def to_finite_forms(rows,basis,inverses,groups):
 from flint import fmpq_mat
 cp=basis['ColumnSqrt2Powers'];rp=basis['RowSqrt2Powers'];out=[{} for row in rows]
 split=defaultdict(lambda:[defaultdict(dict),defaultdict(dict)])
 for i,row in enumerate(rows):
  for j,(a,b) in row.items():
   if cp[j]:a,b=2*b,a
   if a:split[groups[j]][0][i][j]=a
   if b:split[groups[j]][1][i][j]=b
 for group,parts in split.items():
  inverse=inverses[group]
  for part,data in enumerate(parts):
   active=sorted(data)
   for start in range(0,len(active),64):
    batch=active[start:start+64];cols=sorted({j for i in batch for j in data[i]});targets=sorted({k for j in cols for k in inverse[j]})
    if not targets:continue
    cpos={j:i for i,j in enumerate(cols)};tpos={j:i for i,j in enumerate(targets)}
    left=fmpq_mat(len(batch),len(cols));right=fmpq_mat(len(cols),len(targets))
    for i,source in enumerate(batch):
     for j,value in data[source].items():left[i,cpos[j]]=value
    for i,j in enumerate(cols):
     for k,value in inverse[j].items():right[i,tpos[k]]=value
    progress('composing-partial-equalities-with-cached-form-inverse',Group=group,Part=part,Batch=start,Rows=len(active),Shape=[len(batch),len(cols),len(targets)])
    product=left*right
    for i,source in enumerate(batch):
     for j,k in enumerate(targets):
      value=product[i,j]
      if not value:continue
      q=((value,A.F(0)) if part==0 else (A.F(0),value)) if not rp[k] else ((A.F(0),value/2) if part==0 else (value,A.F(0)))
      A.axpy(out[source],{k:q},A.ONE)
 return out
def main():
 global A
 sys.path.insert(0,str(R/'science-pydeps/python-flint-0.8.0'));sys.path.append(str(R))
 import ward_auxiliary as field
 A=field
 from high_ward_native_q2 import activate
 from high_ward_q2_rref import exact_rref
 from flint import ctx
 native=activate(A);ctx.threads=min(int(os.environ.get('SLURM_CPUS_PER_TASK','1')),8)
 basepath=H/'general-stageA-rank-join-v1-complete/incremental-affine-equalities.json';base=read(basepath)
 boundroot=H/'general-parallel-boundary-rank-v1-complete';boundresult=read(boundroot/'result.json');boundpath=boundroot/'combined-boundary-basis.json';bound=read(boundpath)
 assert base['Passed'] and len(base['Rows'])==1258 and boundresult['Passed'] and boundresult['CombinedRankCertified']
 assert bound['Passed'] and bound['PriorExactRank']==2570 and bound['CombinedExactRank']==boundresult['CombinedExactRank']==2622
 rows=[{j:A.parse(q) for j,q in row} for row in base['Rows']+bound['Rows']];assert len(rows)==1310
 progress('loading-certified-partial-Ward-frame',Rows=len(rows),EqualityRank=2622)
 elpath=D/'global-Ward/global-elimination-index.json';el=read(elpath);assert el['Passed'] and el['IndependentEqualityRank']==1315
 free=set(el['FreeOriginalCoordinates']);back={}
 for c in el['Components']:
  p=R/c['Path'];assert sha(p)==c['SHA256']
  with gzip.open(p,'rt') as stream:
   next(stream)
   for line in stream:
    d=json.loads(line);back[d['Coordinate']]={j:A.parse(q) for j,q in d['Entries']}
 fixed=read(FROOT/'finite-ward-gap-physical-fixed-v1/result.json');kpath=Path(fixed['Groups'][0]['KernelPath']);assert fixed['Passed'] and sha(kpath)==fixed['Groups'][0]['KernelSHA256']
 with gzip.open(kpath,'rt') as f:released=[{j:A.parse(q) for j,q in v} for v in json.load(f)['Vectors']]
 assert len(released)==3
 assemblypath=D/'global-Ward/assembly-result.json';assembly=read(assemblypath);source=R/assembly['Path'];assert assembly['Passed'] and sha(source)==assembly['SHA256']
 witness=[5782,5783,6371];bad={i:{} for i in witness}
 progress('recovering-three-released-parameter-functionals')
 with gzip.open(source,'rt') as stream:
  next(stream)
  for line in stream:
   d=json.loads(line);j=d['Column']
   for i,q in d['Entries']:
    if i in bad:bad[i][j]=A.parse(q)
 badrows=[bad[i] for i in witness]
 for row in badrows:
  reduced={}
  for j,q in row.items():
   if j in back:A.axpy(reduced,back[j],q)
   else:assert j in free;A.axpy(reduced,{j:q},A.ONE)
  assert not reduced,'Released-parameter duals must vanish on the original formal kernel'
 values=[[dot(row,v) for v in released] for row in badrows];inverse=inverse_small(values);dual=[]
 for coefficients in inverse:
  row={}
  for q,old in zip(coefficients,badrows):A.axpy(row,old,q)
  dual.append(row)
 assert all(dot(row,v)==(A.ONE if i==j else A.ZERO) for i,row in enumerate(dual) for j,v in enumerate(released))
 finite=read(H.parent/'finite-norm-sdp-20261204/finite-moment-coordinates.json');safe=read(FROOT/'finite-ward-sdp-v1/chart.json')
 gauges=[{j:A.parse(q) for j,q in v} for v in [finite['Direction'],safe['GaugeDirection']]]
 beta=[];rawfree=[]
 for row in rows:
  raw={j:q for j,q in row.items() if j<6654};assert set(raw)<=free
  b=[A.add(row.get(6654+k,A.ZERO),tuple(-x for x in dot(raw,released[k]))) for k in range(3)]
  for g in gauges:
   value=dot(raw,g)
   for q,t in zip(b,dual):value=A.add(value,A.mul(q,dot(t,g)))
   assert value==A.ZERO,'A partial equality depends on an invisible finite-form gauge'
  rawfree.append(raw);beta.append(b)
 del back;gc.collect()
 basispath=U/'coordinate-basis.json';basis=read(basispath);proofpath=U/'chosen-inverse.json';proof=read(proofpath);sharedpath=U/'shared-point-model.json';shared=read(sharedpath)
 assert basis['Passed'] and basis['FormRank']==6652 and basis['WardRank']==1312 and basis['PhysicalVariables']==5338
 assert proof['Passed'] and proof['ExactCoordinateRightInverseVerified'] and proof['BasisSHA256']==basis['BasisSHA256']==shared['BasisSHA256']
 assert sha(proofpath)==shared['CoordinateInverseSHA256'] and shared['AllVariableCoefficientsReusable'] and shared['RequiresPromotionForOtherX2']==0
 with gzip.open(U/'basis-rows.json.gz','rt') as f:labels=json.load(f)['Forms']
 assert labels[1312]['Label']==['one'] and labels[1313]['Label']==['obs','R2'] and labels[1314]['Label']==['obs','K'];del labels
 inverses={};groups={}
 for info in proof['Groups']:
  path=Path(info['Path']);assert sha(path)==info['SHA256']
  with gzip.open(path,'rt') as f:d=json.load(f)
  inverses[d['Group']]={r['Coordinate']:{k:A.F(q) for k,q in r['Entries'] if k>=1312} for r in d['Inverse']}
  for j in d['Columns']:groups[j]=d['Group']
 transformed=to_finite_forms(rawfree+dual,basis,inverses,groups);tforms=transformed[-3:];mapped=[]
 for i,row in enumerate(transformed[:-3]):
  for q,t in zip(beta[i],tforms):
   if q!=A.ZERO:A.axpy(row,t,q)
  mapped.append({(k-1313 if k>=1314 else 5339 if k==1312 else 5340):q for k,q in row.items()})
 del inverses,transformed;gc.collect()
 save('partial-physical-equalities.json',dict(Passed=True,Rows=[serial(row) for row in mapped],Rank=1310,
   OriginalPhysicalVariables=5338,ConstantColumn=5339,RadiusColumn=5340,SourceTotalEqualityRank=2622,
   StageABasisSHA256=sha(basepath),BoundaryBasisSHA256=sha(boundpath),FiniteBasisSHA256=basis['BasisSHA256'],
   FiniteRightInverseSHA256=sha(proofpath),ThreeReleasedDirectionsRestored=True,BothHiddenGaugeActionsZero=True))
 variable_rows=[{j:q for j,q in row.items() if j<=5338} for row in mapped]
 components=[[int(j) for j in c] for c in A.connected_components(variable_rows)];position={j:i for i,g in enumerate(components) for j in g}
 split=[[] for g in components];constant_rows=[]
 for row,variables in zip(mapped,variable_rows):
  if variables:split[position[next(iter(variables))]].append(row)
  else:constant_rows.append(row)
 pivot_rows=[];certificates=[]
 for i,part in enumerate(split):
  progress('exact-partial-affine-elimination-by-variable-component',Component=i+1,TotalComponents=len(split),Rows=len(part),Variables=len(components[i]))
  converted=[{j:tuple(Fraction(str(x)) for x in q) for j,q in row.items()} for row in part]
  reduced,certificate=exact_rref(converted,threads=ctx.threads)
  for row in reduced:
   native_row={j:A.parse([str(x) for x in q]) for j,q in row.items()}
   if min(row)<=5338:pivot_rows.append(native_row)
   else:constant_rows.append(native_row)
  certificates.append(dict(Component=i,Variables=components[i],Proof=certificate))
 constants,constproof=exact_rref([{j:tuple(Fraction(str(x)) for x in q) for j,q in row.items()} for row in constant_rows],threads=ctx.threads) if constant_rows else ([],dict(Passed=True,Rank=0))
 assert len(pivot_rows)+len(constants)==1310,'Coordinate composition changed the certified incremental rank'
 pivots={min(row) for row in pivot_rows};freevars=[j for j in range(1,5339) if j not in pivots]
 points=[]
 for text in ['0.375','1.5']:
  x=A.F(str(Fraction(text)));radius=(27*x,A.F(0));violations=[]
  for row in constants:
   c=A.add(A.parse([str(v) for v in row.get(5339,(0,0))]),A.mul(A.parse([str(v) for v in row.get(5340,(0,0))]),radius))
   if c!=A.ZERO:violations.append([str(v) for v in c])
  points.append(dict(Point=text,X2Exact=str(x),R2Exact=str(27*x),AffineConsistent=not violations,ExactAffineResiduals=violations,
    Objective='minimize K' if text=='0.375' else 'moment feasibility',PrecisionBits=512,OriginalPhysicalDomainAssumptionsUnchanged=True))
 save('partial-affine-chart.json',dict(Passed=True,OriginalPhysicalVariables=5338,Variables=len(freevars),FreeOldVariables=freevars,
   PivotRows=[serial(row) for row in sorted(pivot_rows,key=min)],ConstantRows=[serial(row) for row in constants],
   ConstantColumn=5339,RadiusColumn=5340,Points=points,SourceEqualityRank=2622,AdditionalEqualityRank=1310,
   ComponentCertificates=certificates,ConstantCertificate=constproof,AllInputEqualitiesCertifiedByExactSpan=True,
   SharedPointModelPath=str(sharedpath),SharedPointModelSHA256=sha(sharedpath),FiniteBasisSHA256=basis['BasisSHA256'],
   PhysicalKOldOneBasedIndex=1,OldPhysicalCones=348,NoTauOrTraceCap=True,
   CommonKernelRecheckPending=True,PhysicalDomainCertifiedUnconditionally=False))
 save('result.json',dict(Passed=True,SourceEqualityRank=2622,AdditionalIndependentEqualities=1310,
   OriginalPhysicalVariables=5338,Variables=len(freevars),Points=points,AffineChartSHA256=sha(S/'partial-affine-chart.json'),
   CommonKernelRecheckPending=True,PSDInputsExported=False,SolverStarted=False,NewSDPStarted=False,Seconds=time.monotonic()-START))
if __name__=='__main__':main()
