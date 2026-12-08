"""Certify and locate the finite-outer-row Ward span deficit exactly."""
import gzip,hashlib,json,os,re,time,traceback
from functools import lru_cache
from pathlib import Path
from flint import fmpq,fmpq_mat,nmod_mat
import finite_ward_admission as A
R,D,H=A.R,A.D,A.H;F=R/'finite-norm-sdp-20261204';root=F/'finite-ward-exact-gaps-v1';root.mkdir(exist_ok=True)
for name in ['results','kernels','logs']:(root/name).mkdir(exist_ok=True)
rank=int(os.environ.get('SLURM_PROCID','0'));assert int(os.environ.get('SLURM_NTASKS','1'))==2;group_id=[3,4][rank];started=time.monotonic();plan=A.build_plan();group=next(g for g in plan['Groups'] if g['ID']==group_id);Z=(fmpq(0),fmpq(0));ONE=(fmpq(1),fmpq(0));prime=1000033;sqrt2=next(k for k in range(2,prime) if k*k%prime==2)
def save(p,d):
 t=p.with_name(p.name+'.%d.tmp'%os.getpid());t.write_text(json.dumps(d,indent=2));os.replace(str(t),str(p))
def status(stage,**kw):save(root/'logs'/('group%02d.json'%group_id),dict(Stage=stage,GroupID=group_id,Seconds=time.monotonic()-started,**kw))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
 d=a[0]*a[0]-2*a[1]*a[1];assert d;return a[0]/d,-a[1]/d
@lru_cache(120000)
def parse(q):return tuple(fmpq(v) for v in q)
def embed(q):
 out=0
 for value,factor in zip(q,[1,sqrt2]):
  den=int(value.denominator)%prime;assert den;out+=int(value.numerator)%prime*pow(den,prime-2,prime)*factor
 return out%prime
def accumulate(row,j,value):
 v=add(row.get(j,Z),value)
 if v!=Z:row[j]=v
 else:row.pop(j,None)
def pivot_columns(red,r,n):
 out=[];j=0
 for i in range(r):
  while j<n and not red[i,j]:j+=1
  assert j<n and red[i,j]==1;out.append(j);j+=1
 return out
try:
 prior=A.read(F/'finite-ward-admission-rank-v1/result.json');assert prior['Passed'] and prior['FiniteOuterModularRankLowerBound']==1312 and prior['FullGeneratedExactRank']==1315
 source_info=A.read(D/'global-Ward/assembly-result.json');source=R/source_info['Path'];assert A.sha(source)==source_info['SHA256']=='656db994a608a1ccb38599d90e4c0366b5419fcbad180449ad7850eaacd5c6d1'
 row_index={old:i for i,old in enumerate(group['NewRows'])};columns={old:i for i,old in enumerate(group['PivotColumns'])};nr,nc=len(row_index),len(columns);safe=[{} for _ in range(nr)];original={};reverse={old:[(row_index[new],parse(tuple(q))) for new,q in terms if new in row_index] for old,terms in plan['Reverse'].items()};seen=set()
 status('loading-exact-restricted-columns',Rows=nr,Columns=nc)
 with gzip.open(source,'rt') as stream:
  next(stream)
  for line in stream:
   match=re.search(r'"Column"\s*:\s*(\d+)',line[:120]);assert match;col=int(match.group(1))
   if col not in columns:continue
   data=json.loads(line);seen.add(col);j=columns[col]
   for old,q in data['Entries']:
    value=parse(tuple(q));original.setdefault(old,{})[j]=value
    for i,weight in reverse.get(old,[]):accumulate(safe[i],j,mul(weight,value))
 assert seen==set(columns)
 modular=nmod_mat(nr,nc,prime)
 for i,row in enumerate(safe):
  for j,q in row.items():modular[i,j]=embed(q)
 red,r=modular.transpose().rref();selected_rows=pivot_columns(red,r,nr);del red;selected=nmod_mat(r,nc,prime)
 for i,old in enumerate(selected_rows):
  for j in range(nc):selected[i,j]=modular[old,j]
 red,r2=selected.rref();assert r2==r;pivots=pivot_columns(red,r,nc);free=[j for j in range(nc) if j not in set(pivots)];del red,selected,modular
 assert r==({3:520,4:451}[group_id]) and len(free)==nc-r
 component=next(c for c in A.read(D/'global-Ward/components.json')['Components'] if c['ID']==group_id);powers=dict(zip(component['Columns'],component['ColumnSqrt2Powers']));cp=[powers[j] for j in group['PivotColumns']];rational_rows=[];rational_gauge=True
 for row in safe:
  gauged={j:(q if cp[j]==0 else (q[1],q[0]/2)) for j,q in row.items()};parts=set(0 if q[0] and not q[1] else 1 if q[1] and not q[0] else 2 for q in gauged.values())
  if len(parts)>1 or 2 in parts:rational_gauge=False;break
  part=next(iter(parts)) if parts else 0;rational_rows.append({j:q[part] for j,q in gauged.items()})
 status('solving-exact-kernel',Rank=r,Nullity=len(free),RationalGauge=rational_gauge)
 vectors=[[Z for _ in range(nc)] for _ in free]
 if rational_gauge:
  left=fmpq_mat(r,r);right=fmpq_mat(r,len(free))
  for i,old in enumerate(selected_rows):
   for j,col in enumerate(pivots):left[i,j]=rational_rows[old].get(col,fmpq(0))
   for j,col in enumerate(free):right[i,j]=-rational_rows[old].get(col,fmpq(0))
  solution=left.solve(right);assert left*solution==right
  for k,col in enumerate(free):
   y=[fmpq(0)]*nc;y[col]=fmpq(1)
   for i,j in enumerate(pivots):y[j]=solution[i,k]
   vectors[k]=[(v,fmpq(0)) if cp[j]==0 else (fmpq(0),v/2) for j,v in enumerate(y)]
 else:
  left=fmpq_mat(2*r,2*r);right=fmpq_mat(2*r,len(free))
  for i,old in enumerate(selected_rows):
   for j,col in enumerate(pivots):
    a,b=safe[old].get(col,Z);left[i,j]=a;left[i,r+j]=2*b;left[r+i,j]=b;left[r+i,r+j]=a
   for j,col in enumerate(free):a,b=safe[old].get(col,Z);right[i,j]=-a;right[r+i,j]=-b
  solution=left.solve(right);assert left*solution==right
  for k,col in enumerate(free):
   vectors[k][col]=ONE
   for i,j in enumerate(pivots):vectors[k][j]=solution[i,k],solution[r+i,k]
 for k,col in enumerate(free):
  factor=inv(vectors[k][col]);vectors[k]=[mul(v,factor) for v in vectors[k]]
  assert all(vectors[k][j]==(ONE if k==l else Z) for l,j in enumerate(free))
 status('exact-all-row-kernel-replay',Rows=nr,Nullity=len(free))
 for row in safe:
  for v in vectors:
   value=Z
   for j,q in row.items():value=add(value,mul(q,v[j]))
   assert value==Z,'nonzero exact finite-row Ward residual'
 desc=A.read(D/'global-Ward/row-descriptors.json');exception=A.read(D/'global-Ward/exceptional-projected-equalities.json');residual_rows=[]
 for old,row in sorted(original.items()):
  values=[]
  for v in vectors:
   value=Z
   for j,q in row.items():value=add(value,mul(q,v[j]))
   values.append(value)
  if any(v!=Z for v in values):residual_rows.append((old,values))
 residual_mod=nmod_mat(len(residual_rows),len(free),prime)
 for i,(old,values) in enumerate(residual_rows):
  for j,value in enumerate(values):residual_mod[i,j]=embed(value)
 red,rr=residual_mod.transpose().rref();assert rr==len(free);witness_indices=pivot_columns(red,rr,len(residual_rows));witnesses=[]
 for i in witness_indices:
  old,values=residual_rows[i];item=dict(OriginalRealRow=old,Values=[[str(q) for q in v] for v in values])
  if old<13038:item.update(Kind='row-contained outer operator',Descriptor=desc['ComplexRowDescriptors'][old//2],RealOrImaginary='Re' if old%2==0 else 'Im')
  else:
   function=exception['ProjectedFunctions'][old-13038];item.update(Kind='projected exceptional equality',OriginalOperator=exception['OriginalComplexOperators'][function//2],RealOrImaginary='Re' if function%2==0 else 'Im',ProjectedFunction=function)
  witnesses.append(item)
 kernel_path=root/'kernels'/('group%02d.json.gz'%group_id)
 with gzip.open(kernel_path,'wt',compresslevel=1) as stream:json.dump(dict(GroupID=group_id,FreeOriginalPivotCoordinates=[group['PivotColumns'][j] for j in free],Vectors=[[[group['PivotColumns'][j],[str(q) for q in value]] for j,value in enumerate(v) if value!=Z] for v in vectors],NonzeroFullSystemRows=[dict(Row=old,Values=[[str(q) for q in v] for v in values]) for old,values in residual_rows]),stream,separators=(',',':'))
 result=dict(Passed=True,GroupID=group_id,FiniteOuterExactRank=r,FullGeneratedExactRank=nc,AdditionalIndependentEqualities=len(free),RationalGauge=rational_gauge,ExactAllSafeRowsKernelReplayPassed=True,KernelFreeCoordinateIdentityPassed=True,NonzeroOriginalRowContainedRealRows=sum(old<13038 for old,values in residual_rows),NonzeroProjectedExceptionalRealRows=sum(old>=13038 for old,values in residual_rows),MissingConstraintWitnesses=witnesses,KernelPath=str(kernel_path),KernelSHA256=A.sha(kernel_path),OriginalSourceSHA256=source_info['SHA256'],MetadataSources=plan['Sources'],PhysicalInvalidityClaimed=False,NumericalBoundCertified=False,Seconds=time.monotonic()-started)
 save(root/'results'/('group%02d.json'%group_id),result);status('group-complete',ExactRank=r,AdditionalIndependentEqualities=len(free))
 if rank==0:
  deadline=time.monotonic()+1200
  while len(list((root/'results').glob('group*.json')))<2:
   assert time.monotonic()<deadline,'timed out waiting for exact gap group';time.sleep(2)
  results=[A.read(p) for p in (root/'results').glob('group*.json')];assert all(v['Passed'] for v in results);unaffected=[v for v in prior['Groups'] if v['GroupID'] not in (3,4)];assert all(v['ModularRankLowerBound']==v['FullSystemExactRankUpperBound'] for v in unaffected)
  exact=sum(v['ModularRankLowerBound'] for v in unaffected)+sum(v['FiniteOuterExactRank'] for v in results);out=dict(Passed=True,FiniteOuterExactRank=exact,FullGeneratedExactRank=1315,AdditionalIndependentEqualities=1315-exact,ExactRankGapCertified=True,FiniteOuterEquations=13014,Groups=results,PhysicalInvalidityClaimed=False,FullPhysicalWardGenerationCertified=False,NumericalBoundCertified=False,Seconds=time.monotonic()-started);save(root/'result.json',out);print(json.dumps(out),flush=True)
except BaseException:
 save(root/'logs'/('group%02d.error.json'%group_id),dict(Passed=False,GroupID=group_id,Error=traceback.format_exc(),Seconds=time.monotonic()-started));raise
