"""Admitted raw-coordinate joint elimination without the dense formal quotient.

Two Gram-null parameters are exposed by an invertible rank-two coordinate
change. They remain nuisance variables, never fixed to zero. Modular plans
only schedule exact solves; every original row is replayed over Q(sqrt(2)).
"""
from fractions import Fraction as F

ZERO=(F(0),F(0));ONE=(F(1),F(0))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def neg(a):return -a[0],-a[1]
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def inv(a):
 d=a[0]*a[0]-2*a[1]*a[1];assert d
 return a[0]/d,-a[1]/d
def parse(row):return {int(j):(F(q[0]),F(q[1])) for j,q in row if F(q[0]) or F(q[1])}
def serial(row):return [[j,[str(q[0]),str(q[1])]] for j,q in sorted(row.items())]
def dot(row,vector):
 out=ZERO
 for j,q in vector.items():
  if j in row:out=add(out,mul(row[j],q))
 return out
def gauge_chart(gauges,protected=(0,26,426)):
 assert len(gauges)==2 and all(g.get(j,ZERO)==ZERO for g in gauges for j in protected)
 candidates=sorted(set(gauges[0])|set(gauges[1]))
 for i,j in enumerate(candidates):
  for k in candidates[i+1:]:
   det=add(mul(gauges[0].get(j,ZERO),gauges[1].get(k,ZERO)),neg(mul(gauges[1].get(j,ZERO),gauges[0].get(k,ZERO))))
   if det!=ZERO:return [j,k],det
 raise ValueError('The two retained Gram-null directions are not independent')
def expose_nuisance(original,gauges,gauge_pivots):
 out={j:q for j,q in original.items() if j<6654 and j not in gauge_pivots}
 for j,q in original.items():
  if j>=6654:
   assert j<6785;out[j-6787]=q  # auxiliary: -133..-3
 for k,g in enumerate(gauges):
  value=dot(original,g)
  if value!=ZERO:out[-2+k]=value
 return out
def priority(row,cohort):
 height=max((max(abs(a.numerator).bit_length(),a.denominator.bit_length()) for q in row.values() for a in q),default=0)
 return cohort,len(row),height
def components(rows):
 parent={}
 def find(j):
  parent.setdefault(j,j)
  while parent[j]!=j:parent[j]=parent[parent[j]];j=parent[j]
  return j
 for row in rows:
  cols=list(row)
  if cols:
   root=find(cols[0])
   for j in cols[1:]:parent[find(j)]=root
 groups={}
 for i,row in enumerate(rows):
  if row:groups.setdefault(find(next(iter(row))),[]).append(i)
 return sorted(groups.values(),key=lambda g:g[0])
def embed(q,p,root):
 return (q[0].numerator*pow(q[0].denominator,-1,p)+root*q[1].numerator*pow(q[1].denominator,-1,p))%p
def modular_plan(rows,columns,prime,root):
 from flint import nmod_mat
 pos={j:i for i,j in enumerate(columns)};a=nmod_mat(len(rows),len(columns),prime)
 for i,row in enumerate(rows):
  for j,q in row.items():a[i,pos[j]]=embed(q,prime,root)
 rr,rank=a.transpose().rref();selected=[next(j for j in range(len(rows)) if rr[i,j]) for i in range(rank)]
 sub=nmod_mat([[a[i,j] for j in range(len(columns))] for i in selected],prime)
 reduced,r2=sub.rref();assert rank==r2
 pivots=[columns[next(j for j in range(len(columns)) if reduced[i,j])] for i in range(rank)]
 return dict(Rank=int(rank),InputRows=selected,PivotColumns=pivots,Prime=prime,SquareRoot2=root,NonzeroMinorByTwoPivotSelections=True,ExactRankCertified=False)
def triangular_minor_blocks(rows,pivots):
 """Perfect matching plus SCCs of the pivot minor, not shared RHS columns."""
 cp={j:i for i,j in enumerate(pivots)};n=len(pivots)
 adjacency=[[cp[j] for j in row if j in cp] for row in rows]
 owner=[-1]*n;match=[-1]*n
 for i,cols in enumerate(adjacency):
  if i in cols:owner[i]=i;match[i]=i
 def augment(i,seen):
  for j in adjacency[i]:
   if j in seen:continue
   seen.add(j)
   if owner[j]<0 or augment(owner[j],seen):owner[j]=i;match[i]=j;return True
  return False
 for i in range(n):
  if match[i]<0:assert augment(i,set()),'Nonsingular pivot minor lacks a structural perfect matching'
 graph=[adjacency[owner[j]] for j in range(n)];counter=[0];index=[-1]*n;low=[0]*n;stack=[];on=set();blocks=[]
 def visit(v):
  index[v]=low[v]=counter[0];counter[0]+=1;stack.append(v);on.add(v)
  for w in graph[v]:
   if index[w]<0:visit(w);low[v]=min(low[v],low[w])
   elif w in on:low[v]=min(low[v],index[w])
  if low[v]==index[v]:
   part=[]
   while True:
    w=stack.pop();on.remove(w);part.append(w)
    if w==v:break
   blocks.append(sorted(part))
 for v in range(n):
  if index[v]<0:visit(v)
 done=set();out=[]
 for part in blocks:
  deps=sorted({k for j in part for k in graph[j]}-set(part));assert set(deps)<=done
  out.append(dict(Columns=[pivots[j] for j in part],Rows=[owner[j] for j in part],DependencyColumns=[pivots[j] for j in deps]))
  done.update(part)
 return out
def exact_component(rows,columns,plan,threads,progress=lambda *a,**k:None):
 """Dixon on an original minor, followed by all-row integer replay.

The public FLINT binding returns rational entries, not raw column LCDs.
LCD extraction occurs once after the solve; replay then uses integer products.
"""
 from flint import ctx,fmpq_mat,fmpq,fmpz_mat
 import math
 ctx.threads=max(1,threads)
 chosen=plan['InputRows'];pivots=plan['PivotColumns'];r=len(pivots)
 free=[j for j in columns if j not in set(pivots)];width=len(free)
 if not r:return [],dict(Passed=not any(rows),Rank=0,AllInputRowsReplayed=True)
 cp={j:i for i,j in enumerate(pivots)};fp={j:i for i,j in enumerate(free)}
 original=[rows[i] for i in chosen];blocks=triangular_minor_blocks(original,pivots)
 solved=fmpq_mat(2*r,width)
 progress('pivot-minor-triangular-blocks',Rank=r,FreeColumns=width,Blocks=len(blocks),Orders=[len(b['Columns']) for b in blocks])
 for bi,block in enumerate(blocks):
  cols=block['Columns'];dep=block['DependencyColumns'];bp={j:i for i,j in enumerate(cols)};dp={j:i for i,j in enumerate(dep)}
  n=len(cols);left=fmpq_mat(2*n,2*n);right=fmpq_mat(2*n,width);previous=fmpq_mat(2*n,2*len(dep))
  for i,index in enumerate(block['Rows']):
   for j,(a,b) in original[index].items():
    if j in fp:
     k=fp[j];right[2*i,k]=fmpq(str(-a));right[2*i+1,k]=fmpq(str(-b));continue
    target=left if j in bp else previous;k=(bp[j] if j in bp else dp[j])
    target[2*i,2*k]=fmpq(str(a));target[2*i+1,2*k+1]=fmpq(str(a))
    target[2*i,2*k+1]=fmpq(str(2*b));target[2*i+1,2*k]=fmpq(str(b))
  if dep:
   known=fmpq_mat(2*len(dep),width)
   for i,j in enumerate(dep):
    for k in range(width):known[2*i,k]=solved[2*cp[j],k];known[2*i+1,k]=solved[2*cp[j]+1,k]
   right-=previous*known
  progress('exact-Dixon-original-minor-block',Block=bi,Blocks=len(blocks),Rank=r,BlockOrder=n,FreeColumns=width)
  value=left.solve(right,algorithm='dixon') if width else fmpq_mat(2*n,0)
  assert not width or left*value==right
  for i,j in enumerate(cols):
   for k in range(width):solved[2*cp[j],k]=value[2*i,k];solved[2*cp[j]+1,k]=value[2*i+1,k]
  del left,right,previous,value
 # Parameterization z_p = X z_f. Replay A_p X + A_f = 0 for
 # *all* original rows, including rows not selected at the split prime.
 den=[];xa=fmpz_mat(r,width);xb=fmpz_mat(r,width)
 for k in range(width):
  d=1
  for i in range(2*r):d=math.lcm(d,int(solved[i,k].denominator))
  den.append(d)
  for i in range(r):xa[i,k]=int(solved[2*i,k]*d);xb[i,k]=int(solved[2*i+1,k]*d)
 del solved
 progress('integer-replay-all-original-joint-rows',Rank=r,Rows=len(rows),FreeColumns=width)
 for start in range(0,len(rows),32):
  chunk=rows[start:start+32];aa=fmpz_mat(len(chunk),r);ab=fmpz_mat(len(chunk),r);rhs_a=fmpz_mat(len(chunk),width);rhs_b=fmpz_mat(len(chunk),width)
  for i,row in enumerate(chunk):
   d=1
   for q in row.values():
    for v in q:d=math.lcm(d,v.denominator)
   for j,(a,b) in row.items():
    if j in cp:aa[i,cp[j]]=int(a*d);ab[i,cp[j]]=int(b*d)
    else:rhs_a[i,fp[j]]=-int(a*d)*den[fp[j]];rhs_b[i,fp[j]]=-int(b*d)*den[fp[j]]
  ac=aa*xa;bd=ab*xb;cross=(aa+ab)*(xa+xb)
  if ac+2*bd!=rhs_a or cross-ac-bd!=rhs_b:
   raise ArithmeticError('Scheduling prime lost an exact row: retain all rows and retry with a new prime')
  progress('integer-replay-all-original-joint-rows',Completed=min(start+32,len(rows)),Rows=len(rows),Rank=r)
 basis=[]
 for i,j in enumerate(pivots):
  row={j:ONE}
  for k,f in enumerate(free):
   q=(-F(int(xa[i,k]),den[k]),-F(int(xb[i,k]),den[k]))
   if q!=ZERO:row[f]=q
  basis.append(row)
 return basis,dict(Passed=True,Rank=r,AllInputRowsReplayed=True,NonzeroOriginalInputMinor=plan,
  ExactRationalDixon=True,FullIntegerReplay=True,NoFloatingPointArithmetic=True,
  DenominatorsExtractedAfterPublicRationalSolve=True,OriginalInputRows=len(rows),
  PivotMinorTriangularBlocks=len(blocks),PivotMinorBlockOrders=[len(b['Columns']) for b in blocks])
