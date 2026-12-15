"""Exact adjoint corrections; modular arithmetic only certifies a support minor."""
from functools import lru_cache
class ModularRowBasis:
 def __init__(self,width,prime=1000033,root=95913):
  from flint import nmod_mat
  assert root*root%prime==2;self.width=width;self.prime=prime;self.root=root;self.factory=nmod_mat;self.rows=[];self.items=[];self.null=None;self.skipped=0
  @lru_cache(maxsize=4096)
  def inv(den):
   residue=int(den)%prime
   if not residue:raise ZeroDivisionError('Prime divides coefficient denominator; support scan only')
   return pow(residue,-1,prime)
  self.inverse=inv
 def rational(self,text):
  n,sep,d=text.partition('/');return int(n)%self.prime*(self.inverse(d) if sep else 1)%self.prime
 def vector(self,item):
  out=[0]*self.width;factor=1 if item['I']==item['J'] else 2
  for k,q in item['Coefficients']:
   if k:out[k-1]=factor*(self.rational(q[0])+self.root*self.rational(q[1]))%self.prime
  return out
 def extend(self,items):
  if len(self.rows)==self.width:return 0
  kept=[];vectors=[]
  for item in sorted(items,key=lambda d:(len(d['Coefficients']),d['I']!=d['J'])):
   try:v=self.vector(item)
   except ZeroDivisionError:self.skipped+=1;continue
   if any(v):kept.append(item);vectors.append(v)
  if not vectors:return 0
  m=self.factory(vectors,self.prime);residual=m if self.null is None else m*self.null
  rr,rank=residual.transpose().rref();positions=[next(j for j in range(len(vectors)) if rr[i,j]) for i in range(rank)]
  self.rows.extend(vectors[j] for j in positions);self.items.extend(kept[j] for j in positions)
  reduced,newrank=self.factory(self.rows,self.prime).rref();assert newrank==len(self.rows)
  pivots=[next(j for j in range(self.width) if reduced[i,j]) for i in range(newrank)];free=[j for j in range(self.width) if j not in set(pivots)]
  self.null=self.factory(self.width,len(free),self.prime)
  for c,j in enumerate(free):
   self.null[j,c]=1
   for i,pivot in enumerate(pivots):self.null[pivot,c]=-int(reduced[i,j])%self.prime
  assert self.factory(self.rows,self.prime)*self.null==self.factory(len(self.rows),len(free),self.prime)
  return int(rank)
 def certificate(self):
  assert len(self.rows)==self.width;det=int(self.factory(self.rows,self.prime).det());assert det
  return dict(ExactFullColumnRankCertified=True,Rank=self.width,Prime=self.prime,Sqrt2Residue=self.root,NonzeroMinorDeterminant=det,
   Method='nonzero modular image of a square Q(sqrt2) minor; exact upper rank is the column count',SupportOnlyBadPrimeRowsSkipped=self.skipped)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def scale(a,t):return a[0]*t,a[1]*t
def mul(a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
def solve_corrections(support,right_sides,progress):
 from flint import fmpq,fmpq_mat
 from high_ward_q2_gauged_solve import solve_block
 n=len(support);width=len(right_sides);left=fmpq_mat(2*n,2*n);right=fmpq_mat(2*n,width);rows=[{} for _ in range(n)]
 for j,item in enumerate(support):
  factor=1 if item['I']==item['J'] else 2
  for k,raw in item['Coefficients']:
   if not k:continue
   i=k-1;a,b=(fmpq(q)*factor for q in raw);rows[i][j]=(a,b)
   left[2*i,2*j]=a;left[2*i,2*j+1]=2*b;left[2*i+1,2*j]=b;left[2*i+1,2*j+1]=a
 for point,rhs in enumerate(right_sides):
  assert len(rhs)==n
  for i,q in enumerate(rhs):right[2*i,point]=q[0];right[2*i+1,point]=q[1]
 solution,metadata=solve_block(left,right,rows,list(range(n)),progress,'dual-adjoint-support')
 assert left*solution==right,'Exact original adjoint residual after correction'
 output=[[(solution[2*j,p],solution[2*j+1,p]) for j in range(n)] for p in range(width)]
 for point,rhs in enumerate(right_sides):
  for i,row in enumerate(rows):
   value=(fmpq(0),fmpq(0))
   for j,q in row.items():value=add(value,mul(q,output[point][j]))
   assert value==rhs[i]
 return output,dict(metadata,ExactAdjointEquationsReplayed=n,AllAdjointEquationsReplayedExactly=True)
def corrected_objective(original,positive_scale,support,constants,corrections):
 value=scale(original,positive_scale)
 for item,c0,delta in zip(support,constants,corrections):value=add(value,scale(mul(c0,delta),-1 if item['I']==item['J'] else -2))
 return value
