"""Exact partial-chart substitution and certified common-kernel compression."""
import gzip,json,random,re

def open_text(path):
 return gzip.open(path,'rt') if str(path).endswith('.gz') else open(path,'r',encoding='utf-8')

def array_items(path,key):
 """Stream one JSON array; retain neither the whole chart nor its witnesses."""
 decoder=json.JSONDecoder();buffer='';position=0;started=False
 with open_text(path) as stream:
  while True:
   if not started:
    match=re.search('"'+re.escape(key)+'"'+r'\s*:\s*\[',buffer)
    if match:position=match.end();started=True
   if started:
    while True:
     while position<len(buffer) and buffer[position] in ' \t\r\n,':position+=1
     if position<len(buffer) and buffer[position]==']':return
     try:value,end=decoder.raw_decode(buffer,position)
     except ValueError:break
     yield value;position=end
    buffer=buffer[position:];position=0
   chunk=stream.read(1024**2)
   if not chunk:raise ValueError('Missing or incomplete array '+key)
   buffer+=chunk
   assert len(buffer)<=128*1024**2,'A single JSON record exceeded the streaming bound'

class Quadratic:
 def __init__(self,rational):
  self.F=rational;self.ZERO=(rational(0),rational(0));self.ONE=(rational(1),rational(0))
 def parse(self,q):return tuple(self.F(str(a)) for a in q)
 def serial(self,q):return list(map(str,q))
 def add(self,a,b):return a[0]+b[0],a[1]+b[1]
 def neg(self,a):return -a[0],-a[1]
 def mul(self,a,b):return a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0]
 def scale(self,a,s):return a[0]*s,a[1]*s
 def accumulate(self,row,k,q):
  value=self.add(row.get(k,self.ZERO),q)
  if value==self.ZERO:row.pop(k,None)
  else:row[k]=value

class AffineChart:
 def __init__(self,old_variables,free,pivot_rows,constant_column,radius_column,Q):
  self.Q=Q;self.old_variables=old_variables;self.variables=len(free);self.radius=self.variables+1
  self.position={j:i+1 for i,j in enumerate(free)}
  self.replacement={j:{i+1:Q.ONE} for i,j in enumerate(free)};pivots=[]
  for raw in pivot_rows:
   row={j:Q.parse(q) for j,q in raw};p=min(row);assert row[p]==Q.ONE and p not in self.replacement
   out={}
   for j,q in row.items():
    if j==p:continue
    key=0 if j==constant_column else self.radius if j==radius_column else self.position[j]
    Q.accumulate(out,key,Q.neg(q))
   self.replacement[p]=out;pivots.append(p)
  assert set(self.replacement)==set(range(1,old_variables+1))
  self.pivots=pivots
  self.groups=None
 def prepare_batches(self):
  from flint import fmpq_mat,fmpq
  parent={p:p for p in self.pivots}
  def root(p):
   while parent[p]!=p:parent[p]=parent[parent[p]];p=parent[p]
   return p
  owners={}
  for p in self.pivots:
   for k in self.replacement[p]:
    if k in (0,self.radius):continue
    if k in owners:parent[root(p)]=root(owners[k])
    else:owners[k]=p
  components={}
  for p in self.pivots:components.setdefault(root(p),[]).append(p)
  self.groups=[]
  for pivots in components.values():
   targets=sorted({k for p in pivots for k in self.replacement[p]});index={k:i for i,k in enumerate(targets)}
   if not targets:continue
   right=fmpq_mat(2*len(pivots),len(targets))
   for i,p in enumerate(pivots):
    for k,q in self.replacement[p].items():
     right[2*i,index[k]]=fmpq(str(q[0]));right[2*i+1,index[k]]=fmpq(str(q[1]))
   self.groups.append((pivots,targets,right))
 def substitute_batch(self,batch,baseline_radius):
  from flint import fmpq_mat,fmpq
  if self.groups is None:self.prepare_batches()
  Q=self.Q;out=[];pivot_data=[]
  for original,parameter in batch:
   row={};active={}
   for k,raw in original:
    q=Q.parse(raw)
    if k==0:Q.accumulate(row,0,q)
    elif k in self.position:Q.accumulate(row,self.position[k],q)
    else:
     assert k in self.replacement,'Unexpected artificial variable';active[k]=q
   if parameter!=Q.ZERO:
    Q.accumulate(row,0,Q.scale(parameter,-baseline_radius));Q.accumulate(row,self.radius,parameter)
   out.append(row);pivot_data.append(active)
  for pivots,targets,right in self.groups:
   if not any(set(pivots).intersection(row) for row in pivot_data):continue
   left=fmpq_mat(2*len(batch),2*len(pivots))
   for i,row in enumerate(pivot_data):
    for j,p in enumerate(pivots):
     a,b=row.get(p,Q.ZERO)
     if a:left[2*i,2*j]=fmpq(str(a));left[2*i+1,2*j+1]=fmpq(str(a))
     if b:left[2*i,2*j+1]=fmpq(str(2*b));left[2*i+1,2*j]=fmpq(str(b))
   product=left*right
   for i,row in enumerate(out):
    for j,k in enumerate(targets):Q.accumulate(row,k,Q.parse([product[2*i,j],product[2*i+1,j]]))
  return out
 def substitute(self,original,parameter,baseline_radius):
  Q=self.Q;out={}
  for k,raw in original:
   q=Q.parse(raw)
   if k==0:Q.accumulate(out,0,q)
   else:
    assert 1<=k<=self.old_variables,'An artificial solver variable entered the physical pencil'
    for j,c in self.replacement[k].items():Q.accumulate(out,j,Q.mul(q,c))
  if parameter!=Q.ZERO:
   Q.accumulate(out,0,Q.scale(parameter,-baseline_radius));Q.accumulate(out,self.radius,parameter)
  return out
 def at_point(self,row,radius):
  out=dict(row);q=out.pop(self.radius,self.Q.ZERO);self.Q.accumulate(out,0,self.Q.scale(q,radius));return out
 def old_point(self,new,radius):
  values={0:self.Q.ONE,self.radius:(radius,self.Q.F(0)),**new};out={}
  for j,row in self.replacement.items():
   q=self.Q.ZERO
   for k,c in row.items():q=self.Q.add(q,self.Q.mul(c,values[k]))
   out[j]=q
  return out

def aggregate(order,entries,Q,seed,variables):
 rng=random.Random(seed);weights=[Q.F(1)]+[Q.F(rng.randrange(1,48)) for _ in range(variables)]
 matrix=[[Q.ZERO]*order for _ in range(order)]
 for i,j,row in entries():
  value=Q.ZERO
  for k,q in row.items():value=Q.add(value,Q.scale(q,weights[k]))
  matrix[i][j]=value;matrix[j][i]=value
 return matrix

def exact_kernel(matrices,Q):
 from flint import fmpq_mat,fmpq
 n=len(matrices[0]);left=fmpq_mat(2*n*len(matrices),2*n)
 for b,matrix in enumerate(matrices):
  for i,row in enumerate(matrix):
   for j,(a,c) in enumerate(row):
    left[2*(b*n+i),2*j]=fmpq(str(a));left[2*(b*n+i),2*j+1]=fmpq(str(2*c))
    left[2*(b*n+i)+1,2*j]=fmpq(str(c));left[2*(b*n+i)+1,2*j+1]=fmpq(str(a))
 reduced,rank=left.rref();assert rank%2==0
 pivots=[next(j for j in range(2*n) if reduced[i,j]) for i in range(rank)]
 assert all(pivots[2*i]%2==0 and pivots[2*i+1]==pivots[2*i]+1 for i in range(rank//2))
 kept=[j//2 for j in pivots[::2]];free=[j for j in range(n) if j not in set(kept)];columns=[]
 for f in free:
  column=[Q.ZERO]*n;column[f]=Q.ONE
  for i,p in enumerate(kept):column[p]=Q.parse([-reduced[2*i,2*f],-reduced[2*i+1,2*f]])
  columns.append(column)
 for matrix in matrices:
  for column in columns:
   for row in matrix:
    value=Q.ZERO
    for a,b in zip(row,column):value=Q.add(value,Q.mul(a,b))
    assert value==Q.ZERO,'Exact generic-kernel replay'
 return columns,kept

def annihilates(entries,columns,order,Q):
 for column in columns:
  residual=[{} for _ in range(order)]
  for i,j,row in entries():
   for k,q in row.items():
    if column[j]!=Q.ZERO:Q.accumulate(residual[i],k,Q.mul(q,column[j]))
    if i!=j and column[i]!=Q.ZERO:Q.accumulate(residual[j],k,Q.mul(q,column[i]))
  if any(residual):return False
 return True

def common_kernel(order,entries,Q,variables,seed,initial_matrix=None):
 from flint import nmod_mat
 from finite_field import sqrt_mod
 matrices=[]
 for attempt in range(4):
  matrix=initial_matrix if attempt==0 and initial_matrix is not None else aggregate(order,entries,Q,seed+attempt,variables);matrices.append(matrix)
  for p in (1000033,1000081):
   try:
    root=sqrt_mod(2,p)
    def residue(q):
     a,b=q
     def rational(v):
      from fractions import Fraction
      v=Fraction(str(v))
      if v.denominator%p==0:raise ZeroDivisionError
      return v.numerator*pow(v.denominator,-1,p)%p
     return (rational(a)+root*rational(b))%p
    determinant=int(nmod_mat([[residue(q) for q in row] for row in matrix],p).det())
    if determinant:return [],list(range(order)),dict(Passed=True,CommonKernelDimension=0,
      Method='nonzero-exact-modular-generic-determinant',Prime=p,Sqrt2Residue=root,
      Determinant=determinant,Seed=seed+attempt,AllAffineCoefficientsIncluded=True)
   except ZeroDivisionError:continue
  columns,kept=exact_kernel(matrices,Q)
  if annihilates(entries,columns,order,Q):
   return columns,kept,dict(Passed=True,CommonKernelDimension=len(columns),
    Method='faithful-rational-kernel-and-all-affine-coefficient-replay',GenericMatrices=len(matrices),
    Seeds=list(range(seed,seed+attempt+1)),AllAffineCoefficientsIncluded=True,
    AllAffineCoefficientKernelActionsExactlyZero=True,PrincipalSubmatrixCompressionExactlyEquivalent=True)
 raise RuntimeError('Common-kernel certificate incomplete; no solver input released')
