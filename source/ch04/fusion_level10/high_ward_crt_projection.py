"""Adaptive modular Q4 projection with unused-prime and exact full replay.

No fixed number of primes is treated as sufficient. A reconstructed answer
is returned only after every original M*c=v equation has replayed exactly.
Modular inverse matrices are reused for all RHS columns and target batches.
"""
import hashlib,json,math,time
from collections import OrderedDict
from fractions import Fraction
try:
 from .high_ward_modular_left import FourSplitField
 from .high_ward_q4_linear import row_column_gauges,faithful
except ImportError:
 from high_ward_modular_left import FourSplitField
 from high_ward_q4_linear import row_column_gauges,faithful

def rational_reconstruct(a,m):
 a%=m
 if not a:return Fraction(0)
 limit=math.isqrt(m//2);u,v=m,a;t0,t1=0,1
 while abs(v)>limit:
  q=u//v;u,v=v,u-q*v;t0,t1=t1,t0-q*t1
 if t1<0:v,t1=-v,-t1
 if not (0<t1<=limit and abs(v)<=limit and math.gcd(v,t1)==1 and (a*t1-v)%m==0):return None
 return Fraction(v,t1)

def merge_residues(previous,modulus,values,prime):
 assert len(previous)==len(values) and math.gcd(modulus,prime)==1
 inverse=pow(modulus,-1,prime)
 return [a+modulus*((b-a)%prime*inverse%prime) for a,b in zip(previous,values)],modulus*prime

def prime64(n):
 """Deterministic Miller--Rabin test restricted to unsigned 64-bit inputs."""
 assert 0<=n<2**64
 if n<2:return False
 for p in (2,3,5,7,11,13,17,19,23,29,31,37):
  if n%p==0:return n==p
 d=n-1;s=0
 while d%2==0:d//=2;s+=1
 for a in (2,325,9375,28178,450775,9780504,1795265022):
  a%=n
  if not a:continue
  x=pow(a,d,n)
  if x in (1,n-1):continue
  for _ in range(s-1):
   x=x*x%n
   if x==n-1:break
  else:return False
 return True

def split_primes():
 p=2**60+1
 while p<2**64:
  if prime64(p):yield p
  p+=8
 raise RuntimeError('The split-prime search exhausted the 64-bit range')

class InverseCache:
 def __init__(self,limit_bytes=384*1024**2):self.entries=OrderedDict();self.bytes=0;self.limit=limit_bytes;self.hits=0;self.misses=0
 def get(self,key,matrix):
  if key in self.entries:
   inverse,size=self.entries.pop(key);self.entries[key]=(inverse,size);self.hits+=1;return inverse
  inverse=matrix.inv();product=matrix*inverse
  assert all(int(product[i,j])==int(i==j) for i in range(matrix.nrows()) for j in range(matrix.ncols())),'Modular inverse replay'
  size=8*matrix.nrows()*matrix.ncols();self.misses+=1
  while self.entries and self.bytes+size>self.limit:
   _,(_,old)=self.entries.popitem(last=False);self.bytes-=old
  if size<=self.limit:self.entries[key]=(inverse,size);self.bytes+=size
  return inverse

class MatrixPlan:
 def __init__(self,matrix,Q,cache=None):
  self.matrix=matrix;self.Q=Q;self.n=len(matrix);assert self.n and all(len(row)==self.n for row in matrix)
  self.key=hashlib.sha256(json.dumps([[list(map(str,q)) for q in row] for row in matrix],separators=(',',':')).encode()).hexdigest()
  self.cache=cache or InverseCache();self.gauges=row_column_gauges(matrix)
  if self.gauges:
   rows,cols=self.gauges;gamma=[Q.parse([str(int(i==j)) for i in range(4)]) for j in range(4)]
   half=Fraction(1,2);inverse=[gamma[0],Q.scale(gamma[1],half),Q.neg(gamma[2]),Q.scale(gamma[3],-half)]
   self.row_inverse=[inverse[i] for i in rows];self.col_inverse=[inverse[i] for i in cols]
   self.rational=[]
   for i,row in enumerate(matrix):
    values=[]
    for j,q in enumerate(row):
     value=Q.mul(self.row_inverse[i],Q.mul(q,self.col_inverse[j]));assert not any(value[1:]);values.append(value[0])
    self.rational.append(values)
 def solve(self,columns,field):
  from flint import nmod_mat
  n=self.n;count=len(columns);p=field.p;assert count and all(len(col)==n for col in columns)
  embeddings=[[field.parse(q) for q in col] for col in columns]
  if self.gauges:
   left=nmod_mat([[field.rational(q) for q in row] for row in self.rational],p)
   inverse=self.cache.get((self.key,p,'gauged-rational'),left)
   row_factors=[field.parse(q) for q in self.row_inverse];col_factors=[field.parse(q) for q in self.col_inverse]
   rhs=nmod_mat([[embeddings[k][i][u]*row_factors[i][u]%p for k in range(count) for u in range(4)] for i in range(n)],p)
   result=inverse*rhs
   return [[field.coefficients(tuple(int(result[i,4*k+u])*col_factors[i][u]%p for u in range(4))) for i in range(n)] for k in range(count)]
  matrix=[[field.parse(q) for q in row] for row in self.matrix];solutions=[]
  for u in range(4):
   left=nmod_mat([[q[u] for q in row] for row in matrix],p)
   inverse=self.cache.get((self.key,p,u),left);rhs=nmod_mat([[embeddings[k][i][u] for k in range(count)] for i in range(n)],p)
   solutions.append(inverse*rhs)
  return [[field.coefficients(tuple(int(solutions[u][i,k]) for u in range(4))) for i in range(n)] for k in range(count)]
 def exact_replay(self,columns,solutions):
  from flint import fmpq,fmpq_mat
  n=self.n;rhs=fmpq_mat(4*n,len(columns));solution=fmpq_mat(4*n,len(columns))
  for k,col in enumerate(columns):
   for i,q in enumerate(col):
    for u,a in enumerate(q):rhs[4*i+u,k]=fmpq(str(a))
   for i,q in enumerate(solutions[k]):
    for u,a in enumerate(q):solution[4*i+u,k]=fmpq(str(a))
  return faithful(self.matrix)*solution==rhs

def flatten(solutions):return [int(a) for state in solutions for column in state for q in column for a in q]
def unpack(values,plans,counts,Q):
 position=0;out=[]
 for plan,count in zip(plans,counts):
  columns=[]
  for k in range(count):
   col=[]
   for i in range(plan.n):col.append(Q.parse([str(x) for x in values[position:position+4]]));position+=4
   columns.append(col)
  out.append(columns)
 assert position==len(values);return out

def project_batch(matrices,provider,exact_provider,Q,*,prime_iterator=None,cache=None,progress=lambda *a,**k:None,max_primes=256):
 """Providers return one list of RHS columns for each original matrix.

 The exact provider runs once at final certification, not inside each prime.
 Its cost is measured separately; no end-to-end speedup is assumed.
 """
 from finite_field import sqrt_mod
 start=time.monotonic();cache=cache or InverseCache();plans=[MatrixPlan(m,Q,cache) for m in matrices]
 primes=iter(prime_iterator if prime_iterator is not None else split_primes());modulus=1;crt=None;used=[];skipped=[];counts=None;exact=None;exact_seconds=None;rejected=[]
 for attempt in range(max_primes):
  p=next(primes);field=FourSplitField(p,sqrt_mod(2,p),sqrt_mod(-1,p))
  try:
   progress('modular-left-coefficients-and-batched-solves',Prime=p,CRTPrimes=len(used),ModulusBits=modulus.bit_length())
   rhs=provider(field);current_counts=[len(c) for c in rhs];assert len(rhs)==len(plans)
   if counts is None:counts=current_counts
   else:assert current_counts==counts
   solved=[plan.solve(columns,field) for plan,columns in zip(plans,rhs)];residues=flatten(solved)
  except ZeroDivisionError as error:
   skipped.append(dict(Prime=p,Reason=str(error)));continue
  finally:field.clear()
  if crt is not None:
   reconstructed={};missing=False
   for a in set(crt):
    q=rational_reconstruct(a,modulus)
    if q is None:missing=True;break
    reconstructed[a]=q
   if not missing:
    candidate=[reconstructed[a] for a in crt]
    if all(q.denominator%p and q.numerator*pow(q.denominator,-1,p)%p==r for q,r in zip(candidate,residues)):
     solutions=unpack(candidate,plans,counts,Q)
     if exact is None:
      t=time.monotonic();exact=exact_provider();exact_seconds=time.monotonic()-t
     assert len(exact)==len(plans) and [len(c) for c in exact]==counts
     progress('replaying-all-original-left-projection-equations',CRTPrimes=len(used),UnusedPrime=p)
     if all(plan.exact_replay(columns,solution) for plan,columns,solution in zip(plans,exact,solutions)):
      proof=dict(Passed=True,Backend='four-split-modular-CRT',Matrices=len(plans),Orders=[plan.n for plan in plans],RightHandSides=counts,
        MatrixSHA256=[plan.key for plan in plans],AllFourFieldPartsReconstructed=True,PhysicalAdjointPreserved=True,
        CRTPrimes=used,CRTModulusBits=modulus.bit_length(),UnusedPrime=p,UnusedPrimePassed=True,
        AllCharacteristicZeroEquationsReplayed=True,ExactRHSProviderCalls=1,ExactRHSVerificationSeconds=exact_seconds,
        SkippedPrimes=skipped,RejectedCandidates=rejected,FixedPrimeBudgetAssumedSufficient=False,
        InverseCacheHits=cache.hits,InverseCacheMisses=cache.misses,MaximumNumeratorBits=max(abs(q.numerator).bit_length() for q in candidate),
        MaximumDenominatorBits=max(q.denominator.bit_length() for q in candidate),EndToEndSpeedupClaimed=False,Seconds=time.monotonic()-start)
      return solutions,proof
     rejected.append(dict(Primes=list(used),HoldoutPrime=p,Reason='full characteristic-zero replay failed'))
    else:rejected.append(dict(Primes=list(used),HoldoutPrime=p,Reason='unused-prime mismatch'))
  if crt is None:crt=residues;modulus=p
  else:crt,modulus=merge_residues(crt,modulus,residues,p)
  used.append(p)
 raise RuntimeError('Adaptive CRT budget exhausted; no projected equation was released')
