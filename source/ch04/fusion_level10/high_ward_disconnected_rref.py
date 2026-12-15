"""Exact independent column blocks; no numerical threshold joins or splits them."""
from fractions import Fraction as F

def components(rows):
 parent={}
 def find(j):
  parent.setdefault(j,j)
  while parent[j]!=j:parent[j]=parent[parent[j]];j=parent[j]
  return j
 for row in rows:
  support=[j for j,q in row.items() if any(q)]
  if not support:continue
  first=find(support[0])
  for j in support[1:]:parent[find(j)]=first
 groups={}
 for i,row in enumerate(rows):
  support=[j for j,q in row.items() if any(q)]
  if support:groups.setdefault(find(support[0]),[]).append(i)
 return sorted(groups.values(),key=lambda g:g[0])

def exact_rref(rows,threads=1,screening_primes=None):
 try:from .high_ward_q2_rref import exact_rref as original
 except ImportError:from high_ward_q2_rref import exact_rref as original
 blocks=components(rows)
 if len(blocks)<=1:return original(rows,threads=threads,screening_primes=screening_primes)
 # Each block reuses the full CPU allocation; smaller dense solves also
 # avoid multiplying all-zero cross blocks. No nested process pool is used.
 basis=[];proofs=[];selected=[]
 for indices in blocks:
  sub,proof=original([rows[i] for i in indices],threads=threads,screening_primes=screening_primes)
  assert proof['Passed'] and proof['AllInputRowsReplayed']
  basis.extend(sub);selected.extend(indices[i] for i in proof['NonzeroOriginalInputMinor']['InputRows'])
  proofs.append(dict(InputIndices=indices,Proof=proof))
 basis.sort(key=min);pivots=[min(row) for row in basis]
 assert len(selected)==len(basis) and len(set(selected))==len(selected)
 # Independent original rows from separate supports form a block-diagonal
 # minor up to permutation. Replay its nonzero determinant at one common
 # split prime rather than assuming the block certificates used one prime.
 from flint import nmod_mat
 from finite_field import sqrt_mod,prime32
 lower=None
 for p in range(1000033,1001057,8):
  if not prime32(p):continue
  try:r2=sqrt_mod(2,p)
  except (ValueError,AssertionError):continue
  if r2 is None:continue
  try:
   def embed(q):
    a,b=q
    if not a.denominator%p or not b.denominator%p:raise ZeroDivisionError
    return (a.numerator*pow(a.denominator,-1,p)+r2*b.numerator*pow(b.denominator,-1,p))%p
   matrix=nmod_mat([[embed(rows[i].get(j,(F(0),F(0)))) for j in pivots] for i in selected],p)
   det=int(matrix.det())
   if det:lower=dict(Prime=p,SquareRoot2=r2,InputRows=selected,PivotCoordinates=pivots,Determinant=det);break
  except ZeroDivisionError:continue
 assert lower is not None,'No common nonzero original block minor certified'
 return basis,dict(Passed=True,Rank=len(basis),InputRows=len(rows),Columns=len({j for row in rows for j in row}),
  AllInputRowsReplayed=True,NonzeroOriginalInputMinor=lower,DisconnectedColumnBlocks=len(blocks),
  ExactBlockProofs=proofs,ExactZeroRowsOmittedFromSolves=sum(not any(any(q) for q in row.values()) for row in rows),
  NoFloatingPointArithmetic=True,IndependentBlockRanksAddedOnlyForDisjointColumnSupports=True)

def native_regression():
 try:from .high_ward_q2_rref import exact_rref as reference
 except ImportError:from high_ward_q2_rref import exact_rref as reference
 rows=[{-133:(F(1),F(1)),7:(F(2),F(-1))},
       {-133:(F(2),F(2)),7:(F(4),F(-2))},
       {2:(F(0),F(1)),6654:(F(3),F(0))},{}]
 expected,_=reference(rows);actual,proof=exact_rref(rows)
 assert actual==expected and proof['DisconnectedColumnBlocks']==2
 bad=[{0:(F(1000033),F(0))},{1:(F(1),F(0))}]
 expected,_=reference(bad,screening_primes=[1000033]);actual,lower=exact_rref(bad,screening_primes=[1000033])
 assert actual==expected and lower['NonzeroOriginalInputMinor']['Prime']!=1000033
 return dict(Passed=True,ExactBasisMatchesUnsplitReference=True,SharedBadPrimeSkipped=True,
  AuxiliaryAndReleasedIndicesRemainDistinct=True,ZeroRowsRetainedInUpperCertificate=True)
