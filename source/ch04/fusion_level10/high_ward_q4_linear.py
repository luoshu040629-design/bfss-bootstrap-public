"""Faithful characteristic-zero linear algebra over Q(i,sqrt(2))."""

def field_half(Q):
 # Keep scalar multiplication inside the chosen rational implementation.
 # Python Fraction and FLINT fmpq do not support mixed multiplication.
 return Q.parse(['1/2','0','0','0'])[0]

def block_entries(matrix):
 for i,row in enumerate(matrix):
  for j,q in enumerate(row):
   for u,a in enumerate(q):
    if not a:continue
    for v in range(4):
     ip=u//2+v//2;rp=u%2+v%2;target=2*(ip%2)+rp%2
     yield 4*i+target,4*j+v,a*((-1)**(ip//2)*2**(rp//2))

def faithful(matrix):
 from flint import fmpq,fmpq_mat
 rows=len(matrix);cols=len(matrix[0]) if rows else 0;out=fmpq_mat(4*rows,4*cols)
 assert all(len(row)==cols for row in matrix)
 for i,j,a in block_entries(matrix):out[i,j]+=fmpq(str(a))
 return out

def solve_columns(matrix,columns,Q):
 from flint import fmpq,fmpq_mat
 n=len(matrix);assert n and all(len(row)==n for row in matrix) and all(len(col)==n for col in columns)
 gauges=row_column_gauges(matrix)
 if gauges is not None:
  rows,cols=gauges
  gamma=[Q.parse([str(int(i==j)) for i in range(4)]) for j in range(4)]
  half=field_half(Q)
  inverse=[gamma[0],Q.scale(gamma[1],half),Q.neg(gamma[2]),Q.scale(gamma[3],-half)]
  rational=fmpq_mat(n,n)
  for i,row in enumerate(matrix):
   for j,q in enumerate(row):
    value=Q.mul(inverse[rows[i]],Q.mul(q,inverse[cols[j]]));assert not any(value[1:])
    rational[i,j]=fmpq(str(value[0]))
  rhs=fmpq_mat(n,4*len(columns))
  for k,col in enumerate(columns):
   for i,q in enumerate(col):
    value=Q.mul(inverse[rows[i]],q)
    for u,a in enumerate(value):rhs[i,4*k+u]=fmpq(str(a))
  solution=rational.solve(rhs);assert rational*solution==rhs
  result=[[Q.mul(inverse[cols[i]],Q.parse([str(solution[i,4*k+u]) for u in range(4)])) for i in range(n)] for k in range(len(columns))]
  return result,dict(Passed=True,RationalSolveOrder=n,RightHandSides=len(columns),
      VerifiedRowGauge=rows,VerifiedColumnGauge=cols,AllCharacteristicZeroEquationsReplayed=True,
      FourCoefficientPartsRemainCoupledByInvertibleGauges=True,NoFloatingPointArithmetic=True)
 left=faithful(matrix);right=fmpq_mat(4*n,len(columns))
 for k,col in enumerate(columns):
  for i,q in enumerate(col):
   for u,a in enumerate(q):right[4*i+u,k]=fmpq(str(a))
 solution=left.solve(right);assert left*solution==right,'Faithful exact Q4 solve residual'
 result=[[Q.parse([str(solution[4*i+u,k]) for u in range(4)]) for i in range(n)] for k in range(len(columns))]
 return result,dict(Passed=True,FaithfulRationalOrder=4*n,RightHandSides=len(columns),
     AllCharacteristicZeroEquationsReplayed=True,NoFloatingPointArithmetic=True)

def row_column_gauges(matrix):
 """Find exact Q4 monomial row/column gauges; never approximate a mixture."""
 n=len(matrix);m=len(matrix[0]) if n else 0;edges=[[] for _ in range(n+m)]
 for i,row in enumerate(matrix):
  for j,q in enumerate(row):
   support=[u for u,a in enumerate(q) if a]
   if len(support)>1:return None
   if support:edges[i].append((n+j,support[0]));edges[n+j].append((i,support[0]))
 values=[None]*(n+m)
 for start in range(n+m):
  if values[start] is not None:continue
  values[start]=0;queue=[start]
  for v in queue:
   for w,k in edges[v]:
    want=values[v]^k
    if values[w] is None:values[w]=want;queue.append(w)
    elif values[w]!=want:return None
 return values[:n],values[n:]

def rows_from_columns(columns):return [list(row) for row in zip(*columns)]

def hermitian_columns(adjoint_columns,Q):
 """Columns of (P+P^dagger)/2 and (P-P^dagger)/(2i)."""
 n=len(adjoint_columns);out=[];descriptions=[];minus_i=Q.parse(['0','0','-1','0']);half=field_half(Q)
 for j,col in enumerate(adjoint_columns):
  unit=[Q.ONE if i==j else Q.ZERO for i in range(n)]
  out.append([Q.scale(Q.add(a,b),half) for a,b in zip(unit,col)])
  descriptions.append(dict(OriginalBasisIndex=j,Part='real'))
  out.append([Q.scale(Q.mul(minus_i,Q.add(a,Q.neg(b))),half) for a,b in zip(unit,col)])
  descriptions.append(dict(OriginalBasisIndex=j,Part='imaginary'))
 return out,descriptions
