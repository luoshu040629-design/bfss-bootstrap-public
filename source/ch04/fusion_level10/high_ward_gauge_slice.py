"""Certify a sparse X slice by the actual SU(3) x Spin(9) orbit Jacobian.

A dimension count is not used as a certificate. A nonzero 44x44 minor at
an explicitly supported point proves the rational slice map is dominant
in characteristic zero. It does not certify a point-interpolation solve.
"""
import hashlib,json,random
from fractions import Fraction

def reduce_vector(values,basis,prime):
 out=list(values)
 for pivot,row in sorted(basis.items()):
  factor=out[pivot]
  if factor:out=[(a-factor*b)%prime for a,b in zip(out,row)]
 pivot=next((i for i,a in enumerate(out) if a),None)
 if pivot is None:return False
 inverse=pow(out[pivot],-1,prime);basis[pivot]=[a*inverse%prime for a in out];return True

def lie_closure(seed,dimension,prime):
 import sympy as sp
 matrices=[];words=[];basis={}
 def add(matrix,word):
  values=[]
  for q in matrix:
   q=Fraction(str(q));assert q.denominator%prime;values.append(q.numerator*pow(q.denominator,-1,prime)%prime)
  if reduce_vector(values,basis,prime):matrices.append(matrix);words.append(word)
 for i,matrix in enumerate(seed):add(matrix,['seed',i])
 cursor=0
 while cursor<len(matrices) and len(matrices)<dimension:
  right=matrices[cursor]
  for i,left in enumerate(seed):
   add(left*right-right*left,['commutator',i,cursor])
   if len(matrices)==dimension:break
  cursor+=1
 assert len(matrices)==dimension,('Incomplete frozen Lie action',len(matrices),dimension)
 return matrices,words

def component_generators(action,prime):
 import sympy as sp
 color=[];spin=[]
 for name in ['raise','lower']:
  for r in range(6):
   raw=action[name][r]['x'];n=8 if r<2 else 9;matrix=sp.zeros(n)
   for c in range(8):
    for s in range(9):
     for target,q in raw.get(9*c+s,[]):
      assert not q[1];ct,st=divmod(target,9)
      if r<2:
       assert st==s
       if s==0:matrix[ct,c]=sp.Rational(q[0].numerator,q[0].denominator)
       else:assert matrix[ct,c]==sp.Rational(q[0].numerator,q[0].denominator)
      else:
       assert ct==c
       if c==0:matrix[st,s]=sp.Rational(q[0].numerator,q[0].denominator)
       else:assert matrix[st,s]==sp.Rational(q[0].numerator,q[0].denominator)
   (color if r<2 else spin).append(matrix)
   for c in range(8):
    for s in range(9):
     expected=({9*t+s:matrix[t,c] for t in range(8) if matrix[t,c]} if r<2 else {9*c+t:matrix[t,s] for t in range(9) if matrix[t,s]})
     actual={t:sp.Rational(q[0].numerator,q[0].denominator) for t,q in raw.get(9*c+s,[]) if q[0]}
     assert actual==expected,'Frozen action does not factor as the declared tensor product'
 color,cwords=lie_closure(color,8,prime);spin,swords=lie_closure(spin,36,prime)
 return color,spin,dict(ColorWords=cwords,SpinWords=swords)

def tangent_jacobian(point,color,spin):
 # Frozen derivations act on coordinate functions, hence transpose action.
 rows=[]
 for index in range(72):
  c,s=divmod(index,9)
  rows.append([sum(matrix[t,c]*point[9*t+s] for t in range(8)) for matrix in color]+
   [sum(matrix[t,s]*point[9*c+t] for t in range(9)) for matrix in spin])
 return rows

def determinant_mod(rows,prime):
 n=len(rows);assert all(len(row)==n for row in rows);work=[]
 for row in rows:
  out=[]
  for q in row:
   q=Fraction(str(q));assert q.denominator%prime;out.append(q.numerator*pow(q.denominator,-1,prime)%prime)
  work.append(out)
 determinant=1
 for j in range(n):
  pivot=next((i for i in range(j,n) if work[i][j]),None)
  if pivot is None:return 0
  if pivot!=j:work[pivot],work[j]=work[j],work[pivot];determinant=-determinant
  value=work[j][j];determinant=determinant*value%prime;inverse=pow(value,-1,prime)
  for i in range(j+1,n):
   factor=work[i][j]*inverse%prime
   if factor:
    for k in range(j+1,n):work[i][k]=(work[i][k]-factor*work[j][k])%prime
    work[i][j]=0
 return determinant%prime

def certify(action,prime=1000033,attempts=2000):
 return certify_cartesian(action,prime=prime,attempts=min(attempts,200))

def exterior_rank_required(source_grades,action_grades):
 return max([g[2] for g in source_grades]+[target[2] for grade in source_grades for target in action_grades(grade,third=True)])

def real_coordinate_change(bar,factors):
 import sympy as sp
 n=len(bar);rows=[];seen=set();C=sp.zeros(n)
 for i,j in enumerate(bar):C[i,j]=factors[i]
 for i,j in enumerate(bar):
  if i in seen:continue
  if i==j:
   assert factors[i] in [1,-1];row=[0]*n;row[i]=1 if factors[i]==1 else sp.I;rows.append(row);seen.add(i)
  else:
   assert bar[j]==i and factors[i]*factors[j]==1
   first=[0]*n;second=[0]*n;first[i]=1;first[j]=factors[i];second[i]=sp.I;second[j]=-sp.I*factors[i]
   rows.extend([first,second]);seen.update([i,j])
 T=sp.Matrix(rows);assert T.det()!=0 and T.conjugate()*C==T
 return T

def certify_cartesian(action,prime=1000033,attempts=200):
 """Use a certified Hermitian coordinate change, not zeros in the weight basis."""
 import sympy as sp
 try:from .finite_field import sqrt_mod
 except ImportError:from finite_field import sqrt_mod
 color,spin,words=component_generators(action,prime);data=action['x'];bar=data['bar'];conj=[q[0] for q in data['conj']]
 cbar=[bar[9*c+8]//9 for c in range(8)];sbar=[bar[9*6+s]%9 for s in range(9)]
 cf=[conj[9*c+8] for c in range(8)];sf=[conj[9*6+s]/cf[6] for s in range(9)]
 assert all(bar[9*c+s]==9*cbar[c]+sbar[s] and conj[9*c+s]==cf[c]*sf[s] for c in range(8) for s in range(9))
 Tc=real_coordinate_change(cbar,cf);Ts=real_coordinate_change(sbar,sf);Ci=Tc.inv();Si=Ts.inv();ip=sqrt_mod(-1,prime)
 cg=[Ci.T*m*Tc.T for m in color];sg=[Si.T*m*Ts.T for m in spin]
 def embed(q):
  real,imag=map(lambda a:Fraction(str(a)),sp.expand(q).as_real_imag())
  assert real.denominator%prime and imag.denominator%prime
  return (real.numerator*pow(real.denominator,-1,prime)+ip*imag.numerator*pow(imag.denominator,-1,prime))%prime
 cfp=[[[embed(m[i,j]) for j in range(8)] for i in range(8)] for m in cg]
 sfp=[[[embed(m[i,j]) for j in range(9)] for i in range(9)] for m in sg]
 rng=random.Random(61920261211)
 for attempt in range(attempts):
  support=sorted(rng.sample(range(72),28));chosen=set(support);zeros=[i for i in range(72) if i not in chosen]
  point=[rng.randrange(1,101) if i in chosen else 0 for i in range(72)];normal=[]
  for index in zeros:
   c,s=divmod(index,9)
   normal.append([sum(m[t][c]*point[9*t+s] for t in range(8))%prime for m in cfp]+
    [sum(m[t][s]*point[9*c+t] for t in range(9))%prime for m in sfp])
  det=determinant_mod(normal,prime)
  if not det:continue
  Y=sp.Matrix(8,9,point);X=Ci*Y*Si.T;weight_nonzero=sum(bool(sp.simplify(x)) for x in X)
  return dict(Passed=True,CoordinateConvention='certified Hermitian Cartesian coordinates',Coordinates=72,AllowedCartesianXCoordinates=28,
   Support=support,FixedZeroCartesianXCoordinates=zeros,CartesianPoint=point,
   CartesianFromWeightColor=[[str(x) for x in row] for row in Tc.tolist()],CartesianFromWeightSpin=[[str(x) for x in row] for row in Ts.tolist()],
   PhysicalAdjointRealityExactlyVerified=True,WeightBasisNonzeroXCoordinatesAtWitness=weight_nonzero,
   OrbitJacobianOrder=44,ColorLieDimension=8,SpinLieDimension=36,Prime=prime,ImaginaryRoot=ip,NonzeroDeterminant=det,
   Attempts=attempt+1,LieWords=words,ComplexifiedOrbitSliceDominantInCharacteristicZero=True,DimensionCountAloneUsed=False,
   PCoordinatesRemainUnrestricted=True,FermionicVariablesNotDiscarded=True,PointProjectionProductionEnabled=False,
   ExactInterpolationAndAllFieldEmbeddingsStillRequired=True,UniformMonomialPruningFractionClaimed=False,
   WeightCoordinateZeroSliceObstruction='Six Cartan directions preserve every weight-coordinate zero mask; a Cartesian change is essential')
 raise RuntimeError('No transverse Cartesian slice found; point backend remains disabled')
