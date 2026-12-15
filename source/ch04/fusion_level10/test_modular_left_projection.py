"""Independent exact reference tests for the modular left-projection backend."""
import json,tempfile,unittest
from fractions import Fraction as F
from types import SimpleNamespace
from unittest.mock import patch
import sympy as sp
from .test_auxiliary_realification import Q
from .high_ward_modular_left import FourSplitField,RecursiveModularOracle
from .high_ward_crt_projection import rational_reconstruct,merge_residues,MatrixPlan,project_batch,split_primes,prime64
from .high_ward_singlet_boundary_coefficients import SingletBoundaryCoefficients

def sqrtmod(a,p):return min(sp.sqrt_mod(a,p,all_roots=True))
class Nmod:
 def __init__(self,rows,p):self.a=sp.Matrix(rows).applyfunc(lambda q:int(q)%p);self.p=p
 def __getitem__(self,k):return int(self.a[k])%self.p
 def nrows(self):return self.a.rows
 def ncols(self):return self.a.cols
 def inv(self):
  try:return Nmod(self.a.inv_mod(self.p).tolist(),self.p)
  except Exception as e:raise ZeroDivisionError from e
 def __mul__(self,other):return Nmod((self.a*other.a).tolist(),self.p)
class RationalMatrix:
 def __init__(self,*args):self.a=sp.zeros(*args) if len(args)==2 else sp.Matrix(args[0])
 def __setitem__(self,k,v):self.a[k]=sp.Rational(str(v))
 def __getitem__(self,k):return self.a[k]
 def __mul__(self,other):return RationalMatrix(self.a*other.a)
 def __eq__(self,other):return self.a==other.a
FAKE=SimpleNamespace(nmod_mat=Nmod,fmpq=lambda q:sp.Rational(str(q)),fmpq_mat=RationalMatrix)

class ModularLeftTests(unittest.TestCase):
 def test_64_bit_primes_against_independent_reference(self):
  values=[0,1,2,17,341550071728321,3825123056546413051]+list(range(2**60+1,2**60+2000,8))
  for n in values:self.assertEqual(prime64(n),bool(sp.isprime(n)))
  gen=split_primes()
  for _ in range(5):
   p=next(gen);self.assertEqual(p%8,1);self.assertTrue(sp.isprime(p));self.assertGreater(p,2**60)
 def test_all_four_embeddings_roundtrip_and_physical_adjoint(self):
  field=FourSplitField(17,6,4)
  for u in range(4):
   a=tuple(F(k==u,3) for k in range(4));self.assertEqual(field.coefficients(field.parse(a)),tuple(field.rational(q) for q in a))
   self.assertEqual(field.conj(field.parse(a)),field.parse(Q.conj(a)))
   for v in range(4):
    b=tuple(F(k==v,5) for k in range(4));self.assertEqual(field.mul(field.parse(a),field.parse(b)),field.parse(Q.mul(a,b)))
  with self.assertRaises(ZeroDivisionError):field.parse(['1/17','0','0','0'])
  with self.assertRaises(ZeroDivisionError):field.inv(field.ZERO)
 def test_adaptive_crt_needs_more_than_a_small_prime(self):
  original=F(12345,67891);a=0;m=1
  for p in [1000033,1000081,1000097]:
   values,mnew=merge_residues([a],m,[original.numerator*pow(original.denominator,-1,p)%p],p);a=values[0];m=mnew
  self.assertEqual(rational_reconstruct(a,m),original)
 def test_modular_inverse_cache_and_mixed_full_field_matrix(self):
  matrix=[[Q.parse(['2','1','1','0']),Q.ONE],[Q.parse(['1','0','0','1']),Q.parse(['3','-1','0','1'])]]
  solution=[Q.parse(['1/3','2/5','3/7','4/11']),Q.parse(['-2','1','-1/2','1/13'])]
  rhs=[]
  for row in matrix:
   value=Q.ZERO
   for a,b in zip(row,solution):value=Q.add(value,Q.mul(a,b))
   rhs.append(value)
  with patch.dict('sys.modules',{'flint':FAKE}):
   plan=MatrixPlan(matrix,Q);field=FourSplitField(1000033,sqrtmod(2,1000033),sqrtmod(-1,1000033))
   actual=plan.solve([[field.parse(q) for q in rhs]],field)
   self.assertEqual(actual,[[field.coefficients(field.parse(q)) for q in solution]])
   plan.solve([[field.parse(q) for q in rhs]],field);self.assertEqual(plan.cache.hits,4)
   self.assertTrue(plan.exact_replay([rhs],[solution]))
 def test_crt_batch_checks_exact_original_equations_and_skips_bad_prime(self):
  matrix=[[Q.parse(['1/17','0','0','0']),Q.ONE],[Q.ONE,Q.parse(['2','0','0','0'])]]
  solution=[Q.parse(['12345/67891','2/3','3/7','4/11']),Q.parse(['1','-1/2','1/5','-1/13'])]
  rhs=[]
  for row in matrix:
   value=Q.ZERO
   for a,b in zip(row,solution):value=Q.add(value,Q.mul(a,b))
   rhs.append(value)
  calls={'exact':0}
  def exact():calls['exact']+=1;return [[rhs]]
  with patch.dict('sys.modules',{'flint':FAKE,'finite_field':SimpleNamespace(sqrt_mod=sqrtmod)}):
   actual,proof=project_batch([matrix],lambda field:[[[field.parse(q) for q in rhs]]],exact,Q,prime_iterator=[17]+[int(p) for p in sp.primerange(1000033,1000500) if p%8==1])
  self.assertEqual(actual,[[solution]]);self.assertEqual(calls['exact'],1);self.assertEqual(proof['SkippedPrimes'][0]['Prime'],17)
  self.assertTrue(proof['AllCharacteristicZeroEquationsReplayed']);self.assertNotIn(proof['UnusedPrime'],proof['CRTPrimes'])
 def test_rational_gauges_keep_sqrt2_and_imaginary_phases(self):
  gamma=[Q.parse([int(i==j) for i in range(4)]) for j in range(4)]
  matrix=[[Q.scale(Q.mul(gamma[r],gamma[c]),F([[2,1],[1,3]][i][j])) for j,c in enumerate([2,3])] for i,r in enumerate([0,1])]
  solution=[Q.parse(['1/3','2/5','3/7','4/11']),Q.parse(['-2','1','-1/2','1/13'])];rhs=[]
  for row in matrix:
   value=Q.ZERO
   for a,b in zip(row,solution):value=Q.add(value,Q.mul(a,b))
   rhs.append(value)
  with patch.dict('sys.modules',{'flint':FAKE}):
   plan=MatrixPlan(matrix,Q);self.assertIsNotNone(plan.gauges)
   field=FourSplitField(1000033,sqrtmod(2,1000033),sqrtmod(-1,1000033));actual=plan.solve([[field.parse(q) for q in rhs]],field)
   self.assertEqual(actual,[[field.coefficients(field.parse(q)) for q in solution]])
 def test_recursive_modular_oracle_never_calls_exact_component(self):
  zero=(0,)*6;one=Q.ONE
  sectors={'x':dict(Grade=[1,0,0],Color=[0,0],Spin=[0,0,0,0],BaseField='X'),
   'xx':dict(Grade=[2,0,0],Color=[0,0],Spin=[0,0,0,0],BaseField=None,Records=[dict(CoefficientArray='r',ColorVertexID='c',SpinVertexID='s',ColorMultiplicity=1,SpinMultiplicity=1,PrefixSectorID='x')])}
  def forbidden(*args):raise AssertionError('The exact recursive coefficient path was called')
  sym=SimpleNamespace(sector=sectors.__getitem__,primitive_terms=lambda *a:[(0,Q.parse(['1','1','1','1']))],vertex_component=lambda *a:[(0,0,one)])
  exact=SimpleNamespace(sym=sym,weight=lambda mon:zero,rep_weight=lambda *a:(0,0,0,0) if a[0]=='spin' else (0,0),weight_indices=lambda *a:(0,),columns=lambda *a:{0:[(0,one)]},reverse={'X':{0:[(0,0,Q.parse(['1','1','1','1']))]}},component=forbidden)
  field=FourSplitField(17,6,4);oracle=RecursiveModularOracle(exact,field)
  actual=oracle.component('xx',0,0,((0,0),(),()))
  self.assertEqual(actual,((0,field.parse(Q.mul(Q.parse(['1','1','1','1']),Q.parse(['1','1','1','1'])))),))
 def test_scalar_clifford_contacts_embed_canonical_factors(self):
  from .high_ward_scalar_boundary_coefficients import ScalarBoundaryCoefficients
  from source.ch04.full_color_rotation import ward as W
  field=FourSplitField(17,6,4);f=0;fb=W.B.action()['f']['bar'][f]
  exact=object.__new__(ScalarBoundaryCoefficients);exact.W=W;exact.Q=Q
  modular=object.__new__(ScalarBoundaryCoefficients);modular.W=W;modular.Q=field
  for right,target in [((fb,),()),((fb,),tuple(sorted((f,fb))))]:
   self.assertEqual(modular.clifford(f,right,target),field.parse(exact.clifford(f,right,target)))

if __name__=='__main__':unittest.main()
