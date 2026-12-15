"""Independent exact reference, including deliberate modular rank loss."""
import random,unittest
from fractions import Fraction as F
from types import SimpleNamespace
from unittest.mock import patch
import sympy as sp
from .test_auxiliary_realification import Q
from .test_modular_left_projection import Nmod,sqrtmod
from .high_ward_screened_projection import project_batch_screened
from .high_ward_sparse_chart import compile_chart,transport


class ModMatrix(Nmod):
 def rref(self):
  a=self.a.tolist();rank=0
  for j in range(self.ncols()):
   k=next((i for i in range(rank,self.nrows()) if a[i][j]%self.p),None)
   if k is None:continue
   a[k],a[rank]=a[rank],a[k];factor=pow(int(a[rank][j]),-1,self.p)
   a[rank]=[int(x)*factor%self.p for x in a[rank]]
   for i in range(self.nrows()):
    if i!=rank:
     scale=a[i][j];a[i]=[(int(x)-int(scale)*y)%self.p for x,y in zip(a[i],a[rank])]
   rank+=1
   if rank==self.nrows():break
  return ModMatrix(a,self.p),rank


class RatMatrix:
 def __init__(self,*args):self.a=sp.zeros(*args) if len(args)==2 else sp.Matrix(args[0])
 def __getitem__(self,k):return self.a[k]
 def __setitem__(self,k,v):self.a[k]=sp.Rational(str(v))
 def __mul__(self,other):return RatMatrix(self.a*other.a)
 def __eq__(self,other):return self.a==other.a
 def solve(self,rhs):return RatMatrix(self.a.inv()*rhs.a)


FAKE=SimpleNamespace(nmod_mat=ModMatrix,fmpq=lambda q:sp.Rational(str(q)),fmpq_mat=RatMatrix)


def matvec(matrix,column):
 return [sumq([Q.mul(a,b) for a,b in zip(row,column)]) for row in matrix]


def sumq(values):
 value=Q.ZERO
 for q in values:value=Q.add(value,q)
 return value


class ScreenTests(unittest.TestCase):
 def run_projection(self,matrices,solutions,primes=None):
  rhs=[[matvec(matrix,column) for column in part] for matrix,part in zip(matrices,solutions)]
  calls={'exact':0,'subsets':[]}
  def exact():calls['exact']+=1;return rhs
  def provider(field):return [[[field.parse(q) for q in column] for column in part] for part in rhs]
  def subset(field,indices):
   calls['subsets'].append(list(indices))
   return [[[field.parse(q) for q in part[j]] for j in indices] for part in rhs]
  with patch.dict('sys.modules',{'flint':FAKE,'finite_field':SimpleNamespace(sqrt_mod=sqrtmod)}):
   result,proof=project_batch_screened(matrices,provider,exact,Q,subset_provider=subset,
      prime_iterator=primes or [int(p) for p in sp.primerange(1000033,1000500) if p%8==1])
  self.assertEqual(result,solutions);self.assertEqual(calls['exact'],1)
  self.assertTrue(proof['AllOriginalColumnsExactlyCertified']);return proof,calls

 def test_all_four_parts_multiple_targets_and_nonrational_dependencies(self):
  a=Q.parse(['1/3','2/5','3/7','4/11']);b=Q.parse(['-2','1','-1/2','1/13'])
  matrices=[[[Q.ONE,a],[b,Q.parse(['3','-1','1','1'])]],[[Q.parse(['2','1','0','0'])]]]
  base=[[Q.ONE,Q.ZERO],[Q.ZERO,Q.ONE]]
  coefficients=[base[0],base[1],[a,b],[Q.ZERO,Q.ZERO],[b,a]]
  solutions=[coefficients,[[sumq([Q.mul(c,q) for c,q in zip(col,[a,b])])] for col in coefficients]]
  proof,calls=self.run_projection(matrices,solutions)
  self.assertEqual(proof['CRTColumnsPerTarget'],2)
  self.assertTrue(proof['ExactAllColumnSpanCertified']);self.assertTrue(calls['subsets'])
  self.assertFalse(proof['GlobalPhysicalRankScreen'])

 def test_bad_prime_rank_loss_falls_back_without_losing_equations(self):
  matrix=[[Q.ONE,Q.ZERO],[Q.ZERO,Q.ONE]]
  solutions=[[[Q.ONE,Q.ZERO],[Q.ONE,Q.scale(Q.ONE,F(17))]]]
  proof,_=self.run_projection([matrix],solutions,[17,41,73,89,97,113,137,193,233,241])
  self.assertIsNotNone(proof['ScreenFallbackReason']);self.assertEqual(proof['CRTColumnsPerTarget'],2)
  self.assertFalse(proof['ExactAllColumnSpanCertified'])

 def test_modular_zero_rank_does_not_assign_exact_rhs_zero(self):
  proof,_=self.run_projection([[[Q.ONE]]],[[[Q.scale(Q.ONE,F(17))],[Q.scale(Q.ONE,F(34))]]],
      [17,41,73,89,97,113,137,193,233,241])
  self.assertIsNotNone(proof['ScreenFallbackReason'])

 def test_exact_zero_rhs_requires_no_crt(self):
  proof,_=self.run_projection([[[Q.ONE]]],[[[Q.ZERO],[Q.ZERO],[Q.ZERO]]])
  self.assertEqual(proof['CRTColumnsPerTarget'],0);self.assertEqual(proof['CRTPrimes'],[])

 def test_full_rank_rhs_keeps_original_projection(self):
  proof,_=self.run_projection([[[Q.ONE,Q.ZERO],[Q.ZERO,Q.ONE]]],[[[Q.ONE,Q.ZERO],[Q.ZERO,Q.ONE]]])
  self.assertEqual(proof['CRTColumnsPerTarget'],2);self.assertIsNone(proof['ScreenFallbackReason'])

 def test_prime_dividing_rhs_denominator_is_skipped(self):
  proof,_=self.run_projection([[[Q.ONE]]],[[[Q.scale(Q.ONE,F(1,17))],[Q.scale(Q.ONE,F(2,17))]]],
      [17,41,73,89,97,113,137,193,233,241,257,281,313])
  self.assertEqual(proof['ScreeningSkippedPrimes'],[17])

 def test_sparse_chart_matches_independent_dense_product_with_cancellation(self):
  rng=random.Random(44)
  chart=[[Q.parse([rng.randint(-2,2) if rng.random()<.25 else 0 for u in range(4)]) for j in range(9)] for i in range(7)]
  chart[2]=chart[0][:]
  columns=[[Q.parse([F(rng.randint(-3,3),rng.randint(1,5)) for u in range(4)]) for i in range(7)] for k in range(6)]
  columns.append([Q.ONE,Q.ZERO,Q.neg(Q.ONE)]+[Q.ZERO]*4)
  got=transport(columns,compile_chart(chart,9),Q)
  expected=[{j:q for j in range(9) if any(q:=sumq([Q.mul(column[i],chart[i][j]) for i in range(7)]))} for column in columns]
  self.assertEqual(got,expected);self.assertEqual(got[-1],{})

if __name__=='__main__':unittest.main()
