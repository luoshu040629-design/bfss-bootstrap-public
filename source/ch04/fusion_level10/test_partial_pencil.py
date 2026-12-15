import gzip,json,tempfile,unittest
from fractions import Fraction as F
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch
import sympy as sp
from .high_ward_partial_pencil import AffineChart,Quadratic,array_items,common_kernel
from .test_screened_projection import RatMatrix,ModMatrix,sqrtmod

class Matrix(RatMatrix):
 def nrows(self):return self.a.rows
 def ncols(self):return self.a.cols
 def rref(self):
  reduced,pivots=self.a.rref();return Matrix(reduced),len(pivots)
 def __mul__(self,other):return Matrix(self.a*other.a)

class ModularMatrix(ModMatrix):
 def det(self):return int(self.a.det())%self.p
FLINT=SimpleNamespace(fmpq=F,fmpq_mat=Matrix,nmod_mat=ModularMatrix)
class PartialPencilTests(unittest.TestCase):
 def setUp(self):self.Q=Quadratic(F)
 def test_chart_keeps_radius_constants_and_eliminated_K_objective(self):
  Q=self.Q;rows=[[[1,['1','0']],[2,['2','0']],[3,['0','1']],[4,['3','0']],[5,['4','0']]]]
  chart=AffineChart(3,[2,3],rows,4,5,Q)
  original=[[0,['5','1']],[1,['2','1']],[2,['3','0']]];parameter=Q.parse(['2','-1']);base=F(243,20)
  mapped=chart.substitute(original,parameter,base)
  with patch.dict('sys.modules',{'flint':FLINT}):self.assertEqual(chart.substitute_batch([(original,parameter)],base),[mapped])
  radius=F(81,8);new={1:Q.parse(['2','3']),2:Q.parse(['-4','1'])};old=chart.old_point(new,radius)
  def symbolic(q):return sp.Rational(q[0])+sp.sqrt(2)*sp.Rational(q[1])
  left=symbolic(Q.parse(original[0][1]))+sum(symbolic(Q.parse(q))*symbolic(old[k]) for k,q in original[1:])+(radius-base)*symbolic(parameter)
  right=sum(symbolic(q)*(1 if k==0 else radius if k==chart.radius else symbolic(new[k])) for k,q in mapped.items())
  self.assertEqual(sp.expand(left-right),0)
  self.assertEqual(chart.at_point(chart.replacement[1],radius)[0],Q.parse([str(-3-4*radius),'0']))
  only_parameter=chart.substitute([],parameter,base)
  self.assertEqual(chart.at_point(only_parameter,radius),{0:Q.scale(parameter,radius-base)})
  with patch.dict('sys.modules',{'flint':FLINT}):self.assertEqual(chart.substitute_batch([([],parameter)],base),[only_parameter])
 def test_exact_common_kernel_compression_replays_every_variable(self):
  Q=self.Q
  def entries():return iter([(0,0,{0:Q.ONE,1:Q.parse(['0','1'])}),(0,1,{0:Q.ONE,1:Q.parse(['0','1'])}),(1,1,{0:Q.ONE,1:Q.parse(['0','1'])})])
  with patch.dict('sys.modules',{'flint':FLINT,'finite_field':SimpleNamespace(sqrt_mod=sqrtmod)}):
   columns,kept,proof=common_kernel(2,entries,Q,1,77)
  self.assertEqual(columns,[[Q.neg(Q.ONE),Q.ONE]]);self.assertEqual(kept,[0]);self.assertTrue(proof['AllAffineCoefficientKernelActionsExactlyZero'])
 def test_nonzero_generic_determinant_certifies_no_common_kernel(self):
  Q=self.Q
  def entries():return iter([(0,0,{0:Q.ONE}),(1,1,{1:Q.ONE})])
  with patch.dict('sys.modules',{'flint':FLINT,'finite_field':SimpleNamespace(sqrt_mod=sqrtmod)}):
   columns,kept,proof=common_kernel(2,entries,Q,1,77)
  self.assertFalse(columns);self.assertEqual(kept,[0,1]);self.assertNotEqual(proof['Determinant'],0)
 def test_streaming_array_across_chunks_with_large_records(self):
  rows=[['x'*1100000],{'y':[1,2,3]},[4,5]]
  with tempfile.TemporaryDirectory() as folder:
   for gz in [False,True]:
    path=Path(folder)/('input.json.gz' if gz else 'input.json')
    opener=gzip.open if gz else open
    with opener(path,'wt',encoding='utf-8') as stream:json.dump(dict(Passed=True,Rows=rows,Unused=[99]),stream)
    self.assertEqual(list(array_items(path,'Rows')),rows)
if __name__=='__main__':unittest.main()
