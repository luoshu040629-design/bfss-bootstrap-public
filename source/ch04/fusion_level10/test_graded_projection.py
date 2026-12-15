import unittest
from fractions import Fraction as F
from types import SimpleNamespace
from unittest.mock import patch
from source.ch04.full_color_rotation import ward as W
from .test_auxiliary_realification import Q
from .high_ward_probe_cost import split_cost,support_mask
from .high_ward_reverse_index import ReverseIndex
from .high_ward_short_star_index import RightStarIndex
from .high_ward_native_q4 import regression
class GradedProjectionTests(unittest.TestCase):
 def test_probe_cost_and_all_272_distinct_variable_bits(self):
  self.assertEqual(split_cost(((0,)*4+(1,)*4,(),())),25)
  self.assertEqual(split_cost((tuple(range(8)),(),())),256)
  self.assertEqual(support_mask(((71,),(71,),(127,))).bit_count(),3)
  self.assertEqual(support_mask(((),(),(127,))).bit_length(),272)
 def test_zero_contact_path_never_calls_star_product_and_keeps_signs(self):
  x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j);left=((x,x),(),(1,));right=((x,),(),(0,));output=((x,x,x),(),(0,1))
  index=RightStarIndex({right:[]},W,Q,{(2,0,1)},zero_contact_fastpath=True)
  with patch.object(W,'product',side_effect=AssertionError('A zero-contact query called the star kernel')):
   self.assertEqual(index.candidates(output),((left,right,Q.neg(Q.ONE)),))
 def test_principal_pullback_matches_canonical_and_retains_triple_contacts(self):
  x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j);f=0;fb=W.B.action()['f']['bar'][f]
  generator={((x,x),(),(f,)):Q.parse(['1','1','-1','2']),((),(x,),(f,)):Q.ONE}
  slow=ReverseIndex(generator,W);fast=ReverseIndex(generator,W,principal_fastpath=True);saw_lower=False
  for mon in [((x,x),(x,x,x),(fb,)),((x,x,x),(),(fb,)),((x,),(x,),(f,fb))]:
   grade=tuple(map(len,mon));direct=W.product(generator,{mon:Q.ONE},bracket=True)
   for output in direct:
    self.assertEqual(fast.coefficient(output,grade),slow.coefficient(output,grade))
    if W.weight(output)<W.weight(mon)+1:saw_lower=True
   principal=next(output for output in direct if W.weight(output)==W.weight(mon)+1)
   with patch.object(W,'product',side_effect=AssertionError('The compiled principal path called a star product')):
    fast.coefficient(principal,grade)
  self.assertTrue(saw_lower)
 def test_native_Q4_multiplication_table_against_reference(self):
  with patch.dict('sys.modules',{'flint':SimpleNamespace(fmpq=F)}):field,proof=regression(Q)
  self.assertEqual(proof['ExactMultiplicationTableChecks'],16)
  with self.assertRaises(TypeError):field.parse(0.5)
if __name__=='__main__':unittest.main()
