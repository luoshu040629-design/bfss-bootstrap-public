import unittest
from . import ward_auxiliary as A
from .high_ward_shared_restriction import substitute,reduce_rows
class SharedRestrictionTests(unittest.TestCase):
 def test_released_formal_direction_keeps_its_exact_parameter_dependence(self):
  raw={0:A.parse(['1','2']),1:A.parse(['3','-1']),2:A.parse(['-2','1'])}
  back={0:{1:A.parse(2),2:A.parse(-1)}}
  out,gauge=substitute(raw,back,{1,2},[{0:A.parse(3),2:A.parse(5)}],[],A)
  u,v,t=A.parse(['2','1']),A.parse(['-1','3']),A.parse(['4','-2'])
  original={0:A.add(A.add(A.mul(A.parse(2),u),A.mul(A.parse(-1),v)),A.mul(A.parse(3),t)),1:u,2:A.add(v,A.mul(A.parse(5),t))}
  def value(row,point):
   z=A.ZERO
   for j,q in row.items():z=A.add(z,A.mul(q,point[j]))
   return z
  self.assertEqual(value(raw,original),value(out,{1:u,2:v,6654:t}))
  self.assertNotEqual(out[6654],A.ZERO)
 def test_hidden_direction_action_is_reported_without_fixing_it(self):
  row,actions=substitute({0:A.ONE},{0:{1:A.ONE}},{1},[],[{0:A.ONE}],A)
  self.assertEqual(row,{1:A.ONE});self.assertEqual(actions,[A.ONE])
 def test_sorted_echelon_basis_reduction_preserves_the_quotient_equation(self):
  basis=[{1:A.ONE,3:A.parse(2),7:A.parse(-1)},{3:A.ONE,7:A.parse(4)}]
  self.assertEqual(reduce_rows({1:A.parse(3),3:A.parse(2),7:A.parse(5)},basis,A),{7:A.parse(24)})
if __name__=='__main__':unittest.main()
