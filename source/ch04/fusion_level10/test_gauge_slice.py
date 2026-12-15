import unittest
from .high_ward_gauge_slice import determinant_mod,exterior_rank_required,real_coordinate_change
from .high_ward_gram_scope import action_grades
class GaugeSliceTests(unittest.TestCase):
 def test_determinant_rejects_singular_tangent(self):
  self.assertEqual(determinant_mod([[1,2],[2,4]],1000033),0)
  self.assertEqual(determinant_mod([[1,2],[3,4]],1000033),1000031)
 def test_five_exterior_generators_do_not_cover_Xpsi6_target(self):
  self.assertEqual(exterior_rank_required([(2,0,5)],action_grades),6)
  self.assertEqual(exterior_rank_required([(8,0,1),(4,2,1),(6,1,1)],action_grades),2)
 def test_full_source_action_keeps_right_factor_targets(self):
  self.assertIn((10,0,0),action_grades((8,0,1),third=True))
  self.assertIn((4,0,0),action_grades((4,2,1),third=True))
 def test_hermitian_coordinate_change_uses_both_conjugate_coordinates(self):
  import sympy as sp
  T=real_coordinate_change([1,0],[-1,-1]);x=T.inv()*sp.Matrix([3,5])
  self.assertEqual(sp.conjugate(x[0]),-x[1]);self.assertEqual(sp.conjugate(x[1]),-x[0])
if __name__=='__main__':unittest.main()
