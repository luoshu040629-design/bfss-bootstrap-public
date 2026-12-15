import unittest
import sympy as sp
from .high_ward_integer_tail import q4_product

class IntegerTailProducts(unittest.TestCase):
 def test_all_sixteen_field_unit_products_match_faithful_representation(self):
  from .test_auxiliary_realification import Q
  for u in range(4):
   for v in range(4):
    a=[sp.Matrix([[int(k==u)]]) for k in range(4)];b=[sp.Matrix([[int(k==v)]]) for k in range(4)]
    actual=q4_product(a,b);expected=Q.mul(tuple(int(k==u) for k in range(4)),tuple(int(k==v) for k in range(4)))
    self.assertEqual(tuple(int(part[0,0]) for part in actual),expected)
 def test_rectangular_noncommuting_matrices_keep_multiplication_order(self):
  a=[sp.Matrix([[1+u,2-u],[3*u,-1]]) for u in range(4)];b=[sp.Matrix([[2*u,-1,3],[1,4-u,u]]) for u in range(4)]
  actual=q4_product(a,b)
  self.assertEqual(actual[0],a[0]*b[0]+2*a[1]*b[1]-a[2]*b[2]-2*a[3]*b[3])
  self.assertEqual(actual[1],a[0]*b[1]+a[1]*b[0]-a[2]*b[3]-a[3]*b[2])
  self.assertEqual(actual[2],a[0]*b[2]+2*a[1]*b[3]+a[2]*b[0]+2*a[3]*b[1])
  self.assertEqual(actual[3],a[0]*b[3]+a[1]*b[2]+a[2]*b[1]+a[3]*b[0])

if __name__=='__main__':unittest.main()
