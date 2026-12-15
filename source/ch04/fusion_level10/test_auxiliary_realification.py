"""Physical conjugation is semilinear; real auxiliary charts must retain it."""
import unittest
from fractions import Fraction as F
from types import SimpleNamespace
import sympy as sp
from source.ch04.full_color_rotation import ward as W
from .high_ward_q4_linear import block_entries,rows_from_columns,hermitian_columns,row_column_gauges
Q=SimpleNamespace(ZERO=(F(0),)*4,ONE=(F(1),F(0),F(0),F(0)),parse=lambda q:tuple(map(F,q)),
    add=lambda a,b:tuple(x+y for x,y in zip(a,b)),neg=lambda a:tuple(-x for x in a),
    scale=lambda a,s:tuple(x*s for x in a),mul=W.P.qmul,conj=lambda a:(a[0],a[1],-a[2],-a[3]))
def faithful_sympy(matrix):
 out=sp.zeros(4*len(matrix),4*len(matrix[0]))
 for i,j,a in block_entries(matrix):out[i,j]+=sp.Rational(a.numerator,a.denominator)
 return out
class AuxiliaryRealityTests(unittest.TestCase):
 def check(self,C):
  columns,descriptions=hermitian_columns(rows_from_columns(C),Q);h=rows_from_columns(columns)
  self.assertEqual(len(descriptions),2*len(C))
  self.assertEqual(faithful_sympy(C)*faithful_sympy([[Q.conj(q) for q in row] for row in h]),faithful_sympy(h))
  self.assertEqual(faithful_sympy(h).rank(),4*len(C))
 def test_reverse_star_index_preserves_all_contact_orders(self):
  from .high_ward_short_star_index import canonical_regression
  self.assertGreater(canonical_regression(W,Q),0)
 def test_conjugate_pair_retains_two_real_directions(self):self.check([[Q.ZERO,Q.ONE],[Q.ONE,Q.ZERO]])
 def test_antihermitian_direction_becomes_hermitian_without_being_deleted(self):self.check([[Q.neg(Q.ONE)]])
 def test_multiplication_blocks_match_complex_quadratic_field(self):
  for u in range(4):
   a=tuple(F(k==u) for k in range(4))
   for v in range(4):
    b=tuple(F(k==v) for k in range(4))
    self.assertEqual(faithful_sympy([[a]])*faithful_sympy([[b]]),faithful_sympy([[Q.mul(a,b)]]))
 def test_exact_row_column_gauge_keeps_all_four_parts(self):
  gamma=[Q.parse([int(i==j) for i in range(4)]) for j in range(4)]
  matrix=[[Q.scale(Q.mul(gamma[r],gamma[c]),F(i+j+1)) for j,c in enumerate([2,3])] for i,r in enumerate([0,1])]
  gauges=row_column_gauges(matrix);self.assertIsNotNone(gauges)
  rows,cols=gauges
  for i,row in enumerate(matrix):
   for j,q in enumerate(row):self.assertEqual([u for u,a in enumerate(q) if a],[rows[i]^cols[j]])
 def test_mixed_or_inconsistent_gauges_require_the_full_field(self):
  self.assertIsNone(row_column_gauges([[Q.parse([1,1,0,0])]]))
  self.assertIsNone(row_column_gauges([[Q.ONE,Q.ONE],[Q.ONE,Q.parse([0,0,1,0])]]))
