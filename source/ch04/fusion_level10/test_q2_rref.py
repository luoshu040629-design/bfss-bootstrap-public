import unittest
from fractions import Fraction as F
import sympy as sp
from .high_ward_q2_rref import block_entries,unpack


class QuadraticRrefTests(unittest.TestCase):
    def test_exact_faithful_rref_has_field_blocks_and_correct_rank(self):
        rows=[{2:(F(1),F(1)),7:(F(3),F(0))},
              {2:(F(0),F(1)),7:(F(2),F(-1))},
              {2:(F(1),F(2)),7:(F(5),F(-1))}]
        columns=[2,7];matrix=sp.zeros(6,4)
        for i,j,q in block_entries(rows,columns):matrix[i,j]=sp.Rational(q.numerator,q.denominator)
        rref,pivots=matrix.rref();basis=unpack(rref,len(pivots),columns)
        self.assertEqual(len(basis),2)
        self.assertEqual(basis,[{2:(F(1),F(0))},{7:(F(1),F(0))}])

    def test_one_quadratic_row_reconstructs_both_rational_parts(self):
        rows=[{0:(F(1),F(0)),1:(F(2),F(3))}];m=sp.zeros(2,4)
        for i,j,q in block_entries(rows,[0,1]):m[i,j]=sp.Rational(q.numerator,q.denominator)
        rr,pivots=m.rref()
        self.assertEqual(unpack(rr,len(pivots),[0,1]),rows)
