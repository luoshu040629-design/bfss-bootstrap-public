"""Old imaginary auxiliary functions remain physical Hermitian directions."""
import unittest
from fractions import Fraction as F
from types import SimpleNamespace
from .test_auxiliary_realification import Q as BASE
from .high_ward_aux_embedding import hermitian_values
Q=SimpleNamespace(**vars(BASE),F=F)
def q(a=0,b=0):return (F(a),F(0),F(b),F(0))
class AuxiliaryEmbeddingTests(unittest.TestCase):
 def test_hermitian_change_of_basis_uses_the_selected_rational_scalar_type(self):
  from .high_ward_q4_linear import hermitian_columns
  class BackendScalar(F):pass
  def scale(a,s):
   self.assertIsInstance(s,BackendScalar)
   return BASE.scale(a,s)
  native=SimpleNamespace(**(vars(BASE)|dict(parse=lambda q:tuple(BackendScalar(x) for x in q),scale=scale)))
  cols,desc=hermitian_columns([[BASE.neg(BASE.ONE)]],native)
  self.assertEqual(cols,[[BASE.ZERO],[BASE.parse(['0','0','-1','0'])]])
 def test_nonunit_monomial_adjoint_phases_preserve_hermitian_functions(self):
  preimages=[(1,q(F(1,2))),(0,q(2))]
  out=hermitian_values([{0:q(1,3),1:q(2,-5)}],preimages,[0,1],Q)
  self.assertEqual(out,[[q(1,F(11,4)),q(F(1,4))],[q(2,F(-11,2)),q(F(1,2))]])
  for j in range(2):
   for i in range(2):
    before,phase=preimages[i]
    self.assertEqual(out[i][j],Q.mul(phase,Q.conj(out[before][j])))
 def test_pure_antihermitian_function_gives_a_nonzero_imaginary_auxiliary(self):
  self.assertEqual(hermitian_values([{0:q(0,1)}],[(0,Q.ONE)],[0],Q),[[Q.ZERO,Q.ONE]])
if __name__=='__main__':unittest.main()
