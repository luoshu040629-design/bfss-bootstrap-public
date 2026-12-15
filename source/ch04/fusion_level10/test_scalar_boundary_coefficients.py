"""The coefficient oracle must retain both exterior and Clifford-contact terms."""
import unittest
from types import SimpleNamespace
from source.ch04.full_color_rotation import ward as W
from .test_auxiliary_realification import Q
from .high_ward_scalar_boundary_coefficients import ScalarBoundaryCoefficients

class ScalarBoundaryCoefficientTests(unittest.TestCase):
 def test_coefficients_equal_complete_canonical_star_product(self):
  action=W.B.action();x=next(i for i,j in enumerate(action['x']['bar']) if i==j)
  f=next(i for i,w in enumerate(action['f']['wt']) if w[:2]==(0,0))
  fb=action['f']['bar'][f];g=next(i for i in range(128) if i not in (f,fb) and action['f']['bar'][i] not in (f,fb,i));gb=action['f']['bar'][g]
  generator={((),(x,),(f,)):Q.ONE};a={((x,x),(),()):Q.ONE};b={((),(),tuple(sorted((fb,g,gb)))):Q.ONE}
  image=W.product(generator,W.dagger(a),bracket=True);reference=W.product(image,b)
  oracle=SimpleNamespace(weight=W.B.weight_of,rep_weight=lambda *args:action['f']['wt'][f][2:],
      component=lambda sid,ci,si,m:((0,b[m]),) if m in b else ())
  engine=SimpleNamespace(Q=Q,oracle=oracle,W=W,local_projection=SimpleNamespace(rhs=lambda sid,ci,coupling,m,dagger:(image.get(m,Q.ZERO),)))
  obj=ScalarBoundaryCoefficients.__new__(ScalarBoundaryCoefficients);obj.E=engine;obj.O=oracle;obj.Q=Q;obj.W=W
  obj.left=dict(ID='left',ExpectedRows=1);obj.right=dict(ID='right',ExpectedRows=1);obj.coupling=[(0,0,Q.ONE)];obj.fermions={}
  for i in range(128):obj.fermions.setdefault(W.B.weight_of(((),(),(i,))),[]).append(i)
  self.assertEqual({len(m[2]) for m in reference},{2,4})
  for mon,value in reference.items():self.assertEqual(obj.coefficient(mon),[value])
