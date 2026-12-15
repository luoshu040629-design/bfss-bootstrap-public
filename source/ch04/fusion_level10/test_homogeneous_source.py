"""The batched homogeneous-source evaluator must retain the full bracket."""
import unittest
from types import SimpleNamespace
from unittest.mock import patch
from .test_auxiliary_realification import Q
from .high_ward_homogeneous_source import HomogeneousSourceWard
from .high_ward_reverse_index import ReverseIndex
from source.ch04.full_color_rotation import ward as W
class HomogeneousSourceTest(unittest.TestCase):
 def test_reverse_evaluation_equals_canonical_full_bracket(self):
  x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j);f=0;fb=W.B.action()['f']['bar'][f]
  generator={((),(x,),(f,)):Q.ONE};source={((x,),(),(fb,)):Q.parse(['1','1','-1','2'])}
  class Source:
   def __init__(self,oracle,channel,vertices,selected_pairs=None):pass
   def coefficients(self,alpha,before):return (((0,0),source[before]),) if before in source else ()
  engine=SimpleNamespace(Q=Q,oracle=object(),W=W,vertices={},local_projection=SimpleNamespace(reverse=[ReverseIndex(generator,W)]))
  selected=[dict(Channel=dict(LeftSector='left',RightSector='right'),LeftRow=0,RightRow=0)]
  with patch('source.ch04.fusion_level10.high_ward_homogeneous_source.SourceOracle',Source):
   function=HomogeneousSourceWard(engine,selected,(1,0,1));actual=W.product(generator,source,bracket=True)
   for mon,value in actual.items():self.assertEqual(function.coefficient(mon),[value])
   self.assertEqual(function.coefficient(((x,x),(),())),[Q.ZERO])
if __name__=='__main__':unittest.main()
