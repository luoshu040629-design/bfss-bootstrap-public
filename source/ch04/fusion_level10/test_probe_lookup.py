"""Right-driven lookup preserves the physical adjoint and all source pairs."""
import unittest
from functools import lru_cache
from .test_selected_rows import fixture
from .test_auxiliary_realification import Q
from .high_ward_selected_rows import SelectedRowOracle
from .high_ward_source_oracle import SourceOracle
from .high_ward_probe_lookup import ProbeLookupSourceOracle
from .high_ward_modular_left import FourSplitField

def source(oracle,kind,pairs):
 s=kind.__new__(kind);s.O=oracle;s.Q=oracle.Q;s.left='xx';s.right='xxf';s.relabel=None
 s.grade=(4,0,1);s.left_grade=(2,0,0);s.lmeta=dict(OutputComponentMetricFactors={'Color':[2],'Spin':[3]})
 s.channel=dict(LeftColor=[0,0],LeftSpin=[0,0,0,0]);s.coupling=lambda *a:((0,s.Q.ONE),)
 s.selected_pairs=None if pairs is None else frozenset(pairs);s.left_rows=None if pairs is None else tuple(sorted({p[0] for p in pairs}));s.right_rows=None if pairs is None else tuple(sorted({p[1] for p in pairs}))
 if kind is ProbeLookupSourceOracle:
  s.by_right={}
  for l,r in pairs or ():s.by_right.setdefault(r,set()).add(l)
  s.statistics=dict(RightProbes=0,ZeroRightFactorsSkipped=0,LeftEvaluations=0,LeftRowsBeforeMask=0,LeftRowsAfterMask=0)
  s._right=lru_cache(maxsize=60000)(s._right_vector)
 return s

class ProbeLookupTests(unittest.TestCase):
 def test_all_pairs_exact_and_four_split(self):
  for field in [Q,FourSplitField(17,6,4)]:
   for pairs in [None,(),((1,3),),((0,0),(2,2)),((0,0),(1,3),(2,2))]:
    oracle=SelectedRowOracle(fixture(field));old=source(oracle,SourceOracle,pairs);new=source(oracle,ProbeLookupSourceOracle,pairs)
    for mon in [((0,0,1,1),(),(0,)),((0,0,0,0),(),(1,)),((1,),(),())]:self.assertEqual(new.coefficients(0,mon),old.coefficients(0,mon))
 def test_zero_right_never_evaluates_left(self):
  oracle=SelectedRowOracle(fixture());new=source(oracle,ProbeLookupSourceOracle,((0,0),))
  new._right=lambda *args:()
  def forbidden(*args,**kwargs):raise AssertionError('The expensive left factor was evaluated despite zero right support')
  new.vector=forbidden
  self.assertEqual(new.coefficients(0,((0,0,1,1),(),(0,))),())
  self.assertGreater(new.statistics['ZeroRightFactorsSkipped'],0);self.assertEqual(new.statistics['LeftEvaluations'],0)
 def test_right_support_masks_unused_left_rows(self):
  oracle=SelectedRowOracle(fixture());new=source(oracle,ProbeLookupSourceOracle,((0,0),(1,3),(2,2)))
  new._right=lambda *args:((0,Q.ONE),)
  seen=[];vector=new.vector
  def record(*args,**kwargs):seen.append(kwargs['rows']);return vector(*args,**kwargs)
  new.vector=record;new.coefficients(0,((0,0,1,1),(),(0,)))
  self.assertTrue(seen);self.assertEqual(set(seen),{(0,)})
  self.assertLess(new.statistics['LeftRowsAfterMask'],new.statistics['LeftRowsBeforeMask'])
if __name__=='__main__':unittest.main()
