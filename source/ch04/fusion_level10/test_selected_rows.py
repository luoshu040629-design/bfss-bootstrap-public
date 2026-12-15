"""Selected-row recursion must equal the independent complete-row oracle."""
import itertools,unittest
from types import SimpleNamespace
from .test_auxiliary_realification import Q
from .high_ward_coefficient_oracle import CoefficientOracle
from .high_ward_selected_rows import SelectedRowOracle
from .high_ward_source_oracle import SourceOracle
from .high_ward_modular_left import FourSplitField

def fixture(field=Q):
 q=lambda a:Q.parse(a);one=Q.ONE
 records=lambda prefix:[dict(PrefixSectorID=prefix,CoefficientArray='r')]
 def sector(grade,prefix=None):return dict(Grade=grade,Color=[0,0],Spin=[0,0,0,0],BaseField='X' if prefix is None else None,Records=[] if prefix is None else records(prefix))
 sectors={'x':sector([1,0,0]),'xx':sector([2,0,0],'x'),'xxf':sector([2,0,1],'xx'),'xxff':sector([2,0,2],'xxf')}
 arrays={'xx':{0:[(0,one)],1:[(0,q([0,1,0,0]))],2:[(0,q([0,0,1,0]))]},
  'xxf':{0:[(0,one),(1,q([0,0,1,0]))],1:[(1,one)],2:[(2,one)],3:[(0,q([1,1,1,1])),(2,one)]},
  'xxff':{0:[(0,one),(3,q([0,1,0,0]))],1:[(1,one),(2,q([0,0,1,0]))],2:[(3,one)]}}
 base=CoefficientOracle.__new__(CoefficientOracle);base.Q=field
 base.sym=SimpleNamespace(sector=sectors.__getitem__,array_rows=lambda d,a:arrays[next(s for s,g in sectors.items() if g is d)],primitive_terms=lambda *a:[(0,one),(1,q([1,1,0,1]))])
 base.weight=lambda m:(0,)*6;base.rep_weight=lambda group,*a:(0,)*(2 if group=='color' else 4);base.weight_indices=lambda *a:(0,)
 def prefix(sid,ri,ci,si,physical):
  values=([q([0,0,1,0]),q([0,1,0,0])] if sid=='xxff' else [one,q([1,0,1,0])])
  return ((0,0,field.parse(values[physical])),)
 base.prefix_components=prefix;base.dagger_preimage=lambda m:(m,field.ONE)
 return base

class SelectedRowsTests(unittest.TestCase):
 def test_all_subsets_equal_complete_exact_recursion(self):
  base=fixture();selected=SelectedRowOracle(base);checked=0
  for sid in ['xx','xxf','xxff']:
   fs=() if sid=='xx' else (0,) if sid=='xxf' else (0,1)
   for xs in itertools.combinations_with_replacement([0,1],2):
    mon=(xs,(),fs);complete=base.component(sid,0,0,mon)
    for wanted in [(),(0,),(1,2),tuple(range(4))]:
     self.assertEqual(selected.component_rows(sid,0,0,mon,wanted),tuple((i,q) for i,q in complete if i in wanted));checked+=1
  self.assertEqual(checked,36)
 def test_selected_recursion_never_constructs_complete_nonprimitive_rows(self):
  base=fixture();mon=((0,1),(),(0,1));expected=dict(base.component('xxff',0,0,mon))[0];original=base.component
  def guarded(sid,*args):
   if sid!='x':raise AssertionError('Complete nonprimitive recursion was called')
   return original(sid,*args)
  base.component=guarded;selected=SelectedRowOracle(base)
  self.assertEqual(selected.component_rows('xxff',0,0,mon,(0,)),((0,expected),))
  self.assertLess(selected.statistics()['RowSlotsRetained'],selected.statistics()['RowSlotsBeforeMask'])
 def test_four_split_embeddings_and_fermionic_signs(self):
  exact=fixture();mon=((0,1),(),(0,1));expected=exact.component('xxff',0,0,mon)
  field=FourSplitField(17,6,4);base=fixture(field);selected=SelectedRowOracle(base)
  self.assertEqual(selected.component_rows('xxff',0,0,mon,(0,2)),tuple((i,field.parse(q)) for i,q in expected if i in (0,2)))
 def test_selected_source_pairs_equal_full_source_with_physical_conjugation(self):
  base=fixture();wrapped=SelectedRowOracle(base)
  def source(oracle,pairs=None):
   s=SourceOracle.__new__(SourceOracle);s.O=oracle;s.Q=Q;s.left='xx';s.right='xxf';s.relabel=None
   s.grade=(4,0,1);s.left_grade=(2,0,0);s.lmeta=dict(OutputComponentMetricFactors={'Color':[2],'Spin':[3]})
   s.channel=dict(LeftColor=[0,0],LeftSpin=[0,0,0,0]);s.coupling=lambda *a:((0,Q.ONE),)
   s.selected_pairs=None if pairs is None else frozenset(pairs);s.left_rows=None if pairs is None else tuple(sorted({p[0] for p in pairs}));s.right_rows=None if pairs is None else tuple(sorted({p[1] for p in pairs}))
   return s
  mon=((0,0,1,1),(),(0,));full=dict(source(base).coefficients(0,mon));self.assertTrue(full)
  for pairs in [((1,3),),((0,0),(2,2)),()]:
   self.assertEqual(dict(source(wrapped,pairs).coefficients(0,mon)),{p:q for p,q in full.items() if p in pairs})
 def test_vacuum_primitive_and_wrong_grade(self):
  base=fixture();selected=SelectedRowOracle(base)
  for sid,mon,wanted in [('vacuum',((),(),()),(0,)),('x',((0,),(),()),(0,)),('xx',((0,),(),()),(0,))]:
   self.assertEqual(selected.component_rows(sid,0,0,mon,wanted),tuple((i,q) for i,q in base.component(sid,0,0,mon) if i in wanted))
if __name__=='__main__':unittest.main()
