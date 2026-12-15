import unittest
from fractions import Fraction as F
from types import SimpleNamespace
from .test_auxiliary_realification import Q
from .high_ward_source_pruning import admission
from .high_ward_modular_source import SplitField
from .high_ward_singlet_boundary_coefficients import SingletBoundaryCoefficients
class StageBOptimizationTests(unittest.TestCase):
 def test_pure_X_source_can_be_pruned_only_at_full_character_rank(self):
  self.assertTrue(admission((5,0,0),(3,0,1),376,376)['SourcePruningCertified'])
  self.assertFalse(admission((5,0,0),(3,0,1),375,376)['SourcePruningCertified'])
 def test_delta_six_alone_does_not_certify_lower_Ward_coverage(self):
  proof=admission((1,2,0),(1,1,1),315,315)
  self.assertEqual(proof['MaximumLowerWeight'],13)
  self.assertFalse(proof['SourcePruningCertified'])
  self.assertTrue(admission((1,2,0),(1,1,1),315,315,True)['SourcePruningCertified'])
 def test_split_embeddings_preserve_conjugation_and_all_Q4_products(self):
  field=SplitField(17,6,4)
  for u in range(4):
   a=tuple(F(k==u) for k in range(4))
   self.assertEqual(field.conj(field.parse(a)),field.parse(Q.conj(a)))
   for v in range(4):
    b=tuple(F(k==v,3) for k in range(4))
    self.assertEqual(field.mul(field.parse(a),field.parse(b)),field.parse(Q.mul(a,b)))
  with self.assertRaises(ZeroDivisionError):field.parse(['1/17','0','0','0'])
 def test_weight_bucket_reordering_keeps_every_CG_and_multiplicity_term(self):
  f=object.__new__(SingletBoundaryCoefficients);f.Q=Q
  f.left={'ID':'left','ExpectedRows':2,'Spin':[1,0,0,0]};f.right={'ExpectedRows':2}
  zero=(0,)*6;wa=(0,0,1,0,0,0);wb=(0,0,0,1,0,0)
  lm1=((1,),(),());lm2=((2,),(),());rm=((3,),(),());output=((9,),(),())
  weights={output:zero,lm1:wa,lm2:wb};calls={'count':0}
  def candidates(mon):calls['count']+=1;return ((lm1,rm,Q.ONE),(lm2,rm,Q.parse(['0','1','0','0'])))
  f.index={0:SimpleNamespace(candidates=candidates,right={rm:[(0,Q.ONE),(1,Q.parse(['1','0','1','0']))]})}
  f.O=SimpleNamespace(weight=weights.__getitem__,rep_weight=lambda group,rep,i:((0,0,0,0) if tuple(rep)==(1,0,0,0) else (wa[2:] if i==0 else wb[2:])))
  f.coupling=[(0,0,0,Q.ONE),(1,0,0,Q.parse(['2','0','0','0'])),(0,0,1,Q.parse(['0','0','1','0']))]
  f.weight_buckets={(0,wa):[(0,0,Q.ONE),(1,0,Q.parse(['2','0','0','0']))],(0,wb):[(0,1,Q.parse(['0','0','1','0']))]}
  def rhs(sid,ci,coupling,mon,dagger):return (Q.parse(['1','1','0','0']),Q.parse(['0','0','2','-1']))
  f.E=SimpleNamespace(local_projection=SimpleNamespace(rhs=rhs))
  reference=f.coefficient_reference(output);before=calls['count'];actual=f.coefficient(output)
  self.assertEqual(actual,reference);self.assertEqual(before,3);self.assertEqual(calls['count']-before,1)
if __name__=='__main__':unittest.main()
