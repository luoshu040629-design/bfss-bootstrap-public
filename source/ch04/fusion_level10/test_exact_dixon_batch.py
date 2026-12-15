import unittest
from types import SimpleNamespace
from unittest.mock import patch
from .high_ward_exact_dixon_batch import project
from .test_gauged_exact import multiply
from .test_auxiliary_realification import Q

class ExactDixonBatchTests(unittest.TestCase):
 def test_all_targets_sources_and_holdouts_use_one_exact_provider(self):
  matrices=[[[Q.ONE,Q.parse([0,1,0,0])],[Q.parse([0,0,1,0]),Q.parse([0,0,0,3])]],
            [[Q.parse([2,1,0,0]),Q.ONE],[Q.ONE,Q.parse([3,0,1,0])]]]
  solutions=[[Q.parse([1,2,3,4]),Q.parse(['1/7','2/5','3/11','4/13'])],[Q.parse([2,1,-1,0]),Q.parse([0,2,3,1])]]
  probes=[['a','b'],['c','d']];values={}
  for matrix,mon in zip(matrices,probes):
   rhs=[multiply(matrix,c) for c in solutions]
   for i,m in enumerate(mon):values[m]=[col[i] for col in rhs]
  values['holdout']=[Q.parse([1,1,1,1]),Q.parse([2,3,4,5])]
  states=[dict(Grade=[i,0,0],Dimension=2,Matrix=m,Probes=mon,Extra=['holdout']) for i,(m,mon) in enumerate(zip(matrices,probes))]
  retained=SimpleNamespace(ensure=lambda:values,proof=dict(AllOriginalSourcesAndHoldoutsRetained=True));progress=[]
  with patch('source.ch04.fusion_level10.high_ward_exact_rhs_cache.ExactRHSReuse',return_value=retained) as provider:
   result,actual,proof=project(SimpleNamespace(selected=[0,1],Q=Q),states,2,lambda s,**d:progress.append(s),exact_rhs_reuse=True)
  self.assertEqual(result,values);self.assertEqual(actual,[solutions,solutions]);self.assertEqual(provider.call_count,1)
  self.assertEqual(len(proof['NativeTargetCertificates']),2);self.assertFalse(proof['AdaptiveCRTUsed'])
  self.assertTrue(proof['AllOriginalColumnsExactlyCertified']);self.assertTrue(proof['AllOriginalSourcesAndHoldoutsRetained'])
  self.assertEqual(progress,['native-exact-batched-Dixon-projection']*2)
 def test_no_uncached_or_approximate_rhs_mode(self):
  with self.assertRaises(AssertionError):project(None,[],1,None)
