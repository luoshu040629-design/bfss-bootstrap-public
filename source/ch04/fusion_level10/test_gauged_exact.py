import unittest
from .high_ward_crt_projection import MatrixPlan
from .high_ward_gauged_exact import replay,solve
from .test_auxiliary_realification import Q

def multiply(matrix,column):
 out=[]
 for row in matrix:
  value=Q.ZERO
  for a,b in zip(row,column):value=Q.add(value,Q.mul(a,b))
  out.append(value)
 return out

class GaugedExactTests(unittest.TestCase):
 def columns(self):
  return [[Q.parse(['1/7','2/5','3/11','-4/13']),Q.parse([2,-3,4,5])],
          [Q.parse([0,2,1,-1]),Q.parse(['-7/5','3/7','1/13','2/11'])]]
 def test_all_row_and_column_phases_and_failed_replay(self):
  gamma=[Q.parse([int(i==j) for i in range(4)]) for j in range(4)]
  for phase in range(4):
   matrix=[[Q.scale(Q.mul(gamma[r],gamma[c]),[[2,1],[1,3]][i][j]) for j,c in enumerate([phase,(phase+1)%4])] for i,r in enumerate([phase,(phase+2)%4])]
   plan=MatrixPlan(matrix,Q);columns=self.columns();rhs=[multiply(matrix,c) for c in columns]
   self.assertIsNotNone(plan.gauges);self.assertTrue(replay(plan,rhs,columns));self.assertTrue(plan.exact_replay(rhs,columns))
   result,proof=solve(plan,rhs);self.assertEqual(result,columns);self.assertEqual(proof['RationalSolveOrder'],2)
   self.assertEqual(proof['NativeRationalRightHandSides'],8);self.assertTrue(proof['AllCharacteristicZeroEquationsReplayed'])
   wrong=[list(c) for c in columns];wrong[1][0]=Q.add(wrong[1][0],gamma[phase])
   self.assertFalse(replay(plan,rhs,wrong))
 def test_mixed_field_requires_faithful_fallback(self):
  matrix=[[Q.parse([2,1,1,0]),Q.ONE],[Q.parse([1,0,0,1]),Q.parse([3,-1,0,1])]]
  plan=MatrixPlan(matrix,Q);self.assertIsNone(plan.gauges);columns=self.columns();rhs=[multiply(matrix,c) for c in columns]
  result,proof=solve(plan,rhs);self.assertEqual(result,columns);self.assertEqual(proof['RationalSolveOrder'],8)
  self.assertTrue(replay(plan,rhs,result));self.assertFalse(proof['RandomizedAuditUsed'])
 def test_native_rationals_do_not_mix_with_fraction_arithmetic(self):
  from .high_ward_native_q4 import NativeQ4
  N=NativeQ4();matrix=[[N.ONE,N.parse([0,1,0,0])],[N.parse([0,0,1,0]),N.parse([0,0,0,3])]]
  plan=MatrixPlan(matrix,N);column=[N.parse(q) for q in self.columns()[0]];rhs=[]
  for row in matrix:
   value=N.ZERO
   for a,b in zip(row,column):value=N.add(value,N.mul(a,b))
   rhs.append(value)
  result,proof=solve(plan,[rhs]);self.assertEqual(result,[column]);self.assertTrue(replay(plan,[rhs],result))
