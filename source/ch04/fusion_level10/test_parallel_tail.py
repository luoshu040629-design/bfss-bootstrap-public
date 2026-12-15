import unittest
from types import SimpleNamespace
from .test_auxiliary_realification import Q
from .high_ward_parallel_tail import finalize
from .high_ward_sparse_chart import compile_chart,transport

class ParallelTailTests(unittest.TestCase):
 def fixture(self):
  parse=lambda *q:Q.parse(q)
  states=[dict(Grade=[5,1,2],Dimension=2,Extra=['holdout'],Offset=4,Chart=[
   [parse(1,1,0,0),parse(0,0,1,0),Q.ZERO],[parse(-1,0,0,0),parse(0,0,0,1),parse(2,0,0,0)]])]
  solutions=[[[parse(1,0,1,0),parse(1,1,0,0)],[parse(0,1,0,1),Q.ZERO],[Q.ZERO,Q.ZERO]]]
  row=[parse(1,0,0,1),parse(0,1,-1,0)]
  values={'holdout':[]}
  for column in solutions[0]:
   value=Q.ZERO
   for a,b in zip(row,column):value=Q.add(value,Q.mul(a,b))
   values['holdout'].append(value)
  return states,solutions,values,lambda state,engine,mon:row
 def test_all_complex_parts_cancellations_offsets_and_zero_rows_match_original(self):
  states,solutions,values,basis=self.fixture();raw,proof=finalize(SimpleNamespace(Q=Q),states,solutions,values,1,lambda *a,**k:None,basis,native=False)
  columns=transport(solutions[0],compile_chart(states[0]['Chart'],3),Q)
  expected=[[[4+j,[str(v) for v in q[p:p+2]]] for j,q in sorted(column.items()) if any(q[p:p+2])] for column in columns for p in (0,2)]
  self.assertEqual(raw,expected);self.assertEqual(len(raw),6);self.assertEqual(proof['ExtraProbeChecks'],3)
 def test_bad_holdout_cannot_be_hidden_by_zero_or_sparse_transport(self):
  states,solutions,values,basis=self.fixture();values['holdout'][2]=Q.ONE
  with self.assertRaisesRegex(AssertionError,'Independent exact holdout failed'):
   finalize(SimpleNamespace(Q=Q),states,solutions,values,1,lambda *a,**k:None,basis,native=False)

if __name__=='__main__':unittest.main()
