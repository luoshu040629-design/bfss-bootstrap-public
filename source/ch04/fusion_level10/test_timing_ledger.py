import unittest
from .high_ward_timing_ledger import TimingLedger
class TimingLedgerTests(unittest.TestCase):
 def test_nested_buckets_do_not_double_count(self):
  now=[0.];timer=TimingLedger(lambda:now[0])
  with timer.scope('eval'):
   now[0]+=2
   with timer.scope('cg'):
    now[0]+=3
    with timer.scope('cg'):now[0]+=4
    now[0]+=1
   now[0]+=5
  result=timer.snapshot();self.assertEqual(result['Seconds'],{'eval':7.,'cg':8.});self.assertEqual(result['MeasuredSeconds'],15.);self.assertEqual(sum(result['ExclusivePercent'].values()),100.)
 def test_exception_restores_parent(self):
  now=[0.];timer=TimingLedger(lambda:now[0])
  with timer.scope('outer'):
   try:
    with timer.scope('inner'):now[0]+=2;raise ValueError
   except ValueError:pass
   now[0]+=3
  self.assertEqual(timer.snapshot()['Seconds'],{'outer':3.,'inner':2.})
