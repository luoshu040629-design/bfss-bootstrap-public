import sqlite3,tempfile,unittest
from pathlib import Path
from types import SimpleNamespace
from .high_ward_exact_rhs_cache import ExactRHSDiskCache,ExactRHSReuse
from .high_ward_modular_left import FourSplitField
from .test_auxiliary_realification import Q

class ExactRHSCacheTests(unittest.TestCase):
 def test_persistent_exact_coefficients_and_identity(self):
  with tempfile.TemporaryDirectory() as folder:
   path=Path(folder)/'cache.sqlite3';mon=((1,2),(),(3,));values=[Q.parse(['1/7','2/5','-1/2','0'])]
   cache=ExactRHSDiskCache(path,dict(Source='A'));self.assertIsNone(cache.get(mon,Q));cache.put(mon,values);cache.put(mon,values);cache.close()
   cache=ExactRHSDiskCache(path,dict(Source='A'));self.assertEqual(cache.get(mon,Q),values);cache.close()
   with self.assertRaises(AssertionError):ExactRHSDiskCache(path,dict(Source='B'))
 def test_damaged_record_never_used(self):
  with tempfile.TemporaryDirectory() as folder:
   cache=ExactRHSDiskCache(Path(folder)/'cache.sqlite3',dict(Source='A'));mon=((),(),());cache.put(mon,[Q.ONE]);cache.db.execute("UPDATE probes SET coefficients='[]'");cache.db.commit()
   with self.assertRaises(AssertionError):cache.get(mon,Q)
   cache.close()
 def test_two_primes_subsets_and_exact_replay_share_one_rhs(self):
  mono=[((0,),(),()),((1,),(),()),((2,),(),())];values={m:[Q.parse([i+1,1,2,-1]),Q.parse([1,i,0,2])] for i,m in enumerate(mono)}
  reuse=ExactRHSReuse.__new__(ExactRHSReuse);reuse.values=values;reuse.ready=True;reuse.function=SimpleNamespace(selected=[0,1]);reuse.states=[dict(Probes=mono[:2]),dict(Probes=mono[2:])]
  for field in [FourSplitField(17,6,4),FourSplitField(41,17,9)]:
   self.assertEqual(reuse.modular(field),[[[field.parse(values[m][i]) for m in s['Probes']] for i in range(2)] for s in reuse.states])
   self.assertEqual(reuse.modular(field,[1]),[[[field.parse(values[m][1]) for m in s['Probes']]] for s in reuse.states])
  self.assertEqual(reuse.exact(),[[[values[m][i] for m in s['Probes']] for i in range(2)] for s in reuse.states])
