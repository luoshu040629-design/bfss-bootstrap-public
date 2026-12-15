import sqlite3,tempfile,unittest
from pathlib import Path
from .high_ward_modular_rhs_cache import ModularRHSCache
from .high_ward_modular_left import FourSplitField
from .high_ward_single_prime import transport_modular,replay_modular
from .test_auxiliary_realification import Q

class SinglePrimeTests(unittest.TestCase):
 def test_cache_preserves_basis_parts_and_rejects_another_prime(self):
  field=FourSplitField(17,6,4);values=[field.parse(['1/7','2/5','-1/2','3/4'])];mon=((1,),(),(2,))
  with tempfile.TemporaryDirectory() as folder:
   path=Path(folder)/'cache.sqlite3';cache=ModularRHSCache(path,dict(Source='A'),field)
   self.assertIsNone(cache.get(mon));cache.put(mon,values);cache.put(mon,values);cache.close()
   cache=ModularRHSCache(path,dict(Source='A'),field);self.assertEqual(cache.get(mon),values)
   cache.db.execute("UPDATE probes SET basis_parts='[]'");cache.db.commit()
   with self.assertRaises(AssertionError):cache.get(mon)
   cache.close()
   with self.assertRaises(AssertionError):ModularRHSCache(path,dict(Source='A'),FourSplitField(41,17,9))
 def test_chart_transport_retains_complex_and_sqrt2_parts(self):
  field=FourSplitField(17,6,4)
  chart=[[Q.parse([1,2,3,4]),Q.parse([0,1,1,0]),Q.ZERO],
         [Q.parse([3,0,-1,2]),Q.ONE,Q.parse(['1/3',0,2,0])]]
  columns=[[Q.parse([2,1,-1,0]),Q.parse([0,1,2,3])],[Q.ZERO,Q.ONE]]
  actual=transport_modular(columns,chart,field);expected=[]
  for column in columns:
   row={}
   for j in range(3):
    value=Q.ZERO
    for i in range(2):value=Q.add(value,Q.mul(chart[i][j],column[i]))
    residue=field.coefficients(field.parse(value))
    if any(residue):row[j]=residue
   expected.append(row)
  self.assertEqual(actual,expected)
 def test_full_modular_replay_rejects_wrong_solution(self):
  field=FourSplitField(17,6,4);matrix=[[Q.ONE,Q.parse([0,1,0,1])],[Q.ZERO,Q.ONE]]
  column=[Q.parse([1,2,3,4]),Q.parse([2,0,1,3])]
  rhs=[]
  for row in matrix:
   value=Q.ZERO
   for a,b in zip(row,column):value=Q.add(value,Q.mul(a,b))
   rhs.append(field.parse(value))
  replay_modular(matrix,[rhs],[column],field)
  wrong=[Q.add(column[0],Q.ONE),column[1]]
  with self.assertRaises(AssertionError):replay_modular(matrix,[rhs],[wrong],field)
