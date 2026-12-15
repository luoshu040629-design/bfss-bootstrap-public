import unittest
from .high_ward_partial_export_plan import make_groups,owns,coordinate_hash
class FullExportPlanTests(unittest.TestCase):
 def test_all_remaining_347_blocks_appear_once(self):
  records=[dict(BlockIndex=i,Order=1+i%188,Bytes=(i+1)*100) for i in range(348)]
  groups,loads=make_groups(records);flat=[i for group in groups for i in group]
  self.assertEqual(len(groups),32);self.assertEqual(len(flat),347);self.assertNotIn(142,flat)
  self.assertEqual(set(flat)|{142},set(range(348)));self.assertTrue(all(groups))
 def test_duplicate_or_unknown_reuse_is_rejected(self):
  with self.assertRaises(AssertionError):make_groups([dict(BlockIndex=0,Order=1,Bytes=1)]*2,reused=[])
  with self.assertRaises(AssertionError):make_groups([dict(BlockIndex=0,Order=1,Bytes=1)],reused=[1])
 def test_every_upper_entry_has_one_owner_for_all_part_counts(self):
  for parts in [1,2,4]:
   coords=[(i,j) for i in range(11) for j in range(i,11)];seen=[]
   for part in range(parts):seen.extend((i,j) for i,j in coords if owns(i,part,parts))
   self.assertEqual(sorted(coords),sorted(seen));self.assertEqual(len(seen),len(set(seen)))
  self.assertEqual(coordinate_hash(coords),coordinate_hash(list(reversed(coords))))
if __name__=='__main__':unittest.main()
