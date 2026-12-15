import unittest
from .high_ward_disconnected_rref import components

class DisconnectedRrefTests(unittest.TestCase):
 def test_transitive_overlap_is_one_component(self):
  rows=[{0:(1,0),3:(2,0)},{6:(1,0)},{3:(0,1),9:(1,0)},{9:(1,0),6:(1,0)}]
  self.assertEqual(components(rows),[[0,1,2,3]])
 def test_zeros_do_not_join_and_auxiliary_does_not_alias_release(self):
  rows=[{-133:(1,0),4:(1,0)},{6654:(1,0),5:(1,0)},{4:(2,0),5:(0,0)},{}]
  self.assertEqual(components(rows),[[0,2],[1]])
 def test_zero_only_system_has_no_active_blocks(self):
  self.assertEqual(components([{}, {7:(0,0)}]),[])
if __name__=='__main__':unittest.main()
