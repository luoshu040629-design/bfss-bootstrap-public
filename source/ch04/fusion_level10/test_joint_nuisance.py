import unittest
from . import ward_auxiliary as A
from .high_ward_joint_nuisance import split_raw,attach_actions,physical_consequences

class JointNuisanceTests(unittest.TestCase):
 def test_raw_auxiliary_offset_does_not_alias_released_coordinates(self):
  physical,aux=split_raw({10:A.ONE,6654:A.parse(2),6784:A.parse(3)},A)
  self.assertEqual(physical,{10:A.ONE});self.assertEqual(aux,{-133:A.parse(2),-3:A.parse(3)})
  row=attach_actions({6654:A.parse(7),6656:A.parse(11)},aux,[A.ONE,A.parse(5)],A)
  self.assertEqual(row[6654],A.parse(7));self.assertEqual(row[-133],A.parse(2));self.assertEqual(row[-2],A.ONE)
 def test_auxiliary_values_are_existentially_eliminated(self):
  # z+x=0, z+y=0 -> x-y=0; neither x nor y is set to zero.
  reduced=[{-3:A.ONE,1:A.ONE},{1:A.ONE,2:A.parse(-1)}]
  physical,nuisance=physical_consequences(reduced)
  self.assertEqual(physical,[{1:A.ONE,2:A.parse(-1)}]);self.assertEqual(len(nuisance),1)
 def test_unknown_auxiliary_column_is_rejected(self):
  with self.assertRaises(AssertionError):split_raw({6785:A.ONE},A)
if __name__=='__main__':unittest.main()
