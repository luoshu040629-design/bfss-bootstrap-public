import unittest
from .high_ward_raw_row_selection import select_original_rows

class RawRowSelectionTests(unittest.TestCase):
 def test_original_rows_are_selected_from_lower_minor_not_rref_coordinates(self):
  rows=[{3:(2,0)},{3:(4,0)},{}]
  def reduction(data,threads):
   self.assertIs(data,rows)
   return [{3:(1,0)}],dict(Passed=True,AllInputRowsReplayed=True,NonzeroOriginalInputMinor={'InputRows':[1]})
  indices,proof=select_original_rows(rows,reduction,threads=3)
  self.assertEqual(indices,[1]);self.assertEqual(rows[indices[0]],{3:(4,0)})
  self.assertTrue(proof['AffineLinearityPreservesTheCertifiedSpan'])
 def test_missing_full_exact_replay_is_rejected(self):
  def bad(data,threads):return [{3:(1,0)}],dict(Passed=True,AllInputRowsReplayed=False)
  with self.assertRaises(AssertionError):select_original_rows([{3:(1,0)}],bad)
 def test_zero_rank_requires_every_original_row_to_be_zero(self):
  def zero(data,threads):return [],dict(Passed=True,AllInputRowsReplayed=True)
  self.assertEqual(select_original_rows([{},{}],zero)[0],[])
  with self.assertRaises(AssertionError):select_original_rows([{1:(1,0)}],zero)
if __name__=='__main__':unittest.main()
