import unittest
from .high_ward_gram_scope import action_grades,gram_bracket_grades


class GramScopeTests(unittest.TestCase):
    def test_exact_row_action_has_no_third_channel_below_eleven(self):
        self.assertEqual(action_grades((3,0,1)),{(2,0,2),(3,1,0),(5,0,0)})
        self.assertIn((0,0,0),action_grades((0,2,1),third=True))
        self.assertNotIn((0,0,0),action_grades((0,2,1)))

    def test_source_contacts_are_retained_in_addition_to_Q_contacts(self):
        source=gram_bracket_grades((1,1,0),(1,1,1))
        # Input weight 15: the Q third contact has weight 4; the first
        # contact inside the star source also contributes weight-10 rows.
        self.assertIn((2,0,0),source)
        self.assertIn((3,1,0),source)
        self.assertIn((4,2,0),source)
