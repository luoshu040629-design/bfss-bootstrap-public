"""Check row-action reuse against complete canonical star products."""
import unittest
from fractions import Fraction as F
from source.ch04.full_color_rotation import ward as W
from .high_ward_row_action import RowSuperderivation,gram_defect


class IncrementalWardReuseTests(unittest.TestCase):
    def setUp(self):
        self.x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j)
        self.f=0;self.fb=W.B.action()['f']['bar'][0]
        self.g={((self.x,self.x),(),(self.f,)):W.P.ONE,
                ((),(self.x,),(self.fb,)):(F(1),F(2),F(1),F(-1))}

    def poly(self,x=0,p=0,fs=()):
        return {((self.x,)*x,(self.x,)*p,tuple(sorted(fs))):W.P.ONE}

    def test_local_action_is_exact_on_existing_row_weights(self):
        action=RowSuperderivation(self.g,W)
        for poly in [self.poly(x=4),self.poly(x=3,fs=(self.fb,)),
                     self.poly(p=2),self.poly(x=2,fs=(self.f,self.fb)),
                     self.poly(x=1,p=2)]:
            self.assertEqual(action.apply(poly),W.product(self.g,poly,bracket=True))

    def test_gram_defect_keeps_third_quantum_contact(self):
        saw_third_contact=False
        for left,right in [(self.poly(p=2),self.poly(p=1,fs=(self.fb,))),
                           (self.poly(p=1,fs=(self.fb,)),self.poly(p=2))]:
            value=gram_defect(self.g,left,right,W)
            source=W.product(W.dagger(left),right)
            direct=W.product(self.g,source,bracket=True)
            expected=W.P.scaled(direct,(-1)**(W.parity(left)+1))
            self.assertEqual(value,expected)
            saw_third_contact|=4 in {W.weight(mon) for mon in value}
        self.assertTrue(saw_third_contact)

    def test_high_row_is_rejected_instead_of_dropping_contacts(self):
        with self.assertRaises(ValueError):
            RowSuperderivation(self.g,W).apply(self.poly(p=2,fs=(self.fb,)))
