"""Compare reverse coefficient access against full exact bracket expansion."""
import unittest
from fractions import Fraction as F
from source.ch04.full_color_rotation import ward as W
from .high_ward_reverse_functional import reverse_functional


def mul(a,b):
    ar,as_,ai,ais=a;br,bs,bi,bis=b
    return (ar*br+2*as_*bs-ai*bi-2*ais*bis,
            ar*bs+as_*br-ai*bis-ais*bi,
            ar*bi+2*as_*bis+ai*br+2*ais*bs,
            ar*bis+as_*bi+ai*bs+ais*br)


class ReverseFunctionalTests(unittest.TestCase):
    def test_index_matches_complete_reverse_functionals_including_quartic_H(self):
        from .high_ward_reverse_index import ReverseIndex
        x=0;p=W.B.action()['x']['bar'][x];f=0;fb=W.B.action()['f']['bar'][f]
        generators=[{((x,x),(),(f,)):W.P.ONE},
                    {((x,x,x,x),(),()):W.P.ONE},
                    {((x,),(),(f,)):(F(1),F(2),F(-1),F(0))}]
        sources=[{((),(p,p),(fb,)):W.P.ONE},
                 {((),(p,p,p,p),()):W.P.ONE},
                 {((x,),(p,),tuple(sorted((f,fb)))):W.P.ONE}]
        for gen in generators:
            index=ReverseIndex(gen,W)
            for source in sources:
                grade=tuple(map(len,next(iter(source))))
                full=W.product(gen,source,bracket=True)
                for mon in set(full)|{((),(),())}:
                    self.assertEqual(index.coefficient(mon,grade),reverse_functional(gen,mon,grade,W))

    def test_reverse_access_matches_full_polynomial_with_quantum_contacts(self):
        x=0;p=W.B.action()['x']['bar'][x]
        f=0;fb=W.B.action()['f']['bar'][f]
        generators=[{((x,x),(),(f,)):W.P.ONE},
                    {((x,),(),(f,)):W.P.ONE},
                    {((),(p,),(f,)):(F(1),F(2),F(-1),F(1))}]
        sources=[{((),(p,p),(fb,)):(F(2),F(-1),F(1),F(0))},
                 {((),(p,p,p),(fb,)):W.P.ONE},
                 {((x,),(),(fb,)):W.P.ONE}]
        found_three_contact=False
        for gen in generators:
            for source in sources:
                grade=tuple(map(len,next(iter(source))))
                full=W.product(gen,source,bracket=True)
                outputs=set(full)|{((),(),())}
                for output in outputs:
                    functional=reverse_functional(gen,output,grade,W)
                    value=W.P.ZERO
                    for mon,q in functional.items():
                        term=mul(q,source.get(mon,W.P.ZERO))
                        value=tuple(a+b for a,b in zip(value,term))
                    self.assertEqual(value,full.get(output,W.P.ZERO))
                if next(iter(gen))==((x,x),(),(f,)) and grade==(0,2,1):
                    self.assertIn(((),(),()),full)
                    found_three_contact=True
        self.assertTrue(found_three_contact)

    def test_fermion_permutations_and_mixed_generator_terms(self):
        f=0;fb=W.B.action()['f']['bar'][f]
        other=next(i for i in range(128) if i not in (f,fb))
        x=1;p=W.B.action()['x']['bar'][x]
        gen={((x,),(),tuple(sorted((f,other)))):W.P.ONE,
             ((x,),(),tuple(sorted((fb,other)))):(F(0),F(1),F(0),F(-1))}
        source={((),(p,p),tuple(sorted((f,fb)))):W.P.ONE}
        full=W.product(gen,source,bracket=True)
        self.assertTrue(full)
        for output,expected in full.items():
            functional=reverse_functional(gen,output,(0,2,2),W)
            value=W.P.ZERO
            for mon,q in functional.items():
                value=tuple(a+b for a,b in zip(value,mul(q,source.get(mon,W.P.ZERO))))
            self.assertEqual(value,expected)


if __name__=='__main__':unittest.main()
