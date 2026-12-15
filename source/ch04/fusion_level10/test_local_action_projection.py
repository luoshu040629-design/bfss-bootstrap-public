"""Check exact row-space interpolation without materializing target polynomials."""
import importlib.util,types,unittest
from pathlib import Path
from fractions import Fraction as F
from .high_ward_local_action_projection import LocalActionProjection
spec=importlib.util.spec_from_file_location('local_projection_test_q4',Path(__file__).with_name('exact-q4-v2.py'))
Q=importlib.util.module_from_spec(spec);spec.loader.exec_module(Q)


def rational_inverse(q):
    assert not any(q[1:]);return (1/q[0],F(0),F(0),F(0))


class LocalProjectionTests(unittest.TestCase):
    def make(self,single=False):
        mons=[((0,0),(),()),((0,1),(),()),((1,1),(),())]
        columns=[[1,0,1],[0,1,1]] if not single else [[1]]
        mons=mons if not single else mons[:1]
        target=dict(ID='target',Grade=[2,0,0],ExpectedRows=len(columns))
        def coefficient(sid,row,ci,si,mon,dagger=False):
            return (F(columns[row][mons.index(mon)]),F(0),F(0),F(0))
        oracle=types.SimpleNamespace(coefficient=coefficient,dagger_preimage=lambda m:(m,Q.ONE))
        engine=types.SimpleNamespace(Q=Q,oracle=oracle,sym=None,
            kernel=types.SimpleNamespace(legacy=types.SimpleNamespace(S=types.SimpleNamespace(inv=rational_inverse))),
            progress=lambda *a,**k:None)
        p=LocalActionProjection.__new__(LocalActionProjection);p.E=engine;p.Q=Q;p.O=oracle;p.sym=None;p.proofs=[];p.basis_proof='fixture'
        p.sample=lambda sid,row,ci,si,rng:rng.choice(mons)
        expected=[[Q.parse(['3','0','0','0']),Q.parse(['0','0','1','0'])],
                  [Q.parse(['1','0','0','0']),Q.parse(['0','1','0','0'])]] if not single else [[Q.parse(['3','0','0','0'])]]
        def rhs(sid,ci,coupling,mon,dagger):
            values=[coefficient('target',j,ci,si=0,mon=mon) for j in range(len(columns))]
            out=[]
            for vector in expected:
                value=Q.ZERO
                for a,b in zip(values,vector):value=Q.add(value,Q.mul(a,b))
                out.append(value)
            return tuple(out)
        p.rhs=rhs
        return p,target,expected

    def test_exact_complex_interpolation_and_fresh_support_probe(self):
        p,target,expected=self.make();source=dict(ID='source',ExpectedRows=2)
        actual=p.project(source,0,[],[(target,j) for j in range(2)],0)
        self.assertEqual(actual,expected)
        self.assertGreater(p.proofs[0]['ExtraExactProbes'],0)
        self.assertFalse(p.proofs[0]['FullPolynomialExpansionPerformed'])

    def test_one_monomial_space_needs_no_nonexistent_fresh_probe(self):
        p,target,expected=self.make(single=True)
        actual=p.project(dict(ID='source',ExpectedRows=1),0,[],[(target,0)],0)
        self.assertEqual(actual,expected)
        self.assertEqual(p.proofs[0]['ExtraExactProbes'],0)
        self.assertTrue(p.proofs[0]['ExactIdentityInCertifiedRowSpan'])

    def test_multiple_complex_right_hand_sides(self):
        p,_,_=self.make();one=Q.ONE;neg=Q.neg(one);imag=Q.parse(['0','0','1','0'])
        rhs=[[Q.add(one,imag),Q.parse(['0','1','0','0'])],
             [Q.add(one,Q.neg(imag)),Q.parse(['0','-1','0','0'])]]
        result=p.solve_many([[one,one],[one,neg]],rhs)
        self.assertEqual(result,[[one,imag],[Q.ZERO,Q.parse(['0','1','0','0'])]])
