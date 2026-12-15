"""Top-order split Ward kernels must equal complete canonical brackets."""
import unittest
from fractions import Fraction as F
from source.ch04.full_color_rotation import ward as W
from .high_ward_boundary_kernel import split_ward,expand_left_component
from .high_ward_gram_scope import gram_bracket_grades,star_product_grades
from .high_ward_row_action import RowSuperderivation


from .high_ward_boundary_regression import canonical_cases


class BoundaryKernelTests(unittest.TestCase):
    def test_all_boundary_types_against_full_star_bracket(self):
        self.assertEqual(canonical_cases(),5)

    def test_opposite_parity_and_input_cutoff_are_enforced(self):
        x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j)
        g={((x,x),(),(0,)):W.P.ONE}
        with self.assertRaises(AssertionError):split_ward(g,{((x,),(),()):W.P.ONE},{((x,),(),()):W.P.ONE},W)
        with self.assertRaises(ValueError):split_ward(g,{((x,)*6,(),()):W.P.ONE},{((),(),(0,)):W.P.ONE},W)

    def test_individual_half_contacts_cancel_only_after_both_halves_are_added(self):
        x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j)
        f=0;fb=W.B.action()['f']['bar'][0];fs=tuple(sorted({f,fb,2,3}))[:3]
        g={((x,x),(),(f,)):W.P.ONE,((),(x,),(fb,)):W.P.ONE}
        a={((x,x,x),(x,),()):W.P.ONE};b={((),(),fs):W.P.ONE}
        action=RowSuperderivation(g,W)
        lhs=W.product(action.apply(W.dagger(a)),b);rhs=W.product(W.dagger(a),action.apply(b))
        scope=gram_bracket_grades((3,1,0),(0,0,3))
        self.assertTrue(any(tuple(map(len,m)) not in scope for m in set(lhs)|set(rhs)))
        total=W.P.linear([(1,lhs),(1,rhs)])
        self.assertTrue(all(tuple(map(len,m)) in scope for m in total))
        self.assertEqual(total,W.product(g,W.product(W.dagger(a),b),bracket=True))
        self.assertIn((2,1,2),star_product_grades((3,1,0),(0,1,2)))

    def test_saved_CG_expression_executes_with_all_terms_and_trace_scale(self):
        from types import SimpleNamespace
        x=next(i for i,j in enumerate(W.B.action()['x']['bar']) if i==j)
        g={((x,x),(),(0,)):W.P.ONE};action=RowSuperderivation(g,W)
        a={((x,)*5,(),()):W.P.ONE};b={((x,)*3,(),(W.B.action()['f']['bar'][0],)):W.P.ONE}
        def add(out,p,c):
            for m,q in p.items():W.P.addto(out,m,W.P.qmul(c,q))
        e=SimpleNamespace(by_id={'A':dict(ID='A',ExpectedRows=1),'B':dict(ID='B',ExpectedRows=1)},W=W,
            Q=SimpleNamespace(parse=lambda q:tuple(map(F,q))),actions=[action],add=add,
            sym=SimpleNamespace(component=lambda sid,*args:a if sid=='A' else b))
        c=dict(ColorComponent=0,LeftComponent=0,RightComponent=0,
            LeftActionTerms=[(0,0,['1','0','0','0']),(0,0,['2','0','0','0'])],LeftExpressionScale=7)
        got=expand_left_component(e,dict(LeftSector='A',RightSector='B'),c,0,0)
        self.assertEqual(got,W.P.scaled(W.product(action.apply(W.dagger(a)),b),21))
