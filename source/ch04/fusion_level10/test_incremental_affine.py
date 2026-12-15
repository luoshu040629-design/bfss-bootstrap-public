"""Check affine nesting and reuse of previously admitted auxiliary rows."""
import unittest
from . import high_ward_incremental_affine as I
from . import ward_auxiliary as A


def row(coefficients, rhs=0):
    return {'Coefficients': coefficients, 'RHS': rhs}


class IncrementalAffineTests(unittest.TestCase):
    def test_pullback_and_composition_reuse_old_map(self):
        old={'z': {'Offset': 3, 'Terms': {'q': 2}}}
        new={'q': {'Offset': 1, 'Terms': {'r': -1}}}
        transformed=I.substitute(row({'z': 1,'a': 2},7),old,['a'])
        self.assertEqual(transformed, row({'q':A.parse(2),'a':A.parse(2)},A.parse(4)))
        self.assertEqual(I.compose(old,new),
                         {'z':{'Offset':A.parse(5),'Terms':{'r':A.parse(-2)}}})
        with self.assertRaises(KeyError):
            I.substitute(row({'unknown':1}),old)

    def test_second_chart_preserves_nonzero_offset(self):
        result = I.reduce([row({'x': 2, 'y': 1}, 3),
                           row({'y': 1, 'z': -1}, 1)], ['x', 'y', 'z'])
        self.assertTrue(result['Consistent'])
        self.assertEqual(result['NewEqualityRank'], 2)
        self.assertEqual(result['NewFreeVariables'], ['z'])
        self.assertEqual(result['Chart']['x']['Offset'], A.parse(1))
        self.assertEqual(result['Chart']['x']['Terms'], {'z': A.parse('-1/2')})
        self.assertEqual(result['Chart']['y']['Offset'], A.parse(1))
        self.assertFalse(result['OldSystemReeliminated'])

    def test_pivot_order_need_not_be_lexicographic(self):
        result = I.reduce([row({'y': 1, 'z': 1}, 2),
                           row({'x': 1, 'y': 1}, 3)], ['x', 'y', 'z'])
        self.assertEqual(result['Chart']['x']['Offset'], A.parse(1))
        self.assertEqual(result['Chart']['x']['Terms'], {'z': A.ONE})

    def test_previous_auxiliary_coupling_is_not_lost(self):
        result = I.reduce([row({'a': 1, 'x': -2})], ['x'], ['a'],
                          [row({'a': 1, 'x': -1})])
        self.assertTrue(result['Consistent'])
        self.assertEqual(result['NewFreeVariables'], [])
        self.assertEqual(result['Chart']['x'], {'Offset': A.ZERO, 'Terms': {}})
        self.assertFalse(result['AuxiliaryVariablesSetToZero'])
        with self.assertRaises(ValueError):
            I.reduce([row({'a': 1, 'x': -2})], ['x'], ['a'])

    def test_exact_contradiction_witness(self):
        rows = [row({'x': 1}, 2), row({'x': 2}, 5)]
        result = I.reduce(rows, ['x'])
        self.assertFalse(result['Consistent'])
        replay = {}
        for index, coefficient in result['Witness'].items():
            source = {'x': A.parse(rows[index]['Coefficients']['x']),
                      I.CONSTANT: A.parse(-rows[index]['RHS'])}
            A.axpy(replay, source, coefficient)
        self.assertEqual(replay, result['ExactContradiction'])
        self.assertEqual(set(replay), {I.CONSTANT})

    def test_exact_quadratic_field(self):
        result = I.reduce([row({'x': [0, 1], 'y': -1}, 1)], ['x', 'y'])
        self.assertEqual(result['Chart']['x']['Offset'], A.parse([0, '1/2']))
        self.assertEqual(result['Chart']['x']['Terms'], {'y': A.parse([0, '1/2'])})


if __name__ == '__main__':
    unittest.main()
