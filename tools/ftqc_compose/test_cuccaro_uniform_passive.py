from fractions import Fraction
import unittest

from .cuccaro_uniform_passive import broadcast_cut, report


class PassiveCutTests(unittest.TestCase):
    def test_cuts_and_null(self):
        self.assertEqual(broadcast_cut(Fraction(1, 4)), 1)
        self.assertEqual(broadcast_cut(Fraction(1, 10)), 3)
        self.assertEqual(report(436)["proven_half_diamond_lower"], "0")
        row = report(512)
        self.assertEqual((row["top_input_passive_ticks_at_least"],
                          row["first_broadcast_tick"],
                          row["proven_half_diamond_lower"]), (3570, 3041, "1/4"))

    def test_symmetric_clone_marginals(self):
        # Direct index expansion of 2/3 S (|i><j| tensor I) S for all matrix units.
        for i in (0, 1):
            for j in (0, 1):
                matrix = [[Fraction() for _ in range(4)] for _ in range(4)]
                for k in (0, 1):
                    for x, y in ((i, k), (k, i)):
                        for u, v in ((j, k), (k, j)):
                            matrix[2*x+y][2*u+v] += Fraction(1, 6)
                for a in (0, 1):
                    for b in (0, 1):
                        left = sum(matrix[2*a+r][2*b+r] for r in (0, 1))
                        right = sum(matrix[2*r+a][2*r+b] for r in (0, 1))
                        expected = Fraction(2, 3)*(a == i and b == j) + Fraction(1, 6)*(i == j and a == b)
                        self.assertEqual((left, right), (expected, expected))

    def test_monogamy_and_false_bound(self):
        # U,V columns span the two Bell ranges. Gram of U concatenated
        # with V has 2x2 identity diagonal blocks and I/2 cross blocks.
        def column(bit, first):
            return tuple(int((r == b and a == bit) if first else (r == a and b == bit))
                         for r in range(2) for a in range(2) for b in range(2))
        cols = [column(bit, first) for first in (False, True) for bit in (0, 1)]
        gram = [[Fraction(sum(a*b for a, b in zip(v,w)), 2) for w in cols] for v in cols]
        self.assertEqual(gram, [[1,0,Fraction(1,2),0], [0,1,0,Fraction(1,2)],
                                [Fraction(1,2),0,1,0], [0,Fraction(1,2),0,1]])
        self.assertEqual(max(map(sum,gram)), Fraction(3,2))
        self.assertNotEqual(max(map(sum,gram)), 1)
