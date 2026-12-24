from fractions import Fraction
from itertools import product
import unittest

from .active_six_width import pilot, report


class WidthTests(unittest.TestCase):
    def test_independent_affine_intersections(self):
        # For linear evaluations with constant one, the simultaneous-one
        # solutions form the kernel of the factor coefficient matrix. At
        # non-origin points the product therefore weighs 2^(m-rank)-1.
        from collections import Counter
        from ftqc_codes.gf2 import rank
        for m in (2,3,4):
            by_rank=Counter((1<<(m-rank(list(rows))))-1 for rows in product(range(1<<m),repeat=m-1))
            self.assertEqual({str(j):n for j,n in sorted(by_rank.items())},pilot(m)["product_weight_histogram"])

    def test_unmasked_counterexample(self):
        # Computational repetition on three bits admits arbitrary length
        # coordinatewise products on the same registers. A physical Z on
        # one scalar coordinate is a logical Z in this outer code.
        for bits in product(range(2), repeat=4):
            mask=7
            for b in bits:
                mask &= 7*b
            self.assertEqual(mask,7*int(all(bits)))
        self.assertLess(3,2**4)
        self.assertGreater(Fraction(report(5)["input_coordinate_exposure_lower"]),Fraction(1,10**10))
