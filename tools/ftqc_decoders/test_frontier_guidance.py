import unittest
from fractions import Fraction as F

from .frontier_guidance import (LIMIT, SCALE, bp, guide_probabilities,
                               odd_parity, prior_llr, probability,
                               transfer_priors)


class GuidanceTests(unittest.TestCase):
    def test_prior_and_logistic_symmetry(self):
        self.assertEqual(prior_llr(F(1, 2)), 0)
        self.assertEqual(prior_llr(0), LIMIT)
        self.assertEqual(prior_llr(1), -LIMIT)
        self.assertEqual(prior_llr(F(1, 4)), -prior_llr(F(3, 4)))
        self.assertEqual(probability(0), F(1, 2))

    def test_degree_one_syndrome_and_zero_tie(self):
        messages, posterior, bits = bp([(0,), ()], [F(1, 2), F(1, 2)], [1], 1)
        self.assertEqual(messages[0][0], -LIMIT)
        self.assertEqual(posterior, (-LIMIT, 0))
        self.assertEqual(bits, (1, 0))

    def test_min_sum_and_damping(self):
        p = F(1, 4)
        base = prior_llr(p)
        messages, _, _ = bp([(0,), (0,)], [p, p], [0], 1, algorithm='min_sum')
        expected = round(F(3 * base, 4))
        self.assertEqual(messages[0][0], expected)
        damped, _, _ = bp([(0,)], [p], [0], 1, damping=(17, 20))
        self.assertEqual(damped[0][0], round(F(17 * LIMIT, 20)))

    def test_sp_pair_and_flooding(self):
        p = F(1, 4)
        messages, _, _ = bp([(0,), (0,)], [p, p], [1], 1)
        self.assertEqual(messages[0][0], -prior_llr(p))
        self.assertEqual(messages[1][0], -prior_llr(p))

    def test_block_excludes_internal_checks_and_clips(self):
        priors = [F(1, 4)]
        messages = ({0: -8*SCALE, 1: 4*SCALE},)
        a, b = guide_probabilities(priors, messages, [(0,), (1,)])
        self.assertEqual(a, (F(1, 4),))
        self.assertEqual(b, (F(3, 4),))

    def test_transfer_parity_and_independence(self):
        self.assertEqual(odd_parity([F(1, 4), F(1, 4)]), F(3, 8))
        # Conditioning two independent equal priors on odd parity gives 1/2 each.
        self.assertEqual(transfer_priors([F(1, 4), F(1, 4)], [[0, 1]], [1]), (F(1, 2), F(1, 2)))
        self.assertEqual(transfer_priors([F(1, 4)], [[0]], [F(3, 4)]), (F(3, 4),))
        self.assertEqual(transfer_priors([0, 1], [[0, 1]], [0]), (F(0), F(1)))
        self.assertEqual(transfer_priors([F(1, 4)], [[0]], [None]), (F(1, 4),))

    def test_reject_inexact_and_duplicate(self):
        with self.assertRaises(TypeError):
            prior_llr("0.25")
        with self.assertRaises(ValueError):
            bp([(0, 0)], [F(1, 2)], [0], 1)
        with self.assertRaises(ValueError):
            transfer_priors([F(1, 2)], [[0], [0]], [0, 1])


if __name__ == '__main__':
    unittest.main()


class TransferReference(unittest.TestCase):
    def test_product_exclusion(self):
        from itertools import product
        for priors in product((F(0), F(1, 4), F(1, 2), F(3, 4), F(1)), repeat=3):
            total = odd_parity(priors)
            for q in (F(0), F(1, 3), F(1)):
                expected = list(priors)
                if total not in (0, 1):
                    for i, p in enumerate(priors):
                        rest = odd_parity(priors[:i] + priors[i+1:])
                        expected[i] = p * (q*(1-rest)/total + (1-q)*rest/(1-total))
                self.assertEqual(tuple(expected), transfer_priors(priors, [(2, 0, 1)], [q], quantize=False))
