"""Independent Boolean-polynomial, geometric, and exhaustive syndrome controls."""

import unittest
from collections import Counter
from fractions import Fraction
from math import comb
from itertools import combinations

from ftqc_decoders.carry_bound import (
    _logical_spectrum_prefix, carry_bound, carry_sector_bound,
    rm_sector_correction, rm_sector_syndrome,
)


def direct_words(m, degree):
    # Puncture x=0 and generate the f(0)=1 coset by its evaluation rows.
    n = (1 << m) - 1
    words = [(1 << n) - 1]
    for mask in range(1, 1 << m):
        if mask.bit_count() <= degree:
            row = sum(1 << (x - 1) for x in range(1, n + 1) if (x & mask) == mask)
            words += [word ^ row for word in words]
    return words


class CarryBound(unittest.TestCase):
    def test_spectra_against_explicit_polynomials(self):
        for m, degree in [(3, 0), (3, 1), (4, 1), (4, 2), (4, 3), (5, 2), (6, 1)]:
            words = direct_words(m, degree)
            actual, cutoff = _logical_spectrum_prefix(m, degree, 1 << m)
            expected = Counter(w.bit_count() for w in words)
            self.assertEqual(cutoff, 1 << m)
            self.assertEqual(dict(actual), expected)
            # Dropping the origin-value condition would admit a zero word.
            wrong_coset = Counter((w ^ words[0]).bit_count() for w in words)
            self.assertNotEqual(dict(actual), wrong_coset)

    def test_minimum_word_count_by_independent_triples(self):
        for m in (5, 6, 9):
            # Ordered bases of a three-flat: choose an independent triple;
            # every flat appears (8-1)(8-2)(8-4) times.
            size = 1 << m
            expected = (size - 1) * (size - 2) * (size - 4) // (7 * 6 * 4)
            spectrum, _ = _logical_spectrum_prefix(m, m - 3, 12)
            self.assertEqual(dict(spectrum).get(7), expected)
            self.assertNotIn(9, dict(spectrum))

    def test_exhaustive_steane_syndromes_and_supports(self):
        # A nearest correction for the Hamming check is either empty or the
        # single site whose index is the 3-bit syndrome. An odd residual
        # has the wrong logical value. Enumerate every adversarial submask.
        n = 7
        wrong = set()
        for e in range(1 << n):
            syndrome = 0
            for i in range(n):
                if e & (1 << i):
                    syndrome ^= i + 1
            self.assertEqual(syndrome, rm_sector_syndrome(3, 1, e))
            self.assertEqual(rm_sector_correction(3, 1, syndrome),
                             1 << (syndrome - 1) if syndrome else 0)
            residual = e ^ (1 << (syndrome - 1) if syndrome else 0)
            if residual.bit_count() % 2:
                wrong.add(e)
        q = Fraction(1, 13)
        bad = Fraction(0)
        for marked in range(1 << n):
            can_fail = any((e & marked) == e for e in wrong)
            self.assertEqual(can_fail, marked.bit_count() >= 2)
            if can_fail:
                w = marked.bit_count()
                bad += q ** w * (1 - q) ** (n - w)
        self.assertEqual(carry_bound(3, (1,) * 5, q, independent=True), bad)
        self.assertGreater(bad, q * q)  # one fixed planted pair is an undercount
        self.assertEqual(carry_bound(3, [1], q), min(1, comb(7, 2) * q ** 2))

    def test_harmful_first_shell_against_explicit_supports(self):
        # At w=4 only weight-7 logicals can cause a failure. Count the
        # distinct four-element witnesses directly in the RM(2,5) coset.
        masks = set()
        for word in direct_words(5, 2):
            if word.bit_count() == 7:
                sites = [i for i in range(31) if (word >> i) & 1]
                masks.update(combinations(sites, 4))
        self.assertEqual(len(masks), 155 * comb(7, 4))
        q = Fraction(1, 100)
        tail = sum(comb(31, w) * q ** w * (1 - q) ** (31 - w) for w in range(5, 32))
        direct = len(masks) * q ** 4 * (1 - q) ** 27 + tail
        self.assertEqual(carry_bound(5, (2,) * 5, q, independent=True, max_shell=4), direct)
        radius = carry_bound(5, (2,) * 5, q, independent=True, max_shell=0)
        self.assertLess(direct, radius)

    def test_sector_orders_and_minimum_weight_ties(self):
        q = Fraction(1, 1000)
        x = carry_sector_bound(4, 1, q, independent=True)
        z = carry_sector_bound(4, 2, q, independent=True)
        self.assertLess(x, z)
        self.assertEqual(z, carry_bound(4, [1], q, independent=True))
        # Directly enumerate errors of weights <= 3. For each measured
        # syndrome independently select the minimum (weight, ordered tuple).
        leaders = {}
        for w in range(4):
            for support in combinations(range(15), w):
                err = sum(1 << i for i in support)
                syn = rm_sector_syndrome(4, 1, err)
                leaders.setdefault(syn, err)
        for syn, expected in leaders.items():
            self.assertEqual(rm_sector_correction(4, 1, syn), expected)
        with self.assertRaises(ValueError):
            rm_sector_syndrome(4, 1, 1 << 15)
        with self.assertRaises(ValueError):
            rm_sector_correction(4, 2, 1 << 4)

    def test_large_degree_fallback_and_domains(self):
        q = Fraction(1, 10000)
        # Neither side is quadratic; only minimum words enter this route.
        basic = carry_bound(7, [3], q, max_shell=0)
        self.assertLess(carry_bound(7, [3], q), basic)
        self.assertEqual(carry_bound(5, [0], '1'), 1)
        self.assertEqual(carry_bound(5, [4], '0'), 0)
        self.assertEqual(carry_bound(5, [1, 2, 3], q), carry_bound(5, [3], q))
        for m, degrees, p in [(5, [], q), (0, [0], q), (5, [5], q), (5, [True], q), (5, [1], True)]:
            with self.assertRaises(ValueError):
                carry_bound(m, degrees, p)


if __name__ == '__main__':
    unittest.main()
