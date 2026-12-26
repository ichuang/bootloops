"""Boundary cases for the exact class sweep."""
from fractions import Fraction as F
from itertools import permutations
import unittest
from .frontier import deadline, exact


class ExactTest(unittest.TestCase):
    def test_empty(self):
        self.assertEqual(exact([], 0), {0: F(1)})
        self.assertEqual(exact([], 1), {})
        self.assertEqual(exact([(3, 0, 1)], 1), {})

    def test_offsets_and_duplicates(self):
        columns = [(3, 1, F(1, 3)), (3, 1, F(1, 4)), (0, 2, 1), (4, 0, 0)]
        for order in permutations(range(4)):
            self.assertEqual(exact(columns, 3, order), {3: F(5, 12)})
            self.assertEqual(exact(columns, 0, order), {2: F(7, 12)})
            self.assertEqual(exact(columns, 4, order), {})

    def test_deadlines(self):
        c = [(m, 0, 1) for m in (0, 3, 2, 1, 0)]
        self.assertEqual(deadline(c), [2, 1, 3, 0, 4])
        self.assertEqual(deadline(c, True), [3, 1, 2, 4, 0])

    def test_reject(self):
        for col in [(-1, 0, 1), (1, 1 << 64, 1), (1, 0, "1"), (1, 0, 2),
                    (1 << 65536, 0, 1), (0, 0, F(1, 1 << 4096))]:
            with self.assertRaises(ValueError):
                exact([col], 0)
        with self.assertRaises(ValueError):
            exact([(1, 0, 1)] * 2, 0, [0, 0])
