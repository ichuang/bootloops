"""`ftqc.exact` against definitions computed another way: enumeration and the `decimal` module."""

import decimal
import itertools
import unittest
from fractions import Fraction as F

from ftqc import exact

VALUES = [F(1, 3), F(2, 7), F(10**40 + 1, 10**45), F(999999, 1000000), F(1, 2**200), F(12345678901234567890, 7), F(3)]


def rounded(x, digits, mode):
    """Round x with `decimal`, whose division is correctly rounded in the given direction."""
    with decimal.localcontext(prec=digits, rounding=mode, Emin=-10**6, Emax=10**6):
        return F(decimal.Decimal(x.numerator) / decimal.Decimal(x.denominator)) if max(
            len(str(x.numerator)), len(str(x.denominator))) <= digits else None


class ExactTest(unittest.TestCase):
    def test_rounding_is_outward_and_tight(self):
        for x in VALUES:
            for sig in (3, 10, 50):
                with self.subTest(x=x, sig=sig):
                    hi, lo = exact.up(x, sig), exact.down(x, sig)
                    self.assertLessEqual(lo, x)
                    self.assertLessEqual(x, hi)
                    self.assertLessEqual(hi - lo, x * F(1, 10 ** (sig - 1)))
                    for v in (hi, lo):  # a finite decimal, so the receipt can print it exactly
                        d = v.denominator
                        while d % 10 == 0:
                            d //= 10
                        for p in (2, 5):
                            while d % p == 0:
                                d //= p
                        self.assertEqual(d, 1)

    def test_rounding_direction_against_decimal(self):
        for x in VALUES:
            up, down = rounded(x, 60, decimal.ROUND_CEILING), rounded(x, 60, decimal.ROUND_FLOOR)
            if up is not None:
                self.assertGreaterEqual(exact.up(x), up if up == x else x)
                self.assertLessEqual(exact.down(x), down if down == x else x)
        self.assertNotEqual(exact.up(F(1, 3)), exact.down(F(1, 3)))
        for f in (exact.up, exact.down):
            self.assertEqual(f(0), 0)

    def test_binomial_tail_by_enumeration(self):
        for n, q in itertools.product((1, 4, 7), (F(0), F(1, 5), F(2, 3), F(1))):
            for t in range(-1, n + 1):
                want = sum((q ** sum(b) * (1 - q) ** (n - sum(b)) for b in itertools.product((0, 1), repeat=n) if sum(b) > t), F(0))
                self.assertEqual(exact.binomial_tail(n, t, q), want, (n, t, q))
        for q in (F(-1, 9), F(10, 9)):
            self.assertRaises(ValueError, exact.binomial_tail, 3, 1, q)

    def test_sci_is_not_below_and_is_tight(self):
        for x in VALUES + [F(99999, 100000), F(10**9)]:
            for digits in (1, 2, 4):
                s = exact.sci(x, digits)
                self.assertGreaterEqual(F(s), x)
                self.assertLessEqual(F(s), x * (1 + F(1, 10 ** (digits - 1))))
                self.assertEqual(len(s.split("e")[0].replace(".", "")), digits)
        self.assertEqual((exact.sci(0), exact.sci(F(99999, 100000), 2)), ("0", "1.0e0"))

    def test_probability(self):
        self.assertEqual([exact.probability(v) for v in ("1/3", "0.25", 1, 0)], [F(1, 3), F(1, 4), 1, 0])
        for v in ("-1/3", "4/3", 2, "x", "1/0", 0.5, True, None):
            self.assertRaises(ValueError, exact.probability, v)

    def test_fields_and_names(self):
        exact.fields({"a": 1, "b": 2}, "a", "b")
        for obj in ({"a": 1}, {"a": 1, "b": 2, "c": 3}, ["a", "b"]):
            self.assertRaises(ValueError, exact.fields, obj, "a", "b")
        self.assertEqual(exact.names(["x", "y"]), frozenset("xy"))
        for items in (["x", "x"], [""], [1], "xy"):
            self.assertRaises(ValueError, exact.names, items)


if __name__ == "__main__":
    unittest.main()
