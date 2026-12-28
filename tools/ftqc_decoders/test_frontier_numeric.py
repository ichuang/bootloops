import unittest
from fractions import Fraction

from .frontier_numeric import Mass, ArbMass, arb_precision, endpoint_fraction


class DyadicTests(unittest.TestCase):
    def assertEncloses(self, mass, exact):
        self.assertLessEqual(endpoint_fraction(mass.lower), exact)
        self.assertGreaterEqual(endpoint_fraction(mass.upper), exact)
        for m, _ in (mass.lower, mass.upper):
            self.assertLessEqual(m.bit_length(), 63)

    def test_fraction_conversion_and_serialization(self):
        for x in (Fraction(0), Fraction(1), Fraction(1, 3),
                  Fraction(2**4095 - 1, 2**4096 - 1)):
            mass = Mass.from_fraction(x)
            self.assertEncloses(mass, x)
            self.assertEqual(mass.raw(), {"lower": list(mass.lower),
                                          "upper": list(mass.upper)})
        with self.assertRaises(TypeError):
            Mass.from_fraction("1/3")
        with self.assertRaises(ValueError):
            Mass.from_fraction(-1)

    def test_trace_enclosure(self):
        a = Mass.from_fraction(Fraction(1, 3))
        b = Mass.from_fraction(Fraction(2, 7))
        self.assertEncloses(a * b + b * b, Fraction(2, 21) + Fraction(4, 49))
        self.assertEqual(Mass.from_fraction(0) * a, Mass.from_fraction(0))
        self.assertEqual(Mass.from_fraction(0) + a, a)

    def test_huge_exponent_gap(self):
        one = Mass.from_fraction(1)
        tiny = Mass((1, -10**9), (1, -10**9))
        result = one + tiny
        self.assertEqual(endpoint_fraction(result.lower), 1)
        self.assertEqual(result.upper, (2**62 + 1, -62))
        self.assertEqual((tiny * tiny).lower, (1, -2 * 10**9))

    def test_carry_and_tie_boundaries(self):
        a = Mass((2**63 - 1, 0), (2**63 - 1, 0))
        b = Mass((1, 0), (1, 0))
        self.assertEqual((a + b).lower, (2**62, 1))
        x = Fraction(2**63 + 1, 2**63)
        m = Mass.from_fraction(x)
        self.assertEncloses(m, x)
        self.assertNotEqual(m.lower, m.upper)


class ArbTests(unittest.TestCase):
    def test_precision_scope_and_raw(self):
        try:
            from flint import ctx
        except ImportError:
            self.skipTest("python-flint is optional")
        original = ctx.prec
        with self.assertRaisesRegex(RuntimeError, "scope"):
            with arb_precision(64):
                self.assertEqual(ctx.prec, 64)
                x = ArbMass.from_fraction(Fraction(1, 3))
                raw = (x * x + x).raw()
                self.assertEqual(set(raw), {"midpoint", "radius"})
                self.assertEqual(len(raw["midpoint"]), 2)
                self.assertEqual(len(raw["radius"]), 2)
                raise RuntimeError("scope")
        self.assertEqual(ctx.prec, original)


if __name__ == "__main__":
    unittest.main()
