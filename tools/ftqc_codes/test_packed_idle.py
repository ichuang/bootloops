"""Finite algebra, independent positive binomial tails, and adversarial memory controls."""

from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb
import unittest

from ftqc_codes import gf2
from ftqc_codes.packed_idle import Block, _algebra, _catalogue, _cosets, _scaled_tails, packed_idle


class PackedIdleTests(unittest.TestCase):
    def test_known_steane_and_negative_root_collision(self):
        cosets, _, _, g, dual = _algebra(Block(7, 1, 1))
        self.assertEqual({j for orbit in cosets for j in orbit}, {1, 2, 4})
        bases = [dual << i for i in range(3)]
        self.assertTrue(all(gf2.dot(x, y) == 0 for x in bases for y in bases))
        self.assertTrue(all(gf2.dot(g, y) == 0 for y in bases))
        logical = {g}
        for row in bases:
            logical |= {w ^ row for w in logical}
        self.assertEqual(min(v.bit_count() for v in logical), 3)
        zeros = {j for orbit in _cosets(7, 2) for j in orbit}
        self.assertTrue(zeros.intersection((-j) % 7 for j in zeros))
        with self.assertRaises(ValueError):
            _algebra(Block(7, 1, 2))

    def test_actual_css_ranks_and_consecutive_roots(self):
        for v in (Block(511, 295, 12), Block(1023, 723, 15), Block(2047, 1607, 20)):
            cosets, _, _, _, dual = _algebra(v)
            zeros = {j for orbit in cosets for j in orbit}
            self.assertTrue(set(range(1, 2*v.t+1)) <= zeros)
            self.assertEqual(zeros & {(-j) % v.n for j in zeros}, set())
            self.assertEqual(len(zeros), (v.n-v.k)//2)
            hx = [dual << i for i in range(len(zeros))]
            self.assertEqual(gf2.rank(hx), len(zeros))
            self.assertTrue(all(gf2.dot(x, y) == 0 for x in hx for y in hx))
            corrupted = hx.copy()
            corrupted[0] ^= 1
            self.assertFalse(all(gf2.dot(x, y) == 0 for x in corrupted for y in corrupted))

    def test_exact_tail_and_zero_or_unit_probability(self):
        blocks = _catalogue()
        denominator, numerators = _scaled_tails(blocks, Fraction(1, 2))
        for v in blocks:
            low = sum(comb(v.n, i) for i in range(v.t+1))
            self.assertEqual(Fraction(numerators[v], denominator), 1-Fraction(low, 1 << v.n))
        for p, expected in ((0, True), (1, False)):
            r = packed_idle(1017, 1, p)
            self.assertEqual(r["target_achieved"], expected)
        self.assertTrue(packed_idle(1017, 0, 1)["target_achieved"])
        self.assertEqual(packed_idle(0, 6, "1e-4")["physical_qubits"], 0)

    def test_primary_workload_and_positive_mass_sum(self):
        r = packed_idle(1017, 6, "1e-4")
        self.assertTrue(r["target_achieved"])
        self.assertTrue(r["minimum_over_arbitrary_catalogue_mixtures"])
        self.assertEqual((r["physical_qubits"], r["physical_locations"], r["capacity"]),
                         (1534, 9204, 1018))
        self.assertEqual([(g["n"],g["k"],g["radius"]) for g in r["block_groups"]],
                         [(1023,723,15),(511,295,12)])
        with localcontext() as ctx:
            ctx.prec = 80
            q = 1 - Decimal("0.9999")**6
            value = Decimal(0)
            for g in r["block_groups"]:
                n, t = g["n"], g["radius"]
                value += sum(Decimal(comb(n,j))*q**j*(1-q)**(n-j) for j in range(t+1,n+1))
            self.assertLessEqual(value, Decimal(r["upper"]))
            self.assertLess(Decimal(r["upper"]) - value, Decimal("1e-35"))
        # Per-length capacities of single blocks that individually pass the
        # budget. Enumerate every strictly cheaper stock-size mixture.
        for a in range(13):
            for b in range(4):
                for c in range(2):
                    if 127*a + 511*b + 1023*c < 1534:
                        self.assertLess(29*a + 331*b + 783*c, 1017)

    def test_domain_and_grid(self):
        r = packed_idle(513, 6, "1e-4")
        grid = r["grid"]
        self.assertGreaterEqual(grid["rows"] * grid["columns"], r["physical_qubits"])
        self.assertEqual(r["physical_locations"], r["qubit_ticks"])
        for args in ((-1,6,"1e-4"), (5,-1,0), (5,6,0.01), (1,0,0,"0")):
            with self.assertRaises(ValueError):
                packed_idle(*args)


if __name__ == "__main__":
    unittest.main()
