from fractions import Fraction as F
import unittest
from .frontier import exact, deadline
from .frontier_search import suffix, sweep, log_units
from .frontier_numeric import endpoint_fraction


class Search(unittest.TestCase):
    columns = [(3, 1, F(1, 3)), (1, 2, F(2, 9)), (2, 3, F(1, 7)), (0, 1, F(1, 2))]

    def test_logs(self):
        self.assertEqual(log_units(1, 0), 0)
        self.assertEqual(log_units(1, -1), -45426)
        self.assertEqual(log_units(3, -1), 26573)

    def test_orders(self):
        f, r = [deadline(self.columns, b) for b in (False, True)]
        with self.assertRaises(ValueError):
            sweep(self.columns, 0, r, suffix(self.columns, f))

    def test_lanes(self):
        try:
            import flint
        except ImportError:
            self.skipTest("requires python-flint")
        for reverse in (True, False):
            order = deadline(self.columns, reverse)
            for blocks in (None, [3]):
                tables = suffix(self.columns, order, blocks, lambda j, b: F(1, 4))
                for syndrome in range(4):
                    truth = exact(self.columns, syndrome, order)
                    for cap in (1, 8192):
                        rows, stats = sweep(self.columns, syndrome, order, tables,
                                            cap=cap, window=100, rational=True, precision=64)
                        self.assertLessEqual(stats["peak"], cap)
                        if cap == 8192:
                            self.assertEqual({k: v[1] for k, v in rows.items()}, truth)
                        for k, (fixed, kept, arb) in rows.items():
                            self.assertLessEqual(kept, truth[k])
                            self.assertLessEqual(endpoint_fraction(fixed.lower), kept)
                            self.assertGreaterEqual(endpoint_fraction(fixed.upper), kept)
                            raw = arb.raw()
                            self.assertLessEqual(abs(endpoint_fraction(raw["midpoint"]) - kept),
                                                 endpoint_fraction(raw["radius"]))
