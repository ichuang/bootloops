from fractions import Fraction as F
import unittest
from .frontier_decode import search, partition


class DecodeTests(unittest.TestCase):
    def test_exact_dyadics(self):
        c = [(1, 1, F(1, 4)), (1, 0, F(1, 8))]
        for guided in (False, True):
            x = search(c, 1, guided=guided)
            self.assertEqual(x["label"], 1)
            self.assertEqual(x["top"][0]["lower"], [7, -5])
            self.assertEqual(x["margin"], [[1, -3], [1, -3]])
            self.assertTrue(x["settled"])

    def test_tie(self):
        x = search([(0, 1, F(1, 2))], 0, escalate=False)
        self.assertFalse(x["settled"])
        self.assertEqual(x["label"], 0)

    def test_impossible(self):
        x = search([], 1)
        self.assertIsNone(x["label"])
        self.assertEqual([h["window"] for h in x["history"]], [13, 22])

    def test_partition(self):
        self.assertEqual(partition([(3, 0, 1), (6, 1, 1), (8, 0, 1)]), [7, 8])


class Pipeline(unittest.TestCase):
    def test_linked(self):
        from .frontier_decode import Decoder
        cols = [(3, 1, F(1, 9)), (12, 0, F(1, 7)), (15, 1, F(1, 11))]
        decoder = Decoder(cols, 4, 1)
        for s in (0, 3, 12, 15):
            for arm in ("fr_exact", "fr_plain", "fr_guided_single", "fr_guided"):
                self.assertEqual(decoder.decode(s, arm)["label"], s & 1)

    def test_fallback(self):
        from .frontier_decode import Decoder
        decoder = Decoder([(1, 1, F(3, 4))], 1, 1)
        self.assertEqual(decoder.decode(1)["label"], 1)
        with self.assertRaises(ValueError):
            decoder.decode(0, "fr_guided")

    def test_audit_preserves_fixed_and_offset(self):
        import os
        from .frontier_decode import Decoder
        if not os.getenv("GFI_BINARY"):
            try:
                import flint
            except ImportError:
                self.skipTest("requires python-flint or a native Arb binary")
        decoder = Decoder([(1, 1, F(3, 4))], 1, 1, binary=os.getenv("GFI_BINARY"))
        plain = decoder.decode(1)
        audited = decoder.decode(1, audit=True, retain=True)
        self.assertEqual(audited.pop("retained"), [1])
        self.assertEqual(audited["history"][0].pop("overlap_checks"), 2)
        self.assertEqual(audited, plain)

    def test_disjoint(self):
        from .frontier_decode import _overlap
        from .frontier_native import RawBall
        from .frontier_numeric import Mass
        row = (Mass((3, -2), (3, -2)), RawBall((1, -2), (1, -5)))
        with self.assertRaises(ArithmeticError):
            _overlap([({1: row}, {})])
