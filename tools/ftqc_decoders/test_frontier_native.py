import os
from fractions import Fraction as F
from unittest import TestCase, skipUnless
from .frontier import deadline
from .frontier_search import suffix, sweep
from .frontier_native import native


class NativeTest(TestCase):
    @skipUnless(os.getenv("GFI_BINARY"), "set GFI_BINARY to a built accelerator")
    def test_parity(self):
        cols = [(5, 1, F(1, 3)), (2, 2, F(1, 7)), (7, 1, F(1, 5)),
                (0, 3, F(1, 2)), (5, 1, F(1, 8))]
        for reverse in (False, True):
            order = deadline(cols, reverse)
            for blocks in (None, [3, 4]):
                tables = suffix(cols, order, blocks, lambda j, b: F(2, 5))
                for s in (0, 2, 5, 7, 8):
                    for prec in (None, 64, 128):
                        args = dict(cap=3, precision=prec)
                        a, stats = sweep(cols, s, order, tables, **args)
                        b, native_stats = native(os.environ["GFI_BINARY"], cols, s, order, tables, **args)
                        self.assertEqual(stats, native_stats)
                        self.assertEqual(a.keys(), b.keys())
                        for key in a:
                            self.assertEqual([v.raw() for v in a[key]], [v.raw() for v in b[key]])
