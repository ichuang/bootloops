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

    @skipUnless(os.getenv("GFI_BP"), "set GFI_BP to the BP executable")
    def test_bp(self):
        from .frontier_guidance import bp
        from .frontier_native import native_bp
        cols = [(0, 1), (1, 2), (1,), (0, 1), ()]
        p = [F(1, 3), F(1, 5), F(1, 2), F(1, 7), F(1, 13)]
        for n in range(8):
            s = [(n >> j) & 1 for j in range(3)]
            for algorithm, damping in (("min_sum", (1, 1)), ("sp", (1, 1)), ("sp", (17, 20))):
                kw = dict(algorithm=algorithm, damping=damping)
                self.assertEqual(bp(cols, p, s, 5, **kw), native_bp(os.environ["GFI_BP"], cols, p, s, 5, **kw))
