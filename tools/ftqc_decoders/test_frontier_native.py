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

    @skipUnless(os.getenv("GFI_BINARY"), "set GFI_BINARY to a built accelerator")
    def test_guided_convolution(self):
        from .frontier_native import guide_tables
        import random
        rng = random.Random(1234)
        for n in range(1, 25):
            cols = [(rng.randrange(16), rng.randrange(4), F(1, 7)) for _ in range(n)]
            cols[0] = (15, 1, F(1, 3))
            order = deadline(cols, n % 2)
            ps = [rng.choice([F(0), F(1), F(1, 3), F(1, 2**300), F(2**130-1, 2**130)]) for _ in cols]
            def guide(j, mask):
                return ps[j]
            blocks = [15] if n % 3 else [3, 12]
            py = suffix(cols, order, blocks, guide)
            cpp = guide_tables(cols, order, blocks, guide)
            for s in (0, 3, 15):
                args = dict(cap=7, window=13, precision=64)
                rows, stats = sweep(cols, s, order, py, **args)
                native_rows, native_stats = native(os.environ["GFI_BINARY"], cols, s, order, cpp, **args)
                self.assertEqual(stats, native_stats)
                def dump(records):
                    return {k: [x.raw() for x in v] for k, v in records.items()}
                self.assertEqual(dump(rows), dump(native_rows))

    @skipUnless(os.getenv("GFI_TRANSFER"), "set GFI_TRANSFER to the transfer executable")
    def test_regroup(self):
        from .frontier_native import native_transfer
        from .frontier_sectors import regroup
        import random
        rng = random.Random(731421021)
        for _ in range(32):
            priors = [rng.choice([F(0), F(1, 2), F(1, 3), F(3, 7), F(1), F(1, 2**160)])
                      for _ in range(13)]
            source = dict(groups=[[0, 1, 2], [3, 4, 5, 6], [7, 8], [9], [10, 11]])
            target = dict(groups=[[1, 3, 5], [0, 2, 4], [6, 7, 11, 12], [9, 10]])
            beliefs = [rng.randrange(-1000000, 1000000) for _ in source["groups"]]
            self.assertEqual(native_transfer(os.environ["GFI_TRANSFER"], source, target, priors, beliefs),
                             regroup(source, target, priors, beliefs))

    @skipUnless(os.getenv("GFI_BP"), "requires native BP")
    def test_wire_flags_and_zero_tie(self):
        import subprocess
        from .frontier_native import native_bp
        exe = os.environ["GFI_BP"]
        for bit in (0, 1):
            wire = f"1 1 0 0 1 1 {bit} 0 1 0\n"
            reply = subprocess.run([exe], input=wire, text=True, capture_output=True, check=True)
            self.assertEqual(list(map(int, reply.stdout.split())), [1-bit, 0, 0, 0])
        self.assertEqual(native_bp(exe, [(0,)], [F(1, 2)], [0], 0)[2], (0,))

    @skipUnless(os.getenv("GFI_BINARY"), "requires native sweep")
    def test_plain_key_widths(self):
        import random
        rng = random.Random(731421097)
        for width in (1, 63, 64, 65, 256, 257, 1024, 1025, 2048, 2049, 4096, 4097):
            high = 1 << (width - 1)
            columns = [(high | 1, 1 << 63, F(1,3)), (high, 0, F(1,2))]
            for _ in range(11):
                columns.append((rng.randrange(1 << min(width, 4)), rng.randrange(8),
                                rng.choice([F(0), F(1,3), F(1,2), F(3,8)])))
            for rev in (False, True):
                order = deadline(columns, rev)
                tables = suffix(columns, order)
                for cap in (1, 7):
                    expected = sweep(columns, high, order, tables, cap=cap)
                    actual = native(os.environ["GFI_BINARY"], columns, high, order, tables, cap=cap)
                    self.assertEqual(actual, expected)

    @skipUnless(os.getenv("GFI_BINARY"), "requires native sweep")
    def test_wire_bounds(self):
        import subprocess
        high = 1 << 65535
        columns = [(high, 1 << 63, F(1, (1 << 4096)-1))]
        order = [0]
        tables = suffix(columns, order)
        self.assertEqual(native(os.environ["GFI_BINARY"], columns, high, order, tables),
                         sweep(columns, high, order, tables))
        for wire in ("0"*100000 + " 0 1 1 0 0", "0 " + "0"*100000 + " 1 1 0 0",
                     "1 0 1 1 0 0 0 0 0 " + "0"*1234 + "1 0",
                     "1 0 1 1 0 2 1 0 1 2 1 1 0 0"):
            p = subprocess.run([os.environ["GFI_BINARY"]], input=wire, text=True, capture_output=True)
            self.assertEqual(p.returncode, 1)
            self.assertEqual(p.stdout, "")

    @skipUnless(os.getenv("GFI_TRANSFER"), "requires native transfer")
    def test_transfer_wire_bounds(self):
        import subprocess
        for wire in ("0"*100000 + " 0 0", "1 0 0 0 " + "0"*1234 + "1"):
            p = subprocess.run([os.environ["GFI_TRANSFER"]], input=wire, text=True, capture_output=True)
            self.assertEqual(p.returncode, 1)
            self.assertEqual(p.stdout, "")
