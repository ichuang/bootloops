from pathlib import Path
import json
import unittest

from .cuccaro_public_frame import apply, compile_addend, midpoint, report


class PublicFrameTests(unittest.TestCase):
    def test_all_columns_and_scratch(self):
        for n in range(3, 7):
            for a in range(1 << n):
                before, gates, after = compile_addend(n, a)
                self.assertEqual([apply(before + gates + after, x) for x in range(1 << n)],
                                 [(x+a) % (1 << n) for x in range(1 << n)])

    def test_mismatched_public_scratch_and_missing_reverse(self):
        before, gates, after = compile_addend(5, 0b10110)
        for broken in (before[:-1]+gates+after, before+gates[:-2]+after):
            self.assertTrue(any(apply(broken, x) != (x+22) % 32 for x in range(32)))

    def test_common_pair_and_validation(self):
        self.assertEqual(midpoint(4)["gates"], midpoint(512)["gates"])
        for n, a in [(2, 0), (4, -1), (4, 16), (True, 0)]:
            with self.assertRaises(ValueError):
                compile_addend(n, a)

    def test_archive(self):
        path = Path(__file__).parent / "examples/cuccaro-public-frame-512.receipt.json"
        self.assertEqual(json.loads(json.dumps(report())), json.loads(path.read_text()))
