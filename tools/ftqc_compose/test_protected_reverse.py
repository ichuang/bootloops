import json
from fractions import Fraction
from pathlib import Path
import unittest

from .protected_pair_subsystem import DATA, PATCHES, fused
from .protected_reverse import certify, circuit, report, reverse_suffix
from .test_protected_pair_turn import clifford


class ProtectedReverseTests(unittest.TestCase):
    def test_six_gate_continuity(self):
        first, checks, five, _ = fused()
        start, monitor, end, _ = circuit()
        self.assertEqual((start, monitor, end), (first, checks, five + first))

    def test_joint_surface_roots_with_final_sum(self):
        first, *_ = fused()
        tail = reverse_suffix(first, True)
        prep, gate, sum_layer = tail[:4], tail[4], tail[5]
        _, a, b, c = next(op for op in gate if op[0] == "CCZ")
        for block, indices, axis, target_axis, root in (
                (0, slice(6,9), 1, 1, a), (1, slice(6,9), 1, 1, b),
                (1, slice(None,None,3), 0, 0, b), (2, slice(None,None,3), 0, 1, c)):
            mask = sum(1 << q for q in PATCHES[block][indices])
            pauli = [0, 0]
            pauli[axis] = mask
            expected = [0, 0, 0]
            expected[target_axis] = 1 << root
            self.assertEqual(clifford(*pauli, prep), tuple(expected))
        self.assertEqual([op for op in sum_layer if op[0] != "I"], [("CX", a, b)])
        self.assertEqual(tail[-4:], prep[::-1])

    def test_receipts(self):
        for include_sum, name, ticks, sites, max_error in (
                (False, "six", 33, 37957907955, Fraction(41,10**18)),
                (True, "seven", 36, 4792074238413, Fraction(166,10**24))):
            row = report(include_sum)
            path = Path(__file__).parent / "examples" / f"protected-reverse-{name}.receipt.json"
            self.assertEqual(row, json.loads(path.read_text()))
            self.assertEqual(row["physical_ticks"], ticks)
            self.assertEqual(row["full_bank"]["whole_interval_peak_qubits"], sites)
            self.assertEqual(len(row["leaf_covers"]), 12)
            self.assertTrue(row["passes_whole_interval"])
            self.assertLess(Fraction(row["full_bank"]["whole_interval_upper"]), max_error)

    def test_illegal_intermediate_degree(self):
        with self.assertRaises(ValueError):
            certify([{"upper": "0"}]*12, 33, [(4,1,1,2,2,1,1)])
