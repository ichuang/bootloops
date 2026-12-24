from itertools import product
import unittest

from ftqc_experimental.gadgets.rail_shift_tape import shift_tape
from ftqc_experimental.uncompute.rail_shift import _ideal_cuts, verify_logical_shift, verify_workload_prefix


class RailShiftLogicTests(unittest.TestCase):
    def test_one_hot_encoded_unknown_inputs(self):
        for bits in product(range(2), repeat=3):
            self.assertEqual(verify_logical_shift(bits, shift_tape(bits))["logical_columns_checked"], 1536)
            self.assertEqual(verify_workload_prefix(512, bits)["basis_inputs_checked"], 256)

    def test_arithmetic_oracle_against_independent_branch_truth(self):
        for old, h, b, t in product(range(32), range(2), range(2), range(2)):
            for bits in product(range(2), repeat=3):
                old1, old2, _, loaded, _, final = _ideal_cuts(old,h,b,t,bits)
                x = [(old >> i) & 1 for i in range(5)]
                carry1 = x[2] ^ (sum((x[0], x[1], bits[0])) >= 2)
                carry2 = x[4] ^ (sum((x[3], carry1, bits[1])) >= 2)
                self.assertEqual((old1[0] >> 2) & 1, carry1)
                self.assertEqual(old2[0] >> 4, carry2)
                self.assertEqual(loaded[1], h ^ carry2)
                self.assertEqual(final[1:], (h, b, t ^ (sum((carry2,b,bits[2])) >= 2)))

    def test_occupation_preserving_phase_fault(self):
        bits = (1, 0, 1)
        stages = shift_tape(bits)
        # This input-dependent phase never moves an excitation. Truth-table
        # measurement alone would accept the modified circuit.
        stages[1].append([("Z" if q == 0 else "I", q) for q in range(40)])
        with self.assertRaisesRegex(ValueError, "decoded signed column"):
            verify_logical_shift(bits, stages)

    def test_borrower_prebias_load_and_unload_are_each_needed(self):
        bits = (0, 1, 0)
        for missing in (2, 3, 5):
            stages = shift_tape(bits)
            stages[missing] = [[("I", q) for q in range(40)]]
            with self.assertRaisesRegex(ValueError, f"cut {missing+1}"):
                verify_logical_shift(bits, stages)

    def test_compiler_ports_and_clean_borrow_cut(self):
        result = verify_workload_prefix(512, (0,0,0))
        self.assertEqual(result["prefix_operations"], 3)
        self.assertEqual(result["physical_logical_wire_ids"], [0,1,512,2,513,4,3,514])
        self.assertEqual(verify_workload_prefix(5,(1,1,1))["prefix_operations"], 18)
        with self.assertRaises(ValueError):
            verify_workload_prefix(4, (0,0,0))
