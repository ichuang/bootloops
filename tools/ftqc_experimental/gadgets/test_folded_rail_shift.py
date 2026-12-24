"""Check physical arrival, phases, and the return of an arbitrary quantum borrower."""
from itertools import product
import unittest

from ftqc_experimental.uncompute.rail_shift import verify_folded_logical_shift
from .folded_rail_shift import folded_shift_tape, verify_folded_shift_tape


class FoldedShiftTests(unittest.TestCase):
    def test_all_public_triples(self):
        for bits in product(range(2), repeat=3):
            tape = folded_shift_tape(bits)
            physical = verify_folded_shift_tape(bits, tape)
            logical = verify_folded_logical_shift(bits, tape)
            self.assertEqual(physical["ticks_by_stage"], [3,3,11,3,11])
            self.assertEqual(logical["logical_columns_checked"], 5*256)
            self.assertEqual(logical["loaded_carry_site"], 32)

    def test_remove_physical_exchange(self):
        bits = (0,0,1)
        tape = folded_shift_tape(bits)
        tape[2] = tape[2][:-3]
        for check in (verify_folded_shift_tape, verify_folded_logical_shift):
            with self.assertRaises(ValueError):
                check(bits, tape)

    def test_missing_local_phase_and_unreturned_borrower(self):
        bits = (0,1,1)
        for omit_phase in (True, False):
            tape = folded_shift_tape(bits)
            if omit_phase:
                tape[3][0] = [("I", op[1]) if op[0] == "Z" else op for op in tape[3][0]]
            else:
                tape[4] = tape[4][3:]
            for check in (verify_folded_shift_tape, verify_folded_logical_shift):
                with self.assertRaises(ValueError):
                    check(bits, tape)

    def test_third_stage_cannot_touch_old_bank(self):
        bits = (1,1,1)
        tape = folded_shift_tape(bits)
        tape[3][0] = [("Z",0) if op == ("I",0) else op for op in tape[3][0]]
        with self.assertRaises(ValueError):
            verify_folded_shift_tape(bits, tape)
