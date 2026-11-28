import copy
import unittest
from itertools import product

from .rail_shift_tape import geometry, shift_tape, verify_shift_tape


class RailShiftTapeTest(unittest.TestCase):
    def test_grid_and_signed_action_all_constants(self):
        points = geometry()
        self.assertEqual(len(set(points)), 40)
        self.assertEqual({points[i] for i in range(16,32)},
                         {(x,y) for x in range(8) for y in (1,2)})
        self.assertEqual({points[i] for i in range(33,40,2)},
                         {(x,1) for x in range(8,12)})
        for bits in product(range(2), repeat=3):
            proof = verify_shift_tape(bits, shift_tape(bits))
            self.assertEqual(proof["ticks_by_stage"], [3,3,3,19,3,19])
            self.assertEqual(proof["locations_by_stage"],
                             [108-24*bits[0],108-24*bits[1],117,723,117,723])
            self.assertEqual((proof["verified_columns"], proof["verified_cuts"]), (256,6))

    def test_phase_only_failure(self):
        bits = (1,0,1)
        tape = shift_tape(bits)
        tape[4][0] = [("I", op[1]) if op[0]=="Z" else op for op in tape[4][0]]
        with self.assertRaisesRegex(ValueError,"signed rail action mismatch at cut 5"):
            verify_shift_tape(bits, tape)

    def test_missing_unload_faulty_hadamard_or_borrow(self):
        bits = (0,1,0)
        good = shift_tape(bits)
        for s in (2,5):
            tape = copy.deepcopy(good)
            tape[s] = [[("I",q) for q in range(40)] for _ in tape[s]]
            with self.assertRaisesRegex(ValueError,f"mismatch at cut {s+1}"):
                verify_shift_tape(bits,tape)
        tape = copy.deepcopy(good)
        tape[3][8] = [("I",op[1]) if op[0]=="H" else op for op in tape[3][8]]
        with self.assertRaisesRegex(ValueError,"mismatch at cut 4"):
            verify_shift_tape(bits,tape)

    def test_refuses_nonlocal_missing_cost_and_bypass(self):
        bits = (0,0,0)
        tape = shift_tape(bits)
        tape[3][0] = [("CX",0,39)]+[("I",q) for q in range(1,39)]
        with self.assertRaisesRegex(ValueError,"nonlocal"):
            verify_shift_tape(bits,tape)
        tape = shift_tape(bits)
        tape[3][9].pop()
        with self.assertRaisesRegex(ValueError,"missing occupied"):
            verify_shift_tape(bits,tape)
        tape = shift_tape(bits)
        tape[4][0] = [("Z",0) if op==("I",0) else op for op in tape[4][0]]
        with self.assertRaisesRegex(ValueError,"bypasses"):
            verify_shift_tape(bits,tape)
        with self.assertRaisesRegex(ValueError,"integer bits"):
            shift_tape([True,0,1])
