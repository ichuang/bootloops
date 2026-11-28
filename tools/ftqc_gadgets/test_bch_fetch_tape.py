from itertools import product
import unittest

from .bch_fetch_tape import BORROWER, FIRST_MEMORY, WIDTH, fetch_tape, verify_fetch_tape
from .rail_shift_tape import _apply


class BCHFetchTapeTests(unittest.TestCase):
    def test_signed_fetch_and_cuts(self):
        for bits in product(range(2),repeat=3):
            proof = verify_fetch_tape(bits,fetch_tape(bits))
            self.assertEqual(proof["ticks_by_stage"], [3,3,8,3 if bits[2] else 6,14])
            self.assertEqual(proof["quadratic_coefficients_per_cut"],8128)

    def test_independent_path_sums_on_dirty_words(self):
        # Endpoint logic oracle uses binary addition, two Fourier branches,
        # and equality of integer amplitudes. The raw memory need not encode.
        for k, memory, old, h, target in ((0,15,3,1,0),(0,31,31,0,1),
                                          (1,(1<<63)-1,7,1,1),(1,6,24,1,0)):
            bits = (0,1,k)
            tape = fetch_tape(bits)
            state = {}
            for v in (0,1):
                w = (1<<(old+32*v)) | (h<<BORROWER) | (memory<<FIRST_MEMORY)
                state[w] = (-1)**(v*target)
            denominator_power = 0
            for section in tape:
                for tick in section:
                    for op in tick:
                        if op[0] != "I":
                            state = _apply(state,op)
                            denominator_power += op[0] == "H"
            self.assertEqual(denominator_power,2)
            expected = old
            for s in range(2):
                i = 2*s
                a,b = ((expected>>j)&1 for j in (i,i+1))
                expected ^= ((a+b+bits[s])//2) << (i+2)
            b = memory.bit_count()%2
            out = target ^ (((expected>>4) + b + k)//2)
            wanted = { (1<<(expected+32*v))|(h<<BORROWER)|(memory<<FIRST_MEMORY):
                       2*(-1)**(v*out) for v in (0,1) }
            self.assertEqual(state,wanted)

    def test_missing_fetch_operand_phase_and_return(self):
        bits = (0,1,1)
        for case in ("parity","phase","undo"):
            with self.subTest(case=case):
                tape = fetch_tape(bits)
                if case == "parity":
                    tick = tape[0][0]
                    index = next(j for j,op in enumerate(tick) if op[0]=="CX" and op[1]>=FIRST_MEMORY)
                    _,a,b = tick.pop(index)
                    tick.extend([("I",a),("I",b)])
                elif case == "phase":
                    tick = tape[3][0]
                    index = next(j for j,op in enumerate(tick) if op[0]=="Z")
                    tick[index] = ("I",tick[index][1])
                else:
                    tape[4] = tape[4][:-1]
                with self.assertRaises(ValueError):
                    verify_fetch_tape(bits,tape)

    def test_local_carry_cannot_access_memory(self):
        bits = (0,1,0)
        tape = fetch_tape(bits)
        tick = tape[3][0]
        index = tick.index(("I",WIDTH-1))
        tick[index] = ("Z",WIDTH-1)
        with self.assertRaisesRegex(ValueError,"boundary"):
            verify_fetch_tape(bits,tape)
