from itertools import product
import unittest

from .bch_fetch_tape import BORROWER, FIRST_MEMORY
from .bch_fused import fused_tape, verify_fused_tape
from .rail_shift_tape import _apply


class FusedBCHTests(unittest.TestCase):
    def test_all_public_settings_and_signed_cuts(self):
        for bits in product(range(2), repeat=3):
            result = verify_fused_tape(bits, fused_tape(bits))
            self.assertEqual(result["ticks_by_stage"], [3, 3, 14, 3, 2, 20])

    def test_detects_missing_read_phase_write_and_restoration(self):
        for cut, stage_tick, role in [(0, 0, "memory"), (3, 0, "sign"), (4, 1, "CX"),
                                     (5, -1, "memory")]:
            bits = (1, 0, 1)
            tape = fused_tape(bits)
            tick = tape[cut][stage_tick]
            index = next(i for i, op in enumerate(tick)
                         if (role == "memory" and op[0] == "CX" and op[1] >= FIRST_MEMORY)
                         or (role == "sign" and op[0] == "Z") or (role == "CX" and op[0] == "CX"))
            op = tick.pop(index)
            tick.extend(("I", q) for q in op[1:])
            with self.assertRaises(ValueError):
                verify_fused_tape(bits, tape)

    def test_dirty_basis_inputs_and_both_fourier_branches(self):
        for bits in product(range(2), repeat=3):
            tape = fused_tape(bits)
            for old, memory, h, target in ((0, 0, 0, 1), (3, 15, 1, 0),
                                             (23, 0x618230489dfa205a, 1, 1), (31, 1 << 62, 0, 1)):
                def amplitudes(label, word, phase):
                    return {(1 << (label + 32*v)) | (word << FIRST_MEMORY) | (h << BORROWER):
                            (-1)**(v*phase) for v in (0, 1)}
                state = amplitudes(old, memory, target)
                for stage in tape:
                    for tick in stage:
                        for op in tick:
                            if op[0] != "I":
                                state = _apply(state, op)
                label = old
                for j in (0, 1):
                    a, b = ((label >> i) & 1 for i in (2*j, 2*j+1))
                    label ^= ((a+b+bits[j])//2) << (2*j+2)
                d, k, x3 = label >> 4, bits[2], memory.bit_count() % 2
                out = amplitudes(label, memory ^ (((1 << 63)-1) if d ^ k else 0),
                                 target ^ ((d+x3+k)//2))
                self.assertEqual(state, {key: 2*amp for key, amp in out.items()})
