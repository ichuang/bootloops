from itertools import product
import unittest

from .bch_fetch_tape import BORROWER, FIRST_MEMORY, fetch_tape
from .bch_writeback import verify_writeback_tape, writeback_tape
from .rail_shift_tape import _apply


class BCHWritebackTests(unittest.TestCase):
    def test_all_public_settings(self):
        for bits in product(range(2),repeat=3):
            proof = verify_writeback_tape(bits,writeback_tape(bits))
            self.assertEqual(proof["other_slots_preserved"],1364)
            self.assertEqual(proof["verified_raw_generators"],128)

    def test_wrong_control_partial_memory_and_phase(self):
        bits = (1,0,0)
        with self.assertRaises(ValueError):
            verify_writeback_tape((1,0,1),writeback_tape(bits))
        for cut in (0,1,2):
            tape = writeback_tape(bits)
            tick = tape[cut][0]
            i = next(i for i,op in enumerate(tick) if op[0]=="CX" and (cut==1 or op[1]>=FIRST_MEMORY))
            _,a,b = tick.pop(i)
            tick.extend([("I",a),("I",b)])
            with self.assertRaises(ValueError):
                verify_writeback_tape(bits,tape)
        tape = writeback_tape(bits)
        tick = tape[2][-1]
        i = next(i for i,op in enumerate(tick) if op[0]=="I")
        tick[i] = ("Z",tick[i][1])
        with self.assertRaisesRegex(ValueError,"phase"):
            verify_writeback_tape(bits,tape)

    def test_joined_amplitudes_on_dirty_inputs(self):
        # Evolve sparse amplitudes directly, without the symbolic row checker.
        for k,old,memory,borrower,target in product(range(2),(0,3,15,24),(6,21),range(2),range(2)):
            bits = (1,0,k)
            tape = fetch_tape(bits)+writeback_tape(bits)
            def state_of(label,word,t):
                return {(1<<(label+32*v))|(borrower<<BORROWER)|(word<<FIRST_MEMORY):
                        (-1)**(v*t) for v in range(2)}
            state = state_of(old,memory,target)
            for stage in tape:
                for tick in stage:
                    for op in tick:
                        if op[0]!="I":
                            state = _apply(state,op)
            label = old
            for s in range(2):
                c,b = ((label>>j)&1 for j in (2*s,2*s+1))
                label ^= ((c+b+bits[s])//2) << (2*s+2)
            d = label>>4
            x3 = memory.bit_count()%2
            out_memory = memory ^ (((1<<63)-1) if d^k else 0)
            want = state_of(label,out_memory,target^((x3+d+k)//2))
            self.assertEqual(state,{w:2*a for w,a in want.items()})
