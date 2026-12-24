from itertools import product
from random import Random
import unittest

from .packed_four_window import (
    BORROWER,
    BRIDGES,
    FIRST_MEMORY,
    LEFT,
    RAILS,
    WIDTH,
    geometry,
    prepared_window_tape,
    verify_prepared_window,
    verify_window,
    verify_window_compiler,
    window_tape,
)


def signed_raw_trial(bits,tape,base,h,t4,memory,dirty):
    """Independent exact matrix-vector path sum, retaining integer Hadamard numerators."""
    memory_mask=(1<<(WIDTH-FIRST_MEMORY))-1
    suffix=memory<<FIRST_MEMORY | dirty<<BRIDGES[0]
    state={(1<<(base | (v<<5) | (h<<6) | (u<<7))) | suffix : (-1)**(u*t4)
           for u,v in product(range(2),repeat=2)}
    scale=1
    for stage in tape:
        for tick in stage:
            for name,*q in tick:
                if name=='I':
                    continue
                mask=1<<q[-1]
                if name=='CX':
                    control=1<<q[0]
                    state={(w^mask if w&control else w):a for w,a in state.items()}
                elif name=='Z':
                    state={w:(-a if w&mask else a) for w,a in state.items()}
                elif name=='H':
                    following={}
                    for w,a in state.items():
                        lo=w&~mask
                        for out,sign in [(lo,1),(lo|mask,-1 if w&mask else 1)]:
                            following[out]=following.get(out,0)+sign*a
                    state={w:a for w,a in following.items() if a}
                    scale*=2
                else:
                    raise ValueError('unsupported native operation')
    x0,x1,c1,x2,d=[(base>>j)&1 for j in range(5)]
    c1^=(x0+x1+bits[0])//2
    d^=(c1+x2+bits[1])//2
    source=memory.bit_count()%2
    third=(source+d+bits[2])//2
    fourth=t4^((third+h+bits[3])//2)
    want_base=x0|x1<<1|c1<<2|x2<<3|d<<4|h<<6
    output_memory=memory^(memory_mask if d^bits[2] else 0)
    suffix=(output_memory<<FIRST_MEMORY)|(dirty<<BRIDGES[0])
    if scale!=4:
        raise ValueError('expected a single phased Hadamard pair')
    want={(1<<(want_base | (v<<5) | (u<<7))) | suffix:2*(-1)**(v*third+u*fourth)
          for u,v in product(range(2),repeat=2)}
    return state==want


class PackedFourWindowTests(unittest.TestCase):
    def test_geometry_and_compiler(self):
        self.assertEqual(len(set(geometry())),WIDTH)
        self.assertEqual(len(set(geometry(True))),WIDTH)
        for bits in product(range(2),repeat=4):
            self.assertEqual(verify_window_compiler(512,bits)['basis_inputs_checked'],256)

    def test_all_public_settings_and_signed_words(self):
        rng=Random(298717)
        for bits in product(range(2),repeat=4):
            tape=prepared_window_tape(bits,physical=False)
            self.assertEqual(verify_prepared_window(bits,prepared_window_tape(bits))['unrestricted_raw_input_bits'],WIDTH-36)
            for _ in range(3):
                self.assertTrue(signed_raw_trial(bits,tape,rng.randrange(32),rng.randrange(2),rng.randrange(2),
                                                 rng.getrandbits(63),(rng.getrandbits(1)<<4)))

    def test_remove_a_phase_and_coupling(self):
        bits=(1,0,1,1)
        missing=prepared_window_tape(bits)
        missing[0][0][LEFT]=('I',LEFT)
        with self.assertRaisesRegex(ValueError,'cold site'):
            verify_prepared_window(bits,missing)
        tape=window_tape(bits)
        for tick in tape[2]:
            phases=[g for g in tick if g[0]=='Z']
            if phases:
                g=phases[0]
                tick[tick.index(g)]=('I',g[1])
                break
        with self.assertRaisesRegex(ValueError,'sign or sum'):
            verify_window(bits,tape)
        tape=window_tape(bits)
        coupling=('CX',BORROWER,LEFT)
        tape[3][1].remove(coupling)
        tape[3][1].extend([('I',BORROWER),('I',LEFT)])
        with self.assertRaisesRegex(ValueError,'phase'):
            verify_window(bits,tape)
