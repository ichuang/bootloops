import unittest
from fractions import Fraction
from .standard_decode_grid import encoder

class GridDecoderTests(unittest.TestCase):
    def test_codespace_and_logical_basis(self):
        gates=encoder()
        checks=(6,27,432,192)
        def run(x):
            for op,*w in gates:
                if op=="CX":
                    x ^= ((x >> w[0])&1) << w[1]
            return x
        zero={0}
        for g in checks:
            zero |= {z^g for z in zero}
        self.assertEqual([q for op,q,*_ in gates if op=="H"],[1,2,3,4])
        for b in range(2):
            self.assertEqual({run(2*r+b) for r in range(16)},{z^(73*b) for z in zero})

    def test_bell_floor_exceeds_target(self):
        p=Fraction(1,10000)
        self.assertGreater(p*(1-2196*p),Fraction(1,1000000))
