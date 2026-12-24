import json
from fractions import Fraction
from itertools import product
from pathlib import Path
import unittest

from .protected_pair_subsystem import DATA, PATCHES, cleanup, fused, report
from .protected_pair_turn import FCX
from .test_protected_pair_turn import clifford


class SubsystemTests(unittest.TestCase):
    def test_signed_representatives_and_top_sum(self):
        _,_,end,_=fused()
        prep=end[:4]
        ccz,copy,_,controlled=end[4:8]
        _,u,v,w=next(g for g in ccz if g[0]=="CCZ")
        f=dict(zip(*PATCHES[-2:]))[w]
        for x,z,expected_x,expected_z in (
            (0,PATCHES[2][6:9],0,1<<u), (0,PATCHES[3][6:9],0,1<<v),
            (PATCHES[4][::3],0,0,1<<w), (PATCHES[5][::3],0,0,1<<f),
            (PATCHES[3][::3],0,1<<v,0)):
            xm=sum(1<<q for q in x) if x else 0
            zm=sum(1<<q for q in z) if z else 0
            self.assertEqual(clifford(xm,zm,prep),(expected_x,expected_z,0))
        self.assertIn(("CX",u,v),controlled)
        for q in DATA:
            for x,z in ((1<<q,0),(0,1<<q)):
                self.assertEqual(clifford(x,z,prep[::-1]+[FCX]+prep),clifford(x,z,[copy]))
                self.assertEqual(clifford(x,z,cleanup()),clifford(x,z,prep+[controlled]+prep[::-1]))

    def test_virtual_phase_reduction(self):
        for c,d,e,f in product((0,1),repeat=4):
            phase=(c&d&e)^(c&d&(e^f))
            self.assertEqual(phase,c&d&f)

    def test_output_and_noise(self):
        result=report()
        self.assertEqual(result["finite_control"]["crossing_space_terms"],64)
        self.assertLess(Fraction(result["segment_half_diamond_upper"]),Fraction(51,10**20))
        self.assertEqual(result,json.loads((Path(__file__).parent/"examples/protected-pair-subsystem.receipt.json").read_text()))
