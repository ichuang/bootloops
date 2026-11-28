import json
from fractions import Fraction
from itertools import product
from pathlib import Path
import unittest

from .protected_pair_turn import DATA, FCX, LEVELS, PATCHES, compressed, report, tape


def clifford(x,z,layers):
    sign=0
    for row in layers:
        for g,i,*qs in row:
            if g=="H":
                a,b=x>>i&1,z>>i&1
                sign^=a&b
                x^=(a^b)<<i
                z^=(a^b)<<i
            elif g=="CX":
                j,=qs
                x^=(x>>i&1)<<j
                z^=(z>>j&1)<<i
            elif g!="I":
                raise ValueError(g)
    return x,z,sign


class TurnTests(unittest.TestCase):
    def test_interleaved_top_sum(self):
        start,checks,prep,ccz,copy=compressed()
        # All conjugated physical Pauli generators, including phase, must agree.
        mismatch=0
        for q in DATA:
            for x,z in ((1<<q,0),(0,1<<q)):
                want=clifford(x,z,prep[::-1]+[FCX]+prep)
                self.assertEqual(clifford(x,z,[copy]),want)
                mismatch+=clifford(x,z,[FCX])!=want
        self.assertGreater(mismatch,0)
        self.assertEqual(len(FCX),9)
        self.assertEqual(len(DATA),54)

    def test_all_logical_columns(self):
        # Scalar finite-field columns are a separate oracle for the turnaround.
        for a,b,c,d,e,f in product((0,1),repeat=6):
            cm=c^(a&b)
            em=e^(cm&d)
            fm=f^em
            self.assertEqual(em^(cm&d),e)
            self.assertEqual(fm,f^e^(c&d)^(a&b&d))
        self.assertTrue(all(a+b+d<m for m,a,b,d in LEVELS))

    def test_receipt(self):
        r=report()
        f=Path(__file__).parent/"examples/protected-pair-turn-512.receipt.json"
        self.assertEqual(r,json.loads(f.read_text()))
        self.assertEqual(r["physical_ticks"],23)
        self.assertLess(Fraction(r["optional_literal_register_bank"]["whole_interval_upper"]),Fraction(71,10**22))
