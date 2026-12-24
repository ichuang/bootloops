from fractions import Fraction
from itertools import product
import unittest

from ftqc_codes.carry_rm import code_parameters
from .active_six_three import circuit, degrees, idle_bound, PATCHES
from .cuccaro_screen import patch_ambiguity


class ThreeTests(unittest.TestCase):
    def test_fresh_target_grade_and_input_bits(self):
        # Evaluate noiseless coordinatewise outputs on four random independent
        # linear controls and three arbitrary incoming target polynomials.
        a,b,d,f=[sum(((x&v).bit_count()%2)<<x for x in range(32)) for v in (1,2,4,8)]
        full=(1<<32)-1
        for bits in product(range(2),repeat=7):
            fields=[v^(full if bit else 0) for v,bit in zip((a,b,a&d,d,b&d&f,f,a&f),bits)]
            scalar=list(bits)
            for i in (0,2,4):
                fields[i+2]^=fields[i]&fields[i+1]
                scalar[i+2]^=scalar[i]&scalar[i+1]
                self.assertEqual(fields[i+2]&1,scalar[i+2])
            self.assertEqual(scalar[-1],bits[6]^(bits[5]&(bits[4]^(bits[3]&(bits[2]^(bits[0]&bits[1]))))))

    def test_grade_exclusion(self):
        for m in range(3,11):
            for inputs in product(range(m),repeat=4):
                ds=degrees(inputs)
                if ds[-1]>=m: continue
                self.assertTrue(any(code_parameters(m,d)["d_z"]<=3 for d in inputs)
                                or code_parameters(m,ds[-1])["d_x"]<=3)

    def test_idle_proof_requires_both_rows(self):
        blocks=circuit(True)
        rows=sum(blocks,[])
        r=idle_bound(rows)
        p=Fraction(1,10000)
        q=(1-(1-2*p)**35)/2
        e=patch_ambiguity(9,q)
        lo=Fraction(r["two_equivalent_strings_half_diamond_lower"])
        self.assertLessEqual(lo,2*e*(1-e))
        self.assertGreater(lo,Fraction(1,10**10))
        self.assertLess(e,Fraction(1,10**10))
        q=PATCHES[0][0]
        rows[0]=[("H",q) if op==("I",q) else op for op in rows[0]]
        with self.assertRaisesRegex(ValueError,"active operation"):
            idle_bound(rows)
