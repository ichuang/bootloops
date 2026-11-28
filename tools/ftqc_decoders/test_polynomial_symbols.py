from fractions import Fraction
from itertools import combinations, product
import unittest

from .polynomial_symbols import symbol_profile, symbol_syndrome_recovery, digit_fault_bound


class SymbolTests(unittest.TestCase):
    def test_all_weight_one_and_two_paulis(self):
        for name in ("affine24","parity"):
            code = symbol_profile(9,name)
            self.assertEqual(code["k"], code["n"]-2*len(code["checks"]))
            def syndrome(e):
                return sum(((c&e).bit_count()%2)<<i for i,c in enumerate(code["checks"]))
            for weight in (0,1,2):
                for sites in combinations(range(code["n"]),weight):
                    for axes in product("XYZ",repeat=weight):
                        x = sum(1<<i for i,g in zip(sites,axes) if g in "XY")
                        z = sum(1<<i for i,g in zip(sites,axes) if g in "YZ")
                        recovered = symbol_syndrome_recovery(code,syndrome(x),syndrome(z))
                        if weight < code["flag_at_marks"]:
                            self.assertEqual(recovered,(x,z))
                        elif weight == code["flag_at_marks"]:
                            self.assertIsNone(recovered)

    def test_empty_and_saturated_tapes(self):
        profile = symbol_profile(7,"affine24")
        self.assertEqual(Fraction(digit_fault_bound(127,0,Fraction(0),profile)["upper"]),0)
        self.assertEqual(Fraction(digit_fault_bound(127,100,Fraction(1),profile)["upper"]),1)
        with self.assertRaises(ValueError):
            digit_fault_bound(10,2,Fraction(1,2),profile)
        with self.assertRaises(ValueError):
            digit_fault_bound(9,2,Fraction(1,2),profile)
        with self.assertRaises(ValueError):
            digit_fault_bound(127,2,Fraction(1,2),dict(profile,flag_at_marks=7))
