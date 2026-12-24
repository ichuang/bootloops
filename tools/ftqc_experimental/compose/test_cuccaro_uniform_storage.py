from fractions import Fraction
from itertools import product
import unittest

from .cuccaro_uniform_storage import A, B, join, path_cover, report, short_paths, suffix_sources


def apply(rows, word):
    for row in rows:
        for g,q,*args in row:
            if g == "CX":
                word ^= (word>>q&1)<<args[0]
            elif g == "R":
                word &= ~(1<<q)
    return word


class UniformStorageTests(unittest.TestCase):
    def test_exact_minimal_half_weight_sets(self):
        self.assertEqual(path_cover((1,1,1)), Fraction(3,10000**2))
        self.assertEqual(path_cover((1,4)), Fraction(1,10000))
        self.assertEqual(path_cover((1,1)), Fraction(2,10000))
        for axis in "XZ":
            self.assertLess(Fraction(short_paths(axis,7)["per_start_upper"]),
                            Fraction(short_paths(axis,4)["per_start_upper"]))

    def test_signed_clifford_copy_and_missing_gate(self):
        rows = join()
        # These circuits are permutations with no phases. Check all generator
        # columns from either port and all 32 initially empty input coordinates.
        for q in range(50):
            actual = apply(rows,1<<q)
            expected = (1<<q) if q in A else 0
            if q in B:
                dst = q-4
                expected = (1<<dst)|(1<<(dst-1))
            self.assertEqual(actual, expected)
        self.assertNotEqual(apply(rows[:-1],1<<B[0]), apply(rows,1<<B[0]))

    def test_fault_pullback_by_inverse_simulation(self):
        rows=join()
        for axis,patch in product("XZ",(A,B)):
            mask=sum(1<<q for q in patch)
            count=0
            for i,row in enumerate(rows):
                for _,q,*args in row:
                    found=False
                    for site in (q,*args):
                        error=1<<site
                        for tick in reversed(rows[:i+1]):
                            for g,c,*ts in tick:
                                if g=="CX":
                                    t,=ts
                                    src,dst=(c,t) if axis=="X" else (t,c)
                                    error ^= (error>>src&1)<<dst
                        found |= bool(mask&error)
                    count+=found
            self.assertEqual(count,suffix_sources(rows,patch,axis))
            self.assertEqual(count,180)

    def test_full_bank(self):
        row=report()
        self.assertEqual(row["total_ticks"],3590)
        self.assertLess(Fraction(row["whole_interval_half_diamond_upper"]),Fraction(2,10**25))
        self.assertEqual(row["reserved_sites"],(50+1023*17)*31**4)
