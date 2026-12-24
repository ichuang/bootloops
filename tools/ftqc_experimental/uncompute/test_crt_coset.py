from fractions import Fraction
import unittest

from .crt_coset import coset_plan, verify_coset_layout, verify_digit_shifts


def difference_columns(width, padding, moduli, addend):
    """Directly push each unit-amplitude component through independent cyclic digits."""
    size, length = 1 << width, 1 << padding
    differences = []
    for x in range(size):
        y = (x+addend) % size
        column = {}
        for j in range(length):
            initial = tuple((x + j*size) % m for m in moduli)
            actual = tuple((s + addend % m) % m for s,m in zip(initial,moduli))
            ideal = tuple((y + j*size) % m for m in moduli)
            column[actual] = column.get(actual,0) + 1
            column[ideal] = column.get(ideal,0) - 1
        differences.append({r:z for r,z in column.items() if z})
    return differences


class CRTCosetTests(unittest.TestCase):
    def test_small_exact_gram_and_uniform_addends(self):
        for width, padding in ((1,0),(2,1),(3,2),(4,3)):
            p = coset_plan(width,padding)
            upper = Fraction(p["ideal_half_diamond_upper"])
            for a in range(1 << width):
                ds = difference_columns(width,padding,p["moduli"],a)
                for x,col in enumerate(ds):
                    for y,other in enumerate(ds):
                        gram = sum(z*other.get(r,0) for r,z in col.items())
                        expected = 2*int(x==y and x+a >= (1 << width))
                        self.assertEqual(gram,expected)
                        if x == y:
                            self.assertGreaterEqual(upper**2, min(1,Fraction(gram,1<<padding)))

    def test_range_and_rotation_controls(self):
        with self.assertRaisesRegex(ValueError,"range"):
            verify_coset_layout(2,1,[9])
        # Without the guard a translated edge aliases a *different* column.
        ds = difference_columns(2,1,[9],3)
        self.assertNotEqual(sum(z*ds[2].get(k,0) for k,z in ds[1].items()),0)
        with self.assertRaisesRegex(ValueError,"coprime"):
            verify_coset_layout(2,1,[4,6])
        self.assertTrue(verify_digit_shifts(31,[2,3,5],[1,1,1]))
        with self.assertRaisesRegex(ValueError,"requested addend"):
            verify_digit_shifts(31,[2,3,5],[1,0,1])

    def test_resource_sized_layouts_and_rounding(self):
        for width in (512,1024):
            plan=coset_plan(width,96)
            product=1
            for m in plan["moduli"]:
                self.assertTrue(all(m%j for j in range(2,m)))
                product *= m
            self.assertEqual(product,plan["product"])
            self.assertLess(product//plan["moduli"][-1],plan["guard"])
            self.assertGreaterEqual(product,plan["guard"])
            upper=Fraction(plan["ideal_half_diamond_upper"])
            self.assertGreaterEqual(upper**2,Fraction(2,1<<96))
            self.assertLess(upper,Fraction("5.025e-15"))
        for args in [(0,10),(1025,10),(2,True),(True,4),(3,-1)]:
            with self.assertRaises(ValueError):
                coset_plan(*args)
