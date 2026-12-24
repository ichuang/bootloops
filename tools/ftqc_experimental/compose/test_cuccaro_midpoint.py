from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import unittest

from .cuccaro_midpoint import checkpoint, midpoint_screen, phase_ambiguity
from .cuccaro_screen import patch_ambiguity


class MidpointTests(unittest.TestCase):
    def test_all_intermediate_carries(self):
        for n in range(3, 10):
            for x in range(1 << n):
                carries = sum(int((x+1) % (1 << j) == 0) << (n+j-1) for j in range(1,n))
                self.assertEqual(checkpoint(n,x), (x^1) | carries | (1 << (2*n)))

    def test_genie_optimal_parity(self):
        # Enumerate posterior pairs using successive XORs as the syndrome.
        p = Fraction(1, 5)
        buckets = {}
        for bits in product(range(2),repeat=6):
            syndrome = tuple(bits[i]^bits[i+1] for i in (0,1,3,4))
            odd = bits[0]^bits[3]
            buckets.setdefault(syndrome,[0,0])[odd] += p**sum(bits)*(1-p)**(6-sum(bits))
        expected = sum(min(row) for row in buckets.values())
        self.assertEqual(expected,phase_ambiguity(2,patch_ambiguity(3,p)))
        self.assertLess(expected,1-(1-patch_ambiguity(3,p))**2)

    def test_receipt(self):
        folder = Path(__file__).parent/"examples"
        core = Path(__file__).resolve().parents[2]/"ftqc_compose/examples"
        def read(name, folder=folder):
            return json.loads((folder/name).read_text())
        result = midpoint_screen(read("polynomial-adder-512.json",core),read("polynomial-adder-512.receipt.json",core))
        self.assertEqual(result, read("cuccaro-midpoint-512.receipt.json"))
