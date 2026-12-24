"""Exact controls for the rotated-patch ripple resource lower bounds."""

import unittest
from fractions import Fraction
from itertools import product

from .cuccaro_screen import (
    carry_cx_path,
    cost_floor,
    distance_test,
    forward_triples,
    gate_order_floor,
    mixed_space,
    patch_ambiguity,
)


def folded_ccx_on_increment(n):
    # Original MAJ and UMA with known addend physically prepared. Enumerate
    # all inputs, including scratch, to fold genuinely constant controls.
    tape = [(n,)]
    for i in range(n-1):
        x,y,z = n+i,i,n+i-1 if i else 2*n
        tape.extend(((x,y),(x,z),(z,y,x)))
    tape.extend(((2*n-2,n-1),(2*n-1,n-1)))
    for i in reversed(range(n-1)):
        x,y,z = n+i,i,n+i-1 if i else 2*n
        tape.extend(((z,y,x),(x,z),(z,y)))
    tape.append((n,))
    states = list(range(1 << n))
    retained = []
    for *c, target in tape:
        firing = [all(x >> bit & 1 for bit in c) for x in states]
        if any(firing) and len(c) == 2 and all(
            any(not (x >> bit & 1) for x in states) for bit in c
        ):
            retained.append((*c, target))
        states = [x ^ (int(on) << target) for x,on in zip(states, firing)]
    if states != [(x+1) % (1 << n) for x in range(1 << n)]:
        raise ValueError("wrong increment or unclean scratch")
    return retained


class CuccaroScreenTest(unittest.TestCase):
    def test_installed_logical_family(self):
        for n in range(3, 10):
            triples = forward_triples(n)
            self.assertEqual(folded_ccx_on_increment(n), triples+triples[::-1])
            for swapped in (set(), set(range(n)), set(range(0, n, 2))):
                self.assertEqual(len(carry_cx_path(triples, swapped)), n-2)
        # Planted carry bypass breaks the claimed dependency path.
        triples = forward_triples(6)
        triples[1] = (1, 0, triples[1][2])
        with self.assertRaisesRegex(ValueError, "carry wire"):
            carry_cx_path(triples)

    def test_complement_genie(self):
        p = Fraction(1, 17)
        for d in range(1, 9):
            # Genie reports the d-1 adjacent parities, exactly specifying a
            # fault word up to complement. Enumerate the two posterior masses.
            groups = {}
            for bits in product(range(2), repeat=d):
                syndrome = tuple(a ^ b for a,b in zip(bits,bits[1:]))
                groups.setdefault(syndrome, []).append(p**sum(bits)*(1-p)**(d-sum(bits)))
            oracle = sum(min(pair) for pair in groups.values())
            self.assertEqual(oracle, patch_ambiguity(d,p))
            if d > 1:
                self.assertLessEqual(oracle, patch_ambiguity(d-1,p))
        # Strict majority without the tie term would incorrectly admit a
        # two-location string at error below p.
        self.assertEqual(patch_ambiguity(2,p), p)
        self.assertGreater(patch_ambiguity(2,p), p*p)

    def test_last_tick_and_published_macro(self):
        p, target = Fraction(1, 10000), Fraction(1, 10**10)
        for d in range(1,7):
            self.assertTrue(distance_test(512, d, p, target)["excluded"])
        self.assertFalse(distance_test(512, 7, p, target)["excluded"])
        self.assertEqual(cost_floor(4,3,2)["joined_cx_ticks"], 194)
        self.assertEqual(cost_floor(4,25,2)["joined_cx_ticks"], 1514)
        self.assertEqual(cost_floor(4,3,2,0)["joined_cx_ticks"], 182)

    def test_three_cx_path_and_mixed_patches(self):
        # Independent ASAP scheduling of every CNOT, with all 1q gates omitted.
        for n in range(3, 10):
            triples = folded_ccx_on_increment(n)[:n-2]
            for order in product(range(2), repeat=n-2):
                finish = {}
                for swap, (a,b,t) in zip(order, triples):
                    if swap:
                        a,b = b,a
                    for u,v in ((b,t),(a,t),(b,t),(a,t),(a,b),(a,b)):
                        step = 1+max(finish.get(u,0),finish.get(v,0))
                        finish[u] = finish[v] = step
                self.assertGreaterEqual(max(finish.values()), 3*(n-2))
        p,target = Fraction(1,10000), Fraction(1,10**10)
        area,caps = mixed_space(512,7,p,target)
        self.assertEqual(caps,[0,0,0,0,60,70])
        # Exhaustively minimize the allowable 5,6,7 patch-size histogram.
        oracle = min(25*a+36*b+49*(512-a-b)
                     for a in range(61) for b in range(71-a))
        self.assertEqual(area,oracle)
        row = gate_order_floor(512,7,p,target,dict(physical_qubits=264034,
            deadline=135,qubit_ticks=35644590))
        self.assertEqual(row["costs"][0]["product_lower"],35982540)
        self.assertEqual(row["costs"][1]["product_lower"],38384640)
        self.assertEqual(row["uniform_space_crossover_distance"],23)


if __name__ == "__main__":
    unittest.main()
