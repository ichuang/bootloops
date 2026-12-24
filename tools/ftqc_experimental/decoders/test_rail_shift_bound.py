from fractions import Fraction
from itertools import combinations, product
import unittest

from .rail_shift_bound import _sector_recovery, rail_cones, rail_shift_bound
from ftqc_decoders.staged import syndrome


class RailShiftBoundTests(unittest.TestCase):
    def test_syndrome_leaders_and_logical_operators(self):
        for name, n, t, size in (("steane", 7, 1, 8), ("golay", 23, 3, 2048)):
            code, radius, table = _sector_recovery(name)
            self.assertEqual((code.n, radius, len(table)), (n,t,size))
            all_bits = (1 << n) - 1
            self.assertEqual(syndrome(all_bits, code.hx), 0)
            self.assertEqual(all_bits.bit_count() % 2, 1)
            for weight in range(t+1):
                for sites in combinations(range(n), weight):
                    mask = sum(1 << q for q in sites)
                    self.assertEqual(table[syndrome(mask, code.hz)], mask)

    def test_cones_from_forward_fault_injection(self):
        # This implementation conjugates each possible local generator forward,
        # independently of the backwards observables under test. The two equal
        # CXs make a cancellation visible to a support-only propagation rule.
        ticks = [[("CX",0,1), ("I",2)], [("H",1), ("X",0), ("Z",2)],
                 [("I",0), ("CX",1,2)], [("I",0), ("CX",1,2)]]
        actual, depth, count = rail_cones([ticks[:2], ticks[2:]],3)
        self.assertEqual(depth,4)
        expected = [(set(),set()) for _ in range(3)]
        source = 0
        for t, tick in enumerate(ticks):
            for op in tick:
                for site, axis in product(op[1:], ("X","Z")):
                    pauli = [[False,False] for _ in range(3)]
                    pauli[site][axis == "Z"] = True
                    for later in ticks[t+1:]:
                        for name,*qs in later:
                            if name == "H":
                                pauli[qs[0]].reverse()
                            if name == "CX":
                                c,d = qs
                                pauli[d][0] ^= pauli[c][0]
                                pauli[c][1] ^= pauli[d][1]
                    for j,flags in enumerate(pauli):
                        for comp,flag in enumerate(flags):
                            if flag:
                                expected[j][comp].add(source)
                source += 1
        self.assertEqual(source,count)
        self.assertEqual(actual,expected)
        self.assertNotIn(0, actual[2][0])
        self.assertNotIn(0, actual[2][1])

    def test_scalar_threshold_and_upward_rounding(self):
        stage = [[[("I",0)]]]
        p = Fraction(1,7)
        result = rail_shift_bound(stage, p, ["steane"], 1)
        direct = sum(p**sum(pattern)*(1-p)**(7-sum(pattern))
                     for pattern in product(range(2),repeat=7) if sum(pattern)>1)
        upper = Fraction(result["upper"])
        self.assertGreaterEqual(upper,direct)
        self.assertLess(upper-direct,Fraction(1,10**22))
        self.assertEqual(Fraction(rail_shift_bound(stage, 0, ["golay"],1)["upper"]),0)
        self.assertEqual(Fraction(rail_shift_bound(stage, 1, ["golay"],1)["upper"]),1)

    def test_validation(self):
        for tick in ([("CX",0,0),("I",1)], [("S",0),("I",1)], [("H",0)],
                     [("I",0),("H",0)], [("I",0),("H", True)]):
            with self.assertRaises(ValueError):
                rail_shift_bound([[tick]], "1e-4", ["steane"], 2)
        for codes in ([], ["five-qubit"], ["steane"]*9):
            with self.assertRaises(ValueError):
                rail_shift_bound([[[("I",0)]]], "1e-4",codes,1)


class CyclicRadiusTests(unittest.TestCase):
    def test_cyclic_witness_and_corrupted_order(self):
        from ftqc_codes.codes import qr
        from .rail_shift_bound import cyclic_css_radius
        for n, t in [(7,1),(23,3),(47,5)]:
            self.assertEqual(cyclic_css_radius(qr(n)),t)
        code = qr(47)
        # Independent exhaustive coset enumeration yielded a weight-eleven
        # vector. Check it is a logical, independent of the distance argument.
        witness = 0x7c0400818044
        self.assertEqual(witness.bit_count(), 11)
        self.assertEqual(syndrome(witness,code.hz),0)
        self.assertTrue(witness.bit_count() % 2)  # all stabilizers have even weight

        def swap(x):
            return x ^ 3 if (x & 3) in (1,2) else x
        code.hx = code.hz = [swap(x) for x in code.hx]
        with self.assertRaisesRegex(ValueError,"cyclic shift"):
            cyclic_css_radius(code)


if __name__ == "__main__":
    unittest.main()
