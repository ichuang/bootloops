import unittest
from fractions import Fraction
from itertools import product

from ftqc_codes.codes import golay
from .golay_carry_repair import Circuit, basis, site


class PhysicalGolayTests(unittest.TestCase):
    def test_encoder_generates_exact_golay_coset(self):
        rows, support = basis()
        enc = Circuit(1)
        enc.prepare([0])
        for i in range(len(rows)):
            word = 1 << enc.layers[1][i][1][0]
            for layer in enc.layers[2:]:
                (_, (a, b), _), = layer
                word ^= ((word >> a) & 1) << b
            self.assertEqual(word, rows[i])
        word = sum(1 << i for i in support)
        self.assertEqual(word.bit_count(), 7)
        self.assertTrue(all((word & h).bit_count() % 2 == 0 for h in golay().hx))

    def test_ccz_phase_and_inverse_transforms(self):
        tape = Circuit(3)
        tape.ccz_core([0, 1, 2])
        for initial in product(range(2), repeat=3):
            bits = list(initial)
            phase = 0
            for layer in tape.layers:
                for k, qs, _ in layer:
                    if k == "CX":
                        bits[qs[1]] ^= bits[qs[0]]
                    else:
                        phase += (1 if k == "T" else -1) * bits[qs[0]]
            self.assertEqual(bits, list(initial))
            self.assertEqual(phase % 8, 4 * initial[0] * initial[1] * initial[2])

    def test_controlled_phase_has_equal_branch_cost(self):
        tape = Circuit(2)
        tape.conditional_cz([0, 1], 0)
        for a, b, r in product(range(2), repeat=3):
            x = {0:a, 23:b}
            phase = 0
            for layer in tape.layers:
                for k, qs, flag in layer:
                    if qs[0] not in x:
                        continue
                    if k == "CX":
                        x[qs[1]] ^= x[qs[0]]
                    else:
                        sign = {"T":1,"TDG":-1,"T_if_1_else_TDG":2*r-1,
                                "TDG_if_1_else_T":1-2*r}[k]
                        phase += sign*x[qs[0]]
            self.assertEqual(x, {0:a,23:b})
            self.assertEqual(phase % 8, 4*r*a*b)

    def test_full_twirl_and_physical_heisenberg_witness(self):
        tape = Circuit(4)
        tape.ccx((0, 1, 2), {0, 1})
        w = tape.witness
        mask = 1 << w["physical_z_pivot"]
        for layer in reversed(tape.layers[:w["tick_one_based"]]):
            for k, qs, _ in layer:
                if k == "CX" and mask >> qs[1] & 1:
                    mask ^= 1 << qs[0]
                if k == "H":
                    self.assertFalse(mask >> qs[0] & 1)
        self.assertEqual(mask, sum(1 << i for i in basis()[1]))
        self.assertTrue(all(site(3,0) > q for layer in tape.layers for k,sites,_ in layer for q in sites))
        p = Fraction(1,10000)
        prob = [1-p]+[p/15]*15
        # Multiplying a local Pauli by target-Z pairs four-bit labels i and i xor 1.
        overlap = sum(min(x, prob[i ^ 1]) for i,x in enumerate(prob))
        self.assertEqual(overlap / 2, Fraction(1,18750))

if __name__ == "__main__":
    unittest.main()
