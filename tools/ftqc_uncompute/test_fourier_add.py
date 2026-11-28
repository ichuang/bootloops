"""Exact small-column oracles and independent angle/count sums for Fourier addition."""

from collections import Counter
from fractions import Fraction
import json
import unittest

from ftqc_magic.rings import ZOmega8, ZSqrt2
from ftqc_uncompute.fourier_add import fourier_gates, fourier_result


def study(width, cutoff, target="1e-10"):
    return fourier_result(dict(kind="fourier-add", width=width, cutoff=cutoff, target=target))


def replay(width, gates, x):
    """Each H is unnormalized. A full column has common factor 2^width."""
    size = 1 << width
    state = [ZOmega8.zero()] * size
    state[x] = ZOmega8.one()
    for name, wires, units in gates:
        mask = sum(1 << q for q in wires)
        if name == "H":
            for row in range(size):
                if not row & mask:
                    a, b = state[row], state[row | mask]
                    state[row], state[row | mask] = a + b, a - b
        else:
            phase = ZOmega8.omega_pow(units * (8 // size))
            for row in range(size):
                if row & mask == mask:
                    state[row] = state[row] * phase
    return state


class FourierAddTests(unittest.TestCase):
    def test_exact_signed_columns_for_all_inputs_and_addends(self):
        for width in (1, 2, 3):
            size = 1 << width
            self.assertEqual(study(width, width)["logical_upper"], "0")
            for addend in range(size):
                gates = list(fourier_gates(width, width, addend))
                for x in range(size):
                    ideal = [ZOmega8.zero()] * size
                    ideal[(x + addend) % size] = size * ZOmega8.one()
                    self.assertEqual(replay(width, gates, x), ideal)

    def test_missing_angles_and_branch_sign_detected(self):
        for width, b, expected in ((2, 1, 0), (3, 1, 0), (3, 2, 32)):
            state = replay(width, fourier_gates(width, b, 1), 0)
            self.assertEqual(state[1].abs_sq(), ZSqrt2(expected))
            # The denominator of this squared probability is 2^(2*width).
            self.assertLess(expected, 1 << (2 * width))
            self.assertTrue(study(width, b)["witness_excludes_strict_target"])
        gates = list(fourier_gates(3, 3, 1)) + [("P", (0,), 4)]
        for x, sign in ((0, -1), (7, 1)):
            self.assertEqual(replay(3, gates, x)[(x+1) % 8], sign * 8 * ZOmega8.one())

    def test_count_and_transform_sum_against_literal_loops(self):
        for n in (1, 3, 8, 64, 512):
            for b in sorted({1, (n+1)//2, n}):
                r = study(n, b)
                logical = r["logical_gates"]
                gates = fourier_gates(n, b, logical["middle_count_addend"])
                counts = Counter(op[0] for op in gates)
                self.assertEqual((counts["H"], counts["CP"], counts["P"]),
                                 (2*n, logical["CP"], n))
                single = sum((Fraction(n-j+1, 1 << j) for j in range(b+1, n+1)),
                             Fraction(0))
                self.assertEqual(Fraction(r["transform_upper_each"]), Fraction(22, 7) * single)

    def test_middle_grid_and_cyclic_rounding(self):
        for n in range(1, 7):
            size = 1 << n
            for b in range(1, n+1):
                step = 1 << (n-b)
                deviations = []
                for a in range(size):
                    total = 0
                    angles = {wire[0]: angle for op, wire, angle in fourier_gates(n, b, a)
                              if op == "P"}
                    for wire in range(n):
                        angle = angles.get(wire, 0)
                        exact = (a << (n-wire-1)) % size
                        err = min((angle-exact) % size, (exact-angle) % size)
                        total += err
                        self.assertEqual(angle % step, 0)
                        self.assertLessEqual(2*err, step)
                        if 2*err == step:
                            self.assertEqual((angle-exact) % size, err)
                    deviations.append(Fraction(total, size))
                self.assertEqual(max(deviations), Fraction(study(n, b)["worst_middle_absolute_turns"]))

    def test_workload_budget_and_strict_inequality(self):
        old, passing = study(512, 44), study(512, 45)
        self.assertLess(Fraction(passing["both_transforms_upper"]), Fraction("1e-10"))
        self.assertFalse(old["target_achieved"])
        self.assertTrue(passing["target_achieved"])
        self.assertEqual(passing["logical_gates"]["rotation_max"], 43588)
        self.assertFalse(study(512, 45, passing["logical_upper"])["target_achieved"])
        self.assertFalse(passing["full_physical_adder_certified"])
        spec = dict(kind="fourier-add", width=512, cutoff=46, target="1e-10")
        for bad in (dict(spec, p="1e-4"), dict(spec, synthesis_error="1e-15"),
                    dict(spec, cutoff=0), dict(spec, target=json.loads("1e-10")), dict(spec, width=True)):
            with self.assertRaises(ValueError):
                fourier_result(bad)


if __name__ == "__main__":
    unittest.main()
