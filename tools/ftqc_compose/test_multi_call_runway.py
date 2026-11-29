"""Exhaustive integer-tensor and consistency tests for `multi_call_runway` (`K >= 1` calls)."""

import itertools
import unittest
from fractions import Fraction
from math import prod

from .multi_call_runway import certify_multi_call_runway, tent_overlap_k
from .runway_adder import certify as certify_1call, tent_overlap


class TestMultiCallRunway(unittest.TestCase):
    def test_tent_overlap_closed_form_matches_explicit_dots(self):
        for H in range(1, 10):
            w = list(range(1, H + 1)) + list(range(H - 1, 0, -1))
            norm = sum(t * t for t in w)
            for c in range(0, H + 1):
                dot = sum(w[i] * w[i + c] for i in range(len(w) - c))
                self.assertEqual(tent_overlap_k(H, c), Fraction(dot, norm))
            self.assertEqual(tent_overlap_k(H, 1), tent_overlap(H))

    def test_exhaustive_two_call_projected_translation_tensors(self):
        # Verify K=2 back-to-back public shifts without intermediate recovery on explicit tensors
        for widths, height in [((1, 2), 3), ((2, 1), 3), ((1, 1, 1), 2)]:
            calls = 2
            radices = [1 << w for w in widths]
            dim = prod(radices)
            max_r = max(radices)
            capacity = 2 * height * (max_r + 1) + (calls - 1) * max_r - (calls + 2)

            def chunk_digits(val):
                out = []
                for r in radices:
                    out.append(val % r)
                    val //= r
                return out

            weights = list(range(1, height + 1)) + list(range(height - 1, 0, -1))
            norm = sum(t * t for t in weights) ** len(widths)
            columns = []
            for x in range(dim):
                col = {}
                for js in itertools.product(range(len(weights)), repeat=len(widths)):
                    key = tuple(
                        (v + r * j - prev + len(weights) - 1) % capacity
                        for v, r, j, prev in zip(chunk_digits(x), radices, js, (0,) + js)
                    )
                    self.assertNotIn(key, col)
                    col[key] = prod(weights[j] for j in js)
                columns.append(col)

            for a1, a2, x, y in itertools.product(range(dim), repeat=4):
                d1, d2 = chunk_digits(a1), chunk_digits(a2)
                dots = sum(
                    amp * columns[y].get(
                        tuple((i + b1 + b2) % capacity for i, b1, b2 in zip(key, d1, d2)), 0
                    )
                    for key, amp in columns[x].items()
                )
                # Compute exact cumulative carries c_0 .. c_{B-1} in {0, 1, 2}
                dx = chunk_digits(x)
                carries = []
                c_prev = 0
                for xm, b1, b2, r in zip(dx, d1, d2, radices):
                    c_now = (xm + b1 + b2 + c_prev) // r
                    carries.append(c_now)
                    c_prev = c_now
                target_y = (x + a1 + a2) % dim
                expected = prod(tent_overlap_k(height, c) for c in carries) if y == target_y else Fraction(0)
                self.assertEqual(Fraction(dots, norm), expected)
                if y == target_y:
                    self.assertGreaterEqual(expected, tent_overlap_k(height, calls) ** len(widths))

    def test_k1_matches_single_call_runway_adder_exactly(self):
        s1 = dict(widths=[2, 2], height=4, digits=[[11, "affine16"], [13, "parity"]], addend=9, p="1e-4", target="1")
        r1 = certify_1call(s1)
        rk = certify_multi_call_runway(dict(
            widths=[2, 2], height=4, digits=[[11, "affine16"], [13, "parity"]], addends=[9], p="1e-4", target="1"
        ))
        self.assertEqual(r1["physical_qubits"], rk["physical_qubits"])
        self.assertEqual(r1["qubit_ticks"], rk["qubit_ticks_per_call"])
        self.assertEqual(r1["intrinsic_upper"], rk["intrinsic_upper"])
        self.assertEqual(r1["physical_upper"], rk["physical_upper"])


if __name__ == "__main__":
    unittest.main()
