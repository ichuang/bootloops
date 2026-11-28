"""Exact finite checks independent of the symbolic degree and distance formulas."""

from functools import lru_cache
from itertools import product
import unittest

from ftqc_codes.carry_rm import carry_profile, ccx_check, code_parameters, make_code


@lru_cache(None)
def plotkin_words(m, degree):
    """Full-length classical RM words from the recursive (a,a+b) construction."""
    if degree < 0:
        return (0,)
    if m == 0:
        return (0, 1)
    half = 1 << (m - 1)
    return tuple(a | ((a ^ b) << half)
                 for a in plotkin_words(m - 1, degree)
                 for b in plotkin_words(m - 1, degree - 1))


def columns(m, degree):
    words = plotkin_words(m, degree)
    return tuple(frozenset(w >> 1 for w in words if w & 1 == bit)
                 for bit in (0, 1))


def unsigned_span(rows):
    words = {0}
    for row in rows:
        words |= {v ^ row for v in words}
    return words


def physical_distances(code):
    """Examine every physical Pauli of each CSS type and test commutation."""
    def least(rows, opposite):
        stabilizers = unsigned_span(rows)
        return min(p.bit_count() for p in range(1, 1 << code.n)
                   if p not in stabilizers and all((p & h).bit_count() % 2 == 0
                                                   for h in opposite))
    return least(code.hx, code.hz), least(code.hz, code.hx)


class CarryRMTests(unittest.TestCase):
    def test_known_steane_and_opposite_asymmetries(self):
        for m, degree, expected in [(3, 1, (3, 3)), (4, 1, (7, 3)), (4, 2, (3, 7))]:
            p = code_parameters(m, degree)
            self.assertEqual((p["d_x"], p["d_z"]), expected)
            self.assertEqual(physical_distances(make_code(m, degree)), expected)

    def test_logical_columns_checks_and_distances_include_endpoints(self):
        for m in range(1, 5):
            for degree in range(m):
                with self.subTest(m=m, degree=degree):
                    p = code_parameters(m, degree)
                    code = make_code(m, degree)
                    zero, one = columns(m, degree)
                    self.assertEqual(unsigned_span(code.hx), zero)
                    self.assertEqual(one, {word ^ ((1 << code.n) - 1) for word in zero})
                    self.assertTrue(zero.isdisjoint(one))
                    self.assertTrue(code.commutes())
                    self.assertEqual(len(zero) * len(unsigned_span(code.hz)),
                                     1 << (code.n - p["k"]))
                    self.assertEqual(physical_distances(code), (p["d_x"], p["d_z"]))

    def test_two_gate_chain_by_all_control_words(self):
        # Equality of target cosets reduces to membership of the shift in the
        # expected coset. Enumerate BOTH control words in full at each gate.
        profile = carry_profile(4, 1)
        self.assertEqual(profile["degrees"], [1, 1, 2, 1, 3])
        self.assertEqual([gate["wires"] for gate in profile["gates"]],
                         [[0, 1, 2], [2, 3, 4]])
        pairs = []
        for gate in profile["gates"]:
            left, right, target = [columns(4, gate[k]) for k in ("u", "v", "w")]
            count = 0
            for a, b in product(range(2), repeat=2):
                for x, y in product(left[a], right[b]):
                    self.assertIn(x & y, target[a & b])
                    count += 1
            pairs.append(count)
            self.assertTrue(gate["valid"])
        self.assertEqual(pairs, [1024, 65536])

    def test_undersized_target_detected(self):
        for m, u, v, w in [(3, 1, 1, 1), (3, 2, 1, 2), (3, 0, 2, 1)]:
            self.assertFalse(ccx_check(m, u, v, w)["valid"])
            left, right, target = [columns(m, d) for d in (u, v, w)]
            self.assertTrue(any((x & y) not in target[a & b]
                                for a, b in product(range(2), repeat=2)
                                for x, y in product(left[a], right[b])))

    def test_amplitude_equality_with_reference_and_injected_phase(self):
        # Unnormalized exact Gaussian-integer amplitudes (all physical columns
        # have the same norm). The two reference sectors are nonproportional.
        control = columns(3, 1)
        target = columns(3, 2)
        coeff = ((1, 2j, -3, 4j, 5, -6j, 7, 8j),
                 (3j, 1, -4j, -2, 6j, 5, 8j, -7))
        for sector in coeff:
            actual, expected = {}, {}
            for a, b, c in product(range(2), repeat=3):
                incoming = sector[4 * a + 2 * b + c]
                outgoing = sector[4 * a + 2 * b + (c ^ (a & b))]
                for x, y, z in product(control[a], control[b], target[c]):
                    actual[x, y, z ^ (x & y)] = incoming
                    expected[x, y, z] = outgoing
            self.assertEqual(len(expected), 32768)
            self.assertEqual(actual, expected)
            # A relative minus sign on the physical 111 logical input
            # leaves every output probability unchanged but fails the test.
            for x, y, z in product(control[1], control[1], target[1]):
                key = x, y, z ^ (x & y)
                actual[key] = -actual[key]
            self.assertNotEqual(actual, expected)
            self.assertTrue(all(abs(actual[k]) == abs(expected[k]) for k in expected))

    def test_scaling_and_bad_inputs(self):
        for r in (1, 2, 3, 10):
            p = carry_profile(4 * r + 1, r)
            self.assertEqual(p["d"], (1 << (r + 1)) - 1)
            self.assertEqual(p["t"], (1 << r) - 1)
        for m, r in ((3, -1), (3, 3), (0, 0), (3, 1.0), (True, 0)):
            with self.assertRaises(ValueError):
                code_parameters(m, r)
        with self.assertRaises(ValueError):
            carry_profile(3, 1)


if __name__ == "__main__":
    unittest.main()
