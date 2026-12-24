"""Signed branch, fully expanded graded-code, fault and boundary controls."""

from fractions import Fraction
from itertools import product
import unittest

from ftqc_codes import gf2

from .graded_teleport import TAPE, bell_branches, dirty_upper, teleport_result


class GradedTeleport(unittest.TestCase):
    def test_signed_truth_table_and_orientation(self):
        self.assertEqual(bell_branches(), {'00': [[1, 0], [0, 1]],
                                          '01': [[0, 1], [1, 0]],
                                          '10': [[1, 0], [0, -1]],
                                          '11': [[0, -1], [1, 0]]})
        wrong = ((("CX", 1, 0), ("I", 2)), *TAPE[1:])
        with self.assertRaisesRegex(ValueError, 'Bell branch'):
            bell_branches(wrong)

    def test_full_nine_qubit_resource_and_bell_instrument(self):
        # R(0,2) is the computational repetition code. R(1,2) encodes
        # |j> as a uniform superposition of three-bit strings of parity j.
        # Sum the ENTIRE physical circuit in each fine-grained X/Z outcome.
        even = [x for x in range(8) if x.bit_count() % 2 == 0]
        for incoming_x, ancilla_z in product((0, 1), repeat=2):
            for mx, mz in product(range(8), repeat=2):
                matrix = [[0, 0], [0, 0]]
                for j, lo, aux, old in product(range(2), (0, 7), even, range(8)):
                    if (old.bit_count() & 1) != j:
                        continue
                    # Inject X at old site zero before both ticks, and Z on
                    # auxiliary site zero immediately after the first CX.
                    old ^= incoming_x
                    aux ^= lo
                    phase = (-1) ** (ancilla_z * (aux & 1))
                    aux ^= old
                    if aux == mz:
                        matrix[lo // 7][j] += phase * (-1) ** ((mx & old).bit_count() & 1)
                a_word = mx ^ ancilla_z
                if a_word not in (0, 7):
                    self.assertEqual(matrix, [[0, 0], [0, 0]])
                    continue
                a = a_word // 7
                b = (mz.bit_count() & 1) ^ incoming_x
                # Only a phase depending on the measured records/fault can
                # remain; the sign between the two columns is fixed.
                sign = matrix[b][0] // 4
                self.assertIn(sign, (-1, 1))
                self.assertEqual(matrix, [[4 * sign * int(i == j ^ b) * (-1) ** (a * j)
                                           for j in range(2)] for i in range(2)])

    def test_long_wait_rounding(self):
        p = Fraction(1, 10000)
        incoming = Fraction(3, 1000)
        for k in (4096, 4097, 8192):
            exact = 1 - (1 - incoming) * (1 - p) ** k
            result = dirty_upper(p, k, incoming)
            self.assertGreaterEqual(result, exact)
            self.assertLess(result - exact, Fraction(1, 10 ** 48))
        self.assertEqual(dirty_upper(p, 1 << 48), 1)
        self.assertEqual(dirty_upper(0, 1 << 48, incoming), incoming)

    def test_cold_systematic_plus_single_location(self):
        # Start from the full state-specific V_r systematic generator. There
        # is no extra encoder stage for a logical seed that is known to be +.
        examples = [(5, 1, 32, (2, 11), [4, 8, 12]),
                    (9, 2, 1650, (6, 55), [8, 16, 24, 32, 40, 48, 56])]
        for m, degree, k, fault_gate, expected_coords in examples:
            n = (1 << m) - 1
            masks = [u for u in range(n + 1) if u.bit_count() <= degree]
            monomials = [sum(1 << (x - 1) for x in range(1, n + 1) if x & u == u)
                         for u in masks]
            generators, pivots = gf2.systematic(monomials, n, range(n))
            self.assertEqual(len(generators), len(masks))
            gates = [(c, t) for c, row in zip(pivots, generators)
                     for t in gf2.supp(row ^ (1 << c))]
            # Verify that the linear encoder maps every pivot seed to its
            # complete generator. Thus independent plus seeds prepare V_r.
            for c, expected in zip(pivots, generators):
                word = 1 << c
                for control, target in gates:
                    word ^= ((word >> control) & 1) << target
                self.assertEqual(word, expected)
            self.assertEqual(gates[k], fault_gate)
            z = 1 << gates[k][1]
            for control, target in gates[k+1:]:
                z ^= ((z >> target) & 1) << control
            self.assertEqual([i + 1 for i in gf2.supp(z)], expected_coords)
            # This tests the entire phase functional, including every nonconstant
            # coefficient, even in the larger example with 2**46 codewords.
            self.assertEqual([gf2.dot(z, row) for row in monomials],
                             [int(u == 0) for u in masks])
            if m == 5:
                for seed in range(1 << len(pivots)):
                    word = sum(1 << c for j, c in enumerate(pivots) if seed >> j & 1)
                    for index, (control, target) in enumerate(gates):
                        word ^= ((word >> control) & 1) << target
                        if index == k:
                            phase_bit = (word >> target) & 1
                    # For these polynomials the final punctured-word parity is
                    # the logical value. Direct phase injection agrees on all 64.
                    self.assertEqual(phase_bit, word.bit_count() & 1)
        # Direct bare logical Bell circuit with the resulting |-> resource.
        # Physically remove the measured frame and compare both amplitudes.
        for a, b in product(range(2), repeat=2):
            columns = []
            for j in range(2):
                vector = [0, 0]
                for t in range(2):
                    if (t ^ j) == b:
                        post_x = t ^ b
                        vector[post_x] += (-1) ** (t + a*j + a*post_x)
                columns.append(vector)
            self.assertEqual(columns, [[(-1) ** b, 0], [0, -((-1) ** b)]])

    def test_sources_and_scoped_result(self):
        spec = dict(kind='graded-teleport', m=5, low_degree=1, high_degree=3,
                    physical_p='1/10000', levels=2)
        z = teleport_result(spec)
        self.assertEqual(z['sector_sources'], {
            'low_X': [(0, 0), (1, 1), (2, 2)], 'low_Z': [(0, 0), (1, 1), (2, 2)],
            'bell_X_flip': [(0, 0), (0, 1), (1, 0), (2, 0)],
            'bell_Z_flip': [(0, 0), (0, 1), (1, 0), (2, 1)]})
        self.assertEqual(z['physical_locations'], 7 * 31 ** 2)
        self.assertEqual(z['physical_qubits'], 3 * 31 ** 2)
        self.assertLess(Fraction(z['upper']), Fraction(1, 100000))
        clean = teleport_result(dict(spec, physical_p=0))
        self.assertEqual(clean['upper'], '0')
        wait = teleport_result(dict(spec, service_ticks=3, old_x_cell='1/2000'))
        self.assertEqual(wait['physical_locations'], 10 * 31 ** 2)
        self.assertGreater(Fraction(wait['upper']), Fraction(z['upper']))
        self.assertEqual(wait['sector_upper_by_level']['bell_X_flip'], z['sector_upper_by_level']['bell_X_flip'])
        self.assertGreater(Fraction(wait['wrong_frame_upper']), Fraction(z['wrong_frame_upper']))
        applied = teleport_result(dict(spec, apply_frame=True, service_ticks=3))
        self.assertEqual(applied['physical_locations'], 12 * 31 ** 2)
        self.assertEqual(applied['wrong_frame_upper'], z['wrong_frame_upper'])
        self.assertEqual(applied['ticks'], 8)
        for corrupted in (dict(spec, kind='other'), dict(spec, high_degree=0), dict(spec, levels=False),
                          dict(spec, m=10), dict(spec, levels=9), dict(spec, service_ticks=1 << 63)):
            with self.assertRaises(ValueError):
                teleport_result(corrupted)


if __name__ == '__main__':
    unittest.main()
