"""Signed branch, fully expanded graded-code, fault and boundary controls."""

from fractions import Fraction
from itertools import product
import unittest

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
