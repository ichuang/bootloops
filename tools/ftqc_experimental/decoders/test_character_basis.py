from fractions import Fraction
from itertools import product
import unittest

from ftqc_codes import gf2
from ftqc_codes.codes import steane
from .character_basis import (_outer, _outer_decision, character_bound, select_characters,
                              terminal_pauli_correction)


class CharacterBasisTests(unittest.TestCase):
    def test_known_fault_cones_and_dependent_basis(self):
        tape = [[[("H", 0), ("I", 1)], [("CX", 0, 1)]]]
        # H precedes both post-gate sources of tick one, so a backward CX
        # spreads Z1 and X0 to both first-tick locations, leaving Z0 and X1 local.
        unit = [1, 2, 4, 8]
        bound = character_bound(tape, 2, Fraction(1, 10000), unit)
        self.assertEqual([r["sources"] for r in bound["rows"]], [2, 3, 3, 2])
        basis = select_characters(tape, 2)
        self.assertEqual(gf2.rank(basis), 4)
        with self.assertRaisesRegex(ValueError, "full-rank"):
            character_bound(tape, 2, Fraction(1, 10000), [1, 2, 4, 7])

    def test_logical_delta_for_a_common_syndrome_representative(self):
        # True error at one leaf on rail X0. P0 differs by a full X0 and Z0.
        full = (1 << (23*47))-1
        masks = [3, 6, 12, 8]
        self.assertEqual(terminal_pauli_correction([full ^ 1, 0, full, 0], masks), 5)
        # Representatives of the same syndrome that differ by an inner stabilizer.
        from .transported_golay import _cosets
        stab = _cosets()[0][1]
        self.assertEqual(terminal_pauli_correction([full ^ 1 ^ stab, 0, full, 0], masks), 5)
        with self.assertRaisesRegex(ValueError, "rank"):
            terminal_pauli_correction([0]*4, [1, 2, 4, 7])

    def test_outer_brute_force_comparison_with_ties(self):
        rows = steane().hx
        space = gf2.Echelon(rows)
        for children in ([(0, 3), (2, 1), (4, 0), (5, 2), (1, 3), (0, 1), (0, 4)],
                         [(1, 1)]*7,
                         [(2, 1), (4, 0), (5, 2), (1, 3), (0, 1), (0, 4), (0, 3)]):
            costs = [None, None]
            for bits in product(range(2), repeat=7):
                mask = sum(b << j for j, b in enumerate(bits))
                if any(gf2.dot(mask, row) for row in rows):
                    continue
                parity = sum(bits) % 2
                cost = sum(c[b] for c, b in zip(children, bits))
                if costs[parity] is None or cost < costs[parity]:
                    costs[parity] = cost
            self.assertEqual(_outer_decision(children, rows, space), int(costs[1] < costs[0]))

    def test_qr47_complete_spectrum(self):
        _, _, spectrum, _ = _outer()
        self.assertEqual(spectrum[0], (11, 4324))
        self.assertEqual(sum(n for _, n in spectrum), 2**23)
        # The dual distance exceeds three. Its odd coset therefore has a
        # uniform projection on any three positions (orthogonal array identity).
        from math import comb
        for j in range(1, 4):
            self.assertEqual(sum(n*comb(w, j) for w, n in spectrum), comb(47, j)*2**(23-j))
