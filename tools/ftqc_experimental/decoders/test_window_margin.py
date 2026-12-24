from fractions import Fraction
import unittest

from ftqc_experimental.decoders.character_basis import select_characters
from ftqc_experimental.decoders.rail_shift_bound import _backward, _enumerate_ticks
from ftqc_experimental.decoders.window_margin import (
    batch_cones,
    check_data_basis,
    conditional_parent_cdf,
    raw_bus_correction,
    window_sector_upper,
)


class WindowMarginTests(unittest.TestCase):
    def test_batch_counts_and_cold_bus_rank(self):
        stages = [[[("I", 0), ("I", 1)], [("CX", 0, 1)], [("I", 0), ("H", 1)]]]
        masks = list(range(1, 16))
        counts, depth, n = batch_cones(stages, 2, masks)
        ticks, locations = _enumerate_ticks(stages, 2)
        self.assertEqual((depth, n), (3, locations))
        self.assertEqual(counts, [len(_backward(ticks, m >> 2, m & 3)) for m in masks])
        selected = select_characters(stages, 2, raw_zero=(1,))
        self.assertEqual(check_data_basis(2, (1,), selected), 1)
        with self.assertRaises(ValueError):
            check_data_basis(2, (1,), [1, 8])
        with self.assertRaises(ValueError):
            check_data_basis(2, (1,), [1, 3])

    def test_readout_enters_physical_reference(self):
        # One encoded data site, one raw |0> bus. P0 is an all-ones logical
        # plus one flipped leaf, while the true error is just that single flip.
        full = (1 << 23)-1
        # Both the physical data X and the bus readout now carry one same-index
        # error. Their XOR has zero error, but its chosen syndrome reference
        # still differs by a full logical X.
        self.assertEqual(raw_bus_correction([full ^ 1, 0, 0, 0], {1: 1}, [3, 4], levels=1), 1)
        with self.assertRaises(ValueError):
            raw_bus_correction([full ^ 1, 0, 0, 0], {1: 1}, [3, 8], levels=1)

    def test_parent_shell_exact_for_single_word(self):
        atoms = [3, 5]
        counts = conditional_parent_cdf(atoms, [(3, 1)], 3, 1, 3)
        self.assertEqual(counts, [27, 162, 387, 512])
        with self.assertRaises(ValueError):
            conditional_parent_cdf(atoms, [(3, 1)], 3, 1, 5)

    def test_exceptional_cone(self):
        bound = window_sector_upper(838, Fraction(1, 10000))
        self.assertGreater(bound, Fraction(45, 10**12))
        self.assertLess(bound, Fraction(47, 10**12))
        self.assertEqual(window_sector_upper(838, Fraction(0)), 0)
