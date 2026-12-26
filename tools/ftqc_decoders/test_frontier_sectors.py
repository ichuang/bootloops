import unittest
from fractions import Fraction as F
from unittest.mock import patch
from .frontier_sectors import split_linked, stage1, stage2, _aggregate


class SectorTests(unittest.TestCase):
    def setUp(self):
        self.split = {'n_components': 2, 'sectors': [
            {'det_indices': [0], 'obs_bits': [0]},
            {'det_indices': [1], 'obs_bits': [1]}]}
        # Duplicate projections in A; correlated third mechanism touches both.
        self.columns = [(1, 1, F(1, 4)), (1, 1, F(1, 4)),
                        (3, 3, F(1, 8)), (2, 2, F(1, 4))]

    def linked(self):
        with patch('{}.split_raw_dem_css_sectors'.format(split_linked.__module__),
                   return_value=self.split):
            return split_linked(self.columns, 2, 2)

    def test_reconstructs_exact_mechanism_groups(self):
        linked = self.linked()
        a, b = linked['sectors']
        self.assertEqual(a['groups'], ((0, 1, 2),))
        self.assertEqual(b['groups'], ((2, 3),))
        self.assertEqual(_aggregate(a, linked['priors']), (F(13, 32),))

    def test_unverified_split_refused(self):
        with patch('{}.split_raw_dem_css_sectors'.format(split_linked.__module__), return_value=None):
            self.assertIsNone(split_linked(self.columns, 2, 2))

    def test_exchange_outputs_valid_complemented_model(self):
        linked = self.linked()
        result = stage2(linked, 3)
        self.assertTrue(all(0 <= p <= F(1, 2) for p in result['priors']))
        self.assertEqual(result['syndrome'], 3 ^ result['detector_offset'])
        self.assertIn(result['label_offset'], (0, 1))
        self.assertEqual(len(result['final_a']['posterior']), 1)

    def test_stage1_rejects_unconfident_tie(self):
        linked = {'priors': (F(1, 2),), 'sectors': (
            {'det_indices': (0,), 'columns': ((),), 'labels': (1,), 'groups': ((0,),)},
            {'det_indices': (1,), 'columns': (), 'labels': (), 'groups': ()})}
        self.assertFalse(stage1(linked, 0)['accepted'])

    def test_unobserved_helper(self):
        cols = [(3, 1, F(1, 9)), (12, 0, F(1, 7)), (15, 1, F(1, 11))]
        linked = split_linked(cols, 4, 1)
        self.assertEqual(linked["sectors"][1]["groups"], ((1, 2),))
        self.assertEqual(linked["sectors"][1]["labels"], (0,))

    def test_invalid_probability_refused(self):
        with self.assertRaises(ValueError):
            split_linked([(1, 0, "0.1")], 2, 2)


if __name__ == '__main__':
    unittest.main()

class ProjectionOrder(unittest.TestCase):
    def test_first_occurrence_precedes_label_sort(self):
        cols = [(3, 1, F(1, 8)), (3, 0, F(1, 7)), (12, 0, F(1, 6))]
        self.assertEqual(split_linked(cols, 4, 1)["sectors"][0]["labels"], (1, 0))
