"""Temporal coverage of a scheduled active interval on a one-site grid."""

import unittest

from .grid_layout import validate_grid_floorplan


class FloorplanCoverage(unittest.TestCase):
    def test_union_of_bands_covers_entire_interval(self):
        def check(intervals):
            bands = [{"t_start": lo, "t_end": hi,
                      "regions": [{"name": "data", "rect": [0, 0, 1, 1]}]}
                     for lo, hi in intervals]
            schedule = {"grid": {"rows": 1, "cols": 1, "couplings": []},
                        "grid_floorplan": {"tick_bands": bands},
                        "boxes": [{"kind": "active", "name": "data",
                                   "t_start": 1, "t_end": 5}]}
            return validate_grid_floorplan(schedule, {"Q_peak": 1, "D_ticks": 6})

        self.assertTrue(check([(3, 5), (0, 3)])["validated"])
        with self.assertRaisesRegex(ValueError, "tick 2 uncovered"):
            check([(0, 2), (3, 5)])
