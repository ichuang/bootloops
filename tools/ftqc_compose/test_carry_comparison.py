import json
import unittest
from fractions import Fraction
from pathlib import Path

from ftqc_gadgets.carry_rails import rails_result
from .__main__ import receipt


class ComparisonTest(unittest.TestCase):
    def test_held_live_width_and_census(self):
        path = Path(__file__).parent / "examples" / "carry-comparison-512.json"
        study = receipt(json.loads(path.read_text()))["result"]
        self.assertEqual(study["spectators"], 512+510-5)
        self.assertFalse(study["whole_adder_certified"])
        for design in study["designs"].values():
            self.assertTrue(design["all_pairs_pass"])
            self.assertEqual(len(design["cases"]), 4)
            self.assertEqual(design["worst"]["constants"], [1,1])
        row = study["designs"]["rails"]["worst"]
        self.assertEqual(row["qubit_ticks"], (32+1017)*625*102)
        self.assertEqual(row["physical_locations"], 66311250)
        self.assertLess(Fraction(row["upper"]), Fraction("1.12e-14"))
        alone = rails_result(dict(kind="carry-rails", constants=[1,1], levels=4, p="1e-4", target="1e-10"))
        self.assertEqual(row["physical_locations"]-alone["physical_locations"], 1017*625*102)
        self.assertGreater(Fraction(row["upper"]), 32*Fraction(alone["upper"]))
