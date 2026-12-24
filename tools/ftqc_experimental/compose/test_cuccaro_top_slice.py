"""Cross-check both complete-word resource receipts against a separate signed oracle."""
from fractions import Fraction
import json
from pathlib import Path
import unittest

from .active_cut_slice_audit import audit
from .cuccaro_top_slice import report


class CompleteWordTests(unittest.TestCase):
    def test_both_menus_and_external_decoder(self):
        folder = Path(__file__).parent/"examples"
        for native, name in ((False, "cuccaro-top-slice-512"), (True, "cuccaro-top-slice-native-512")):
            with self.subTest(name=name):
                row = report(native)
                self.assertEqual(row, json.loads((folder/(name+".receipt.json")).read_text()))
                oracle = audit(native)
                self.assertEqual(oracle["truth_columns"], 64)
                self.assertEqual(oracle["qubits"], row["peak_qubits"])
                self.assertEqual(oracle["max_ticks"], row["max_ticks"])
                self.assertLess(Fraction(oracle["upper"]), Fraction(1,10**10))
                self.assertTrue(row["target_achieved"])
                self.assertFalse(row["all_addends_certified"])
