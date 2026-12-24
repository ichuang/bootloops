from copy import deepcopy
import json
from pathlib import Path
import unittest

from .four_root_input_audit import audit_gauges, correction_terms, verify


class FourRootInputAudit(unittest.TestCase):
    def test_independent_gauge_and_noise_replay(self):
        path = Path(__file__).parent / "examples" / "cuccaro-four-root-512.receipt.json"
        self.assertLess(float(verify(json.loads(path.read_text()))),1e-10)

    def test_wrong_gauge_correction(self):
        terms = deepcopy(correction_terms(1))
        terms[-1].clear()
        with self.assertRaisesRegex(ValueError,"leaked a logical bit"):
            audit_gauges(terms,1)
