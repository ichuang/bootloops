import json
from pathlib import Path
import unittest

from .forward_three_audit import check_commutation, verify


class ForwardThreeAudit(unittest.TestCase):
    def test_commuting_with_sign(self):
        check_commutation([[("CX",0,1)]],[(0,1),(2,0)])
        with self.assertRaisesRegex(ValueError, "changes transferred"):
            check_commutation([[("X",0)]],[(0,1)])

    def test_all_counted_sectors_and_held_wires(self):
        verify(json.loads((Path(__file__).parent / "examples" /
                           "protected-forward-three.receipt.json").read_text()))
