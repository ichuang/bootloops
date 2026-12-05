import importlib.util
from pathlib import Path
from fractions import Fraction
import unittest

from .certify import build_receipt
from .delivery import read_delivery
from .soft_escape import pullback, transfer_witness, seam_schedule, ROOT


class SurfaceFlowTests(unittest.TestCase):
    def test_physical_flow_and_mutation(self):
        source = (ROOT / "wan_zapirain/clifft_d3_p001.stim").read_text()
        for d, m in ((3, 818), (5, 1528)):
            port = transfer_witness(d, source)
            self.assertEqual(sum(port["transfer_channels"].values()), m)
            self.assertEqual(port["attempt_ticks"], 73)
            self.assertEqual(list(map(len, port["seam_layers"])), [7, 7, 7, 7])
            self.assertEqual(port["seam_layers"][0][0][0], "S_DAG")
        with self.assertRaisesRegex(ValueError, "different magic state"):
            seam_schedule({}, [], "S")
        ops = [("CX", [0, 1], None)]
        row = {"output_qubits": [0, 1], "visible_rec_zero_based": [], "invert": False}
        pullback(ops, row, "X", 0)
        for changed in (
            dict(row, invert=True),
            dict(row, output_qubits=[1]),
            dict(row, visible_rec_zero_based=[0]),
        ):
            with self.assertRaises(ValueError):
                pullback(ops, changed, "X", 0)

    @unittest.skipUnless(
        importlib.util.find_spec("numpy"), "physical transfer needs NumPy"
    )
    def test_surface_blocks_fix_noiseless_target(self):
        for distance, groups in ((3, 1), (5, 3)):
            result = build_receipt(dict(kind="soft-surface", distance=distance, p=0))
            self.assertEqual(result["encoded_overlap_interval"], ["1", "1"])
            self.assertEqual(len(result["projector_blocks"]), groups)
            self.assertEqual(result["output_encoded_infidelity_upper"], "0")

    @unittest.skipUnless(
        importlib.util.find_spec("numpy"), "physical transfer needs NumPy"
    )
    def test_punctured_noiseless_port(self):
        spec = dict(kind="soft-d3", circuit="puncture-twirled", p=0)
        rec = build_receipt(spec)
        delivery = read_delivery(spec, rec)
        self.assertEqual(Fraction(delivery["acceptance_lower"]), Fraction(1, 64))
        self.assertEqual(delivery["conditional_z_mass"], {"0": "1", "1": "0"})
        self.assertEqual(delivery["physical_port"]["attempt_ticks"], 44)
        with self.assertRaises(ValueError):
            read_delivery(spec, dict(rec, physical_p="1/1000"))
