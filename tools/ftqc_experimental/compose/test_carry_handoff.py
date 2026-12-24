from fractions import Fraction
import unittest

from ftqc_compose.__main__ import receipt
from .carry_handoff import handoff_result


def spec(**kwargs):
    return dict(dict(kind="carry-handoff", constants=[0, 0], primitive="native_ccz",
                     levels=[dict(m=4, r=1)], spectators=0, p="1e-4", target="1e-10"), **kwargs)


class CarryHandoffTests(unittest.TestCase):
    def test_matching_cut_and_cost(self):
        proof = receipt(spec(spectators=2))["result"]
        depth = sum(map(len, proof["physical_cell_tape"]))
        self.assertEqual(proof["physical_qubits"], 7 * 15)
        self.assertEqual(proof["qubit_ticks"], 7 * 15 * depth)
        self.assertEqual(proof["physical_locations"], (26 + 2 * depth) * 15)
        source = ("first", 1, 0)  # joint fault on stage one's CCZ
        self.assertIn(source, proof["cut_sources"][2]["X"])
        self.assertIn(source, proof["output_sources"][4]["X"])
        self.assertFalse(proof["internal_recovery"])
        self.assertEqual(proof["sector_bounds"][-1]["multiplicity"], 2)

    def test_exact_target_and_zero_noise(self):
        for a in (0, 1):
            for b in (0, 1):
                result = handoff_result(spec(constants=[a,b], p=0, target=0))
                self.assertEqual(Fraction(result["upper"]), 0)
                self.assertFalse(result["target_achieved"])

    def test_reject_phase_corruption_and_asserted_cut(self):
        with self.assertRaises(ValueError):
            handoff_result(spec(cut_sources=[]))
        base = handoff_result(spec(primitive="clifford_t"))
        tape = base["physical_cell_tape"]
        tape[0][0][1] = ("TDG", 0)
        with self.assertRaisesRegex(ValueError, "carry mismatch"):
            handoff_result(spec(primitive="clifford_t", schedule=tape))

    def test_target_workload_prefix(self):
        study = receipt(dict(kind="carry-workload", width=512, base_degree=2, m=9))["result"]
        self.assertEqual(study["seed_boundary"]["degrees"], [2,2,4,2,6])
        self.assertFalse(study["physical_coverage"]["full_clean_adder_certified"])
        result = handoff_result(spec(levels=[dict(m=9, r=2)]*3, spectators=510))
        self.assertTrue(result["target_achieved"])
        self.assertLess(Fraction(result["upper"]), Fraction("1e-20"))
        self.assertFalse(result["full_adder_certified"])

    def test_invalid_layout_and_model(self):
        for changes in (dict(levels=[dict(m=6,r=2)]), dict(spectators=True),
                        dict(p=0.0001), dict(constants=[True,1])):
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                handoff_result(spec(**changes))
