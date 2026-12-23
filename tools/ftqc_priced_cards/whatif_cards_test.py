"""Unit tests for whatif_cards (no competition checkout needed)."""
from __future__ import annotations

import unittest

try:
    from . import whatif_cards as wc  # type: ignore
except ImportError:  # run as a script beside the module
    import sys
    from pathlib import Path
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import whatif_cards as wc  # type: ignore


def _card():
    return {"card_id": "c", "primitives": [
        {"primitive": "MEM", "footprint_qubits": "10", "duration_ticks": "5", "certified_error": {"measured_upper": "0.001"}},
        {"primitive": "INJ", "footprint_qubits": "10", "duration_ticks": "2",
         "certified_error": {"measured_upper": "0.01", "p_acc_lo": "0.8"}}]}


def _dag():
    t_fac = {"id": "L0", "inputs": [{"count": 15, "source": "RAW_T", "state_type": "T"}],
             "outputs": {"m_F": 1, "states": [{"state_type": "T"}]}, "card": "cpu", "schedule": {"T_run": 1, "cycles": []}}
    tof = {"id": "L1", "card": "cpu", "inputs": [{"count": 2, "port": 0, "source": "L0", "state_type": "T"}],
           "outputs": {"m_F": 1, "states": [{"state_type": "TOF"}]},
           "schedule": {"T_run": 1, "cycles": [{"t": 1, "alloc": [
               {"input_idx": 0, "input_port": 0, "op": "MAGIC_IN", "qubits": ["a"], "state_type": "T"},
               {"input_idx": 1, "input_port": 0, "op": "MAGIC_IN", "qubits": ["b"], "state_type": "T"},
               {"basis": "+", "op": "INIT", "q": "c"}]}]}}
    return {"factories": [t_fac, tof],
            "batches": [{"batch_id": "L0_b0", "factory_id": "L0"}, {"batch_id": "L0_b1", "factory_id": "L0"},
                        {"batch_id": "L1_b0", "factory_id": "L1"}],
            "inter_stage_links": [{"from_batch": "L0_b0", "to_batch": "L1_b0"}, {"from_batch": "L0_b1", "to_batch": "L1_b0"}]}


class T(unittest.TestCase):
    def test_validate_refuses_unpriced_and_nonstring(self):
        with self.assertRaises(ValueError):
            wc.validate_overlay({"c": {"primitives": {"INJ": {"n_inst": "2"}}}})
        with self.assertRaises(TypeError):
            wc.validate_overlay({"c": {"primitives": {"INJ": {"measured_upper": 0}}}})
        with self.assertRaises(ValueError):
            wc.validate_overlay({"c": {"other": {}}})

    def test_apply_overlay_copies(self):
        c = _card()
        o = wc.apply_overlay_to_card(c, {"primitives": {"INJ": {"measured_upper": "0.000001", "footprint_qubits": "99"}}})
        inj = [p for p in o["primitives"] if p["primitive"] == "INJ"][0]
        self.assertEqual(inj["certified_error"]["measured_upper"], "0.000001")
        self.assertEqual(inj["footprint_qubits"], "99")
        self.assertEqual(c["primitives"][1]["footprint_qubits"], "10")  # original untouched
        with self.assertRaises(ValueError):
            wc.apply_overlay_to_card(c, {"primitives": {"PPM_X": {"measured_upper": "0.1"}}})

    def test_f1_rewrite(self):
        dag, info = wc.rewrite_dag_f1(_dag(), {"cycles": [{"alloc": [{"batch_id": "L1_b0", "op": "MAGIC_IN"}]}]})
        self.assertEqual(info["removed_factories"], ["L0"])
        self.assertEqual([f["id"] for f in dag["factories"]], ["L1"])
        self.assertEqual(dag["factories"][0]["inputs"][0]["source"], "RAW_T")
        ops = [a["op"] for a in dag["factories"][0]["schedule"]["cycles"][0]["alloc"]]
        self.assertEqual(ops, ["RAW_T", "RAW_T", "INIT"])
        self.assertEqual(dag["inter_stage_links"], [])
        self.assertEqual([b["batch_id"] for b in dag["batches"]], ["L1_b0"])

    def test_f1_not_applicable_when_compute_uses_leaf(self):
        with self.assertRaises(ValueError):
            wc.rewrite_dag_f1(_dag(), {"cycles": [{"alloc": [{"batch_id": "L0_b0"}, {"batch_id": "L1_b0"}]}]})

    def test_min_r_inj_exact_boundary(self):
        from fractions import Fraction as F
        # (1/2)^2 == (1/4)^1 exactly: the budget stops at equality.
        self.assertEqual(wc._min_r_inj(1, F(3, 4), F(1, 2)), 2)
        self.assertEqual(wc._min_r_inj(8, F(1, 2), F(1, 2)), 8)
        self.assertEqual(wc._min_r_inj(8, F(1, 2), F(3, 4)), 8)

    def test_leaf_t_factory_classifier(self):
        raw = {"source": "RAW_T", "state_type": "T"}
        self.assertTrue(wc._is_leaf_t_factory({"inputs": [raw], "outputs": {"states": [{"state_type": "T"}]}}))
        self.assertFalse(wc._is_leaf_t_factory({"inputs": [raw, {"source": "L0"}], "outputs": {"states": [{"state_type": "T"}]}}))
        self.assertFalse(wc._is_leaf_t_factory({"inputs": [raw], "outputs": {"states": [{"state_type": "TOF"}]}}))
        self.assertTrue(wc._is_leaf_t_factory({"factory_card": "fac", "outputs": {"states": [{"state_type": "T"}]}}))

    def test_no_floats_in_output(self):
        with self.assertRaises(TypeError):
            wc._assert_no_floats({"a": [1, 2.0]})


if __name__ == "__main__":
    unittest.main()
