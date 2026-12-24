"""Planted-truth unit tests (P0-P7) for `timeline_relifter.py` (Season 0 A17)."""
from __future__ import annotations

import ast
import copy
from decimal import Decimal
import json
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
if str(HERE.parents[2]) not in sys.path:
    sys.path.insert(0, str(HERE.parents[2]))
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import timeline_relifter as tr


def _make_card(cid: str = "c0", *, d_mem: int = 2, fp_mem: int = 5, err_mem: str = "0.0001") -> dict:
    return {
        "card_id": cid,
        "card_digest": "a" * 64,
        "schema_version": "uhr-ftqc-card-v1",
        "contract": "free",
        "family": "surface",
        "block": {"k": 1},
        "primitives": [
            {"primitive": "MEM", "duration_ticks": d_mem, "footprint_qubits": fp_mem, "evidence_tier": "anchored", "certified_error": {"anchored_upper": err_mem}},
            {"primitive": "IO", "duration_ticks": d_mem, "footprint_qubits": fp_mem, "evidence_tier": "anchored", "certified_error": {"anchored_upper": err_mem}},
            {"primitive": "PPM_IN", "duration_ticks": d_mem, "footprint_qubits": fp_mem, "evidence_tier": "anchored", "certified_error": {"anchored_upper": err_mem}},
            {"primitive": "PPM_X", "duration_ticks": d_mem, "footprint_qubits": fp_mem, "evidence_tier": "anchored", "certified_error": {"anchored_upper": err_mem}},
            {"primitive": "INJ", "duration_ticks": d_mem, "footprint_qubits": 1, "evidence_tier": "measured", "certified_error": {"measured_upper": "0.001", "p_acc_lo": "1"}},
        ],
    }


def _make_two_batch_fixture() -> tuple[dict, dict, dict]:
    card = _make_card(d_mem=2, fp_mem=5, err_mem="0.0001")
    comp = {
        "io_qubits": {"X": ["x0"]},
        "cycles": [
            {
                "t": 1,
                "alloc": [
                    {"op": "MAGIC_IN", "q": "m1", "batch_id": "b1", "state_idx": 0},
                    {"op": "MAGIC_IN", "q": "m2", "batch_id": "b2", "state_idx": 0},
                ],
                "meas": [{"q": "m1", "out": "r1"}, {"q": "m2", "out": "r2"}],
            }
        ],
        "physical": {
            "card_digest": "a" * 64,
            "blocks": {"blk0": {"coord": [0, 0]}, "blk1": {"coord": [1, 0]}, "blk2": {"coord": [2, 0]}},
            "qubit_to_block": {
                "x0": {"block": "blk0", "slot": 0},
                "m1": {"block": "blk1", "slot": 0},
                "m2": {"block": "blk2", "slot": 0},
            },
            "cycle_start_tick": {"1": 5},
            "ppm_ops": {},
        },
    }
    dag = {
        "factories": [{"id": "f", "schedule": {"T_run": 2, "W_peak": 1, "cycles": []}, "physical_w_peak": 5}],
        "batches": [
            {"batch_id": "b1", "factory_id": "f", "t_done": 2, "t_done_phys": 4},
            {"batch_id": "b2", "factory_id": "f", "t_done": 2, "t_done_phys": 4},
        ],
        "inter_stage_links": [],
    }
    return comp, dag, card


class TestTimelineRelifter(unittest.TestCase):
    def test_p0_single_copy_never_idle_equal_charges(self) -> None:
        # Cycle 1 at tick 5 (duration 1, width 10), cycle 2 at tick 6 (duration 1, width 10).
        # Factory b1 runs [0, 4), b2 runs [4, 5) — actually use 2 equal batches of duration 4 with D=8:
        # b1 runs [0, 4) for cycle 1 (tick 5..8), b2 runs [4, 8) for cycle 2 (tick 9..12)?
        # Simplest exact P0 (factory busy EVERY tick 1..D): b1 runs [0,4) for cycle 1 at tick 5,
        # OR cycle 1 has q_comp peak at tick 1..4 (x0 alive across 1..4) and factory runs [0,4) ->
        # Check exact factory charge equality AND exact total peak equality when comp peak overlaps factory!
        comp = {
            "io_qubits": {"X": ["x0"]},
            "cycles": [
                {"t": 1, "alloc": [{"op": "MAGIC_IN", "q": "m1", "batch_id": "b1", "state_idx": 0}], "meas": [{"q": "m1", "out": "r1"}]},
                {"t": 2, "alloc": [{"op": "MAGIC_IN", "q": "m2", "batch_id": "b2", "state_idx": 0}], "meas": [{"q": "m2", "out": "r2"}]},
            ],
            "physical": {
                "card_digest": "a" * 64,
                "blocks": {"blk0": {"coord": [0, 0]}, "blk1": {"coord": [1, 0]}, "blk2": {"coord": [2, 0]}},
                "qubit_to_block": {"x0": {"block": "blk0", "slot": 0}, "m1": {"block": "blk1", "slot": 0}, "m2": {"block": "blk2", "slot": 0}},
                "cycle_start_tick": {"1": 5, "2": 9},
                "ppm_ops": {},
            },
        }
        card = _make_card(d_mem=1, fp_mem=5, err_mem="0")
        dag = {
            "factories": [{"id": "f", "schedule": {"T_run": 4, "W_peak": 1, "cycles": []}, "physical_w_peak": 5}],
            "batches": [
                {"batch_id": "b1", "factory_id": "f", "t_done": 4, "t_done_phys": 4},
                {"batch_id": "b2", "factory_id": "f", "t_done": 8, "t_done_phys": 8},
            ],
            "inter_stage_links": [],
        }
        model = tr.FastTimelineModel(
            comp, dag, {"_": card}, board="anchored", hybrid=False,
            e_a_by_factory={"f": "2"}, e_inj_attempts="0", e_inj_attempts_by_factory={},
            eps_fac_base=Decimal("0"), target_eps=Decimal("1e-3"), fac_phys={"f": (4, 5)},
        )
        res = model.evaluate_fast({"f": 1})
        # D=10 (cyc2 t0=9 alloc, meas at 10), E_A=2, t_run=4 -> ceil(8/10)=1 copy -> Q_fac_present=5 == peak_factory_qubits=5
        # At tick 5: x0(5)+m1(5)+f_b2(5) = 15 == q_comp_peak(10) + Q_fac_present(5) = 15!
        self.assertEqual(res["D_ticks"], 10)
        self.assertEqual(res["Q_fac_present"], 5)
        self.assertEqual(res["peak_factory_qubits"], 5)
        self.assertEqual(res["peak_concurrent_copies"], 1)
        self.assertEqual(res["Q_peak_present"], res["Q_peak_timeline"])
        self.assertEqual(res["V_phys_present"], res["V_phys_timeline"])

    def test_p1_double_copies_halve_use_doubles_standing_charge(self) -> None:
        comp, dag, card = _make_two_batch_fixture()
        comp["physical"]["cycle_start_tick"] = {"1": 9}
        model = tr.FastTimelineModel(
            comp, dag, {"_": card}, board="anchored", hybrid=False,
            e_a_by_factory={"f": "2"}, e_inj_attempts="0", e_inj_attempts_by_factory={},
            eps_fac_base=Decimal("0"), target_eps=Decimal("1"), fac_phys={"f": (4, 5)},
        )
        res_k1 = model.evaluate_fast({"f": 1})
        res_k2 = model.evaluate_fast({"f": 2})
        # Present factory charge is unchanged; standing/peak factory charge doubles (5 -> 10)
        self.assertEqual(res_k1["Q_fac_present"], 5)
        self.assertEqual(res_k2["Q_fac_present"], 5)
        self.assertEqual(res_k1["peak_factory_qubits"], 5)
        self.assertEqual(res_k2["peak_factory_qubits"], 10)
        self.assertEqual(res_k1["peak_concurrent_copies"], 1)
        self.assertEqual(res_k2["peak_concurrent_copies"], 2)
        self.assertEqual(res_k2["peak_factory_qubits"], 2 * res_k1["peak_factory_qubits"])

    def test_p2_stretched_duration_breaks_budget_infeasible(self) -> None:
        comp, dag, card = _make_two_batch_fixture()
        model = tr.FastTimelineModel(
            comp, dag, {"_": card}, board="anchored", hybrid=False,
            e_a_by_factory={"f": "2"}, e_inj_attempts="0", e_inj_attempts_by_factory={},
            eps_fac_base=Decimal("0"), target_eps=Decimal("0.00055"), fac_phys={"f": (4, 5)},
        )
        res_k2 = model.evaluate_fast({"f": 2})
        res_k1 = model.evaluate_fast({"f": 1})
        # K=1 stretches cycle 1 from tick 5 to tick 9, increasing IO idle MEM windows -> breaks tight budget
        self.assertGreater(res_k1["D_ticks"], res_k2["D_ticks"])
        self.assertGreater(Decimal(res_k1["eps_total"]), Decimal(res_k2["eps_total"]))
        self.assertFalse(res_k1["feasible"])

    def test_materialize_explicit_instances_and_right_shift(self) -> None:
        comp, dag, card = _make_two_batch_fixture()
        model = tr.FastTimelineModel(
            comp, dag, {"_": card}, board="anchored", hybrid=False,
            e_a_by_factory={"f": "2"}, e_inj_attempts="0", e_inj_attempts_by_factory={},
            eps_fac_base=Decimal("0"), target_eps=Decimal("1"), fac_phys={"f": (4, 5)},
        )
        c_out, d_out = tr.materialize_relifted(comp, dag, model, {"f": 1}, right_shift_buffers=True)
        self.assertEqual(len(d_out["instances"]), 1)
        iid = d_out["instances"][0]["instance_id"]
        self.assertEqual(d_out["batches"][0]["instance"], iid)
        self.assertEqual(d_out["batches"][1]["instance"], iid)
        ivs = sorted((b["t_start_phys"], b["t_done_phys"]) for b in d_out["batches"])
        self.assertEqual(ivs, [(0, 4), (4, 8)])
        # Logical t_done must remain untouched for dag_cost_audit logical causality
        self.assertEqual(d_out["batches"][0]["t_done"], 2)
        self.assertEqual(d_out["batches"][1]["t_done"], 2)
        self.assertEqual(c_out["physical"]["cycle_start_tick"]["1"], 9)

    def test_p7_zero_float_ast_check(self) -> None:
        src_path = Path(tr.__file__)
        tree = ast.parse(src_path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                self.assertNotEqual(node.func.id, "float", f"float() call at line {node.lineno}")
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                self.fail(f"float literal {node.value!r} at line {node.lineno}")

    def test_cap_candidates_cover_endpoints(self) -> None:
        cands = tr.generate_cap_candidates(
            {"f0": 100, "f1": 10}, {"f0": 50, "f1": 10}, {"f0": 12, "f1": 2}, {"f0": 10, "f1": 20}, 100
        )
        self.assertIn({"f0": 1, "f1": 1}, cands)
        self.assertIn({"f0": 50, "f1": 10}, cands)
        self.assertIn({"f0": 12, "f1": 2}, cands)


if __name__ == "__main__":
    unittest.main()
