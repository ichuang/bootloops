"""Unit tests for PP4 Wave 1 BootLoops extensions (T1, T2, T3, T4, T7, T8, T9)."""
from __future__ import annotations

import json
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

TOOLS = Path(__file__).resolve().parents[3]
if str(TOOLS) not in sys.path:
    sys.path.insert(0, str(TOOLS))

from ftqc_cards.uhr.circuit_ir import ContractSpec, CircuitSpecError
from ftqc_cards.uhr.competition_export import (
    SD_I10_CONTRACT_ID,
    apply_contract_noise_to_stim,
    assert_circuit_export_p17,
    audit_circuit_export_p17,
)
from ftqc_cards.uhr.schedules import get_named_uhr_schedule, list_named_uhr_schedules
from ftqc_cards.priced import factory_hosting as fh
from ftqc_codes import orbit_minweight as omw
from ftqc_decoders import decoder_loss_report as dlr
from ftqc_decoders import low_weight_probes as lwp


class TestPP4Wave1Tools(unittest.TestCase):
    def test_t1_named_pp576_schedules(self) -> None:
        self.assertEqual(list_named_uhr_schedules("PP576"), ["l10_k00", "l8_s02", "l8_s09"])
        self.assertEqual(list_named_uhr_schedules("UNKNOWN_CODE"), [])
        s9 = get_named_uhr_schedule("PP576", "l8_s09")
        self.assertEqual(s9["depth_cnots"], 8)
        self.assertEqual(s9["ticks_per_round"], 10)
        self.assertEqual(s9["d_window"], 22)
        self.assertEqual(len(s9["tick_plan"]), 8)
        # Mutating returned copy must not corrupt registry
        s9["tick_plan"].clear()
        self.assertEqual(len(get_named_uhr_schedule("PP576", "l8_s09")["tick_plan"]), 8)
        with self.assertRaises(KeyError):
            get_named_uhr_schedule("PP576", "no_such_schedule")
        with self.assertRaises(KeyError):
            get_named_uhr_schedule("UNKNOWN_CODE", "l8_s09")

    def test_t2_contract_spec_idle_ratio_and_stim_injection(self) -> None:
        c_free = ContractSpec()
        self.assertEqual(c_free.idle_ratio, Fraction(1, 1))
        self.assertEqual(c_free.p_idle, Fraction(1, 1000))
        c_i10 = ContractSpec(idle_ratio=Fraction(1, 10))
        self.assertEqual(c_i10.p_idle, Fraction(1, 10000))
        c_z = ContractSpec(idle_ratio=Fraction(0, 1))
        self.assertEqual(c_z.p_idle, Fraction(0, 1))
        with self.assertRaises(CircuitSpecError):
            ContractSpec(idle_ratio=Fraction(3, 2))
        with self.assertRaises(CircuitSpecError):
            ContractSpec(idle_ratio=Fraction(-1, 10))
        self.assertEqual(SD_I10_CONTRACT_ID, "free/sd-i10/p=1e-3/latency=10")

        raw = "\n".join([
            "#!REF_QUBITS",
            "ZONE_ENCODE",
            "R 0 1 2",
            "ZONE_BODY",
            "CX 0 1",
            "TICK",
            "M 2",
            "TICK",
            "ZONE_READOUT",
            "M 0 1",
            "DETECTOR rec[-1]",
            "OBSERVABLE_INCLUDE(0) rec[-2]",
        ]) + "\n"
        ns_free, st_free = apply_contract_noise_to_stim(raw, p_gate=Fraction(1, 1000), idle_ratio=Fraction(1, 1))
        ns_i10, st_i10 = apply_contract_noise_to_stim(raw, p_gate=Fraction(1, 1000), idle_ratio=Fraction(1, 10))
        ns_z, st_z = apply_contract_noise_to_stim(raw, p_gate=Fraction(1, 1000), idle_ratio=Fraction(0, 1))
        self.assertEqual(st_free["p_idle"], "0.001")
        self.assertEqual(st_i10["p_idle"], "0.0001")
        self.assertEqual(st_z["p_idle"], "0")
        self.assertIn("DEPOLARIZE1(0.001) 2", ns_free)
        self.assertIn("DEPOLARIZE1(0.0001) 2", ns_i10)
        self.assertNotIn("DEPOLARIZE1", ns_z)
        self.assertIn("DEPOLARIZE2(0.001) 0 1", ns_i10)
        with self.assertRaises(ValueError):
            apply_contract_noise_to_stim(ns_free, p_gate=Fraction(1, 1000), idle_ratio=Fraction(1, 1))
        from ftqc_cards.uhr.circuit_ir import TickCircuit, compile_contract_circuit
        tc = TickCircuit(nq=3, live_body_qubits=frozenset({0, 1, 2}), ticks=[("ENCODE", [("R", [0, 1, 2])]), ("BODY", [("CX", [0, 1])]), ("READOUT", [("M", [0, 1, 2])])])
        flat_i10, _m = compile_contract_circuit(tc, ContractSpec(p=Fraction(1, 1000), idle_ratio=Fraction(1, 10)))
        d1_ops = [op for op in flat_i10 if op[0] == "D1"]
        self.assertTrue(any(op[1] == Fraction(1, 10000) and op[2] == [2] for op in d1_ops), d1_ops)

    def test_t3_low_weight_probes_p18(self) -> None:
        res = lwp.selftest_p18()
        self.assertTrue(res["pass"], res)
        self.assertTrue(res["clean_pass"])
        self.assertTrue(res["neg_planted_w2_logical_caught"])
        self.assertEqual(lwp.summarize_first_failing_weight({2: 0, 3: 0}), None)
        self.assertEqual(lwp.summarize_first_failing_weight({2: 0, 3: 2, 4: 5}), 3)

    def test_t3_exact_low_weight_index_matches_dfs(self) -> None:
        clean_mechs = [((0,), 0), ((0, 1), 0), ((1, 2), 0), ((2, 3), 0), ((3, 4), 0), ((4, 5), 0), ((5,), 1)]
        idx = lwp.ExactLowWeightIndex(clean_mechs)
        for w in (2, 3):
            for pr in lwp.sample_weight_w_fault_sets(clean_mechs, w, 20, seed=7100100 + w):
                r_dfs = lwp.exact_check_weight_le_w_dfs(clean_mechs, pr["syn_dets"], pr["obs_mask"], w)
                r_idx = idx.check_weight_le_w(pr["syn_dets"], pr["obs_mask"], w, gurobi_fallback_on_empty_syn=False)
                self.assertEqual(r_idx["status"], r_dfs["status"])
        bad_w2 = list(clean_mechs) + [((0, 1), 1)]
        rw2 = lwp.ExactLowWeightIndex(bad_w2).check_weight_le_w((0, 1), 0, 2, gurobi_fallback_on_empty_syn=False)
        self.assertIn(rw2["status"], ("LIGHTER_FOUND", "TIE_FOUND"))
        rw2_dfs = lwp.exact_check_weight_le_w_dfs(bad_w2, (0, 1), 0, 2)
        self.assertIn(rw2_dfs["status"], ("LIGHTER_FOUND", "TIE_FOUND"))
        bad_w3 = list(clean_mechs) + [((0, 10), 0), ((10, 11), 0), ((11, 3), 1)]
        rw3_w2 = lwp.ExactLowWeightIndex(bad_w3).check_weight_le_w((0, 3), 0, 2, gurobi_fallback_on_empty_syn=False)
        self.assertEqual(rw3_w2["status"], "NO_LOGICAL_LE_W")
        rw3 = lwp.ExactLowWeightIndex(bad_w3).check_weight_le_w((0, 3), 0, 3, gurobi_fallback_on_empty_syn=False)
        self.assertEqual(rw3["status"], "TIE_FOUND")
        self.assertEqual(rw3["witness_weight"], 3)
        rw3_clean = lwp.ExactLowWeightIndex(clean_mechs).check_weight_le_w((0, 3), 0, 3, gurobi_fallback_on_empty_syn=False)
        self.assertEqual(rw3_clean["status"], "NO_LOGICAL_LE_W")

    def test_t4_gate_d_classifier_and_kill_k1(self) -> None:
        r_idle = dlr.classify_gate_d_family(
            family_id="cand1", fails_idle_p=200, shots_idle_p=10000,
            fails_idle_p_div_10=10, shots_idle_p_div_10=10000,
            best_arm_fails_idle_0=0, best_arm_shots_idle_0=10000,
            adm_probe_w23_fails=0, exact_probe_w23_fails=0,
            oracle_solved_total=10, oracle_suboptimal_total=9,
            oracle_solved_i10=10, oracle_lighter_i10=1,
            fitted_slope_exponent=Fraction(4, 1),
        )
        self.assertEqual(r_idle["labels"], ["IDLE_LIMITED", "DECODER_LIMITED"])
        self.assertTrue(r_idle["advances_to_track_b"])

        r_fault = dlr.classify_gate_d_family(
            family_id="cand2", fails_idle_p=100, shots_idle_p=1000,
            fails_idle_p_div_10=80, shots_idle_p_div_10=1000,
            best_arm_fails_idle_0=5, best_arm_shots_idle_0=1000,
            adm_probe_w23_fails=1, exact_probe_w23_fails=0,
            oracle_solved_total=10, oracle_suboptimal_total=1,
            oracle_solved_i10=10, oracle_lighter_i10=3,
            fitted_slope_exponent=Fraction(2, 1),
        )
        self.assertIn("FAULT_LIMITED", r_fault["labels"])
        self.assertIn("DECODER_LIMITED", r_fault["labels"])
        self.assertFalse(r_fault["advances_to_track_b"])

        r_dc = dlr.classify_gate_d_family(
            family_id="cand3", fails_idle_p=1, shots_idle_p=1000,
            fails_idle_p_div_10=0, shots_idle_p_div_10=1000,
            best_arm_fails_idle_0=0, best_arm_shots_idle_0=1000,
            adm_probe_w23_fails=0, exact_probe_w23_fails=1,
            oracle_solved_total=0, oracle_suboptimal_total=0,
            oracle_solved_i10=0, oracle_lighter_i10=0,
        )
        self.assertIn("DISTANCE_CONTRADICTED", r_dc["labels"])
        self.assertFalse(r_dc["advances_to_track_b"])
        r_edge = dlr.classify_gate_d_family(
            family_id="edge", fails_idle_p=90, shots_idle_p=1000,
            fails_idle_p_div_10=10, shots_idle_p_div_10=1000,
            best_arm_fails_idle_0=0, best_arm_shots_idle_0=1000,
            adm_probe_w23_fails=0, exact_probe_w23_fails=0,
            oracle_solved_total=10, oracle_suboptimal_total=0,
            oracle_solved_i10=10, oracle_lighter_i10=0,
            fitted_slope_exponent=Fraction(3, 1),
        )
        self.assertNotIn("IDLE_LIMITED", r_edge["labels"])
        self.assertNotIn("FAULT_LIMITED", r_edge["labels"])
        self.assertTrue(dlr.evaluate_gate_d([r_fault, r_dc])["kill_k1_fired"])
        self.assertFalse(dlr.evaluate_gate_d([r_idle, r_dc])["kill_k1_fired"])

    def test_t7_control_p17_export_check(self) -> None:
        try:
            import stim  # noqa: F401
        except ImportError:
            self.skipTest("stim not installed")
        txt = "\n".join([
            "R 0 1 2 3 4", "RX 5", "DEPOLARIZE1(0.001) 0 1 2 3",
            "CX 0 4 1 4 2 4 3 4", "DEPOLARIZE2(0.001) 0 4 1 4 2 4 3 4",
            "H 5", "CX 5 0 5 1 5 2 5 3", "DEPOLARIZE2(0.001) 5 0 5 1 5 2 5 3", "H 5", "TICK",
            "X_ERROR(0.001) 4", "M 4", "Z_ERROR(0.001) 5", "MX 5", "DETECTOR rec[-2]",
            "R 4", "RX 5", "TICK",
            "DEPOLARIZE1(0.001) 0 1 2 3",
            "CX 0 4 1 4 2 4 3 4", "DEPOLARIZE2(0.001) 0 4 1 4 2 4 3 4",
            "H 5", "CX 5 0 5 1 5 2 5 3", "DEPOLARIZE2(0.001) 5 0 5 1 5 2 5 3", "H 5", "TICK",
            "X_ERROR(0.001) 4", "M 4", "Z_ERROR(0.001) 5", "MX 5",
            "DETECTOR rec[-2] rec[-4]", "DETECTOR rec[-1] rec[-3]",
            "M 0 1 2 3", "DETECTOR rec[-1] rec[-2] rec[-3] rec[-4] rec[-6]",
            "OBSERVABLE_INCLUDE(0) rec[-4] rec[-3]",
            "OBSERVABLE_INCLUDE(1) rec[-4] rec[-2]",
        ]) + "\n"
        res = assert_circuit_export_p17(
            txt, basis="Z", n_final=1, flips_supp=[[0, 1], [0, 2]],
            expected_obs=2, max_final_median=16, cut_line_idx=2,
        )
        self.assertTrue(res["pass"])
        # Corrupt with a redundant observable and verify loud ValueError
        bad = txt + "OBSERVABLE_INCLUDE(2) rec[-3] rec[-2]\n"
        with self.assertRaises(ValueError):
            assert_circuit_export_p17(
                bad, basis="Z", n_final=1, flips_supp=[[0, 1], [0, 2]],
                expected_obs=2, max_final_median=16, cut_line_idx=2, run_neg_controls=False,
            )

    def test_t8_budget_grid_and_no_floats(self) -> None:
        fac = {
            "id": "toy",
            "inputs": [{"state_type": "T", "count": 1, "width": 1}],
            "outputs": {"m_F": 1, "states": [{"state_type": "T", "qubits": ["q0"]}]},
            "error_model": {"method": "test"},
            "schedule": {
                "T_run": 2,
                "W_peak": 2,
                "cycles": [
                    {"t": 1, "alloc": [{"op": "INIT", "q": "q0"}], "ppms": [], "meas": []},
                    {"t": 2, "alloc": [{"op": "RAW_T", "q": "q1"}], "ppms": [{"pauli": {"q0": "Z", "q1": "Z"}, "out": "m0"}], "meas": [{"q": "q1"}]},
                ],
            },
        }
        hg = fh.extract_factory_hypergraph(fac)
        grid = fh.evaluate_gadget_budget_grid(
            hg, {"q0": 0, "q1": 0}, k_val=12, fp_mem=1008, d_mem=220, d_io=10,
            e_mem=Fraction(1, 1000000), e_io=Fraction(1, 1000000),
            routing_tile_q=0,
            ibox={"footprint_qubits": 50, "duration_ticks": 12, "error_upper": "0.002", "p_acc_lo": "0.95", "r_inj": 8, "delta_stored": "0"},
            pa_d=Fraction(95, 100), eps_d=Fraction(1, 100000),
            surf_qt=Fraction(10000000, 1), eff_meas_target=Fraction(1, 10000),
            footprints=[1071, 2000], durations=[146, 250],
        )
        self.assertEqual(sorted(grid.keys()), ["q1071_t146", "q1071_t250", "q2000_t146", "q2000_t250"])
        fh.assert_no_floats(grid)
        # Verify baseline_override["INJ"] footprint propagates into surface baseline qt
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            fac_p = tdp / "fac.json"
            fac_p.write_text(json.dumps(fac), encoding="utf-8")
            entry = {"fh1_id": "t0", "canonical_name": "toy", "source_kind": "standalone", "source_ref": "fac.json", "protocol_digest": hg["protocol_digest"]}
            pack = {"hosts": {"pp576": {"best_assignment": {"q0": 0, "q1": 0}}, "surface_d19": {"best_assignment": {"q0": 0, "q1": 1}}}}
            dist = {"by_p_in": {"0.002": {"ok": True, "p_acc": "0.95", "P_block": "1e-5"}, "0.005": {"ok": True, "p_acc": "0.90", "P_block": "1e-5"}}}
            hprim = {"MEM": {"footprint_qubits": 1008, "duration_ticks": 220, "error_upper": "1e-6"}, "IO": {"footprint_qubits": 1008, "duration_ticks": 10, "error_upper": "1e-6"}, "PPM_IN": {"footprint_qubits": 1071, "duration_ticks": 146, "error_upper": "1e-6"}, "PPM_X": {"footprint_qubits": 1071, "duration_ticks": 146, "error_upper": "1e-6", "routing_tile_qubits": 1008}}
            hdoc = {"hosts": {"pp576": {"k": 12, "primitives": hprim}, "surface_d19": {"k": 1, "primitives": hprim}}, "inj_boxes": {"gateK_min_f50_t12_e2e-3": {"footprint_qubits": 50, "duration_ticks": 12, "error_upper": "0.002", "p_acc_lo": "0.95", "r_inj": 8, "delta_stored": "0"}, "moderate_f150_t40_e5e-3": {"footprint_qubits": 150, "duration_ticks": 40, "error_upper": "0.005", "p_acc_lo": "0.90", "r_inj": 8, "delta_stored": "0"}, "surface_d19_inj": {"footprint_qubits": 721, "duration_ticks": 12, "error_upper": "0.01", "p_acc_lo": "0.83", "r_inj": 8, "delta_stored": "0"}}}
            r_big = fh.reprice_factory_row_with_overrides(entry, pack, dist, hdoc, baseline_override={"INJ": {"footprint_qubits": 721, "duration_ticks": 500}}, comp_root=tdp, msd_root=tdp, run_f4_grid=False)
            r_sml = fh.reprice_factory_row_with_overrides(entry, pack, dist, hdoc, baseline_override={"INJ": {"footprint_qubits": 241, "duration_ticks": 12}}, comp_root=tdp, msd_root=tdp, run_f4_grid=False)
            self.assertNotEqual(r_big["boxes"]["fast_box"]["surf_qt_per_state"], r_sml["boxes"]["fast_box"]["surf_qt_per_state"])

    def test_t9_min_support_logical_product(self) -> None:
        res = omw.find_min_support_logical_product(
            4, [0b1111], [0b1111], [0b0011, 0b0101], [0b0101, 0b0011], 2, basis="Z", n_trials=8, seed=0
        )
        self.assertEqual(res["support_weight"], 2)
        self.assertEqual(res["logical_indices"], [0, 1])
        # Valid [[6,2,2]]-like CSS: hz=[0b111100], hx=[0b111111] (even overlap 4), bar=0b111001 (wt 4), dual=0b000101 (commutes with hz? 0b000101&0b111100=1 -> odd! use 0b001101: &0b111100=2 even, &0b111001=2 even -> use 0b001001: &0b111100=1 odd!)
        # Simpler valid [[6,2,2]] CSS: hz=[0b111100, 0b000011]? No, bar=0b111001 overlaps 0b111100(3) odd; wait bar is Z, dual is X:
        # Z bar must commute with hx=[0b111111] (even wt), X dual must commute with hz=[0b111100] (even overlap with 0..3).
        # Let bar0 = 0b111001 (wt 4), dual0 = 0b010010 (wt 2: &hz=1 odd). Better: bar0 = 0b111010 (wt 4), dual0 = 0b000011 (wt 2: &hz=0 even, &bar0=1 odd!)
        # bar0 ^ hz[0] = 0b111010 ^ 0b111100 = 0b000110 (wt 2!)
        red_check = omw._reduce_coset_greedy_2opt(0b111010, [0b111100], seed=0, max_rounds=10)
        self.assertEqual(red_check.bit_count(), 2)
        with self.assertRaisesRegex(ValueError, "out of"):
            omw.find_min_support_logical_product(4, [0b1111], [0b1111], [0b0011, 0b0101], [0b0101, 0b0011], 3)


if __name__ == "__main__":
    unittest.main()
