"""Planted-truth (`P0`-`P7`) and adversarial controls (`C123`-`C130`) for `aft-correlated-cert-2`."""

from __future__ import annotations

import ast
import copy
from fractions import Fraction
import glob
import os
import unittest

from ftqc_aft.aft_factories import certify_aft_factory
from ftqc_aft.circuits import build_aft_surface_circuit
from ftqc_aft.correlated_cert import certify_surface_cw_partition, certify_surface_cw_periodic_bound
from ftqc_aft.lop_projector import analyze_active_epoch_pullback
from ftqc_aft.placed_compiler import compile_placed_aft_spec, stage4a_table_scope
from ftqc_aft.placed_schema import expand_lowering_template
from ftqc_aft.placed_verify import verify_placed_spec
from ftqc_compose.algorithm_cert import algorithm_cert_result
from ftqc_compose.test_depth_and_factory_controls import _A1_PROBLEM_SPEC, _QASM_A1_CQ_ADD8

_B1_QASM8 = """OPENQASM 3.0;
include "stdgates.inc";
// @register r0 q a 0,1,2,3,4,5,6,7
// @register r1 q b 8,9,10,11,12,13,14,15
// @register r2 q cout 16
// @register r3 q carry 17,18,19,20,21,22,23
// @role inputs 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15
// @role outputs 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16
qubit[24] q;
bit[7] b;
ccx q[0], q[8], q[17];
cx q[17], q[1];
cx q[17], q[9];
ccx q[1], q[9], q[18];
cx q[17], q[18];
cx q[18], q[2];
cx q[18], q[10];
ccx q[2], q[10], q[19];
cx q[18], q[19];
cx q[19], q[3];
cx q[19], q[11];
ccx q[3], q[11], q[20];
cx q[19], q[20];
cx q[20], q[4];
cx q[20], q[12];
ccx q[4], q[12], q[21];
cx q[20], q[21];
cx q[21], q[5];
cx q[21], q[13];
ccx q[5], q[13], q[22];
cx q[21], q[22];
cx q[22], q[6];
cx q[22], q[14];
ccx q[6], q[14], q[23];
cx q[22], q[23];
cx q[23], q[7];
cx q[23], q[15];
ccx q[7], q[15], q[16];
cx q[23], q[16];
cx q[23], q[7];
cx q[7], q[15];
cx q[22], q[23];
h q[23];
b[0] = measure q[23];
reset q[23];
if (b[0]) {
  cz q[6], q[14];
}
cx q[22], q[6];
cx q[6], q[14];
cx q[21], q[22];
h q[22];
b[1] = measure q[22];
reset q[22];
if (b[1]) {
  cz q[5], q[13];
}
cx q[21], q[5];
cx q[5], q[13];
cx q[20], q[21];
h q[21];
b[2] = measure q[21];
reset q[21];
if (b[2]) {
  cz q[4], q[12];
}
cx q[20], q[4];
cx q[4], q[12];
cx q[19], q[20];
h q[20];
b[3] = measure q[20];
reset q[20];
if (b[3]) {
  cz q[3], q[11];
}
cx q[19], q[3];
cx q[3], q[11];
cx q[18], q[19];
h q[19];
b[4] = measure q[19];
reset q[19];
if (b[4]) {
  cz q[2], q[10];
}
cx q[18], q[2];
cx q[2], q[10];
cx q[17], q[18];
h q[18];
b[5] = measure q[18];
reset q[18];
if (b[5]) {
  cz q[1], q[9];
}
cx q[17], q[1];
cx q[1], q[9];
h q[17];
b[6] = measure q[17];
reset q[17];
if (b[6]) {
  cz q[0], q[8];
}
cx q[0], q[8];
"""

_FAN4_QASM = """OPENQASM 3.0;
include "stdgates.inc";
qubit[4] q;
cx q[0], q[1];
cx q[2], q[3];
cx q[1], q[3];
"""


def _a1_bench() -> dict:
    return {
        "benchmark_id": "A1_cq_add8",
        "qasm3": _QASM_A1_CQ_ADD8,
        "problem_spec": dict(_A1_PROBLEM_SPEC),
    }


def _b1_bench() -> dict:
    return {
        "benchmark_id": "B1_qq_add8",
        "qasm3": _B1_QASM8,
        "problem_spec": {"carry_out": True, "out_width": 9, "requires_qasm_arith_binding": True, "task": "QQ-Add", "width": 8},
    }


def _fan4_bench() -> dict:
    return {
        "benchmark_id": "fan4_planted",
        "qasm3": _FAN4_QASM,
        "problem_spec": {"kind": "fan4"},
    }


class TestAftPlacedControls(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.a1_clean = compile_placed_aft_spec(
            _a1_bench(), track="aft_placed_direct_ccz", d=5, r_se=1, s_max=4, p_str="1/10000", target_eps="9/10"
        )
        cls.b1_clean = compile_placed_aft_spec(
            _b1_bench(), track="aft_placed_direct_ccz", d=5, r_se=1, s_max=4, p_str="1/10000", target_eps="9/10"
        )

    def test_p0_zero_float_ast_across_ftqc_aft(self) -> None:
        aft_dir = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "ftqc_aft")
        files = sorted(glob.glob(os.path.join(aft_dir, "*.py")))
        self.assertGreaterEqual(len(files), 13)
        for fp in files:
            with open(fp, "r", encoding="utf-8") as fh:
                tree = ast.parse(fh.read(), filename=fp)
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                    self.fail(f"Float literal {node.value!r} in {fp}")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                    self.fail(f"{node.func.id}() call in {fp}")
                if isinstance(node, ast.Div):
                    self.fail(f"ast.Div in {fp}")

    def test_p1_p2_p3_p4_p5_p6_p7_planted_truth(self) -> None:
        # P1: hand-built 4-block CX fan recovers |S|=4 exactly
        fan_sp = compile_placed_aft_spec(
            _fan4_bench(), track="aft_placed_direct_ccz", d=3, r_se=1, s_max=4, p_str="1/10000", target_eps="9/10"
        )
        pv_fan = verify_placed_spec(fan_sp, strict=True)
        self.assertEqual(pv_fan["max_pullback_support"], 4)

        # P2: multi-terminal_obs pullback in lop_projector.py never folds [(1,'Z'),(2,'Z')] to 2
        sp_m = build_aft_surface_circuit(
            3, 3, ["Z", "Z", "Z"], [("SE", 1), ("CX", 0, 1), ("CX", 1, 2), ("SE", 1)], ["Z", "Z", "Z"], [(1, "Z"), (2, "Z")]
        )
        pb_m = analyze_active_epoch_pullback(sp_m, raise_on_error=True)
        self.assertEqual(pb_m["max_active_support"], 3)
        # Dual-sector CW partition >= single-sector Z bound
        cw_z = certify_surface_cw_partition(d=3, num_rounds=7, commit_ends=[3], buffer_rounds=3, p="1/10000", sector="Z")
        cw_xz = certify_surface_cw_partition(d=3, num_rounds=7, commit_ends=[3], buffer_rounds=3, p="1/10000", sector="XZ")
        self.assertGreater(cw_xz["bound"], cw_z["bound"])
        cw_per = certify_surface_cw_periodic_bound(d=3, total_rounds=25, p="1/10000", sector="XZ")
        self.assertTrue(cw_per["certified"])

        # P3: clean twins certify via full algorithm_cert_result
        res_a1 = algorithm_cert_result(self.a1_clean)
        self.assertEqual(res_a1["ft_bound_summary"]["window_binding"], "placed-netlist")
        self.assertGreaterEqual(res_a1["D_ticks"], res_a1["ft_bound_summary"]["placed_verification"]["critical_path_ticks"])

        # P4 & C127 clean check passed on a1_clean; P5 lowering template exact op count
        ops_ccz, n_p = expand_lowering_template(0, "ccx", (0, 1, 2), "ccz_teleport", 10)
        self.assertEqual((len(ops_ccz), n_p), (11, 3))
        ops_j4t, n_p4 = expand_lowering_template(0, "ccx", (0, 1, 2), "jones_4t", 10)
        self.assertEqual((len(ops_j4t), n_p4), (15, 4))

        # P6: factory multi-block internal support & refusal of |S|=2 override
        fac_unb = certify_aft_factory({"scheme": "aft-8-to-ccz", "d_fac": 5, "r_se": 1, "physical_p": "1/10000", "placed_internal_support": True})["result"]
        self.assertEqual(fac_unb["blocks_used"], 12)
        self.assertGreaterEqual(fac_unb["internal_support_certified"], 6)
        fac_bar = certify_aft_factory({"scheme": "aft-8-to-ccz", "d_fac": 5, "r_se": 1, "physical_p": "1/10000", "placed_internal_support": True, "factory_barrier_s_max": 4})["result"]
        self.assertEqual(fac_bar["internal_support_certified"], 4)
        self.assertGreater(fac_bar["n_internal_barriers"], 0)
        with self.assertRaisesRegex(ValueError, "AFT-LOP-WEIGHT-UNDERCOUNT"):
            certify_aft_factory({"scheme": "aft-8-to-ccz", "d_fac": 5, "physical_p": "1/10000", "force_s2_override": True})

        # P7: p=0 zero-noise identity
        a1_p0 = compile_placed_aft_spec(_a1_bench(), track="aft_placed_direct_ccz", d=3, r_se=1, s_max=4, p_str="0", target_eps="1/10")
        res_p0 = algorithm_cert_result(a1_p0)
        self.assertEqual(res_p0["eps_ft_upper"], "0")

        # X and Z sector LOP canonical trees both preserve exact active_support == sup
        from ftqc_aft.placed_compiler import _certify_lop_window_cached
        lcache: dict = {}
        for sup_t in (1, 2, 4):
            for hh_t in (False, True):
                for sec_t in ("Z", "X"):
                    lt = _certify_lop_window_cached(
                        lcache, d=3, support=sup_t, r_se=1, p_str="1/10000", noise_model="IID-Dep", sector=sec_t, has_h=hh_t
                    )
                    self.assertEqual(lt["max_active_support"], sup_t)

    def test_c123_window_coverage_gap_and_count_only(self) -> None:
        bad = copy.deepcopy(self.a1_clean)
        for w in bad["ft_bound"]["placed_windows"]:
            if not w.get("is_barrier") and not w.get("is_idle"):
                bad["ft_bound"]["placed_windows"].remove(w)
                break
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-GAP"):
            algorithm_cert_result(bad)

        bad2 = copy.deepcopy(self.a1_clean)
        del bad2["ft_bound"]["placed_windows"]
        bad2["lowering_map"]["min_aft_windows"] = 10
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-GAP"):
            algorithm_cert_result(bad2)

    def test_c124_window_coverage_overlap(self) -> None:
        bad = copy.deepcopy(self.a1_clean)
        act_ws = [w for w in bad["ft_bound"]["placed_windows"] if not w.get("is_barrier") and not w.get("is_idle")]
        act_ws[1]["op_indices"].append(act_ws[0]["op_indices"][0])
        with self.assertRaisesRegex(ValueError, "WINDOW-COVERAGE-OVERLAP"):
            algorithm_cert_result(bad)

    def test_c125_support_undercount_b1_uncompute_ladder(self) -> None:
        # Remove barriers on B1 and claim max_support_certified=2 across the uncompute ladder -> AFT-LOP-SUPPORT-UNDERCOUNT
        bad = copy.deepcopy(self.b1_clean)
        bad["ft_bound"]["placed_windows"] = [
            w for w in bad["ft_bound"]["placed_windows"] if not w.get("is_barrier")
        ]
        for w in bad["ft_bound"]["placed_windows"]:
            if not w.get("is_idle"):
                w["max_support_certified"] = 2
        with self.assertRaisesRegex(ValueError, "AFT-LOP-SUPPORT-UNDERCOUNT|AFT-NON-CSS-PULLBACK"):
            algorithm_cert_result(bad)

    def test_c126_depth_below_window_path(self) -> None:
        bad = copy.deepcopy(self.a1_clean)
        # Shrink active box span to D_v2 (far below placed-window critical path)
        for b in bad["schedule"]["boxes"]:
            if b["kind"] == "active":
                t_s = b["t_start"]
                b["t_end"] = t_s + 60
                b["locations"] = (b["q_end"] - b["q_start"]) * 60
                bad["schedule"]["D_ticks"] = t_s + 60
                bad["schedule"]["live_intervals"] = [[0, b["q_end"], 0, t_s + 60, "data"]]
                bad["lowering_map"]["live_duration_ticks"] = t_s + 60
                bad["lowering_map"]["min_logical_depth_ticks"] = t_s + 60
                for cd in bad["lowering_map"]["conditional_dependencies"]:
                    cd["t_meas"] = min(cd["t_meas"], t_s + 58)
                    cd["t_fix"] = min(cd["t_fix"], t_s + 59)
                break
        with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-WINDOW-PATH|UNANCHORED-CONDITIONAL-DEP"):
            algorithm_cert_result(bad)

    def test_c127_barrier_concurrency_unpaid(self) -> None:
        bad = copy.deepcopy(self.a1_clean)
        # Force two placed barriers to overlap in time while reserving ancillas for only 1 barrier
        bars = [w for w in bad["ft_bound"]["placed_windows"] if w.get("is_barrier")]
        self.assertGreaterEqual(len(bars), 2)
        bars[1]["t_start"] = bars[0]["t_start"]
        bars[1]["t_end"] = bars[0]["t_end"]
        bars[1]["blocks"] = [bars[0]["blocks"][0] + 100]  # non-colliding block
        bad["ft_bound"]["knill_ancilla_qubits"] = int(bars[0]["ancilla_qubits"])
        with self.assertRaisesRegex(ValueError, "BARRIER-CONCURRENCY-UNPAID"):
            verify_placed_spec(bad, strict=True)

    def test_c128_magic_consumption_unlowered(self) -> None:
        bad = copy.deepcopy(self.a1_clean)
        del bad["ft_bound"]["default_lowering_template"]
        with self.assertRaisesRegex(ValueError, "MAGIC-CONSUMPTION-UNLOWERED"):
            algorithm_cert_result(bad)

    def test_c129_unplaced_barrier_cannot_cut_support(self) -> None:
        # Take fan4 with barrier stripped of t_start/t_end and claim support=2 -> unplaced barrier cuts nothing!
        fan_sp = compile_placed_aft_spec(
            _fan4_bench(), track="aft_placed_direct_ccz", d=3, r_se=1, s_max=4, p_str="1/10000", target_eps="9/10"
        )
        bad = copy.deepcopy(fan_sp)
        for w in bad["ft_bound"]["placed_windows"]:
            if not w.get("is_idle") and not w.get("is_barrier"):
                w["max_support_certified"] = 2
        bad["ft_bound"]["placed_windows"].append({
            "id": "fake_unplaced_barrier",
            "kind": "surface_knill_barrier",
            "is_barrier": True,
            "blocks": [0, 1, 2, 3],
            # Missing t_start / t_end!
        })
        with self.assertRaisesRegex(ValueError, "AFT-LOP-SUPPORT-UNDERCOUNT"):
            verify_placed_spec(bad, strict=True)

    def test_c130_division_label_mismatch(self) -> None:
        bad = copy.deepcopy(self.a1_clean)
        bad["division_name"] = "2D-Grid Surface (Delta_lat=0)"
        with self.assertRaisesRegex(ValueError, "DIVISION-LABEL-MISMATCH"):
            algorithm_cert_result(bad)



    def test_p8_stage4a_table_scope_parity_and_fail_closed(self) -> None:
        import json
        import tempfile
        from ftqc_aft.correlated_cert import certify_surface_cw_partition
        from ftqc_aft.lop_projector import extract_lop_matching_graph
        from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit
        from ftqc_aft.circuits import build_placement_b_knill_circuit

        d, p_str = 3, "1/200000"
        cold_spec = compile_placed_aft_spec(
            _a1_bench(), track="aft_placed_direct_ccz", d=d, r_se=1, s_max=4, p_str=p_str, target_eps="9/10"
        )
        cold_cert = algorithm_cert_result(cold_spec)

        tables = {"bootloops_git_sha": "testsha", "lop": {}, "knill": {}, "cw": {}, "rule_pb": {}, "factory": {}}
        from ftqc_aft.placed_compiler import _certify_lop_window_cached as _clw
        # Populate LOP entries seen in a1 at d=3 using canonical helper
        tmp_c: dict = {}
        for sup in (1, 2, 3, 4):
            for hh in (False, True):
                for sec in ("Z", "X"):
                    lr = _clw(tmp_c, d=d, support=sup, r_se=1, p_str=p_str, noise_model="IID-Dep", sector=sec, has_h=hh)
                    tables["lop"][f"{d}|{sup}|1|{p_str}|IID-Dep|{sec}|{int(hh)}"] = {
                        "d_circ": int(lr["d_circ"]),
                        "ler_exact": f"{lr['ler_exact'].numerator}/{lr['ler_exact'].denominator}",
                        "window_ticks": int(lr["window_ticks"]),
                        "physical_qubits_per_block": int(lr["physical_qubits_per_block"]),
                        "max_active_support": int(lr["max_active_support"]),
                    }
        k_err = Fraction(0, 1)
        k_t = 0
        for sk in ("Z", "X"):
            kc, km = build_placement_b_knill_circuit(d, sector=sk, b_rounds=d, split_detectors=True, with_spectator_idles=True)
            k_t = max(k_t, int(km["ticks"]))
            mgk = extract_matching_graph_from_circuit(kc, p_str, sector=sk, noise="depolarizing")
            mpk = certify_matching_peierls(mgk, mgf_mode="bernoulli")
            k_err += Fraction(mpk["ler_hi_exact"])
        tables["knill"][f"{d}|{d}|{p_str}|IID-Dep"] = {
            "knill_err": f"{k_err.numerator}/{k_err.denominator}",
            "knill_ticks": k_t,
            "d_circ": d,
            "physical_qubits_per_block": 2 * d * d - 1,
        }
        per_d_sum = Fraction(0, 1)
        for ax in ("Z", "X"):
            sl = certify_surface_cw_partition(d=d, num_rounds=3 * d, commit_ends=[d, 2 * d, 3 * d], buffer_rounds=d, p=p_str, noise_model="IID-Dep", seam_pinned=True, sector=ax)
            per_d_sum += max(Fraction(w["eps_local"]) + Fraction(w["eps_escape_tail"]) for w in sl["windows"])
        tables["cw"][f"{d}|{p_str}|IID-Dep|XZ"] = {
            "certified": True,
            "per_d_slab": f"{per_d_sum.numerator}/{per_d_sum.denominator}",
            "d_circ": d,
            "physical_qubits_per_block": 2 * d * d - 1,
            "rho_glob": "1/1000",
        }
        frec = certify_aft_factory({"scheme": "aft-8-to-ccz", "d_fac": 5, "r_se": 1, "placed_internal_support": True, "factory_barrier_s_max": 4, "physical_p": p_str, "noise_model": "IID-Dep"})
        tables["factory"][f"aft-8-to-ccz|5|1|{p_str}|1|4|IID-Dep"] = {"certified": True, "result": frec["result"]}

        with tempfile.TemporaryDirectory() as td:
            tpath = os.path.join(td, "stage4a_tables.json")
            with open(tpath, "w", encoding="utf-8") as fh:
                json.dump(tables, fh)
            with self.assertRaisesRegex(ValueError, "AFT-STAGE4A-SHA-MISMATCH"):
                with stage4a_table_scope(tpath, fail_closed=True, expect_git_sha="wrong"):
                    pass
            with stage4a_table_scope(tpath, fail_closed=True, expect_git_sha="testsha"):
                warm_spec = compile_placed_aft_spec(
                    _a1_bench(), track="aft_placed_direct_ccz", d=d, r_se=1, s_max=4, p_str=p_str, target_eps="9/10"
                )
                warm_cert = algorithm_cert_result(warm_spec)
            self.assertEqual(Fraction(warm_cert["eps_ft_upper"]), Fraction(cold_cert["eps_ft_upper"]))
            self.assertEqual(warm_cert["Q_peak"], cold_cert["Q_peak"])
            self.assertEqual(warm_cert["D_ticks"], cold_cert["D_ticks"])

            # Delete one required LOP key and assert fail-closed refusal
            del tables["lop"][f"{d}|1|1|{p_str}|IID-Dep|Z|0"]
            with open(tpath, "w", encoding="utf-8") as fh:
                json.dump(tables, fh)
            with self.assertRaisesRegex(ValueError, "AFT-STAGE4A-CACHE-MISS"):
                with stage4a_table_scope(tpath, fail_closed=True):
                    compile_placed_aft_spec(
                        _a1_bench(), track="aft_placed_direct_ccz", d=d, r_se=1, s_max=4, p_str=p_str, target_eps="9/10"
                    )


    def test_p8_barrier_convergence_smax2_jones4t(self) -> None:
        """Regression (Bug A): _find_barrier_cuts converges cleanly with s_max=2 on jones_4t and <=4 cond bits."""
        spec = compile_placed_aft_spec(
            _b1_bench(),
            track="aft_placed_jones_4t",
            d=5,
            r_se=1,
            s_max=2,
            p_str="1/200000",
            delta_lat=60,
            knill_conc_cap=4,
            target_eps="9/10",
            factory_cfg={
                "scheme": "aft-15-to-1",
                "d_fac": 5,
                "r_se": 1,
                "placed_internal_support": True,
                "factory_barrier_s_max": 2,
            },
        )
        active_sups = [
            int(w["max_support_certified"])
            for w in spec["ft_bound"]["placed_windows"]
            if not w.get("is_barrier") and not w.get("is_idle")
        ]
        self.assertTrue(active_sups)
        self.assertLessEqual(max(active_sups), 2)
        pv = verify_placed_spec(spec, strict=True)
        self.assertTrue(pv["verified"])
        self.assertLessEqual(pv["max_pullback_support"], 2)

    def test_p8_nc_data_qubit_sync_and_cond_dep_prefix_order(self) -> None:
        """Regression (Bug B): NC data-wire sync and QASM measurement-ordered conditional_dependencies pass v4 audit."""
        spec = compile_placed_aft_spec(
            _b1_bench(),
            track="aft_placed_jones_4t",
            d=7,
            r_se=1,
            s_max=4,
            p_str="1/200000",
            delta_lat=10,
            tau_op=7,
            knill_conc_cap=16,
            target_eps="9/10",
            factory_cfg={
                "scheme": "aft-15-to-1",
                "d_fac": 7,
                "r_se": 1,
                "placed_internal_support": True,
                "factory_barrier_s_max": 4,
            },
        )
        res = algorithm_cert_result(spec)
        self.assertEqual(res["status"], "certified")
        self.assertEqual(len(spec["lowering_map"]["conditional_dependencies"]), 7)


if __name__ == "__main__":
    unittest.main()
