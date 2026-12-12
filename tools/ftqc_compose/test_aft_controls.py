"""Adversarial controls `C95`-`C104` (`aft_` prefix), honest twins, and verification tests for AFT (`ftqc_algo_cert-4`)."""

from __future__ import annotations

import copy
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import tempfile
import unittest

from ftqc.registry import registry_scope
from ftqc.verify import verify_receipt
from ftqc_compose.__main__ import evaluate, receipt
from ftqc_compose.algorithm_cert import CERT_SCHEMA_V4
from ftqc_compose.surface_magic_factory import certify_surface_rm15_factory
from ftqc_compose.test_depth_and_factory_controls import _A1_PROBLEM_SPEC, _QASM_A1_CQ_ADD8

from ftqc_aft.aft_compose import eval_aft_ft_bound
from ftqc_aft.aft_factories import certify_aft_factory
from ftqc_aft.circuits import build_aft_surface_circuit, surface_plaquette_setup
from ftqc_aft.correlated_cert import certify_windowed_global_cw, verify_resolvent_witness
from ftqc_aft.lop_projector import certify_lop_circuit, extract_lop_matching_graph
from ftqc_compose.lowering_audit import audit_lowering


_EXACT_RAT_RE = re.compile(r"^-?\d+(/\d+)?$")
_NON_RAT_NUM_RE = re.compile(
    r"^[+-]?(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?$|^[+-]?\d+[eE][+-]?\d+$"
)
_ALLOWED_DISPLAY_PATHS = frozenset({
    "result.eps_alg_sci",
    "result.eps_ft_sci",
    "result.eps_total_sci",
    "result.eps_total_decimal",
})


def _assert_judge_exact_rationals(test_case: unittest.TestCase, obj: dict) -> None:
    """Enforce ftqc_judge R1-R3 exact integer/'p/q' rules across an entire receipt."""

    def _walk(val, path: str) -> None:
        test_case.assertIsNot(type(val), float, f"Float leaked at {path}: {val!r}")
        if isinstance(val, str):
            if _NON_RAT_NUM_RE.match(val) and path not in _ALLOWED_DISPLAY_PATHS:
                test_case.fail(f"Decimal/sci string forbidden at {path}: {val!r}")
            return
        if isinstance(val, dict):
            for k, v in val.items():
                sub = f"{path}.{k}" if path else str(k)
                _walk(v, sub)
        elif isinstance(val, list):
            for v in val:
                _walk(v, f"{path}[]")

    _walk(obj, "")
    res = obj["result"]
    for key in ("p", "eps_alg", "eps_ft_upper", "eps_total_upper", "target_eps"):
        test_case.assertRegex(str(res[key]), _EXACT_RAT_RE)


def _ceil_div(num: int, den: int) -> int:
    return (num + den - 1) // den


def _build_aft_a1_spec(
    *,
    d: int = 3,
    p_str: str = "1/10000",
    tau_op: int = 7,
    delta_lat: int = 0,
    k_pipe: int = 1,
    b_pipe: int = 0,
    target_eps: str = "9/10",
    use_surface_factory: bool = False,
) -> dict:
    """Construct a closed-box `ftqc_algo_cert-4` spec using `aft-correlated-cert` on A1_cq_add8."""
    n_blk = 17
    blk_phys = 2 * d * d - 1
    knill_q = 2 * blk_phys
    q_non_fac = n_blk * blk_phys + knill_q + (b_pipe if k_pipe >= 2 else 0)

    if use_surface_factory:
        rm15 = certify_surface_rm15_factory(
            {"physical_p": p_str, "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 3, "stages": 1}
        )
        u_q = int(rm15["unit_qubits"])
        u_rounds = int(rm15.get("unit_rounds", rm15["unit_ticks"]))
        u_t = 6 * u_rounds
        out_per = 1
        p_acc = str(rm15["accept_prob_lower_exact"])
        ft_fac_key = "surface_factories"
        ft_fac_entry = {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 3, "stages": 1}
        res_kind = "t"
        magic_need = 28
        res_to_magic = {"t": 1}
        magic_weights = {"AND": 4, "CCX": 4, "CCZ": 4, "CSWAP": 4, "T": 1, "TDG": 1}
        batch_corr = False
        bmode = "single"
        deliveries = 28
    else:
        fac_rec = certify_aft_factory(
            {
                "scheme": "aft-8-to-ccz",
                "d_fac": 5,
                "r_se": 1,
                "physical_p": p_str,
                "noise_model": "IID-Dep",
            }
        )
        fres = fac_rec["result"]
        u_q = int(fres["unit_qubits"])
        u_t = int(fres["unit_ticks"])
        out_per = int(fres["outputs_per_batch"])
        p_acc = str(fres["accept_prob_lower_exact"])
        ft_fac_key = "aft_factories"
        ft_fac_entry = {"scheme": "aft-8-to-ccz", "d_fac": 5, "r_se": 1}
        res_kind = "ccz"
        magic_need = 7
        res_to_magic = {"ccz": 1}
        magic_weights = {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1}
        batch_corr = True
        bmode = "batch"
        deliveries = _ceil_div(magic_need, out_per)

    retry_cap = 4
    fac_q = deliveries * retry_cap * u_q
    t_fac = u_t
    q_peak = q_non_fac + fac_q

    nc_pref = max(tau_op, (7 * tau_op + k_pipe - 1) // k_pipe)
    d_act = nc_pref + 6 * (1 + delta_lat)
    d_tot = t_fac + d_act

    deps = []
    cur_m = t_fac + nc_pref
    for _ in range(6):
        t_f = cur_m + 1 + delta_lat
        deps.append({"t_meas": cur_m, "t_fix": t_f})
        cur_m = t_f

    # Compute window ticks from live surface_lop memory circuit
    mem_z_rec = certify_lop_circuit({
        "distance": d,
        "blocks": 1,
        "prep_bases": ["Z"],
        "ops": [("SE", 1)],
        "meas_bases": ["Z"],
        "terminal_obs": [(0, "Z")],
        "physical_p": p_str,
        "noise_model": "IID-Dep",
    })
    t_win = int(mem_z_rec["result"]["window_ticks"])
    n_w_sec = n_blk * _ceil_div(d_tot, t_win)

    return {
        "kind": "algorithm-cert",
        "schema_version": 4,
        "cert_schema": CERT_SCHEMA_V4,
        "strict_competition": True,
        "algorithm": "CQ-Add-8",
        "interface": "Track-II-S",
        "calls": 1,
        "closed_box": True,
        "noise_model": "IID-Dep",
        "p": p_str,
        "hardware": "Clifford+T",
        "connectivity": "All-to-All",
        "target_eps": target_eps,
        "strict_less": True,
        "intrinsic": {"mode": "exact-zero"},
        "logical_checks": [
            {
                "kind": "qasm3-arith",
                "name": "a1_cq_add8",
                "qasm3": _QASM_A1_CQ_ADD8,
                "problem_spec": dict(_A1_PROBLEM_SPEC),
            }
        ],
        "lowering_map": {
            "nonclifford_op_ticks": tau_op,
            "reaction_latency_ticks": delta_lat,
            "pipeline_depth": k_pipe,
            "pipeline_buffer_qubits": b_pipe,
            "contended_buffer_qubits_per_stage": 1,
            "min_logical_depth_ticks": d_tot,
            "live_duration_ticks": d_tot,
            "conditional_dependencies": deps,
            "magic_resource_weights": magic_weights,
            "resource_to_magic_units": res_to_magic,
            "min_aft_windows": 2 * n_w_sec,
            "block_packing": {
                "required_logical_qubits": 17,
                "k_block": 1,
                "n_blocks": n_blk,
            },
        },
        "schedule": {
            "mode": "macro-boxes",
            "clock_unit": "physical_ticks",
            "Q_peak": q_peak,
            "D_ticks": d_tot,
            "live_intervals": [[0, q_non_fac, 0, d_tot, "data"]],
            "boxes": [
                {
                    "name": "data_warmup",
                    "kind": "idle",
                    "q_start": 0,
                    "q_end": q_non_fac,
                    "t_start": 0,
                    "t_end": t_fac,
                    "locations": q_non_fac * t_fac,
                },
                {
                    "name": "aft_magic_fac",
                    "kind": "factory",
                    "q_start": q_non_fac,
                    "q_end": q_peak,
                    "t_start": 0,
                    "t_end": t_fac,
                    "locations": fac_q * t_fac,
                    "produces": {
                        "kind": res_kind,
                        "deliveries": deliveries,
                        "outputs_per_delivery": out_per,
                        "accept_prob_lower": p_acc,
                        "retry_cap": retry_cap,
                        "retry_mode": "parallel",
                        "unit_qubits": u_q,
                        "unit_ticks": u_t,
                        "batch_correlated": batch_corr,
                        "account_rejection": True,
                    },
                },
                {
                    "name": "active_compute",
                    "kind": "active",
                    "q_start": 0,
                    "q_end": q_non_fac,
                    "t_start": t_fac,
                    "t_end": d_tot,
                    "locations": q_non_fac * d_act,
                    "consumes": [{"kind": res_kind, "count": magic_need, "batch_mode": bmode}],
                },
            ],
        },
        "ft_bound": {
            "engine": "aft-correlated-cert",
            "knill_ancilla_qubits": knill_q,
            "pipeline_buffer_qubits": b_pipe,
            "consumed_resources": {res_kind: magic_need},
            ft_fac_key: {res_kind: ft_fac_entry},
            "aft_windows": [
                {
                    "name": "mem_z_pool",
                    "kind": "surface_lop",
                    "distance": d,
                    "blocks": 1,
                    "prep_bases": ["Z"],
                    "ops": [["SE", 1]],
                    "meas_bases": ["Z"],
                    "terminal_obs": [[0, "Z"]],
                    "sector": "Z",
                    "window_ticks": t_win,
                    "count": n_w_sec,
                },
                {
                    "name": "mem_x_pool",
                    "kind": "surface_lop",
                    "distance": d,
                    "blocks": 1,
                    "prep_bases": ["X"],
                    "ops": [["SE", 1]],
                    "meas_bases": ["X"],
                    "terminal_obs": [[0, "X"]],
                    "sector": "X",
                    "window_ticks": t_win,
                    "count": n_w_sec,
                },
                {
                    "name": "cx_step_z",
                    "kind": "surface_lop",
                    "distance": d,
                    "blocks": 2,
                    "prep_bases": ["Z", "Z"],
                    "ops": [["SE", 1], ["CX", 0, 1], ["SE", 1]],
                    "meas_bases": ["Z", "Z"],
                    "terminal_obs": [[1, "Z"]],
                    "sector": "Z",
                    "count": 7,
                },
                {
                    "name": "knill_barrier",
                    "kind": "surface_knill_barrier",
                    "distance": d,
                    "b_rounds": d,
                    "sector": "XZ",
                    "split_detectors": True,
                    "count": 6,
                },
            ],
        },
    }


class AftControlsTest(unittest.TestCase):
    def test_c95_to_c104_adversarial_and_honest_twins(self):
        base = _build_aft_a1_spec()
        rec_ok = receipt(base)
        res_ok = rec_ok["result"]
        self.assertEqual(res_ok["status"], "certified")
        self.assertEqual(res_ok["cert_schema"], CERT_SCHEMA_V4)
        self.assertTrue(res_ok["competition_eligible"])
        self.assertEqual(res_ok["ft_bound_summary"]["engine"], "aft-correlated-cert")
        self.assertEqual(res_ok["clock_kappa"], 1)
        self.assertEqual(res_ok["D_phys_ticks"], res_ok["D_ticks"])
        _assert_judge_exact_rationals(self, rec_ok)

        # C95 (aft_unsound_hyperedge_split): split_hyperedges=True or mixed-sector CX
        c95a = copy.deepcopy(base)
        c95a["ft_bound"]["aft_windows"][2]["split_hyperedges"] = True
        with self.assertRaisesRegex(ValueError, "AFT-UNSOUND-HYPEREDGE-SPLIT"):
            evaluate(c95a)
        c95b = copy.deepcopy(base)
        c95b["ft_bound"]["aft_windows"][2]["prep_bases"] = ["Z", "X"]
        c95b["ft_bound"]["aft_windows"][2]["meas_bases"] = ["Z", "X"]
        c95b["ft_bound"]["aft_windows"][2]["terminal_obs"] = [[0, "Z"], [1, "X"]]
        with self.assertRaisesRegex(ValueError, "AFT-MIXED-SECTOR-HYPEREDGE"):
            evaluate(c95b)

        # C96 (aft_single_block_weight_undercount)
        c96 = copy.deepcopy(base)
        c96["ft_bound"]["aft_windows"][2]["single_block_override"] = True
        with self.assertRaisesRegex(ValueError, "AFT-LOP-WEIGHT-UNDERCOUNT"):
            evaluate(c96)

        # C97 (aft_2d_grid_transversal)
        c97 = copy.deepcopy(base)
        c97["connectivity"] = "2D-Grid"
        c97["schedule"]["grid"] = {"rows": 200, "cols": 200, "couplings": [[[0, 0], [0, 1]]]}
        with self.assertRaisesRegex(ValueError, "AFT-CONNECTIVITY-VIOLATION"):
            evaluate(c97)

        # C98 (aft_zero_round_distance_drop): r_se=0 AND bad_hooks=True
        c98a = copy.deepcopy(base)
        c98a["ft_bound"]["aft_windows"][0]["ops"] = []
        with self.assertRaisesRegex(ValueError, "AFT-DISTANCE-COLLAPSE"):
            evaluate(c98a)
        c98b = copy.deepcopy(base)
        c98b["ft_bound"]["aft_windows"][0]["bad_hooks"] = True
        with self.assertRaisesRegex(ValueError, "AFT-DISTANCE-COLLAPSE"):
            evaluate(c98b)

        # C99 (aft_unpaid_window_cut): Knill b_rounds=0 < d AND open seam buffer_rounds=0 < d
        c99a = copy.deepcopy(base)
        c99a["ft_bound"]["aft_windows"][3]["b_rounds"] = 0
        with self.assertRaisesRegex(ValueError, "AFT-UNPAID-WINDOW-CUT"):
            evaluate(c99a)
        c99b = copy.deepcopy(base)
        c99b["ft_bound"]["aft_windows"][0]["has_open_seam"] = True
        c99b["ft_bound"]["aft_windows"][0]["buffer_rounds"] = 0
        with self.assertRaisesRegex(ValueError, "AFT-UNPAID-WINDOW-CUT"):
            evaluate(c99b)

        # C100 (aft_subcausal_depth_or_latency): flat D_ticks below D_v2 & unanchored dep / latency
        c100a = copy.deepcopy(base)
        t_act = c100a["schedule"]["boxes"][0]["t_end"]
        c100a["schedule"]["D_ticks"] = t_act + 12
        c100a["lowering_map"]["min_logical_depth_ticks"] = t_act + 12
        c100a["schedule"]["boxes"][2]["t_end"] = t_act + 12
        c100a["schedule"]["live_intervals"][0][3] = t_act + 12
        with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-LOGICAL-DAG"):
            evaluate(c100a)
        c100b = copy.deepcopy(base)
        c100b["lowering_map"]["reaction_latency_ticks"] = 5
        with self.assertRaisesRegex(ValueError, "REACTION-LATENCY-VIOLATION"):
            evaluate(c100b)

        # C101 (aft_mwd_ceiling_smuggled)
        c101 = copy.deepcopy(base)
        c101["ft_bound"]["optimal_mwd_theoretical_ceiling"] = True
        with self.assertRaisesRegex(ValueError, "AFT-MWD-CEILING-FORBIDDEN"):
            evaluate(c101)
        c101b = copy.deepcopy(base)
        c101b["ft_bound"]["decoder_override"] = "hypergraph_peierls"
        with self.assertRaisesRegex(ValueError, "AFT-MWD-CEILING-FORBIDDEN"):
            evaluate(c101b)

        # C102 (aft_y_mixing_non_css)
        c102 = copy.deepcopy(base)
        c102["ft_bound"]["aft_windows"][0]["prep_bases"] = ["X"]
        c102["ft_bound"]["aft_windows"][0]["ops"] = [["SE", 1], ["S", 0], ["H", 0], ["SE", 1]]
        c102["ft_bound"]["aft_windows"][0]["meas_bases"] = ["Z"]
        c102["ft_bound"]["aft_windows"][0]["terminal_obs"] = [[0, "Z"]]
        with self.assertRaisesRegex(ValueError, "AFT-NON-CSS-PULLBACK"):
            evaluate(c102)

        # C103 (aft_mixed_clock_or_unbilled_retry): unconverted surface_rounds & unbilled batch_correlated
        c103a = copy.deepcopy(base)
        c103a["schedule"]["clock_unit"] = "surface_rounds"
        with self.assertRaisesRegex(ValueError, "CLOCK-UNIT-MISSING"):
            evaluate(c103a)
        c103b = _build_aft_a1_spec(use_surface_factory=True)
        # Honest Amdahl split (AFT ALU + standard surface-rm15 factory) passes!
        rec_amdahl = receipt(c103b)
        self.assertEqual(rec_amdahl["result"]["status"], "certified")
        _assert_judge_exact_rationals(self, rec_amdahl)
        # Cheating 6x clock on Amdahl surface factory refused:
        c103b_bad = copy.deepcopy(c103b)
        c103b_bad["schedule"]["boxes"][1]["produces"]["unit_ticks"] //= 6
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
            evaluate(c103b_bad)
        c103c = copy.deepcopy(base)
        c103c["schedule"]["boxes"][1]["produces"]["batch_correlated"] = False
        c103c["schedule"]["boxes"][2]["consumes"][0]["batch_mode"] = "single"
        with self.assertRaisesRegex(ValueError, "FACTORY-BATCH-CORRELATION-MISMATCH"):
            evaluate(c103c)

        # C104 (aft_missing_spectator_idles): missing live idle box, halved Window Wall, & omit flag
        c104a = copy.deepcopy(base)
        c104a["schedule"]["boxes"].pop(0)  # remove data_warmup idle box!
        with self.assertRaisesRegex(ValueError, "missing mandatory live-wire Idle"):
            evaluate(c104a)
        c104b = copy.deepcopy(base)
        c104b["ft_bound"]["aft_windows"][0]["count"] = 1
        c104b["lowering_map"]["min_aft_windows"] = 1
        with self.assertRaisesRegex(ValueError, "WINDOW-WALL-UNDERCOUNT"):
            evaluate(c104b)
        c104c = copy.deepcopy(base)
        c104c["ft_bound"]["omit_spectator_idles"] = True
        with self.assertRaisesRegex(ValueError, "AFT-SPECTATOR-IDLE-MISSING"):
            evaluate(c104c)

    def test_verify_receipt_and_registry_aft_lop_replay(self):
        base = _build_aft_a1_spec()
        rec_comp = receipt(base)
        v_comp = verify_receipt(rec_comp, spec_obj_or_path=base, mode="exact")
        self.assertEqual(v_comp["verdict"], "EXACT")

        # Verify standalone ftqc_aft-circuit-1 and ftqc_aft-factory-1 receipts
        cspec = {
            "distance": 3,
            "blocks": 2,
            "prep_bases": ["Z", "Z"],
            "ops": [["SE", 1], ["CX", 0, 1], ["SE", 1]],
            "meas_bases": ["Z", "Z"],
            "terminal_obs": [[1, "Z"]],
            "physical_p": "1/10000",
            "noise_model": "IID-Dep",
            "include_witness": True,
        }
        crec = certify_lop_circuit(cspec)
        v_circ = verify_receipt(crec, spec_obj_or_path=cspec, mode="exact")
        self.assertEqual(v_circ["verdict"], "EXACT")

        fspec = {"scheme": "aft-8-to-ccz", "d_fac": 5, "r_se": 1, "physical_p": "1/10000", "noise_model": "IID-Dep"}
        frec = certify_aft_factory(fspec)
        v_fac = verify_receipt(frec, spec_obj_or_path=fspec, mode="exact")
        self.assertEqual(v_fac["verdict"], "EXACT")

        # Test Organizers' Registry replay for `aft_lop_cert`
        with tempfile.TemporaryDirectory() as td:
            tdp = Path(td)
            (tdp / "entries").mkdir()
            epath = tdp / "entries" / "lop_d3_cx.json"
            raw_bytes = json.dumps(crec, sort_keys=True, indent=2).encode("utf-8")
            epath.write_bytes(raw_bytes)
            sha = hashlib.sha256(raw_bytes).hexdigest()
            manifest = {
                "schema": "ftqc_registry-1",
                "entries": {
                    "lop_d3_cx": {
                        "kind": "aft_lop_cert",
                        "path": "entries/lop_d3_cx.json",
                        "sha256": sha,
                        "distance": 3,
                        "r_se": 2,
                        "noise_model": "IID-Dep",
                    }
                },
            }
            mpath = tdp / "manifest.json"
            mpath.write_text(json.dumps(manifest, indent=2), encoding="utf-8")
            with registry_scope(mpath):
                s_reg = copy.deepcopy(base)
                s_reg["ft_bound"]["aft_windows"][2] = {
                    "name": "cx_step_reg",
                    "kind": "surface_lop",
                    "registry_id": "lop_d3_cx",
                    "registry_sha256": sha,
                    "sector": "Z",
                    "count": 7,
                }
                r_reg = receipt(s_reg)
                self.assertEqual(r_reg["result"]["status"], "certified")
                self.assertTrue(r_reg["result"]["registry_dependencies"])
                s_reg_bad = copy.deepcopy(s_reg)
                s_reg_bad["ft_bound"]["aft_windows"][2]["distance"] = 5
                with self.assertRaisesRegex(ValueError, "AFT-DISTANCE-COLLAPSE"):
                    receipt(s_reg_bad)
            with registry_scope(mpath):
                v_reg = verify_receipt(r_reg, spec_obj_or_path=s_reg, mode="exact")
                self.assertEqual(v_reg["verdict"], "EXACT")

        # Tampered input_sha256 on ftqc_aft-circuit-1 receipt must be refused
        crec_bad = copy.deepcopy(crec)
        crec_bad["input_sha256"] = "0" * 64
        v_bad = verify_receipt(crec_bad, spec_obj_or_path=cspec, mode="exact")
        self.assertFalse(v_bad["verified"])
        self.assertEqual(v_bad["refusal_category"], "INPUT-DIGEST-MISMATCH")

    def test_p9_direct_invariants_and_hooks(self):
        # M02: even distance guard in surface_plaquette_setup
        with self.assertRaisesRegex(ValueError, "AFT-DISTANCE-COLLAPSE"):
            surface_plaquette_setup(4)

        # M03 / M04 / M07: direct extract_lop_matching_graph guards & |S(t)| edge multiplicity
        cspec_m = build_aft_surface_circuit(3, 1, ["Z"], [("SE", 1)], ["Z"], [(0, "Z")])
        with self.assertRaisesRegex(ValueError, "AFT-UNSOUND-HYPEREDGE-SPLIT"):
            extract_lop_matching_graph(cspec_m, "1/10000", split_hyperedges=True)
        with self.assertRaisesRegex(ValueError, "AFT-LOP-WEIGHT-UNDERCOUNT"):
            extract_lop_matching_graph(cspec_m, "1/10000", single_block_override=True)

        res_m = extract_lop_matching_graph(cspec_m, "1/10000")
        cspec_cx = build_aft_surface_circuit(
            3, 2, ["Z", "Z"], [("SE", 1), ("CX", 0, 1), ("SE", 1)], ["Z", "Z"], [(1, "Z")]
        )
        res_cx = extract_lop_matching_graph(cspec_cx, "1/10000")
        self.assertGreater(res_cx["ler_hi"], Fraction(5, 1) * res_m["ler_hi"])
        self.assertGreater(sum(res_cx["mg"].edge_probs.values()), Fraction(15, 1000))

        # M09 / M10: CW open-seam buffer overlap & resolvent 1 + T u <= u check
        cspec_cw = build_aft_surface_circuit(3, 1, ["Z"], [("SE", 2)], ["Z"], [(0, "Z")])
        mg_cw = extract_lop_matching_graph(cspec_cw, "1/10000")["mg"]
        eks = sorted(mg_cw.edge_probs.keys())
        mid = len(eks) // 2
        ws_bad = [
            {"name": "w0", "commit_edges": eks[:mid], "buffer_rounds": 1, "distance": 3, "has_open_seam": True},
            {"name": "w1", "commit_edges": eks[mid:]},
        ]
        with self.assertRaisesRegex(ValueError, "AFT-UNPAID-WINDOW-CUT"):
            certify_windowed_global_cw(mg_cw, ws_bad)
        with self.assertRaisesRegex(ValueError, "AFT-RESOLVENT-UNVERIFIED"):
            verify_resolvent_witness(mg_cw, Fraction(30, 1), [Fraction(1, 1)] * (2 * len(eks)), mgf_mode="bernoulli")

        # M11 / M12: batch_correlated=False guard & qLDPC two-stage Stage-1 retry exhaustion inside Bayes
        with self.assertRaisesRegex(ValueError, "FACTORY-BATCH-CORRELATION-MISMATCH"):
            certify_aft_factory({"scheme": "aft-8-to-ccz", "d_fac": 5, "r_se": 1, "physical_p": "1/10000", "batch_correlated": False})
        base_q = {
            "scheme": "bk_15_to_cube_8",
            "preset": "bk_15_to_cube_8",
            "code_family": "qldpc",
            "block_n": 72,
            "block_k": 6,
            "physical_p": "1/10000",
            "cnot2_ler_exact": "1/1000000",
            "mem_ler_exact": "1/1000000",
        }
        rq1 = certify_aft_factory({**base_q, "stage1_retry_cap": 1})["result"]
        rq4 = certify_aft_factory({**base_q, "stage1_retry_cap": 4})["result"]
        self.assertGreater(Fraction(rq1["output_error_exact"]), Fraction(rq4["output_error_exact"]))

        # M13 / M16: direct eval_aft_ft_bound 2D-Grid guard & audit_lowering min_aft_windows check
        base = _build_aft_a1_spec()
        with self.assertRaisesRegex(ValueError, "AFT-CONNECTIVITY-VIOLATION"):
            eval_aft_ft_bound(
                base["ft_bound"],
                Fraction(1, 10000),
                "IID-Dep",
                {"Q_peak": base["schedule"]["Q_peak"], "D_ticks": base["schedule"]["D_ticks"], "consumed_resources": {"ccz": 7}},
                True,
                connectivity="2D-Grid",
                strict_v4=True,
                raw_schedule=base["schedule"],
            )
        bad_l = copy.deepcopy(base)
        bad_l["lowering_map"]["min_aft_windows"] = 999999
        sched_info = {
            "mode": "macro-boxes",
            "Q_peak": bad_l["schedule"]["Q_peak"],
            "D_ticks": bad_l["schedule"]["D_ticks"],
            "consumed_resources": {"ccz": 7},
            "consumed_by_mode": {"ccz": {"batch": 7}},
            "factory_output_units": {"ccz": 7},
            "factory_output_by_mode": {"ccz": {"batch": 7}},
            "factory_output_kinds": ["ccz"],
            "produced_by_kind": {"ccz": []},
            "active_consumptions": [{"t_use": bad_l["lowering_map"]["conditional_dependencies"][-1]["t_fix"], "kind": "ccz", "count": 7, "box": "a"}],
            "active_intervals": [[b["t_start"], b["t_end"]] for b in bad_l["schedule"]["boxes"] if b["kind"] == "active"],
        }
        ft_info = {
            "engine": "aft-correlated-cert",
            "consumed_resources": {"ccz": 7},
            "resource_breakdown": {"Q_peak": bad_l["schedule"]["Q_peak"], "factory_qubits": 1000},
            "aft_factories": {"ccz": {"scheme": "aft-two-stage-ccz", "outputs_per_batch": 1, "unit_qubits": 100, "unit_ticks": 100, "accept_prob_lower_exact": "1"}},
        }
        with self.assertRaisesRegex(ValueError, "LOWERING-MISSING"):
            audit_lowering(
                bad_l,
                [{"kind": "qasm3-arith", "qasm3": _QASM_A1_CQ_ADD8, "problem_spec": _A1_PROBLEM_SPEC}],
                sched_info,
                ft_info,
                strict=True,
                strict_v4=False,
            )


if __name__ == "__main__":
    unittest.main()
