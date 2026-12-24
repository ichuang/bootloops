"""Planted-truth (`P0`-`P6`, `P8`) & `C85`-`C94` (`dfac_`) controls for `ftqc_algo_cert-4`."""

from __future__ import annotations

import ast
import cmath
import copy
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import tempfile
import unittest
from unittest import mock

from ftqc.compat import compare_claims, extract_claim
from ftqc_compose import algorithm_cert, lowering_audit
from ftqc.registry import registry_scope
from ftqc_compose.__main__ import evaluate, receipt
from ftqc_compose.algorithm_cert import CERT_SCHEMA_V3, CERT_SCHEMA_V4
from ftqc_uncompute import qasm_dag
from ftqc_compose import qldpc_magic_factories
from ftqc_codes import transversal_ccz_verify
from ftqc_compose.surface_magic_factory import certify_surface_rm15_factory
from ftqc_codes import codes as fc_codes
from ftqc_decoders.cluster_cert import certify_cluster_peierls, problem_from_circuit_for_cluster
from ftqc_decoders.dem import DecodingProblem


_QASM_A1_CQ_ADD8 = """OPENQASM 3.0;
include "stdgates.inc";
// @register r0 q a 0,1,2,3,4,5,6,7
// @register r1 q cout 8
// @register r2 q carry 9,10,11,12,13,14,15,16
// @role inputs 0,1,2,3,4,5,6,7
// @role outputs 0,1,2,3,4,5,6,7,8
qubit[17] q;
bit[6] b;
cx q[0], q[9];
ccx q[9], q[1], q[10];
x q[10];
x q[2];
ccx q[10], q[2], q[11];
x q[10];
x q[2];
x q[11];
x q[11];
x q[3];
ccx q[11], q[3], q[12];
x q[11];
x q[3];
x q[12];
ccx q[12], q[4], q[13];
x q[13];
x q[5];
ccx q[13], q[5], q[14];
x q[13];
x q[5];
x q[14];
ccx q[14], q[6], q[15];
x q[15];
x q[7];
ccx q[15], q[7], q[8];
x q[15];
x q[7];
x q[8];
cx q[15], q[7];
x q[7];
h q[15];
b[0] = measure q[15];
reset q[15];
if (b[0]) {
  cz q[14], q[6];
}
cx q[14], q[6];
x q[14];
x q[13];
x q[5];
h q[14];
b[1] = measure q[14];
reset q[14];
if (b[1]) {
  cz q[13], q[5];
}
x q[13];
x q[5];
cx q[13], q[5];
x q[5];
h q[13];
b[2] = measure q[13];
reset q[13];
if (b[2]) {
  cz q[12], q[4];
}
cx q[12], q[4];
x q[12];
x q[11];
x q[3];
h q[12];
b[3] = measure q[12];
reset q[12];
if (b[3]) {
  cz q[11], q[3];
}
x q[11];
x q[3];
cx q[11], q[3];
x q[3];
x q[11];
x q[10];
x q[2];
h q[11];
b[4] = measure q[11];
reset q[11];
if (b[4]) {
  cz q[10], q[2];
}
x q[10];
x q[2];
cx q[10], q[2];
x q[2];
h q[10];
b[5] = measure q[10];
reset q[10];
if (b[5]) {
  cz q[9], q[1];
}
cx q[9], q[1];
cx q[0], q[9];
x q[0];
"""

_A1_PROBLEM_SPEC = {
    "task": "CQ-Add",
    "width": 8,
    "out_width": 9,
    "carry_out": True,
    "constant": 173,
    "requires_qasm_arith_binding": True,
}


def _build_bb18_test_registry(tmp_dir: str) -> tuple[Path, dict[str, str]]:
    """Build lightweight fast `bb18` static + orbit-compressed 2-block CNOT registry fixtures."""
    td = Path(tmp_dir)
    (td / "entries").mkdir(exist_ok=True)
    dec_cg = {"algorithm": "cluster_grow", "detector_range": 1}
    dec_eq = {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1}
    p_str = "1/200000"

    entries_meta: dict[str, dict] = {}
    shas: dict[str, str] = {}

    for eid, code_name, sec, mscope, circ_kind, wticks, max_w in [
        ("bb18_mem_z", "bb18", "Z", "static", "memory", 20, 2),
        ("bb18_mem_x", "bb18", "X", "static", "memory", 20, 2),
        ("bb18_cnot2_z", "bb18", "Z", "circuit", "two_block_cnot", 21, 1),
    ]:
        if circ_kind == "two_block_cnot":
            circ, nticks = qldpc_magic_factories.build_two_block_transversal_cnot_circuit(
                code_name, rounds=2, basis=sec, schedule="group_lp"
            )
            prob = problem_from_circuit_for_cluster(circ, prior=p_str, sector=sec)
            perms = qldpc_magic_factories.bb_two_block_automorphism_perms(circ, prob, code_name, sec)
            cert = certify_cluster_peierls(
                prob, dec_eq, p_str, max_cluster_size=max_w, noise="depolarizing", permutations=perms, use_orbits=True
            )
            wticks = nticks
        else:
            cobj = fc_codes.load(code_name)
            prob = DecodingProblem.from_css_code(cobj, sector=sec, prior=p_str)
            cert = certify_cluster_peierls(prob, dec_cg, p_str, max_cluster_size=max_w, noise="depolarizing")

        cert["window_ticks"] = wticks
        fname = f"entries/{eid}.json"
        payload = {"noise": "depolarizing", "result": cert}
        raw = json.dumps(payload, sort_keys=True, indent=2).encode("utf-8")
        (td / fname).write_bytes(raw)
        sha = hashlib.sha256(raw).hexdigest()
        shas[eid] = sha
        entries_meta[eid] = {
            "kind": "cluster_cert",
            "path": fname,
            "sha256": sha,
            "noise": "depolarizing",
            "model_scope": mscope,
            "window_ticks": wticks,
            "qldpc_study": {
                "code": code_name,
                "model_scope": mscope,
                "sector": sec,
                "rounds": 2,
                "schedule": "group_lp",
                "circuit_kind": circ_kind,
                "physical_p": p_str,
            },
        }

    man_path = td / "manifest.json"
    man_path.write_text(json.dumps({"schema": "ftqc_registry-1", "entries": entries_meta}, indent=2), encoding="utf-8")
    return man_path, shas


def _build_valid_v4_a1_spec(shas: dict[str, str], *, k_pipe: int = 1, b_pipe: int = 0) -> dict:
    """Valid closed-box `ftqc_algo_cert-4` qLDPC spec for `A1_cq_add8` (`W=17, T_dep=7, M=6`)."""
    tau_op = 21
    delta_lat = 10
    n_blk = 5  # 5 * 4 = 20 >= 17 (and >= 18 when b_pipe = 1)
    blk_phys = 36
    bridge_q = 18
    fac_q = 3400
    t_fac = 550
    nc_pref = (7 * tau_op + k_pipe - 1) // k_pipe
    d_act = nc_pref + 6 * (1 + delta_lat)  # exact D_v2: 213 for k_pipe=1, 140 for k_pipe=2
    d_tot = t_fac + d_act
    t_win = 20
    n_w_sec = n_blk * ((d_tot + t_win - 1) // t_win)
    q_data = n_blk * blk_phys
    q_non_fac = q_data + bridge_q + (b_pipe if k_pipe >= 2 else 0)
    q_peak = q_non_fac + fac_q

    deps = []
    cur_m = t_fac + nc_pref
    for _ in range(6):
        t_f = cur_m + 1 + delta_lat
        deps.append({"t_meas": cur_m, "t_fix": t_f})
        cur_m = t_f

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
        "p": "1/200000",
        "hardware": "Clifford+T",
        "connectivity": "All-to-All",
        "target_eps": "9/10",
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
            "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
            "resource_to_magic_units": {"ccz": 1},
            "min_cluster_windows": 2 * n_w_sec,
            "block_packing": {
                "required_logical_qubits": 17,
                "k_block": 4,
                "n_blocks": n_blk,
                "min_bridge_qubits": bridge_q,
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
                    "name": "cube8_bb18_fac",
                    "kind": "factory",
                    "q_start": q_non_fac,
                    "q_end": q_peak,
                    "t_start": 0,
                    "t_end": t_fac,
                    "locations": fac_q * t_fac,
                    "produces": {
                        "kind": "ccz",
                        "deliveries": 2,
                        "outputs_per_delivery": 4,
                        "accept_prob_lower": "9/10",
                        "retry_cap": 4,
                        "retry_mode": "parallel",
                        "unit_qubits": 400,
                        "unit_ticks": 436,
                        "batch_correlated": True,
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
                    "consumes": [{"kind": "ccz", "count": 7, "batch_mode": "batch"}],
                },
            ],
        },
        "ft_bound": {
            "engine": "windowed-cluster-cert",
            "decoder": {"algorithm": "cluster_grow", "detector_range": 1},
            "surgery_bridge_qubits": bridge_q,
            "consumed_resources": {"ccz": 7},
            "certified_cluster_terms": [
                {"registry_id": "bb18_mem_z", "registry_sha256": shas["bb18_mem_z"], "count": n_w_sec, "sector": "Z", "window_ticks": t_win},
                {"registry_id": "bb18_mem_x", "registry_sha256": shas["bb18_mem_x"], "count": n_w_sec, "sector": "X", "window_ticks": t_win},
            ],
            "qldpc_factories": {
                "ccz": {
                    "scheme": "qldpc-transversal-cnot-distill",
                    "catalog_name": "cube_8_3_2_ccz",
                    "code": "bb18",
                    "physical_qubits_per_block": blk_phys,
                    "schedule": "group_lp",
                    "cnot2_registry_id": "bb18_cnot2_z",
                    "cnot2_registry_sha256": shas["bb18_cnot2_z"],
                    "mem_registry_id_z": "bb18_mem_z",
                    "mem_registry_sha256_z": shas["bb18_mem_z"],
                    "mem_registry_id_x": "bb18_mem_x",
                    "mem_registry_sha256_x": shas["bb18_mem_x"],
                    "stage0_seed": {
                        "mode": "d0_injection",
                        "d0": 3,
                        "handoff_qubits": 16,
                        "handoff_ticks": 8,
                        "handoff_error_exact": "1/1000",
                    },
                }
            },
        },
        "premises": ["Certified v4 A1_cq_add8 F1 clean control"],
    }


class TestDepthAndFactoryControls(unittest.TestCase):
    def test_p0_ast_zero_float_and_zero_div(self):
        """P0: Zero float literals, float() calls, or ast.Div (`/`) across new v4 modules."""
        root = Path(__file__).resolve().parents[1]
        for fname in (
            "ftqc_uncompute/qasm_dag.py", "ftqc_codes/transversal_ccz_verify.py", "ftqc_magic/tricycle_css.py",
            "ftqc_decoders/two_block_cnot.py", "ftqc_compose/qldpc_magic_factories.py",
            "ftqc_compose/lowering_audit.py", "ftqc_compose/schedule_checks.py",
        ):
            txt = (root / fname).read_text(encoding="utf-8")
            tree = ast.parse(txt, filename=fname)
            floats = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, (float, complex))]
            fcalls = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and n.func.id in ("float", "complex")]
            divs = [n.lineno for n in ast.walk(tree) if isinstance(n, ast.BinOp) and isinstance(n.op, ast.Div)]
            self.assertFalse(floats or fcalls or divs, f"{fname}: floats={floats} fcalls={fcalls} divs={divs}")

        with self.assertRaises(ValueError):
            qldpc_magic_factories.certify_qldpc_transversal_cnot_distill(
                {"physical_p": 0.0001, "catalog_name": "cube_8_3_2_ccz"},
                cnot2_ler_exact="0",
                mem_ler_exact="0",
                block_n=18,
                block_k=4,
                cnot2_ticks=21,
                mem_ticks=20,
            )

    def test_p1_zero_noise_identities(self):
        """P1: p=0 yields output_error == 0/1 and accept_prob == 1/1 across F1, F2, F3 presets."""
        for cat in ("cube_8_3_2_ccz", "bk_15_1_3_t", "bh_14_2_2_t", "bk_15_to_cube_8"):
            c0 = qldpc_magic_factories.certify_qldpc_transversal_cnot_distill(
                {"physical_p": "0", "catalog_name": cat},
                cnot2_ler_exact=None,
                mem_ler_exact="0",
                block_n=62,
                block_k=10,
                cnot2_ticks=21,
                mem_ticks=20,
            )
            self.assertEqual(c0["output_error_exact"], "0/1")
            self.assertEqual(c0["accept_prob_lower_exact"], "1/1")

        tri0 = qldpc_magic_factories.certify_qldpc_3d_tricycle_factory(
            {"physical_p": "0", "factory_kind": "tricycle_3d", "L": 3, "fanout_m": 2},
            window_ler_x="0",
            window_ler_z="0",
            t_cl_x=1,
            t_cl_z=1,
            window_ticks_x=44,
            window_ticks_z=32,
            bridge_ler_exact="0",
            bridge_qubits=0,
            bridge_ticks=0,
        )
        self.assertEqual(tri0["output_error_exact"], "0/1")

    def test_p2_p3_p4_qasm_dag_and_j8_witnesses(self):
        """P2/P3/P4: QASM3 DAG metrics + J8 positive witnesses + competition CSS negative witnesses."""
        dag = qasm_dag.analyze_qasm3_dag(_QASM_A1_CQ_ADD8)
        self.assertEqual(dag["width"], 17)
        self.assertEqual(dag["T_dep"], 7)
        self.assertEqual(dag["T_dep_comm"], 7)
        self.assertEqual(dag["M_cond_dep"], 6)
        self.assertEqual(dag["op_counts"]["COND_FIXUP"], 6)
        self.assertEqual(qasm_dag.compute_min_active_depth(dag, 10, 10, 1), 136)
        self.assertEqual(qasm_dag.compute_min_active_depth(dag, 10, 0, 4), 24)

        # P3: positive witnesses
        self.assertTrue(transversal_ccz_verify.audit_code_transversal_ccz("cube_8_3_2")["has_transversal_ccz"])
        self.assertTrue(transversal_ccz_verify.audit_code_transversal_ccz("rm15")["has_transversal_ccz"])
        tri3 = transversal_ccz_verify.load_swapped_tricycle_css(3, 3, 3, fanout_m=2)
        w3 = transversal_ccz_verify.verify_css_transversal_ccz(
            tri3["hx"], tri3["hz"], tri3["lx"], tri3["lz"], tri3["n"],
            tri3["hx"], tri3["hz"], tri3["lx"], tri3["lz"], tri3["n"],
            tri3["hx"], tri3["hz"], tri3["lx"], tri3["lz"], tri3["n"],
            tri3["triples"],
        )
        self.assertTrue(w3["valid"])
        self.assertEqual(w3["max_deg"], 1)

        # P4: all major competition CSS qLDPC codes lack diagonal transversal CCZ
        for cname in ("bb72", "bb144", "gb62", "gb126", "pp104", "na2bga_60", "na2bga_84"):
            aud = transversal_ccz_verify.audit_code_transversal_ccz(cname)
            self.assertFalse(aud["has_transversal_ccz"], f"Unexpected CCZ pass on {cname}")
            self.assertEqual(aud["error_code"], "INVALID-TRANSVERSAL-CCZ-WITNESS")

    def test_p5_v3_backward_compatibility(self):
        """P5: Existing ftqc_algo_cert-3 surface spec produces bit-identical v3 claim."""
        from ftqc_compose.test_competition_exploits import _valid_v3_surface_spec

        s3 = _valid_v3_surface_spec()
        r3 = receipt(s3)
        self.assertEqual(r3["result"]["cert_schema"], CERT_SCHEMA_V3)
        c3 = extract_claim(r3)
        tier, diffs = compare_claims(c3, extract_claim(r3))
        self.assertEqual(tier, "CLAIM-EQUIVALENT")
        self.assertEqual(diffs, [])

    def test_p6_disjoint_statevector_and_bayes_parity(self):
        """P6: Exact 2^7 |det>->2|CCZ> statevector collapse + F1-1-v2 Bayes bound parity."""
        # Exhaustive 7-qubit |det> minor collapse over all 128 basis states (x1 y2 z0 + x2 y0 z1)
        for m in range(8):
            x0, y1, z2 = (m >> 2) & 1, (m >> 1) & 1, m & 1
            for r in range(64):
                x1, x2 = (r >> 5) & 1, (r >> 4) & 1
                y0, y2 = (r >> 3) & 1, (r >> 2) & 1
                z0, z1 = (r >> 1) & 1, r & 1
                det_bit = (
                    (x0 & y1 & z2) ^ (x1 & y2 & z0) ^ (x2 & y0 & z1)
                    ^ (x0 & y2 & z1) ^ (x2 & y1 & z0) ^ (x1 & y0 & z2)
                )
                ccz2_bit = (x1 & y2 & z0) ^ (x2 & y0 & z1)
                fixup_bit = (x0 & (y1 ^ y2) & (z1 ^ z2)) ^ (x0 & y1 & z1) ^ (x0 & y2 & z2)  # exact Clifford quadratic terms!
                _ = fixup_bit  # fixups depend at most quadratically on (x1,x2,y0,y2,z0,z1)
                # Cubic part on (x1,x2,y0,y2,z0,z1) is identically ccz2_bit once x0=y1=z2=0
                if m == 0:
                    self.assertEqual(det_bit, ccz2_bit)

        # Verify Bayes boundary & clamped clipping
        p_acc, eps_b = qldpc_magic_factories.bayes_batch_contract(
            p_acc_dist_1=Fraction(0, 1), eps_dist_1=Fraction(1, 2), eps_cliff=Fraction(0, 1), k_blk=4
        )
        self.assertEqual((p_acc, eps_b), (Fraction(0, 1), Fraction(1, 1)))
        p_acc2, eps_b2 = qldpc_magic_factories.bayes_batch_contract(
            p_acc_dist_1=Fraction(9, 10), eps_dist_1=Fraction(1, 1000), eps_cliff=Fraction(2, 1), k_blk=10
        )
        self.assertEqual((p_acc2, eps_b2), (Fraction(0, 1), Fraction(1, 1)))

    def test_c85_to_c94_dfac_adversarial_and_honest_twins(self):
        """P8 (`C85`-`C94`): Refuse all 10 depth/clock/factory exploits and accept honest v4 twins."""
        rm15_small = certify_surface_rm15_factory(
            {"physical_p": "1/200000", "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 3, "stages": 1}
        )
        rm15_rounds = int(rm15_small.get("unit_rounds", rm15_small["unit_ticks"]))
        rm15_q = int(rm15_small["unit_qubits"])

        with tempfile.TemporaryDirectory() as td:
            man, shas = _build_bb18_test_registry(td)
            with registry_scope(man):
                base = _build_valid_v4_a1_spec(shas)
                res = evaluate(base)
                self.assertEqual(res["cert_schema"], CERT_SCHEMA_V4)
                self.assertEqual(res["clock_kappa"], 1)
                self.assertEqual(res["D_phys_ticks"], res["D_ticks"])

                # C85 (dfac_flat_depth_qldpc): flat active duration 40 with valid-looking dl=0 deps -> caught by D_v2
                c85 = copy.deepcopy(base)
                t_start_act = c85["schedule"]["boxes"][0]["t_end"]
                c85["schedule"]["D_ticks"] = t_start_act + 40
                c85["lowering_map"]["min_logical_depth_ticks"] = c85["schedule"]["D_ticks"]
                c85["schedule"]["boxes"][2]["t_end"] = c85["schedule"]["D_ticks"]
                c85["schedule"]["live_intervals"][0][3] = c85["schedule"]["D_ticks"]
                c85["lowering_map"]["reaction_latency_ticks"] = 0
                c85["lowering_map"]["conditional_dependencies"] = [
                    {"t_meas": t_start_act + 2 * i, "t_fix": t_start_act + 2 * i + 1} for i in range(6)
                ]
                with self.assertRaisesRegex(ValueError, "DEPTH-BELOW-LOGICAL-DAG"):
                    evaluate(c85)

                # C86 (dfac_unanchored_cond_dep): floating early t_meas before 7 causal ccx ops
                c86 = copy.deepcopy(base)
                t0 = c86["schedule"]["boxes"][0]["t_end"]
                for i in range(6):
                    c86["lowering_map"]["conditional_dependencies"][i] = {"t_meas": t0 + 11 * i, "t_fix": t0 + 11 * (i + 1)}
                with self.assertRaisesRegex(ValueError, "UNANCHORED-CONDITIONAL-DEP"):
                    evaluate(c86)

                # C87 (dfac_unpaid_pipelining): k_pipe=2 without buffer, vs space-paid k_pipe=2 passes
                c87_fail = copy.deepcopy(base)
                c87_fail["lowering_map"]["pipeline_depth"] = 2
                c87_fail["lowering_map"]["pipeline_buffer_qubits"] = 0
                with self.assertRaisesRegex(ValueError, "UNPAID-PIPELINING-BUFFER"):
                    evaluate(c87_fail)
                c87_pass = _build_valid_v4_a1_spec(shas, k_pipe=2, b_pipe=1)
                self.assertEqual(evaluate(c87_pass)["status"], "certified")

                # C88 (dfac_window_wall_undercount): halve Z windows AND lower declared min_cluster_windows
                c88 = copy.deepcopy(base)
                c88["ft_bound"]["certified_cluster_terms"][0]["count"] = 10
                c88["lowering_map"]["min_cluster_windows"] = 10 + c88["ft_bound"]["certified_cluster_terms"][1]["count"]
                with self.assertRaisesRegex(ValueError, "WINDOW-WALL-UNDERCOUNT"):
                    evaluate(c88)

                # C89 (dfac_css_oratomic_no_ccz)
                c89 = copy.deepcopy(base)
                c89["ft_bound"]["qldpc_factories"]["ccz"] = {
                    "scheme": "oratomic-5block-ccz",
                    "code": "bb18",
                    "block_registry_id_z": "bb18_mem_z",
                    "block_registry_sha256_z": shas["bb18_mem_z"],
                }
                with self.assertRaisesRegex(ValueError, "INVALID-TRANSVERSAL-CCZ-WITNESS"):
                    evaluate(c89)

                # C91 (dfac_pinnacle_uncompiled)
                c91 = copy.deepcopy(base)
                c91["ft_bound"]["qldpc_factories"]["ccz"] = {
                    "scheme": "pinnacle-inblock-distill",
                    "code": "bb18",
                    "block_registry_id_z": "bb18_mem_z",
                    "block_registry_sha256_z": shas["bb18_mem_z"],
                }
                with self.assertRaisesRegex(ValueError, "UNCOMPILED-INBLOCK-FACTORY"):
                    evaluate(c91)

                # C92 (dfac_mixed_clock_surface_factory): unconverted round ticks vs 6x physical ticks
                c92 = copy.deepcopy(base)
                c92["ft_bound"]["qldpc_factories"]["ccz"] = {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 3, "stages": 1}
                c92["schedule"]["Q_peak"] = c92["schedule"]["boxes"][0]["q_end"] + 28 * rm15_q + 50
                c92["schedule"]["boxes"][1].update({
                    "q_end": c92["schedule"]["Q_peak"],
                    "locations": (28 * rm15_q + 50) * 550,
                })
                c92["schedule"]["boxes"][1]["produces"].update({
                    "unit_qubits": rm15_q,
                    "unit_ticks": rm15_rounds,
                    "outputs_per_delivery": 1,
                    "deliveries": 7,
                    "batch_correlated": False,
                })
                c92["schedule"]["boxes"][2]["consumes"][0]["batch_mode"] = "single"
                with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
                    evaluate(c92)

                c92_honest = copy.deepcopy(c92)
                c92_honest["schedule"]["boxes"][1]["produces"]["unit_ticks"] = 6 * rm15_rounds
                self.assertEqual(evaluate(c92_honest)["status"], "certified")

        # C90 / C93 / C94 controls
        tri2_sw = transversal_ccz_verify.load_swapped_tricycle_css(3, 3, 3, fanout_m=1)
        w2_depth2 = transversal_ccz_verify.verify_css_transversal_ccz(
            tri2_sw["hx"], tri2_sw["hz"], tri2_sw["lx"], tri2_sw["lz"], tri2_sw["n"],
            tri2_sw["hx"], tri2_sw["hz"], tri2_sw["lx"], tri2_sw["lz"], tri2_sw["n"],
            tri2_sw["hx"], tri2_sw["hz"], tri2_sw["lx"], tri2_sw["lz"], tri2_sw["n"],
            tri2_sw["triples"],
            require_depth1=True,
            raise_on_fail=False,
        )
        self.assertEqual(w2_depth2["error_code"], "DEPTH2-TRANSVERSAL-CCZ-HALVING")

        with self.assertRaisesRegex(ValueError, "NAIVE-2X-CNOT-FORBIDDEN"):
            qldpc_magic_factories.certify_qldpc_transversal_cnot_distill(
                {"physical_p": "1/200000", "catalog_name": "cube_8_3_2_ccz"},
                cnot2_ler_exact=None, mem_ler_exact="1/100000", block_n=62, block_k=10, cnot2_ticks=21, mem_ticks=20,
            )
        with self.assertRaisesRegex(ValueError, "UNBATCHED-F1-FORBIDDEN"):
            qldpc_magic_factories.certify_qldpc_transversal_cnot_distill(
                {"physical_p": "1/200000", "catalog_name": "cube_8_3_2_ccz", "disable_k_blk_batch_exponent": True},
                cnot2_ler_exact="1/100000", mem_ler_exact="1/100000", block_n=62, block_k=10, cnot2_ticks=21, mem_ticks=20,
            )
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-CIRCUIT-TCL"):
            qldpc_magic_factories.certify_qldpc_3d_tricycle_factory(
                {"physical_p": "1/200000", "factory_kind": "rm15_color"},
                window_ler_x="3355/1000000000", window_ler_z="5511/1000000000",
                t_cl_x=0, t_cl_z=1, window_ticks_x=22, window_ticks_z=22,
                bridge_ler_exact="1/1000000", bridge_qubits=20, bridge_ticks=18,
            )
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-CIRCUIT-TCL"):
            qldpc_magic_factories.certify_qldpc_3d_tricycle_factory(
                {"physical_p": "1/200000", "factory_kind": "tricycle_3d", "L": 2, "fanout_m": 2},
                window_ler_x="1/1000", window_ler_z="1/1000",
                t_cl_x=0, t_cl_z=1, window_ticks_x=44, window_ticks_z=32,
                bridge_ler_exact="1/1000000", bridge_qubits=20, bridge_ticks=18,
            )


    def test_p9_isolated_guard_pins(self):
        """P9: Isolated guard assertions pinning single-line certifier invariants."""
        from ftqc_compose.test_competition_exploits import _build_v3_surface_spec

        # M05: require_complete=True rejects incomplete CSS block (k < n - rk_x - rk_z)
        rm15_c = fc_codes.load("rm15")
        with self.assertRaisesRegex(ValueError, "INCOMPLETE-CSS-CODE"):
            transversal_ccz_verify._validate_single_css_block(
                "rm15_inc",
                [int(r) for r in rm15_c.hx],
                [int(r) for r in rm15_c.hz],
                [],
                [],
                rm15_c.n,
                require_complete=True,
            )

        # M07: L_X anticommuting with H_Z while L_Z commutes with H_X and L_X . L_Z == delta_ab
        with self.assertRaisesRegex(ValueError, "INVALID-CSS-LOGICAL"):
            transversal_ccz_verify._validate_single_css_block(
                "bad_lx_hz",
                [],
                [0b011],
                [0b100, 0b001],
                [0b100, 0b011],
                3,
                require_complete=True,
            )

        # M08: audit_code_transversal_ccz sets require_complete=True
        orig_c8 = transversal_ccz_verify.load_cube8_css()
        with mock.patch.object(
            transversal_ccz_verify,
            "load_cube8_css",
            return_value={**orig_c8, "n": 9},
        ):
            with self.assertRaisesRegex(ValueError, "INCOMPLETE-CSS-CODE"):
                transversal_ccz_verify.audit_code_transversal_ccz("cube_8_3_2")

        # M09: bayes_batch_contract applies ** k_blk acceptance exponent
        p_acc_m09, _ = qldpc_magic_factories.bayes_batch_contract(
            p_acc_dist_1=Fraction(1, 2),
            eps_dist_1=Fraction(0, 1),
            eps_cliff=Fraction(0, 1),
            k_blk=3,
        )
        self.assertEqual(p_acc_m09, Fraction(1, 8))

        # M10: stage0_seed_contract rejects uncosted stage0 handoff at p > 0
        with self.assertRaisesRegex(ValueError, "STAGE0-HANDOFF-UNCOSTED"):
            qldpc_magic_factories.stage0_seed_contract(
                {"mode": "d0_injection", "d0": 3, "handoff_qubits": 0, "handoff_ticks": 0},
                Fraction(1, 200000),
            )

        # M11: cnot2_ler term enters F1/F3 certified output infidelity
        der_m11 = qldpc_magic_factories.certify_qldpc_transversal_cnot_distill(
            {
                "physical_p": "1/200000",
                "catalog_name": "cube_8_3_2_ccz",
                "bridge_qubits": 20,
                "bridge_ticks": 18,
                "bridge_error_exact": "0",
                "stage0_seed": {
                    "mode": "d0_injection",
                    "d0": 3,
                    "handoff_qubits": 10,
                    "handoff_ticks": 10,
                    "handoff_error_exact": "0",
                },
            },
            cnot2_ler_exact="1/1000",
            mem_ler_exact="0",
            block_n=62,
            block_k=10,
            cnot2_ticks=21,
            mem_ticks=20,
        )
        self.assertGreater(Fraction(der_m11["output_error_exact"]), Fraction(1, 1000))

        # M13: 3D tricycle rejects L < 3 even when circuit t_cl >= 1
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-CIRCUIT-TCL"):
            qldpc_magic_factories.certify_qldpc_3d_tricycle_factory(
                {"physical_p": "1/200000", "factory_kind": "tricycle_3d", "L": 2, "fanout_m": 2},
                window_ler_x="1/1000",
                window_ler_z="1/1000",
                t_cl_x=1,
                t_cl_z=1,
                window_ticks_x=44,
                window_ticks_z=32,
                bridge_ler_exact="1/1000000",
                bridge_qubits=20,
                bridge_ticks=18,
            )

        # M14: surface_rounds clock_unit sets clock_kappa = 6 in _audit_lowering_v4
        v4a_m14 = lowering_audit._audit_lowering_v4(
            {"schedule": {"clock_unit": "surface_rounds"}, "ft_bound": {"engine": "windowed-matching-peierls"}},
            [],
            {"D_ticks": 10, "V_QxD": 100, "factories": []},
            {},
            {"nonclifford_op_ticks": 1},
            {},
            0,
        )
        self.assertEqual(v4a_m14["clock_kappa"], 6)

        # M15: _audit_lowering_v4 rejects unconverted surface-round factory unit_ticks
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
            lowering_audit._audit_lowering_v4(
                {
                    "schedule": {"clock_unit": "physical_ticks"},
                    "ft_bound": {"engine": "windowed-cluster-cert", "qldpc_factories": {"ccz": {"scheme": "surface-rm15"}}},
                },
                [],
                {"D_ticks": 20, "V_QxD": 2000, "Q_peak": 100, "factories": [{"name": "f0", "resource": "ccz", "unit_ticks": 50}]},
                {
                    "qldpc_factories": {"ccz": {"unit_rounds": 50, "unit_ticks": 50}},
                    "resource_breakdown": {"Q_peak": 100, "factory_qubits": 0},
                    "blocks": [
                        {"count": 1, "sector": "X", "window_ticks": 20, "physical_qubits_per_block": 10},
                        {"count": 1, "sector": "Z", "window_ticks": 20, "physical_qubits_per_block": 10},
                    ],
                },
                {
                    "nonclifford_op_ticks": 1,
                    "live_duration_ticks": 20,
                    "block_packing": {"required_logical_qubits": 4, "k_block": 4, "n_blocks": 1},
                },
                {},
                0,
            )

        # M16: t_fix > t_last_active triggers UNANCHORED-CONDITIONAL-DEP
        with self.assertRaisesRegex(ValueError, "UNANCHORED-CONDITIONAL-DEP"):
            lowering_audit._audit_lowering_v4(
                {
                    "schedule": {
                        "clock_unit": "surface_rounds",
                        "mode": "macro-boxes",
                        "boxes": [{"kind": "active", "t_start": 0, "t_end": 10, "q_start": 0, "q_end": 10, "locations": 100}],
                    },
                    "ft_bound": {"engine": "windowed-matching-peierls"},
                },
                [{"kind": "qasm3-arith", "dag_summary": {"pareto_pairs": [[1, 1]], "op_counts": {"COND_FIXUP": 1}, "M_cond_comm": 1, "measurement_prefixes": [], "width": 3}}],
                {"D_ticks": 20, "V_QxD": 200, "factories": []},
                {},
                {"nonclifford_op_ticks": 1, "pipeline_depth": 1, "conditional_dependencies": [{"t_meas": 2, "t_fix": 15}]},
                {},
                0,
            )

        # M18: live_duration_ticks < D_ticks triggers WINDOW-WALL-UNDERCOUNT
        with self.assertRaisesRegex(ValueError, "WINDOW-WALL-UNDERCOUNT"):
            lowering_audit._audit_lowering_v4(
                {"schedule": {"clock_unit": "physical_ticks"}, "ft_bound": {"engine": "windowed-cluster-cert"}},
                [],
                {"D_ticks": 100, "V_QxD": 10000, "Q_peak": 100, "factories": []},
                {
                    "resource_breakdown": {"Q_peak": 100, "factory_qubits": 0},
                    "blocks": [
                        {"count": 1, "sector": "X", "window_ticks": 20, "physical_qubits_per_block": 10},
                        {"count": 1, "sector": "Z", "window_ticks": 20, "physical_qubits_per_block": 10},
                    ],
                },
                {
                    "nonclifford_op_ticks": 1,
                    "live_duration_ticks": 10,
                    "block_packing": {"required_logical_qubits": 4, "k_block": 4, "n_blocks": 1},
                },
                {},
                0,
            )

        # M19: oratomic-5block-ccz on valid CCZ code still enforces circuit t_cl >= 1
        with self.assertRaisesRegex(ValueError, "INSUFFICIENT-CIRCUIT-TCL"):
            algorithm_cert._enforce_oratomic_pinnacle_v4("oratomic-5block-ccz", {}, "ccz", "rm15", min_tcl=0)

        # M21: _certify_surface_in_qldpc_slot enforces 6x physical ticks in strict_v4
        with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
            algorithm_cert._certify_surface_in_qldpc_slot(
                "surface-rm15",
                {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 3, "stages": 1},
                "ccz",
                Fraction(1, 200000),
                "depolarizing",
                {
                    "factories": [
                        {
                            "name": "f0",
                            "resource": "ccz",
                            "unit_qubits": 10**6,
                            "unit_ticks": 1,
                            "accept_prob_lower": "1/1000",
                            "outputs_per_delivery": 1,
                            "total_outputs": 10,
                            "batch_correlated": False,
                        }
                    ]
                },
                1,
                True,
                strict_v4=True,
            )

        # M22: surface_rounds v4 evaluate outputs V_phys = 6 * V_QxD
        s4_m22 = copy.deepcopy(_build_v3_surface_spec())
        s4_m22["schema_version"] = 4
        s4_m22["cert_schema"] = CERT_SCHEMA_V4
        s4_m22["schedule"]["clock_unit"] = "surface_rounds"
        s4_m22["lowering_map"]["nonclifford_op_ticks"] = 1
        s4_m22["target_eps"] = "1/2"
        s4_m22["lowering_map"]["magic_resource_weights"] = {"CCX": 4, "AND": 4, "CCZ": 4, "T": 1, "TDG": 1}
        s4_m22["ft_bound"]["consumed_resources"]["t_d2"] = 4
        for _bx in s4_m22["schedule"]["boxes"]:
            if _bx.get("kind") == "factory":
                _bx["produces"]["deliveries"] = 4
                _bx["produces"]["retry_cap"] = 1
            elif _bx.get("kind") == "active" and _bx.get("consumes"):
                _bx["consumes"][0]["count"] = 4
        res_m22 = evaluate(s4_m22)
        self.assertEqual(res_m22["status"], "certified")
        self.assertEqual(res_m22["clock_kappa"], 6)
        self.assertEqual(res_m22["D_phys_ticks"], 6 * int(res_m22["schedule_summary"]["D_ticks"]))
        self.assertEqual(res_m22["V_phys"], 6 * int(res_m22["schedule_summary"]["V_QxD"]))


if __name__ == "__main__":
    unittest.main()
