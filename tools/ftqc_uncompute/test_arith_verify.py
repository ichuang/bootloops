"""Tests and planted-bug controls for OpenQASM 3.0 arithmetic functional verification."""

from __future__ import annotations

import os
import sys
import unittest

sys.path.insert(0, os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))

from ftqc_codes.sat import find_cadical
from ftqc_compose.__main__ import evaluate, receipt
from ftqc_compose.algorithm_cert import CERT_SCHEMA_V3
from ftqc_compose.surface_magic_factory import certify_surface_rm15_factory
from ftqc_uncompute.adapters import bloq_spec_to_qasm3, cirq_available, parse_qasm3_with_metadata, qiskit_available, qualtran_available
from ftqc_uncompute.arith_circuits import build_arithmetic_qasm3
from ftqc_uncompute.arith_verify import verify_arithmetic_qasm3


class TestArithVerify(unittest.TestCase):
    def test_qasm3_metadata_roundtrip_and_qualtran_descriptor_export(self) -> None:
        qasm = build_arithmetic_qasm3("QQ-Add", {"width": 4, "carry_out": True})
        circ, meta = parse_qasm3_with_metadata(qasm)
        self.assertIn("a", meta["registers"])
        self.assertIn("b", meta["registers"])
        self.assertIn("cout", meta["registers"])
        self.assertGreater(len(meta["cuts"]), 0)
        qasm2 = bloq_spec_to_qasm3("CQ-Add", {"width": 4, "constant": 5, "carry_out": True})
        self.assertIn("OPENQASM 3.0;", qasm2)
        self.assertGreater(circ.num_qubits, 8)

    def test_all_six_tasks_small_and_prove_relation(self) -> None:
        cases = [
            ("CQ-Add", {"task": "CQ-Add", "width": 8, "constant": 173, "carry_out": True, "out_width": 9}),
            ("QQ-Add", {"task": "QQ-Add", "width": 8, "carry_out": True, "out_width": 9}),
            ("CQ-Mul", {"task": "CQ-Mul", "width": 6, "constant": 41, "out_width": 12}),
            ("QQ-Mul", {"task": "QQ-Mul", "width": 4, "out_width": 8}),
            ("CQ-ModMul", {"task": "CQ-ModMul", "width": 4, "constant": 7, "modulus": 11, "out_width": 4}),
            ("QQ-ModMul", {"task": "QQ-ModMul", "width": 4, "modulus": 13, "out_width": 4}),
        ]
        for task, spec in cases:
            with self.subTest(task=task):
                qasm = build_arithmetic_qasm3(task, spec)
                res = verify_arithmetic_qasm3(qasm, spec)
                self.assertTrue(res["valid"], msg=f"{task} failed: {res}")

    def test_wide_algebraic_adders_and_multipliers(self) -> None:
        wide_cases = [
            ("CQ-Add", {"task": "CQ-Add", "width": 512, "constant": (1 << 500) + 123456789, "carry_out": True, "out_width": 513}),
            ("QQ-Add", {"task": "QQ-Add", "width": 128, "carry_out": True, "out_width": 129}),
            ("CQ-Mul", {"task": "CQ-Mul", "width": 32, "constant": 0x9E3779B1, "out_width": 64}),
            ("QQ-Mul", {"task": "QQ-Mul", "width": 16, "out_width": 32}),
        ]
        for task, spec in wide_cases:
            with self.subTest(task=task, width=spec["width"]):
                qasm = build_arithmetic_qasm3(task, spec)
                res = verify_arithmetic_qasm3(qasm, spec)
                self.assertTrue(res["valid"], msg=f"{task}-{spec['width']} failed: {res}")
                self.assertEqual(res["proof_method"], "cuts.prove_relation")

    @unittest.skipUnless(find_cadical() is not None, "cadical required for large SAT/LRAT checks")
    def test_cadical_lrat_modular_and_qqmodmul16(self) -> None:
        # Modular CQ-Add (no cout, pure LRAT SAT miter) + QQ-ModMul-16 (staged cuts + LRAT induction)
        q_cq = build_arithmetic_qasm3("CQ-Add", {"width": 64, "constant": 0x123456789ABCDEF1})
        res_cq = verify_arithmetic_qasm3(q_cq, {"task": "CQ-Add", "width": 64, "constant": 0x123456789ABCDEF1, "out_width": 64})
        self.assertTrue(res_cq["valid"], msg=res_cq)
        self.assertTrue(res_cq["lrat_verified"])

        spec_mod = {"task": "QQ-ModMul", "width": 16, "modulus": 65521, "out_width": 16}
        q_mod = build_arithmetic_qasm3("QQ-ModMul", spec_mod)
        res_mod = verify_arithmetic_qasm3(q_mod, spec_mod)
        self.assertTrue(res_mod["valid"], msg=res_mod)
        self.assertEqual(res_mod["proof_method"], "staged_cuts_plus_cadical_lrat")
        self.assertTrue(res_mod["lrat_verified"])

        # Planted bug inside Stage 2 copyout of QQ-ModMul-16 must be rejected by LRAT
        q_bad_mod = q_mod.replace("// @probe copyout", "x q[32];\n// @probe copyout")
        res_bad = verify_arithmetic_qasm3(q_bad_mod, spec_mod)
        self.assertFalse(res_bad["valid"])

    def test_planted_bug_controls_rejected(self) -> None:
        # 1. Wrong arithmetic output (missing X flip on output LSB)
        spec_add = {"task": "CQ-Add", "width": 4, "constant": 5, "carry_out": True, "out_width": 5}
        q_ok = build_arithmetic_qasm3("CQ-Add", spec_add)
        q_bad_arith = q_ok.rstrip() + "\nx q[0];\n"
        r1 = verify_arithmetic_qasm3(q_bad_arith, spec_add)
        self.assertFalse(r1["valid"])

        # 2. Uncleaned scratch qubit (toggled spare qubit at exit)
        q_dirty_scratch = q_ok.replace("bit[", "// extra\nbit[")
        # Append an X onto a carry scratch wire (wire index 5+)
        lines = q_ok.splitlines()
        lines.insert(-1, "x q[6];")
        r2 = verify_arithmetic_qasm3("\n".join(lines) + "\n", spec_add)
        self.assertFalse(r2["valid"])

        # 3. Uncompensated HMR phase fixup (delete conditional cz)
        no_cz_lines = [ln for ln in q_ok.splitlines() if "cz " not in ln]
        r3 = verify_arithmetic_qasm3("\n".join(no_cz_lines) + "\n", spec_add)
        self.assertFalse(r3["valid"])

        # 4. Dirty reset hazard inside circuit
        q_dirty_reset = q_ok.rstrip() + "\nx q[6];\nreset q[6];\n"
        r4 = verify_arithmetic_qasm3(q_dirty_reset, spec_add)
        self.assertFalse(r4["valid"])

        # 5. Domain cheat: entrant restricts @domain narrower than problem_spec modulus
        spec_mod = {"task": "CQ-ModMul", "width": 4, "constant": 3, "modulus": 11, "out_width": 4}
        q_mod = build_arithmetic_qasm3("CQ-ModMul", spec_mod)
        q_cheat_dom = q_mod.replace("// @domain 0 <= a < 11", "// @domain 0 <= a < 2")
        r5 = verify_arithmetic_qasm3(q_cheat_dom, spec_mod)
        self.assertFalse(r5["valid"])
        self.assertEqual(r5["findings"][0]["code"], "SPEC-LAYOUT-ERROR")

    def test_algorithm_cert_v3_with_qasm3_arith(self) -> None:
        spec = {"task": "QQ-Add", "width": 4, "carry_out": True, "out_width": 5}
        qasm = build_arithmetic_qasm3("QQ-Add", spec)
        res = verify_arithmetic_qasm3(qasm, spec)
        self.assertTrue(res["valid"])
        counts = res["op_counts"]
        n_magic = max(1, counts["CCX"] + counts["T"])

        d = 3
        fac = certify_surface_rm15_factory(
            {"physical_p": "1/10000", "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 3, "stages": 1}
        )
        fac_q = n_magic * 4 * fac["unit_qubits"]
        fac_t = int(fac.get("unit_rounds", fac["unit_ticks"]))
        patch_q = 2 * d * d
        data_q = 12 * patch_q
        cert_spec = {
            "kind": "algorithm-cert",
            "schema_version": 3,
            "strict_competition": True,
            "algorithm": "QQ-Add-4-Spec",
            "interface": "Track-II-S",
            "calls": 1,
            "closed_box": True,
            "noise_model": "IID-Dep",
            "p": "1/10000",
            "hardware": "Clifford+T",
            "connectivity": "All-to-All",
            "target_eps": "1/10",
            "strict_less": True,
            "intrinsic": {"mode": "exact-zero"},
            "logical_checks": [
                {
                    "kind": "qasm3-arith",
                    "name": "qq_add4_spec",
                    "qasm3": qasm,
                    "problem_spec": spec,
                }
            ],
            "lowering_map": {
                "reaction_latency_ticks": 0,
                "min_logical_depth_ticks": fac_t + 6,
                "magic_resource_weights": {"CCX": 1, "AND": 1, "CCZ": 1, "T": 1, "TDG": 1},
                "resource_to_magic_units": {"t_d2": 1},
                "min_clifford_windows": 1,
            },
            "schedule": {
                "mode": "macro-boxes",
                "Q_peak": fac_q + data_q,
                "D_ticks": fac_t + 6,
                "live_intervals": [[0, data_q, 0, fac_t + 6, "input"]],
                "boxes": [
                    {
                        "name": "idle_during_distill",
                        "kind": "idle",
                        "q_start": 0,
                        "q_end": data_q,
                        "t_start": 0,
                        "t_end": fac_t,
                        "locations": data_q * fac_t,
                    },
                    {
                        "name": "rm15_factory_box",
                        "kind": "factory",
                        "q_start": data_q,
                        "q_end": data_q + fac_q,
                        "t_start": 0,
                        "t_end": fac_t,
                        "locations": fac_q * fac_t,
                        "produces": {
                            "kind": "t_d2",
                            "deliveries": n_magic,
                            "outputs_per_delivery": 1,
                            "accept_prob_lower": fac["accept_prob_lower"],
                            "retry_cap": 4,
                            "retry_mode": "parallel",
                            "unit_qubits": fac["unit_qubits"],
                            "unit_ticks": fac_t,
                            "batch_correlated": False,
                            "account_rejection": True,
                        },
                    },
                    {
                        "name": "body_active",
                        "kind": "active",
                        "q_start": 0,
                        "q_end": data_q,
                        "t_start": fac_t,
                        "t_end": fac_t + 6,
                        "locations": data_q * 6,
                        "consumes": [{"kind": "t_d2", "count": n_magic, "batch_mode": "single"}],
                    },
                ],
            },
            "ft_bound": {
                "engine": "windowed-matching-peierls",
                "distance": d,
                "buffer_rounds": d,
                "consumed_resources": {"t_d2": n_magic},
                "surface_factories": {"t_d2": {"scheme": "surface-rm15", "d0": 3, "d1": 5, "d2": 3, "stages": 1}},
                "clifford_windows": [{"name": "zz_step", "kind": "patch_pair", "distance": d, "rounds": d, "count": 2}],
            },
            "premises": ["qasm3-arith integration test"],
        }
        rcp = receipt(cert_spec)
        res = rcp["result"]
        self.assertEqual(res["cert_schema"], CERT_SCHEMA_V3)
        self.assertEqual(res["status"], "certified")
        self.assertTrue(res["competition_eligible"])
        self.assertEqual(res["logical_checks"][0]["kind"], "qasm3-arith")
        ev = evaluate(cert_spec)
        self.assertEqual(ev["cert_schema"], CERT_SCHEMA_V3)

        # Flip logical QASM to larger circuit requiring more magic and expect L6 LOWERING refusal
        spec2 = {"task": "QQ-Add", "width": 16, "carry_out": True, "out_width": 17}
        qasm2 = build_arithmetic_qasm3("QQ-Add", spec2)
        cert_bad_lower = dict(cert_spec)
        cert_bad_lower["logical_checks"] = [
            {"kind": "qasm3-arith", "name": "qq_add16_spec", "qasm3": qasm2, "problem_spec": spec2}
        ]
        with self.assertRaises(ValueError):
            receipt(cert_bad_lower)

    @unittest.skipUnless(cirq_available(), "cirq optional")
    def test_cirq_bridge_smoke(self) -> None:
        import cirq  # type: ignore[import-not-found]
        from ftqc_uncompute.adapters import cirq_to_qasm3

        a, b = cirq.LineQubit.range(2)
        c = cirq.Circuit(cirq.CNOT(a, b))
        qasm = cirq_to_qasm3(c)
        self.assertIn("cx q[0], q[1];", qasm)

    @unittest.skipUnless(qiskit_available(), "qiskit optional")
    def test_qiskit_bridge_smoke(self) -> None:
        import qiskit  # type: ignore[import-not-found]
        from ftqc_uncompute.adapters import qiskit_to_qasm3

        qc = qiskit.QuantumCircuit(2)
        qc.cx(0, 1)
        qasm = qiskit_to_qasm3(qc)
        self.assertIn("cx", qasm)


if __name__ == "__main__":
    unittest.main()
