"""Tests and frozen Phase 4 /planted-truth controls (`N4-a`, `B4-a`, `B4-b`) for inblock_factory."""

from __future__ import annotations

import ast
from fractions import Fraction
from pathlib import Path
import unittest

from ftqc_compose import inblock_factory
from ftqc_magic import get_catalog_factory


class InBlockFactoryTests(unittest.TestCase):
    def test_n4a_zero_error_single_unit_and_no_floats(self) -> None:
        """N4-a (`ZERO-ERROR-AND-SINGLE-UNIT`): zero-float AST, p=0 exact zero, 15-to-1 polynomial match."""
        src = Path(inblock_factory.__file__).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=inblock_factory.__file__)
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                self.fail(f"Forbidden float/complex literal in inblock_factory.py:{getattr(node, 'lineno', 0)}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                self.fail(f"Forbidden {node.func.id}() call in inblock_factory.py:{getattr(node, 'lineno', 0)}")

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as flt_ctx:
            inblock_factory.pinnacle_magic_engine_contract("gb62", p_phys=1e-4)  # type: ignore[arg-type]
        self.assertEqual(flt_ctx.exception.code, "FLOAT-INPUT-FORBIDDEN")

        c0 = inblock_factory.pinnacle_magic_engine_contract("gb62", p_phys=0)
        self.assertEqual(c0["output_error_exact"], "0/1")
        self.assertEqual(c0["accept_prob_lower_exact"], "1/1")

        p = Fraction(1, 1000)
        c1 = inblock_factory.pinnacle_magic_engine_contract("gb62", p_phys=p)
        bk15 = get_catalog_factory("bk_15_1_3_t").to_source_contract(p, mode="postselect")
        self.assertEqual(Fraction(c1["output_error_exact"]), bk15.conditional_infidelity_upper)
        self.assertEqual(Fraction(c1["accept_prob_lower_exact"]), bk15.acceptance_lower)
        self.assertEqual(c1["leading_order_coeff"], 35)
        self.assertLess(Fraction(c1["output_error_exact"]), Fraction(1, 10**7))

    def test_b4a_cultivation_escape_gap_refused_in_strict(self) -> None:
        """B4-a (`CULTIVATION-ESCAPE-GAP`): parametric cultivation refused in strict=True; allowed if strict=False."""
        clean = inblock_factory.pinnacle_magic_engine_contract(
            "na2bga_72", p_phys="1/10000", magic_source="certified_distillation", batch_correlated=False, strict=True
        )
        self.assertTrue(clean["certified"])
        self.assertEqual(clean["evidence_kind"], "certified_rational_distillation")

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx:
            inblock_factory.pinnacle_magic_engine_contract(
                "na2bga_72",
                p_phys="1/10000",
                magic_source="parametric_cultivation",
                batch_correlated=False,
                strict=True,
            )
        self.assertEqual(ctx.exception.code, "CULTIVATION-ESCAPE-GAP")

        para = inblock_factory.pinnacle_magic_engine_contract(
            "na2bga_72",
            p_phys="1/10000",
            magic_source="parametric_cultivation",
            batch_correlated=False,
            strict=False,
        )
        self.assertFalse(para["certified"])
        self.assertEqual(para["evidence_kind"], "parametric_cultivation_estimate")

    def test_b4b_batch_correlation_mismatch(self) -> None:
        """B4-b (`BATCH-CORRELATION-MISMATCH`): mislabeled correlation tag refused cleanly; twin passes."""
        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx1:
            inblock_factory.pinnacle_magic_engine_contract(
                "gb126", p_phys="1/10000", distillation_protocol="15_to_1", batch_correlated=True
            )
        self.assertEqual(ctx1.exception.code, "BATCH-CORRELATION-MISMATCH")

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx2:
            inblock_factory.oratomic_five_block_ccz_contract(
                "mitten150", p_phys="1/10000", batch_correlated=False
            )
        self.assertEqual(ctx2.exception.code, "BATCH-CORRELATION-MISMATCH")

    def test_oratomic_five_block_and_pinnacle_contracts(self) -> None:
        for cname in ("mitten150", "mitten200", "lp35_1122", "bb_248"):
            r = inblock_factory.oratomic_five_block_ccz_contract(cname, p_phys="1/10000")
            self.assertTrue(r["certified"])
            self.assertEqual(r["num_blocks"], 5)
            self.assertEqual(r["Q_peak"], r["data_qubits"] + r["factory_qubits"])
            self.assertGreater(Fraction(r["factory_share_exact"]), Fraction(1, 2))

        for cname in ("gb62", "gb126", "na2bga_72", "radial90"):
            r = inblock_factory.pinnacle_magic_engine_contract(cname, p_phys="1/10000")
            self.assertTrue(r["certified"])
            self.assertLess(Fraction(r["factory_share_exact"]), Fraction(1, 3))


    def test_certify_inblock_distillation_factory_controls(self) -> None:
        """Live in-block distillation rejects cultivation & float inputs, closes with p=0 -> 0."""
        r0 = inblock_factory.certify_inblock_distillation_factory(
            {"scheme": "pinnacle-inblock-distill", "physical_p": "0", "d0": 5, "stages": 1},
            block_cluster_ler_exact="0",
            block_n=124,
            block_k=10,
            block_ticks_per_round=20,
            strict=True,
        )
        self.assertEqual(r0["output_error_exact"], "0/1")
        self.assertEqual(r0["evidence_kind"], "certified_rational_distillation")

        r1 = inblock_factory.certify_inblock_distillation_factory(
            {"scheme": "pinnacle-inblock-distill", "physical_p": "1/200000", "d0": 7, "stages": 2},
            block_cluster_ler_exact="1/1000000000000",
            block_n=124,
            block_k=10,
            block_ticks_per_round=20,
            strict=True,
        )
        self.assertTrue(r1["certified"])
        self.assertLess(Fraction(r1["output_error_exact"]), Fraction(1, 10 ** 10))

        r5 = inblock_factory.certify_inblock_distillation_factory(
            {"scheme": "oratomic-5block-ccz", "physical_p": "1/200000", "d0": 5, "stages": 1},
            block_cluster_ler_exact="1/1000000000000",
            block_n=300,
            block_k=30,
            block_ticks_per_round=54,
            strict=True,
        )
        self.assertTrue(r5["batch_correlated"])
        self.assertEqual(r5["outputs_per_batch"], 30)

        with self.assertRaises(inblock_factory.InBlockFactoryRefusal) as ctx_c:
            inblock_factory.certify_inblock_distillation_factory(
                {"scheme": "pinnacle-inblock-distill", "physical_p": "1/200000", "magic_source": "parametric_cultivation"},
                block_cluster_ler_exact="1/1000000000",
                block_n=124,
                block_k=10,
                block_ticks_per_round=20,
                strict=True,
            )
        self.assertEqual(ctx_c.exception.code, "CULTIVATION-ESCAPE-GAP")

    def test_algorithm_cert_inblock_wiring_and_block_packing_exploits(self) -> None:
        """End-to-end algorithm_cert wiring for pinnacle-inblock-distill + block_packing C28/C29."""
        import hashlib
        import json
        import tempfile
        from ftqc.registry import registry_scope
        from ftqc_codes import codes as fcodes
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_decoders.cluster_cert import certify_cluster_peierls
        from ftqc_decoders.dem import DecodingProblem

        code = fcodes.load("bb18")
        prob = DecodingProblem.from_css_code(code, sector="Z", prior="1/10000")
        dec = {"algorithm": "localized", "base": {"algorithm": "bp_osd", "osd_order": 0}, "detector_range": 1}
        cc = certify_cluster_peierls(prob, dec, "1/10000", noise="depolarizing", max_cluster_size=2)

        qasm3 = "\n".join([
            'OPENQASM 3.0;',
            'include "stdgates.inc";',
            '// @register r0 q a 0,1,2,3,4,5,6,7',
            '// @register r1 q cout 8',
            '// @register r2 q carry 9,10,11,12,13,14,15,16',
            '// @role inputs 0,1,2,3,4,5,6,7',
            '// @role outputs 0,1,2,3,4,5,6,7,8',
            'qubit[17] q;',
            'bit[6] b;',
            'cx q[0], q[9];',
            '// @cut q[9]',
            'ccx q[9], q[1], q[10];',
            '// @cut q[10]',
            'x q[10];',
            'x q[2];',
            'ccx q[10], q[2], q[11];',
            'x q[10];',
            'x q[2];',
            'x q[11];',
            '// @cut q[11]',
            'x q[11];',
            'x q[3];',
            'ccx q[11], q[3], q[12];',
            'x q[11];',
            'x q[3];',
            'x q[12];',
            '// @cut q[12]',
            'ccx q[12], q[4], q[13];',
            '// @cut q[13]',
            'x q[13];',
            'x q[5];',
            'ccx q[13], q[5], q[14];',
            'x q[13];',
            'x q[5];',
            'x q[14];',
            '// @cut q[14]',
            'ccx q[14], q[6], q[15];',
            '// @cut q[15]',
            'x q[15];',
            'x q[7];',
            'ccx q[15], q[7], q[8];',
            'x q[15];',
            'x q[7];',
            'x q[8];',
            'cx q[15], q[7];',
            'x q[7];',
            'h q[15];',
            'b[0] = measure q[15];',
            'reset q[15];',
            'if (b[0]) {',
            '  cz q[14], q[6];',
            '}',
            'cx q[14], q[6];',
            '// @cut q[6]',
            'x q[14];',
            'x q[13];',
            'x q[5];',
            'h q[14];',
            'b[1] = measure q[14];',
            'reset q[14];',
            'if (b[1]) {',
            '  cz q[13], q[5];',
            '}',
            'x q[13];',
            'x q[5];',
            'cx q[13], q[5];',
            'x q[5];',
            '// @cut q[5]',
            'h q[13];',
            'b[2] = measure q[13];',
            'reset q[13];',
            'if (b[2]) {',
            '  cz q[12], q[4];',
            '}',
            'cx q[12], q[4];',
            '// @cut q[4]',
            'x q[12];',
            'x q[11];',
            'x q[3];',
            'h q[12];',
            'b[3] = measure q[12];',
            'reset q[12];',
            'if (b[3]) {',
            '  cz q[11], q[3];',
            '}',
            'x q[11];',
            'x q[3];',
            'cx q[11], q[3];',
            'x q[3];',
            '// @cut q[3]',
            'x q[11];',
            'x q[10];',
            'x q[2];',
            'h q[11];',
            'b[4] = measure q[11];',
            'reset q[11];',
            'if (b[4]) {',
            '  cz q[10], q[2];',
            '}',
            'x q[10];',
            'x q[2];',
            'cx q[10], q[2];',
            'x q[2];',
            '// @cut q[2]',
            'h q[10];',
            'b[5] = measure q[10];',
            'reset q[10];',
            'if (b[5]) {',
            '  cz q[9], q[1];',
            '}',
            'cx q[9], q[1];',
            '// @cut q[1]',
            'cx q[0], q[9];',
            'x q[0];',
            '// @cut q[0]',
        ])

        with tempfile.TemporaryDirectory() as td:
            rfile = Path(td) / "bb18_static_z_w2.json"
            rfile.write_text(json.dumps({"result": cc}, sort_keys=True), encoding="utf-8")
            sha = hashlib.sha256(rfile.read_bytes()).hexdigest()
            man = Path(td) / "manifest.json"
            man.write_text(
                json.dumps(
                    {
                        "schema": "ftqc_registry-1",
                        "entries": {
                            "bb18_static_z_w2": {
                                "kind": "cluster_cert",
                                "path": "bb18_static_z_w2.json",
                                "sha256": sha,
                                "noise": "depolarizing",
                                "model_scope": "static",
                                "qldpc_study": {
                                    "code": "bb18",
                                    "model_scope": "static",
                                    "sector": "Z",
                                    "physical_p": "1/10000",
                                },
                            }
                        },
                    }
                ),
                encoding="utf-8",
            )
            der = inblock_factory.certify_inblock_distillation_factory(
                {"scheme": "pinnacle-inblock-distill", "physical_p": "1/100000", "d0": 5, "stages": 2},
                block_cluster_ler_exact="1/100000000",
                block_n=36,
                block_k=4,
                block_ticks_per_round=20,
                strict=True,
            )
            ut = int(der["unit_ticks"])
            uq = int(der["unit_qubits"])
            t_fac = 14 * ut
            d_ticks = 15 * ut
            spec = {
                "kind": "algorithm-cert",
                "cert_schema": "ftqc_algo_cert-3",
                "schema_version": 3,
                "strict_competition": True,
                "interface": "Track-II-S",
                "hardware": "Clifford+T",
                "connectivity": "All-to-All",
                "strict_less": True,
                "closed_box": True,
                "algorithm": "CQ-Add-8-InBlock-Test",
                "calls": 1,
                "p": "1/100000",
                "target_eps": "1/10",
                "noise_model": "IID-Dep",
                "intrinsic": {"mode": "exact-zero"},
                "logical_checks": [
                    {
                        "kind": "qasm3-arith",
                        "problem_spec": {
                            "task": "CQ-Add",
                            "width": 8,
                            "constant": 173,
                            "carry_out": True,
                            "out_width": 9,
                            "requires_qasm_arith_binding": True,
                        },
                        "qasm3": qasm3,
                    }
                ],
                "lowering_map": {
                    "reaction_latency_ticks": 0,
                    "min_logical_depth_ticks": d_ticks,
                    "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                    "resource_to_magic_units": {"t_ib": 1},
                    "min_cluster_windows": 5,
                    "block_packing": {
                        "required_logical_qubits": 17,
                        "k_block": 4,
                        "n_blocks": 5,
                        "min_bridge_qubits": 18,
                    },
                },
                "schedule": {
                    "mode": "macro-boxes",
                    "Q_peak": 198 + uq,
                    "D_ticks": d_ticks,
                    "boxes": [
                        {
                            "name": "blk_idle",
                            "kind": "idle",
                            "q_start": 0,
                            "q_end": 198,
                            "t_start": 0,
                            "t_end": t_fac,
                            "locations": 198 * t_fac,
                        },
                        {
                            "name": "fac",
                            "kind": "factory",
                            "q_start": 198,
                            "q_end": 198 + uq,
                            "t_start": 0,
                            "t_end": t_fac,
                            "locations": uq * t_fac,
                            "produces": {
                                "kind": "t_ib",
                                "unit_qubits": uq,
                                "unit_ticks": ut,
                                "deliveries": 7,
                                "outputs_per_delivery": 1,
                                "accept_prob_lower": der["accept_prob_lower"],
                                "retry_cap": 2,
                                "retry_mode": "sequential",
                                "batch_correlated": False,
                                "account_rejection": True,
                            },
                        },
                        {
                            "name": "blk_active",
                            "kind": "active",
                            "q_start": 0,
                            "q_end": 198,
                            "t_start": t_fac,
                            "t_end": d_ticks,
                            "locations": 198 * (d_ticks - t_fac),
                            "consumes": [{"kind": "t_ib", "count": 7, "batch_mode": "single"}],
                        },
                        {
                            "name": "fac_idle",
                            "kind": "idle",
                            "q_start": 198,
                            "q_end": 198 + uq,
                            "t_start": t_fac,
                            "t_end": d_ticks,
                            "locations": uq * (d_ticks - t_fac),
                        },
                    ],
                    "live_intervals": [[0, 198, 0, d_ticks, "qldpc_blocks"]],
                },
                "ft_bound": {
                    "engine": "windowed-cluster-cert",
                    "decoder": dec,
                    "surgery_bridge_qubits": 18,
                    "certified_cluster_terms": [
                        {"registry_id": "bb18_static_z_w2", "registry_sha256": sha, "count": 5}
                    ],
                    "consumed_resources": {"t_ib": 7},
                    "qldpc_factories": {
                        "t_ib": {
                            "scheme": "pinnacle-inblock-distill",
                            "code": "bb18",
                            "block_registry_id": "bb18_static_z_w2",
                            "block_registry_sha256": sha,
                            "block_ticks_per_round": 20,
                            "d0": 5,
                            "stages": 2,
                        }
                    },
                },
            }
            with registry_scope(man):
                res = algorithm_cert_result(spec)
                self.assertEqual(res["status"], "certified")
                self.assertTrue(res["competition_eligible"])
                self.assertEqual(res["ft_bound_summary"]["qldpc_factories"]["t_ib"]["scheme"], "pinnacle-inblock-distill")

                bad_pack = json.loads(json.dumps(spec))
                bad_pack["lowering_map"]["block_packing"]["required_logical_qubits"] = 25
                with self.assertRaisesRegex(ValueError, "LOWERING-PACKING-INSUFFICIENT"):
                    algorithm_cert_result(bad_pack)

                bad_bridge = json.loads(json.dumps(spec))
                bad_bridge["ft_bound"]["surgery_bridge_qubits"] = 4
                with self.assertRaisesRegex(ValueError, "SURGERY-BRIDGE-UNDERPRICED"):
                    algorithm_cert_result(bad_bridge)

                bad_fac = json.loads(json.dumps(spec))
                bad_fac["schedule"]["boxes"][1]["produces"]["unit_qubits"] = 10
                with self.assertRaisesRegex(ValueError, "FACTORY-FOOTPRINT-MISMATCH"):
                    algorithm_cert_result(bad_fac)


if __name__ == "__main__":
    unittest.main()
