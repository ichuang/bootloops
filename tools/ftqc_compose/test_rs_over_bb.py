"""Unit, planted-truth (P3, P5-P7), and live judge smoke tests for `ftqc_compose.rs_over_bb`."""

from __future__ import annotations

import ast
import copy
import importlib.util
import json
import os
import sys
import unittest
from fractions import Fraction
from pathlib import Path

from ftqc.registry import registry_scope
from ftqc_compose.__main__ import evaluate
from ftqc_compose.rs_over_bb import design_rs_over_bb_for_problem
from ftqc_compose.rs_over_bb_bicycle import verify_mode_b_bicycle
from ftqc.testing import needs_certificates


def _load_judge():
    judge_path = Path(__file__).resolve().parents[3] / "FTQC_Certificates" / "judge" / "ftqc_judge.py"
    spec = importlib.util.spec_from_file_location("ftqc_judge_mod", judge_path)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules["ftqc_judge_mod"] = mod
    spec.loader.exec_module(mod)
    return mod


@needs_certificates
class TestRSOverBB(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.cert_root = Path(__file__).resolve().parents[3] / "FTQC_Certificates"
        work_man = Path(os.environ.get("FTQC_WORK_REGISTRY_MANIFEST", "/nonexistent"))
        cls.manifest_path = work_man if work_man.is_file() else (cls.cert_root / "registry" / "registry_manifest.json")
        cls.prob_a1_path = cls.cert_root / "problems_arith" / "A1_cq_add8__concat_a2a.problem.json"
        cls.prob_a1 = json.loads(cls.prob_a1_path.read_text(encoding="utf-8"))
        with registry_scope(cls.manifest_path):
            cls.base_spec = design_rs_over_bb_for_problem(
                cls.prob_a1, bb_code="bb72", d_outer=3, detector_range=2, magic_distances=(7, 11, 15), lowering_path="path1_fetch_alu", calls=1
            )
            cls.legacy_spec = design_rs_over_bb_for_problem(
                cls.prob_a1, bb_code="bb72", d_outer=3, detector_range=2, magic_scheme="oratomic-5block-ccz", batch_wave=4, calls=1
            )

    def test_p3_judge_j2_bank_starvation_vs_sufficient(self) -> None:
        with registry_scope(self.manifest_path):
            sp_ok = copy.deepcopy(self.base_spec)
            res_ok = evaluate(sp_ok)
            self.assertEqual(res_ok["status"], "certified")
            self.assertTrue(res_ok["competition_eligible"])

            # Judge J2 starvation: slash retry_cap from adequate to 1 -> bank exhaustion explodes > target_eps
            sp_starve = copy.deepcopy(sp_ok)
            for box in sp_starve["schedule"]["boxes"]:
                if box["kind"] == "factory":
                    box["produces"]["retry_cap"] = 1
            with self.assertRaisesRegex(ValueError, "error budget exceeded"):
                evaluate(sp_starve)

    def test_p5_zero_noise_null(self) -> None:
        with registry_scope(self.manifest_path):
            sp0 = copy.deepcopy(self.base_spec)
            sp0["p"] = "0"
            if "noise_rates" in sp0:
                del sp0["noise_rates"]
            res0 = evaluate(sp0)
            self.assertEqual(Fraction(res0["eps_total_upper"]), Fraction(0, 1))
            mb = verify_mode_b_bicycle(
                {"n_outer": 15, "d_outer": 3, "cat_retry_cap": 6, "s_data": 11, "pivot_qubits": 1},
                inner_block_err=Fraction(0, 1),
                p=Fraction(0, 1),
            )
            self.assertEqual(mb["total_mode_b_error"], Fraction(0, 1))

    def test_p6_clean_vs_float_twin(self) -> None:
        sp_bad = copy.deepcopy(self.base_spec)
        sp_bad["p"] = 1e-4  # IEEE-754 float injection
        with self.assertRaisesRegex(ValueError, "float"):
            evaluate(sp_bad)

    def test_p7_live_judge_a1_concat_a2a(self) -> None:
        judge = _load_judge()
        with registry_scope(self.manifest_path):
            spec = copy.deepcopy(self.base_spec)
            ver = judge.judge_submission(self.prob_a1, spec, strict_clean=False, registry_manifest=self.manifest_path)
            self.assertEqual(ver["verdict"], "VALID")
            self.assertLessEqual(Fraction(ver["eps_total_upper"]), Fraction(self.prob_a1["target_eps"]))

    def test_soundness_upgrades_and_oratomic_factory(self) -> None:
        judge = _load_judge()
        with registry_scope(self.manifest_path):
            # (a) bare legacy mode_a2_bb_windows without logical_gate_lowering MUST refuse C77 under strict=True
            with self.assertRaisesRegex(ValueError, "C77-UNCOSTED-OUTER-LOGICAL-GATE"):
                evaluate(copy.deepcopy(self.legacy_spec))

            # (b) mode_a2_bb_windows with num_ec_cycles=2 refuses C75
            sp_cyc = copy.deepcopy(self.legacy_spec)
            sp_cyc["ft_bound"]["num_ec_cycles"] = 2
            with self.assertRaisesRegex(ValueError, "C75-UNCOSTED-TRANSVERSAL-CNOT-PROP"):
                evaluate(sp_cyc)

            # (c) insufficient cluster_win_count for D_ticks refuses INSUFFICIENT-CLUSTER-WINDOWS
            sp_win = copy.deepcopy(self.base_spec)
            for t in sp_win["ft_bound"]["certified_cluster_terms"]:
                t["count"] = 1
            sp_win["lowering_map"]["min_cluster_windows"] = 2
            with self.assertRaisesRegex(ValueError, "INSUFFICIENT-CLUSTER-WINDOWS"):
                evaluate(sp_win)

            # (d) Path 1 designer spec on qldpc_a2a_circ (p=1/200000) builds cleanly and passes judge
            prob_q = json.loads((self.cert_root / "problems_arith" / "A1_cq_add8__qldpc_a2a_circ.problem.json").read_text(encoding="utf-8"))
            sp_or = design_rs_over_bb_for_problem(
                prob_q,
                bb_code="bb72",
                d_outer=3,
                detector_range=2,
                lowering_path="path1_fetch_alu",
                magic_distances=(7, 11, 15),
                calls=1,
            )
            ver_or = judge.judge_submission(prob_q, sp_or, strict_clean=False, registry_manifest=self.manifest_path)
            self.assertEqual(ver_or["verdict"], "VALID")
            self.assertLessEqual(Fraction(ver_or["eps_total_upper"]), Fraction(prob_q["target_eps"]))

    def test_mode_b_bicycle_evaluation(self) -> None:
        out = verify_mode_b_bicycle(
            {
                "n_outer": 15,
                "d_outer": 3,
                "s_data": 11,
                "pivot_qubits": 1,
                "cat_verify_rounds": 3,
                "extra_tlf_checks": 2,
                "cat_retry_cap": 10,
                "verify_outer_code": True,
                "p_zz": "1/10000",
                "p_1": "2/10000",
                "p_3": "2/10000",
            },
            inner_block_err=Fraction(1, 1000),
            p=Fraction(1, 10000),
        )
        self.assertGreater(out["total_mode_b_error"], Fraction(0, 1))
        self.assertLess(out["total_mode_b_error"], Fraction(1, 1))

    def test_zero_float_ast_in_compose_modules(self) -> None:
        root = Path(__file__).resolve().parent
        for name in ("rs_over_bb.py", "rs_over_bb_gates.py", "rs_over_bb_bicycle.py", "lowering_audit.py", "schedule_checks.py"):
            tree = ast.parse((root / name).read_text(encoding="utf-8"), filename=name)
            bad = [
                n.lineno
                for n in ast.walk(tree)
                if (isinstance(n, ast.Constant) and isinstance(n.value, float))
                or (isinstance(n, ast.Name) and n.id == "float")
            ]
            self.assertEqual(bad, [], f"{name} contains float AST nodes at {bad}")


if __name__ == "__main__":
    unittest.main()
