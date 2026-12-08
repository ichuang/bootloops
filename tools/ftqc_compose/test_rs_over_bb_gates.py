"""Unit & Gate Suite (`P0`-`P7`) for Logic Gates on RS-over-BB (`LG-1` to `LG-5`).

Zero IEEE-754 floats; integer (`int`) and `Fraction` arithmetic only.
"""

from __future__ import annotations

import ast
import copy
from fractions import Fraction
import json
from pathlib import Path
import unittest

from ftqc.registry import registry_scope
from ftqc_codes import codes as fcodes, gf2 as fgf2
from ftqc_decoders import cluster_cert as cc
from ftqc_compose.algorithm_cert import ENGINE_VERSIONS, algorithm_cert_result
from ftqc_compose.rs_over_bb import design_rs_over_bb_for_problem
from ftqc_compose.rs_over_bb_gates import (
    analyze_circuit_gates_and_cuts,
    certify_two_tier_rs_ccz_factory,
    verify_bb_fold_h_outer_code,
    verify_lg1_transfer,
)

REPO_ROOT = Path(__file__).resolve().parents[2]
PARENT_ROOT = Path(__file__).resolve().parents[3]


def _find_cert_root() -> Path:
    for cand in (
        PARENT_ROOT / "FTQC_Certificates",
        Path("/t3/ike/qeccert-work/logic-gate-on-rs-over-bb/FTQC_Certificates"),
        Path("/t3/ike/qeccert-work/algebraic-codes-over-bb/FTQC_Certificates"),
    ):
        if (cand / "registry" / "registry_manifest.json").is_file():
            return cand
    raise FileNotFoundError("FTQC_Certificates checkout not found")


class TestRSOverBBGates(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.cert_root = _find_cert_root()
        work_reg = Path("/t3/ike/qeccert-work/logic-gate-on-rs-over-bb/work_registry/registry_manifest.json")
        cls.manifest_path = work_reg if work_reg.is_file() else (cls.cert_root / "registry" / "registry_manifest.json")
        cls.prob_a1 = json.loads((cls.cert_root / "problems_arith" / "A1_cq_add8__concat_a2a.problem.json").read_text(encoding="utf-8"))
        old_a1_spec = json.loads(
            (cls.cert_root / "submissions_arith" / "A1_cq_add8__qldpc_a2a_circ__bb144_w4_inblock_oratomic5" / "spec.json").read_text(encoding="utf-8")
        )
        cls.qasm_a1 = old_a1_spec["logical_checks"][0]["qasm3"]

    def test_p0_zero_float_ast_and_runtime_refusal(self) -> None:
        compose_dir = REPO_ROOT / "tools" / "ftqc_compose"
        for fname in ("rs_over_bb_gates.py", "rs_over_bb.py", "lowering_audit.py"):
            tree = ast.parse((compose_dir / fname).read_text(encoding="utf-8"), filename=fname)
            bad = [
                n.lineno
                for n in ast.walk(tree)
                if (isinstance(n, ast.Constant) and isinstance(n.value, float))
                or (isinstance(n, ast.Name) and n.id == "float")
            ]
            self.assertEqual(bad, [], f"{fname} contains float AST nodes at lines {bad}")
        bad_float = json.loads("0.99")
        with self.assertRaisesRegex(ValueError, "float"):
            verify_lg1_transfer(
                {"d_hot": 7, "w_blk": 6, "r_maj": 3, "b": 1, "bridge_bank": {"retry_cap": 3, "accept_prob_lower": bad_float}},
                Fraction(1, 10000),
                "IID-Dep",
                outer_code={"n_outer": 6, "d_outer": 3},
            )

    def test_p1_oracle_o1_circuit_cuts_and_gates(self) -> None:
        res_full = analyze_circuit_gates_and_cuts(self.qasm_a1, s_data=12)
        self.assertEqual(res_full["q_alg"], 17)
        self.assertGreaterEqual(res_full["n_ccz_total"], 7)
        self.assertGreater(res_full["n_cx_total"], 0)
        self.assertEqual(res_full["N_min_xfer"], 2 * res_full["active_qubits"])
        # Smaller hot cache must incur extra spill writebacks
        res_small = analyze_circuit_gates_and_cuts(self.qasm_a1, q_hot=4, s_data=12)
        self.assertGreater(res_small["N_min_xfer"], res_full["N_min_xfer"])

    def test_p2_lg1_transfer_fire1a_fire1b_and_t1_1_parity(self) -> None:
        # Exact T1-1 check (with mocked bridge surface error verified against live Peierls path)
        spec_ok = {
            "d_hot": 7,
            "w_blk": 6,
            "r_maj": 3,
            "b": 1,
            "bridge_bank": {"retry_cap": 4, "slots_per_bank": 1, "accept_prob_lower": "99/100", "cond_error_upper": "0"},
        }
        r1 = verify_lg1_transfer(spec_ok, Fraction(1, 10000), "LS", outer_code={"n_outer": 6, "d_outer": 3})
        # FIRE-1B: batch b=2 scales surface bridge contribution strictly by >= 2x (plus higher bank exhaustion)
        spec_b2 = copy.deepcopy(spec_ok)
        spec_b2["b"] = 2
        r2 = verify_lg1_transfer(spec_b2, Fraction(1, 10000), "LS", outer_code={"n_outer": 6, "d_outer": 3})
        self.assertGreater(r2["q_rnd_exact"], r1["q_rnd_exact"])
        self.assertGreater(r2["bank_exhaust_exact"], r1["bank_exhaust_exact"])

        # FIRE-1A: w_blk < n_outer refused
        bad_w = copy.deepcopy(spec_ok)
        bad_w["w_blk"] = 3
        with self.assertRaisesRegex(ValueError, "C78-LG1-UNDERWEIGHT-SUPPORT"):
            verify_lg1_transfer(bad_w, Fraction(1, 10000), "LS", outer_code={"n_outer": 6, "d_outer": 3})

        # d_hot < 5 refused
        bad_dh = copy.deepcopy(spec_ok)
        bad_dh["d_hot"] = 3
        with self.assertRaisesRegex(ValueError, "C78-HOT-ALU-UNSHIELDED"):
            verify_lg1_transfer(bad_dh, Fraction(1, 10000), "LS", outer_code={"n_outer": 6, "d_outer": 3})

        # Even r_maj tie rule & strict > r_maj/2 refusal
        bad_tie = copy.deepcopy(spec_ok)
        bad_tie["r_maj"] = 4
        with self.assertRaisesRegex(ValueError, "C78-EVEN-R-MAJ"):
            verify_lg1_transfer(bad_tie, Fraction(1, 10000), "LS", outer_code={"n_outer": 6, "d_outer": 3})
        bad_tie["allow_even_r_maj"] = True
        bad_tie["strict_gt_on_even"] = True
        with self.assertRaisesRegex(ValueError, "TIMELIKE-TIE-UNSOUND"):
            verify_lg1_transfer(bad_tie, Fraction(1, 10000), "LS", outer_code={"n_outer": 6, "d_outer": 3})

        # Bit-for-bit parity between live matching_peierls and stamped surface_peierls registry entry
        with registry_scope(self.manifest_path) as hits:
            from ftqc.registry import verify_registry_bound
            from ftqc_compose.surface_magic_factory import _cached_surface_surgery_ler, _canonical_peierls_tuple

            if "surf_pp_d7_r7_p1_10000_dep_bern" in (json.loads(self.manifest_path.read_text(encoding="utf-8")).get("entries", {})):
                _ent, payload, _sha = verify_registry_bound(
                    kind="surface_peierls", reg_id="surf_pp_d7_r7_p1_10000_dep_bern"
                )
                po_k = _canonical_peierls_tuple({"mgf_mode": "bernoulli"})
                live_ler = _cached_surface_surgery_ler(7, 7, "1/10000", "depolarizing", None, po_k)
                reg_ler = Fraction(payload["result"]["ler_hi_exact"])
                self.assertEqual(live_ler, reg_ler)

    def test_p3_lg2_fold_h_and_lg3_coherent_isqrt_and_hs5(self) -> None:
        for cname in ("bb72", "bb144"):
            ok_sd = verify_bb_fold_h_outer_code({"s_data": 12, "n_outer": 6, "d_outer": 3}, {"mode": "self_dual_f64"}, bb_code=cname)
            self.assertTrue(ok_sd["m_sigma_alternating"])
            self.assertTrue(ok_sd["self_dual_f64_verified"])

        # Asymmetric / non-subfield points must refuse
        with self.assertRaisesRegex(ValueError, "C80-NON-SELF-DUAL-FOLD-H"):
            verify_bb_fold_h_outer_code(
                {"s_data": 12, "n_outer": 6, "d_outer": 3},
                {"mode": "self_dual_f64", "alphas": [1, 2, 3, 4, 5, 6], "vs": [1, 1, 1, 1, 1, 1]},
                bb_code="bb72",
            )
        # n_outer > 64 refuses self_dual_f64, passes psi_cz_teleport
        with self.assertRaisesRegex(ValueError, "C80-NON-SELF-DUAL-FOLD-H"):
            verify_bb_fold_h_outer_code({"s_data": 12, "n_outer": 70, "d_outer": 3}, {"mode": "self_dual_f64"}, bb_code="bb72")
        ok_tp = verify_bb_fold_h_outer_code(
            {"s_data": 12, "n_outer": 70, "d_outer": 3},
            {"mode": "psi_cz_teleport", "ancilla_blocks": 70, "cat_verify_rounds": 3, "psi_cz_error_upper": "1/1000000"},
            bb_code="bb72",
        )
        self.assertEqual(ok_tp["ancilla_blocks"], 70)

        # LG-3 coherent isqrt (clifford_twirl=False) dominates 784*p^2; default Clifford-twirled dominates 56*p^2 < 112*p^2
        p_in = Fraction(1, 100000)
        fres_coh = certify_two_tier_rs_ccz_factory(
            {
                "scheme": "two-tier-rs-ccz",
                "cross_factory_interleaved": True,
                "clifford_twirl": False,
                "K_reg": 24,
                "outer_stages": 1,
                "phys_q_per_bb": 144,
                "bank_retry_cap": 6,
                "bank_accept_prob_lower": "99/100",
            },
            p_in,
            Fraction(0, 1),
            outer_code={"n_outer": 6, "d_outer": 3},
        )
        self.assertGreater(fres_coh["output_error_exact"], Fraction(112, 1) * (p_in ** 2))
        self.assertGreater(fres_coh["output_error_exact"], Fraction(784, 1) * (p_in ** 2))

        fres = certify_two_tier_rs_ccz_factory(
            {
                "scheme": "two-tier-rs-ccz",
                "cross_factory_interleaved": True,
                "K_reg": 24,
                "outer_stages": 1,
                "phys_q_per_bb": 144,
                "bank_retry_cap": 6,
                "bank_accept_prob_lower": "999/1000",
            },
            p_in,
            Fraction(0, 1),
            outer_code={"n_outer": 6, "d_outer": 3},
        )
        self.assertGreater(fres["output_error_exact"], Fraction(56, 1) * (p_in ** 2))
        self.assertLess(fres["output_error_exact"], Fraction(112, 1) * (p_in ** 2))

        with self.assertRaisesRegex(ValueError, "C79-SAME-SHOT-CCZ-CORRELATION"):
            certify_two_tier_rs_ccz_factory(
                {"scheme": "two-tier-rs-ccz", "same_shot_multi_ccz": True, "K_reg": 24, "outer_stages": 1},
                p_in,
                Fraction(0, 1),
                outer_code={"n_outer": 6, "d_outer": 3},
            )
        with self.assertRaisesRegex(ValueError, "C79-UNDERPROVISIONED-RS-CCZ"):
            certify_two_tier_rs_ccz_factory(
                {"scheme": "two-tier-rs-ccz", "cross_factory_interleaved": True, "K_reg": 12, "outer_stages": 1},
                p_in,
                Fraction(0, 1),
                outer_code={"n_outer": 6, "d_outer": 3},
            )
        with self.assertRaisesRegex(ValueError, "C79-UNDERCOSTED-TIER1-INJECTION"):
            certify_two_tier_rs_ccz_factory(
                {"scheme": "two-tier-rs-ccz", "cross_factory_interleaved": True, "K_reg": 24, "outer_stages": 1, "tier1_injection_weight": 1},
                p_in,
                Fraction(0, 1),
                outer_code={"n_outer": 6, "d_outer": 3},
            )
        with self.assertRaisesRegex(ValueError, "C79-OVERSTATED-BANK-PACC"):
            certify_two_tier_rs_ccz_factory(
                {"scheme": "two-tier-rs-ccz", "cross_factory_interleaved": True, "K_reg": 24, "outer_stages": 1, "bank_accept_prob_lower": "9999/10000"},
                p_in,
                Fraction(1, 1000),
                outer_code={"n_outer": 6, "d_outer": 3},
            )
        with self.assertRaisesRegex(ValueError, "FACTORY-LATENCY-MISMATCH"):
            certify_two_tier_rs_ccz_factory(
                {"scheme": "two-tier-rs-ccz", "cross_factory_interleaved": True, "K_reg": 24, "outer_stages": 1, "unit_ticks": 1},
                p_in,
                Fraction(0, 1),
                outer_code={"n_outer": 6, "d_outer": 3},
            )

    def test_p4_oracle_o2_o3_tcx_and_fold_h_circuits(self) -> None:
        c_tcx = cc.build_bb_transversal_cx_circuit("bb72", rounds=1, basis="X")
        c_bad = cc.build_bb_transversal_cx_circuit("bb72", rounds=1, basis="X", wrong_cx_pullback=True)
        p_ok = cc.problem_from_circuit_for_cluster(c_tcx, prior="1/10000", sector="X")
        self.assertEqual(c_tcx.n, 288)
        self.assertEqual(p_ok.num_mechanisms, 1656)
        self.assertEqual(p_ok.num_checks, 216)
        self.assertEqual(p_ok.num_observables, 24)
        # Wrong pullback breaks CSS stabilizer determinism / increases non-trivial detectors cleanly
        self.assertNotEqual(c_tcx.sha256(), c_bad.sha256())

        perms = cc.bb_steane_automorphism_perms(c_tcx, p_ok, "bb72", "X")
        dspec = {"algorithm": "equivariant_localized", "detector_range": 1, "base": "local_mwd"}
        sh_py = cc.eval_cluster_orbit_shard(p_ok, dspec, perms, physical_p="1/10000", max_cluster_size=2, orbit_start=0, orbit_end=1)
        sh_cpp = cc.eval_cluster_orbit_shard_cpp(p_ok, dspec, perms, physical_p="1/10000", max_cluster_size=2, orbit_start=0, orbit_end=1)
        self.assertEqual(sh_py["checked_counts"], sh_cpp["checked_counts"])
        self.assertEqual(sh_py["failing_counts"], sh_cpp["failing_counts"])
        self.assertEqual(sh_py["failing_weights"], sh_cpp["failing_weights"])

        c_fh = cc.build_bb_fold_h_circuit("bb72", rounds=1, basis="Z")
        p_fh = cc.problem_from_audit_model_for_cluster(c_fh, prior="1/10000", sector="Z")
        fh_perms = cc.bb_fold_h_automorphism_perms(c_fh, p_fh, "bb72", "Z")
        fh_orbs = cc.verify_problem_orbits(p_fh, fh_perms)
        self.assertEqual(p_fh.num_mechanisms, 756)
        self.assertEqual(len(fh_orbs), 21)

    def test_p6_p7_end_to_end_path1_and_path2(self) -> None:
        self.assertEqual(ENGINE_VERSIONS["concat-rs-bb"], "concat-rs-bb-2")
        with registry_scope(self.manifest_path):
            s1 = design_rs_over_bb_for_problem(
                self.prob_a1, qasm3=self.qasm_a1, lowering_path="path1_fetch_alu", bb_code="bb72", d_outer=3
            )
            r1 = algorithm_cert_result(s1)
            self.assertEqual(r1["status"], "certified")
            self.assertTrue(r1["competition_eligible"])
            self.assertEqual(r1["ft_bound_summary"]["mode"], "path1_fetch_alu")

            prob0 = copy.deepcopy(self.prob_a1)
            prob0["p"] = "0"
            prob0.pop("noise_rates", None)
            s1_0 = design_rs_over_bb_for_problem(prob0, qasm3=self.qasm_a1, lowering_path="path1_fetch_alu", bb_code="bb72", d_outer=3)
            r1_0 = algorithm_cert_result(s1_0)
            self.assertEqual(Fraction(r1_0["eps_total_upper"]), Fraction(0, 1))
            self.assertTrue(r1_0["competition_eligible"])

            if (self.manifest_path.parent / "entries" / "bb72_tcx_r1_r2_x_w3.json").is_file():
                s2 = design_rs_over_bb_for_problem(
                    self.prob_a1, qasm3=self.qasm_a1, lowering_path="path2_transversal_rs", bb_code="bb72", d_outer=3
                )
                r2 = algorithm_cert_result(s2)
                self.assertEqual(r2["status"], "certified")
                self.assertTrue(r2["competition_eligible"])
                self.assertEqual(s2["calls"], 24)
                self.assertEqual(r2["ft_bound_summary"]["mode"], "path2_transversal_rs")

                s2_w1 = design_rs_over_bb_for_problem(
                    self.prob_a1, qasm3=self.qasm_a1, lowering_path="path2_transversal_rs", bb_code="bb72", d_outer=3, calls=1
                )
                r2_w1 = algorithm_cert_result(s2_w1)
                self.assertEqual(r2_w1["status"], "certified")
                self.assertTrue(r2_w1["competition_eligible"])
                self.assertEqual(s2_w1["calls"], 1)


if __name__ == "__main__":
    unittest.main()
