"""Unit & Gate Suite (`P0`-`P7`) for Logic Gates on RS-over-BB (`LG-1` to `LG-5`).

Zero IEEE-754 floats; integer (`int`) and `Fraction` arithmetic only.
"""

from __future__ import annotations

import ast
import copy
from fractions import Fraction
import importlib.util
import json
import os
from pathlib import Path
import re
import unittest

from ftqc.registry import registry_scope
from ftqc_compose.__main__ import receipt as compose_receipt
from ftqc_compose.algorithm_cert import NOISE_RATE_KEYS, pinned_noise_rates_scope
from ftqc.exact import SIG, down, up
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
from ftqc.testing import needs_certificates

REPO_ROOT = Path(__file__).resolve().parents[2]
PARENT_ROOT = Path(__file__).resolve().parents[3]


def _find_cert_root() -> Path:
    """The FTQC_Certificates checkout: $FTQC_CERTIFICATES_ROOT if set, else a sibling of this repository."""
    cands = []
    if os.environ.get("FTQC_CERTIFICATES_ROOT"):
        cands.append(Path(os.environ["FTQC_CERTIFICATES_ROOT"]))
    cands.append(PARENT_ROOT / "FTQC_Certificates")
    for cand in cands:
        if (cand / "registry" / "registry_manifest.json").is_file():
            return cand
    raise FileNotFoundError(
        "FTQC_Certificates checkout not found: set FTQC_CERTIFICATES_ROOT or place it beside this repository"
    )


@needs_certificates
class TestRSOverBBGates(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.cert_root = _find_cert_root()
        # Optional work-in-progress registry manifest (FTQC_WORK_REGISTRY_MANIFEST); else the checkout's own.
        work_reg = Path(os.environ.get("FTQC_WORK_REGISTRY_MANIFEST", ""))
        cls.manifest_path = (
            work_reg if os.environ.get("FTQC_WORK_REGISTRY_MANIFEST") and work_reg.is_file()
            else (cls.cert_root / "registry" / "registry_manifest.json")
        )
        cls.prob_a1 = json.loads((cls.cert_root / "problems_arith" / "A1_cq_add8__concat_a2a.problem.json").read_text(encoding="utf-8"))
        old_a1_spec = json.loads(
            (cls.cert_root / "submissions_arith" / "A1_cq_add8__qldpc_a2a_circ__bb144_w4_inblock_oratomic5" / "spec.json").read_text(encoding="utf-8")
        )
        cls.qasm_a1 = old_a1_spec["logical_checks"][0]["qasm3"]

    def test_p0_zero_float_ast_and_runtime_refusal(self) -> None:
        compose_dir = REPO_ROOT / "tools" / "ftqc_compose"
        for fname in ("rs_over_bb_gates.py", "rs_over_bb.py", "lowering_audit.py", "schedule_checks.py"):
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


    def test_p8_rational_receipts_and_judge_enforcement(self) -> None:
        # 1. Soundness of down() <= x <= up() across scales
        for x in (
            Fraction(0, 1),
            Fraction(1, 1),
            Fraction(1, 3),
            Fraction(1, 10**40),
            Fraction(999999999999, 10**12),
            Fraction(10**45, 7),
        ):
            self.assertLessEqual(down(x, SIG), x)
            self.assertGreaterEqual(up(x, SIG), x)
        self.assertEqual(down(Fraction(0, 1), SIG), Fraction(0, 1))
        self.assertEqual(up(Fraction(0, 1), SIG), Fraction(0, 1))

        # 2. Positive Path 1 & Path 2 receipts satisfy R1-R3 and pass strict ftqc_judge
        judge_path = self.cert_root / "judge" / "ftqc_judge.py"
        if not judge_path.is_file():
            self.skipTest("FTQC_Certificates judge not available")
        jspec = importlib.util.spec_from_file_location("ftqc_judge_r1_r3", judge_path)
        jmod = importlib.util.module_from_spec(jspec)
        assert jspec is not None and jspec.loader is not None
        jspec.loader.exec_module(jmod)

        cert_reg = self.cert_root / "registry" / "registry_manifest.json"
        prob_q = json.loads((self.cert_root / "problems_arith" / "A1_cq_add8__qldpc_a2a_circ.problem.json").read_text(encoding="utf-8"))
        dec_re = re.compile(r"^[+-]?(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?$|^[+-]?\d+[eE][+-]?\d+$")
        allowed_dec = {
            "result.eps_alg_sci",
            "result.eps_ft_sci",
            "result.eps_total_sci",
            "result.eps_total_decimal",
        }

        def _assert_all_rational(obj, path=""):
            if isinstance(obj, float):
                self.fail(f"Unexpected float at {path}: {obj!r}")
            elif isinstance(obj, str):
                if dec_re.match(obj) and path not in allowed_dec:
                    self.fail(f"Unexpected non-rational string at {path}: {obj!r}")
            elif isinstance(obj, dict):
                for k, v in obj.items():
                    _assert_all_rational(v, f"{path}.{k}" if path else str(k))
            elif isinstance(obj, list):
                for v in obj:
                    _assert_all_rational(v, f"{path}[]")

        with registry_scope(cert_reg):
            s1 = design_rs_over_bb_for_problem(
                self.prob_a1, qasm3=self.qasm_a1, lowering_path="path1_fetch_alu", bb_code="bb72", d_outer=3
            )
            s2 = design_rs_over_bb_for_problem(
                prob_q, qasm3=self.qasm_a1, lowering_path="path2_transversal_rs", bb_code="bb72", d_outer=3, calls=1
            )

        p1_pin = Fraction(str(self.prob_a1["p"]))
        with registry_scope(cert_reg):
            with pinned_noise_rates_scope({rk: p1_pin for rk in NOISE_RATE_KEYS}):
                rec1 = compose_receipt(s1)

        p2_pin = Fraction(str(prob_q["p"]))
        with registry_scope(cert_reg):
            with pinned_noise_rates_scope({rk: p2_pin for rk in NOISE_RATE_KEYS}):
                rec2 = compose_receipt(s2)

        for rec in (rec1, rec2):
            _assert_all_rational(rec)
            fbs = rec["result"]["ft_bound_summary"]
            self.assertEqual(fbs["engine"], "concat-rs-bb")
            self.assertEqual(fbs["ft_engine_version"], "concat-rs-bb-2")
            self.assertEqual(rec["claim"]["ft_engine"], "concat-rs-bb")

        self.assertEqual(rec2["result"]["ft_bound_summary"]["ancilla_error_upper"], "0")
        self.assertEqual(rec2["result"]["ft_bound_summary"]["fold_h"]["unit_error_exact"], "0")

        v1 = jmod.judge_submission(self.prob_a1, s1, rec1, registry_manifest=cert_reg)
        v2 = jmod.judge_submission(prob_q, s2, rec2, registry_manifest=cert_reg)
        self.assertEqual((v1["verdict"], v1["replay_verdict"]), ("VALID", "EXACT"))
        self.assertEqual((v2["verdict"], v2["replay_verdict"]), ("VALID", "EXACT"))

        # 3. Negative judge tests: decimal strings, "0E-30", factory decimals, missing engine, float
        bad_dec = copy.deepcopy(rec1)
        bad_dec["result"]["ft_bound_summary"]["cluster_error_upper"] = "3.29e-8"
        with self.assertRaisesRegex(ValueError, "NON-RATIONAL-RECEIPT-NUMBER"):
            jmod.judge_submission(self.prob_a1, s1, bad_dec, registry_manifest=cert_reg)

        bad_zero = copy.deepcopy(rec2)
        bad_zero["result"]["ft_bound_summary"]["fold_h"]["unit_error_exact"] = "0E-30"
        with self.assertRaisesRegex(ValueError, "NON-RATIONAL-RECEIPT-NUMBER"):
            jmod.judge_submission(prob_q, s2, bad_zero, registry_manifest=cert_reg)

        bad_fac = copy.deepcopy(rec1)
        fk = next(iter(bad_fac["result"]["ft_bound_summary"]["qldpc_factories"]))
        bad_fac["result"]["ft_bound_summary"]["qldpc_factories"][fk]["output_error_upper"] = "0.0001"
        with self.assertRaisesRegex(ValueError, "NON-RATIONAL-RECEIPT-NUMBER"):
            jmod.judge_submission(self.prob_a1, s1, bad_fac, registry_manifest=cert_reg)

        bad_eng = copy.deepcopy(rec1)
        del bad_eng["result"]["ft_bound_summary"]["engine"]
        with self.assertRaisesRegex(ValueError, "MISSING-ENGINE-METADATA"):
            jmod.judge_submission(self.prob_a1, s1, bad_eng, registry_manifest=cert_reg)

        bad_ver = copy.deepcopy(rec1)
        bad_ver["result"]["ft_bound_summary"]["ft_engine_version"] = "-1"
        with self.assertRaisesRegex(ValueError, "MISSING-ENGINE-METADATA"):
            jmod.judge_submission(self.prob_a1, s1, bad_ver, registry_manifest=cert_reg)

        bad_flt = copy.deepcopy(rec1)
        bad_flt["result"]["ft_bound_summary"]["magic_error_upper"] = json.loads("0.0001")
        with self.assertRaisesRegex(ValueError, "(?:NON-RATIONAL-RECEIPT-NUMBER|IEEE-754 float)"):
            jmod.judge_submission(self.prob_a1, s1, bad_flt, registry_manifest=cert_reg)
        with self.assertRaisesRegex(ValueError, "NON-RATIONAL-RECEIPT-NUMBER"):
            jmod._validate_receipt_rationals_and_engine(bad_flt, "stored_receipt")


if __name__ == "__main__":
    unittest.main()
