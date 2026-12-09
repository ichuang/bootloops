"""Zero-float P0-P8 planted-truth, soundness, and adversarial tests for `ftqc_uhr_gadgets`.

Covers Theorems T1, T2, T3, hook integrations across `ftqc_decoders` and `ftqc_compose`,
and fail-closed rejections under strict `ftqc_algo_cert-4`.
Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

import ast
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import unittest

TOOLS_DIR = Path(__file__).resolve().parents[1]
if str(TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(TOOLS_DIR))

import ftqc_uhr_gadgets as uhr  # noqa: E402
from ftqc.registry import registry_scope  # noqa: E402
from ftqc_codes import codes as fc_codes, gf2 as fc_gf2  # noqa: E402
from ftqc_compose.__main__ import receipt as compose_receipt  # noqa: E402
from ftqc_compose.algorithm_cert import algorithm_cert_result  # noqa: E402
from ftqc_compose.qldpc_magic_factories import (  # noqa: E402
    bb_two_block_automorphism_perms,
    build_two_block_transversal_cnot_circuit,
    certify_qldpc_transversal_cnot_distill,
    stage0_seed_contract,
    two_block_automorphism_perms as compose_two_block_aut_perms,
)
from ftqc_compose.rs_over_bb_gates import verify_bb_fold_h_outer_code  # noqa: E402
from ftqc_decoders.cluster_cert import (  # noqa: E402
    RefusalError,
    build_qldpc_memory_circuit,
    certify_cluster_peierls,
    problem_from_circuit_for_cluster,
)
from ftqc_decoders.decimal_bounds import parse_exact_probability  # noqa: E402
from ftqc_decoders.dem import DecodingProblem  # noqa: E402


BANNED_PRNG_ATTRS = frozenset(
    {"random", "uniform", "gauss", "normalvariate", "expovariate", "betavariate", "triangular"}
)


def _canon_json_bytes(obj: object) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")


def _build_temp_uhr_registry(root: Path, *, p_str: str = "1/100000") -> tuple[Path, dict[str, dict[str, str]]]:
    """Create fast deterministic `r_cert=1, detector_range=1` registry fixtures for v4 end-to-end tests."""
    (root.joinpath("entries")).mkdir(parents=True, exist_ok=True)
    dec_cg = {"algorithm": "cluster_grow", "detector_range": 1}
    dec_eq = {"algorithm": "equivariant_localized", "base": dec_cg, "detector_range": 1}
    manifest_entries: dict[str, dict] = {}
    info: dict[str, dict[str, str]] = {}

    specs = [
        ("pp104_mem_x", "pp104", "X", "static", "memory", 18, 1),
        ("pp104_mem_z", "pp104", "Z", "static", "memory", 18, 1),
        ("bb18_cnot2_x", "bb18", "X", "circuit", "two_block_cnot", 21, 1),
        ("bb18_cnot2_z", "bb18", "Z", "circuit", "two_block_cnot", 21, 1),
        ("bb18_mem_x", "bb18", "X", "static", "memory", 20, 2),
        ("bb18_mem_z", "bb18", "Z", "static", "memory", 20, 2),
    ]
    for eid, cname, sec, scope, kind, wticks, max_w in specs:
        if kind == "two_block_cnot":
            sched_use = "group_lp"
            circ, nticks = build_two_block_transversal_cnot_circuit(cname, rounds=2, basis=sec, schedule=sched_use)
            prob = problem_from_circuit_for_cluster(circ, prior=p_str, sector=sec)
            perms = compose_two_block_aut_perms(circ, prob, cname, sec)
            cert = certify_cluster_peierls(
                prob,
                dec_eq,
                p_str,
                max_cluster_size=max_w,
                noise="depolarizing",
                permutations=perms,
                use_orbits=True,
            )
            wticks = nticks
        else:
            cobj = fc_codes.load(cname)
            prob = DecodingProblem.from_css_code(cobj, sector=sec, prior=p_str)
            cert = certify_cluster_peierls(prob, dec_cg, p_str, max_cluster_size=max_w, noise="depolarizing")
            sched_use = "static"
        cert["window_ticks"] = wticks
        cert["sector"] = sec
        fname = f"entries/{eid}.json"
        payload = {"noise": "depolarizing", "result": cert}
        raw = json.dumps(payload, sort_keys=True, indent=2).encode("utf-8")
        root.joinpath(fname).write_bytes(raw)
        sha = hashlib.sha256(raw).hexdigest()
        info[eid] = {"id": eid, "sha256": sha, "window_ticks": str(wticks)}
        manifest_entries[eid] = {
            "kind": "cluster_cert",
            "path": fname,
            "sha256": sha,
            "noise": "depolarizing",
            "model_scope": scope,
            "window_ticks": wticks,
            "qldpc_study": {
                "code": cname,
                "model_scope": scope,
                "sector": sec,
                "rounds": 2,
                "schedule": sched_use,
                "circuit_kind": kind,
                "physical_p": p_str,
            },
        }

    # Add a native magic_factory registry entry (for inner_ccz_registry_id tests)
    gprw_fac = uhr.certify_uhr_native_ccz_factory(
        {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": p_str},
        window_ler_x=Fraction(1, 100000),
        window_ler_z=Fraction(1, 100000),
        t_cl_x=1,
        t_cl_z=1,
        window_ticks_x=20,
        window_ticks_z=20,
    )
    f_fname = "entries/gprw64_fac.json"
    f_pay = {"noise": "depolarizing", "result": gprw_fac}
    f_raw = json.dumps(f_pay, sort_keys=True, indent=2).encode("utf-8")
    root.joinpath(f_fname).write_bytes(f_raw)
    f_sha = hashlib.sha256(f_raw).hexdigest()
    info["gprw64_fac"] = {"id": "gprw64_fac", "sha256": f_sha}
    manifest_entries["gprw64_fac"] = {
        "kind": "magic_factory",
        "code": "gprw_64_6_4_css",
        "path": f_fname,
        "sha256": f_sha,
        "physical_p": p_str,
        "noise": "depolarizing",
    }

    man_path = root.joinpath("manifest.json")
    manifest = {"schema": "ftqc_registry-1", "entries": manifest_entries}
    man_path.write_bytes(_canon_json_bytes(manifest))
    return man_path, info


class UhrGadgetsTests(unittest.TestCase):
    """P0-P8 planted-truth & adversarial verification suite for `ftqc_uhr_gadgets`."""

    @classmethod
    def setUpClass(cls) -> None:
        try:
            _soft, hard = resource.getrlimit(resource.RLIMIT_AS)
            limit = 4 * 1024 * 1024 * 1024
            if hard == resource.RLIM_INFINITY or hard >= limit:
                resource.setrlimit(resource.RLIMIT_AS, (limit, hard))
        except (ValueError, OSError):
            pass

    def test_ast_zero_float_zero_div_all_modules(self) -> None:
        pkg_dir = Path(__file__).resolve().parent
        py_files = sorted(pkg_dir.glob("*.py"))
        self.assertGreaterEqual(len(py_files), 8)
        for pyf in py_files:
            tree = ast.parse(pyf.read_text(encoding="utf-8"), filename=str(pyf))
            for node in ast.walk(tree):
                if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                    self.fail(f"Forbidden IEEE-754 float constant {node.value!r} in {pyf.name}:{node.lineno}")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                    self.fail(f"Forbidden float()/complex() call in {pyf.name}:{node.lineno}")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute) and node.func.attr in BANNED_PRNG_ATTRS:
                    self.fail(f"Forbidden float PRNG call .{node.func.attr}() in {pyf.name}:{node.lineno}")
                if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Div):
                    self.fail(f"Forbidden ast.Div (/) operator in {pyf.name}:{node.lineno}")

    def test_p0_identity_and_edge_controls(self) -> None:
        p_acc, sym_err = uhr.uhr_rs_stoch_step_exact(Fraction(0, 1), Fraction(0, 1), 6)
        self.assertEqual(p_acc, Fraction(1, 1))
        self.assertEqual(sym_err, Fraction(0, 1))

        f0 = uhr.certify_uhr_two_tier_rs_ccz_factory(
            {"scheme": "uhr-two-tier-rs-ccz", "K_reg": 30, "outer_stages": 1, "delivery_mode": "unpack_to_inner_uhr"},
            Fraction(0, 1),
            Fraction(0, 1),
            outer_code={"n_outer": 5, "d_outer": 3},
            k_in=30,
        )
        self.assertEqual(f0["output_error_exact"], Fraction(0, 1))

        c0 = uhr.verify_uhr_convolved_injection(
            "pp104",
            {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
            single_program=(0,),
            physical_p="0",
        )
        self.assertEqual(c0["r_in_upper"], "0")

        g0 = uhr.certify_uhr_native_ccz_factory(
            {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": "0"},
            window_ler_x="0",
            window_ler_z="0",
            t_cl_x=0,
            t_cl_z=0,
            window_ticks_x=10,
            window_ticks_z=10,
        )
        self.assertEqual(g0["output_error_exact"], "0/1")

    def test_p1_monotonicity_and_scaling(self) -> None:
        a1, e1 = uhr.uhr_rs_stoch_step_exact(Fraction(1, 1000), Fraction(1, 10000), 6)
        a2, e2 = uhr.uhr_rs_stoch_step_exact(Fraction(2, 1000), Fraction(1, 10000), 6)
        a3, e3 = uhr.uhr_rs_stoch_step_exact(Fraction(1, 1000), Fraction(3, 10000), 6)
        self.assertLess(a2, a1)
        self.assertGreater(e2, e1)
        self.assertLess(a3, a1)
        self.assertGreater(e3, e1)

        base_spec = {
            "scheme": "uhr-two-tier-rs-ccz",
            "K_reg": 30,
            "outer_stages": 1,
            "bank_accept_prob_lower": "9/10",
            "phys_q_per_blk": 182,
            "t_tcx": 25,
            "t_mem": 20,
        }
        fd = uhr.certify_uhr_two_tier_rs_ccz_factory(
            {**base_spec, "delivery_mode": "direct_outer_rs"},
            Fraction(1, 10000),
            Fraction(1, 100000),
            outer_code={"n_outer": 5, "d_outer": 3},
            k_in=30,
            p_mem_blk=Fraction(1, 100000),
        )
        fu = uhr.certify_uhr_two_tier_rs_ccz_factory(
            {**base_spec, "delivery_mode": "unpack_to_inner_uhr", "eps_unenc": "1/10000"},
            Fraction(1, 10000),
            Fraction(1, 100000),
            outer_code={"n_outer": 5, "d_outer": 3},
            k_in=30,
            p_mem_blk=Fraction(1, 100000),
        )
        self.assertGreater(fu["output_error_exact"], fd["output_error_exact"])
        self.assertGreater(fu["unpack_error_exact"], Fraction(0, 1))

        # Staged Stage-2 prep at p > 0 strictly charges idle memory across Stage 2
        s_unstaged = certify_qldpc_transversal_cnot_distill(
            {"preset": "bh_14_to_cube_8", "physical_p": "1/100000", "noise": "depolarizing", "stage2_staged_prep": False},
            cnot2_ler_exact="1/10000000",
            mem_ler_exact="1/1000000",
            block_n=182,
            block_k=30,
            cnot2_ticks=25,
            mem_ticks=11,
        )
        s_staged = certify_qldpc_transversal_cnot_distill(
            {"preset": "bh_14_to_cube_8", "physical_p": "1/100000", "noise": "depolarizing", "stage2_staged_prep": True},
            cnot2_ler_exact="1/10000000",
            mem_ler_exact="1/1000000",
            block_n=182,
            block_k=30,
            cnot2_ticks=25,
            mem_ticks=11,
        )
        self.assertGreater(
            Fraction(s_staged["output_error_exact"]),
            Fraction(s_unstaged["output_error_exact"]),
        )

    def test_p2_known_identities_and_cross_checks(self) -> None:
        # BB18 two-block automorphisms must match legacy BB routine identically
        for sec in ("X", "Z"):
            c18, _ = build_two_block_transversal_cnot_circuit("bb18", rounds=2, basis=sec, schedule="group_lp")
            p18 = problem_from_circuit_for_cluster(c18, prior="1/1000", sector=sec)
            g_new = uhr.two_block_automorphism_perms(c18, p18, "bb18", sec)
            g_old = bb_two_block_automorphism_perms(c18, p18, "bb18", sec)
            self.assertEqual(g_new, g_old)

        # Interleaved PP104 compresses memory ticks from 38 to 24 (CNOT ticks 16 -> 9) and 2-block CNOT to 25
        c_std = build_qldpc_memory_circuit("pp104", rounds=2, basis="Z", schedule="group_lp_uhr")
        c_fast = build_qldpc_memory_circuit("pp104", rounds=2, basis="Z", schedule="group_lp_uhr_fast")
        self.assertEqual(len(c_std.ticks), 38)
        self.assertEqual(len(c_fast.ticks), 24)
        self.assertLess(len(c_fast.ticks), len(c_std.ticks))

        c_fast_2blk, ticks_2blk = build_two_block_transversal_cnot_circuit(
            "pp104", rounds=2, basis="Z", schedule="group_lp_uhr_fast"
        )
        self.assertEqual(ticks_2blk, 25)
        p_fast_2blk = problem_from_circuit_for_cluster(c_fast_2blk, prior="1/1000", sector="Z")
        perms_fast = uhr.two_block_automorphism_perms(c_fast_2blk, p_fast_2blk, "pp104", "Z")
        self.assertGreaterEqual(len(perms_fast), 1)

        # Moore/Higman checks: GQ(2,2) (J=L=3) and GQ(3,3) (J=L=4) feasible; (3,8) infeasible at n=120
        m33 = uhr.bipartite_moore_girth8_lower_bound(3, 3)
        self.assertEqual(m33["moore_bound_n"], 15)
        self.assertTrue(m33["higman_gq_feasible"])
        m38 = uhr.bipartite_moore_girth8_lower_bound(3, 8)
        self.assertEqual(m38["moore_bound_n"], 120)
        self.assertFalse(m38["higman_gq_feasible"])
        self.assertEqual(m38["min_n_strict"], 121)
        self.assertEqual(m38["min_cpm_lift_for_L"], 16)
        self.assertEqual(m38["min_cpm_n_for_L"], 128)

        # Parallel GRS (5 lanes x [5,1,3] over GF(2^6))
        pgrs = uhr.build_parallel_grs_uhr_code(30, n_outer=5, d_outer=3)
        self.assertEqual(pgrs["n_qubits"], 150)
        self.assertEqual(pgrs["k_logical"], 30)
        self.assertTrue(pgrs["css_code"].commutes())

    def test_p3_planted_truth_recovery(self) -> None:
        # Planted 4-cycle check matrix
        h4 = [0b0011, 0b0011]
        g4 = uhr.measure_bipartite_girth(h4, 4)
        self.assertTrue(g4["has_4_cycle"])
        self.assertEqual(g4["girth"], 4)

        # Planted K_{3,3} girth-6 matrix (cols 0,1,2 x rows 0,1,2 wait: 3 cols of deg 2, pairs share 1 col -> C_6)
        h6 = [0b001011, 0b010101, 0b100110]
        g6 = uhr.measure_bipartite_girth(h6, 6)
        self.assertFalse(g6["has_4_cycle"])
        self.assertTrue(g6["has_6_cycle"])
        self.assertEqual(g6["girth"], 6)

        # Planted girth-8 PP248 code
        aud248 = uhr.verify_moore_girth8_bound(fc_codes.load("pp248"), require_girth8=True)
        self.assertEqual(aud248["x_sector"]["girth"], 8)
        self.assertEqual(aud248["z_sector"]["girth"], 8)

        # Planted GPRW [[64,6,(16,4)]] depth-1 2-CCZ code
        gprw = uhr.load_gprw_64_6_4_css()
        self.assertEqual(gprw["n"], 64)
        self.assertEqual(gprw["k"], 6)
        self.assertEqual(gprw["outputs_per_batch"], 2)
        self.assertEqual(gprw["active_triples"], [[0, 1, 2], [3, 4, 5]])

    def test_p4_negative_adversarial_controls(self) -> None:
        # 1. Bad automorphism permutation refused
        c_pp, _ = build_two_block_transversal_cnot_circuit("pp104", rounds=2, basis="Z", schedule="group_lp_uhr")
        p_pp = problem_from_circuit_for_cluster(c_pp, prior="1/1000", sector="Z")
        bad_perm = list(range(104))
        bad_perm[0], bad_perm[1] = bad_perm[1], bad_perm[0]
        with self.assertRaises(RefusalError):
            uhr.two_block_automorphism_perms(c_pp, p_pp, "pp104", "Z", code_generators=[bad_perm])

        # 2. Colliding interleaved tick_plan refused
        with self.assertRaises(RefusalError) as ctx_col:
            uhr.build_interleaved_pp_round_layers(
                "pp104",
                tick_plan=[[("X", 0, 0), ("Z", 0, 0)]] + uhr.INTERLEAVED_PP_SCHEDULES["PP104"][1:],
            )
        self.assertIn("PARALLEL-TICK-COLLISION", str(ctx_col.exception))

        # 3. Non-commuting interleaved tick_plan refused by pullback verifier
        non_comm_plan = [
            [("X", 0, 0)],
            [("Z", j, b) for j in range(3) for b in (0,)] if False else [],
        ]
        # Construct valid-disjoint non-commuting PP104 plan (only X0b0 before Z0b0, rest Z before X -> single nonzero term)
        bad_plan = []
        bad_plan.append([("X", 0, 0)])
        for t in range(8):
            bad_plan.append([("Z", j, (t + j) % 8) for j in range(3)])
        for t in range(8):
            ops = [("X", i, (t + i) % 8) for i in range(3) if not (i == 0 and ((t + i) % 8) == 0)]
            if ops:
                bad_plan.append(ops)
        with self.assertRaises(RefusalError) as ctx_comm:
            uhr.build_interleaved_pp_round_layers("pp104", tick_plan=bad_plan, verify=True)
        self.assertIn("LP-CYCLE-COMMUTATION-FAILED", str(ctx_comm.exception))

        # 4. Non-unit convolution g=(0,1) refused (1+x divides x^P - 1)
        with self.assertRaises(Exception) as ctx_unit:
            stage0_seed_contract(
                {
                    "mode": "uhr_convolved_injection",
                    "code": "pp104",
                    "coupling_polys": {"f_exps_list": [[0, 1]], "g_exps_list": [[0, 1]]},
                },
                Fraction(1, 1000),
            )
        self.assertIn("NON-UNIT-CONVOLUTION-MAP", str(ctx_unit.exception))

        # 5. Dropped Z-pivot breaking Def 2 faithfulness refused (query actual sz_blocks index)
        from ftqc_codes.packet_basis import cpm_systematic_standard_form

        sf_pp = cpm_systematic_standard_form(fc_codes.load("pp104"))
        with self.assertRaises(Exception) as ctx_def2:
            uhr.verify_uhr_convolved_injection(
                "pp104",
                {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
                single_program=(0,),
                drop_sz_blocks=(sf_pp["sz_blocks"][0],),
            )
        self.assertIn("DEF2", str(ctx_def2.exception))

        # 6. Underprovisioned K_reg & uncosted unpack refused
        with self.assertRaises(ValueError) as ctx_kreg:
            uhr.certify_uhr_two_tier_rs_ccz_factory(
                {"scheme": "uhr-two-tier-rs-ccz", "K_reg": 12, "outer_stages": 1},
                Fraction(1, 10000),
                Fraction(1, 100000),
                outer_code={"n_outer": 5, "d_outer": 3},
                k_in=30,
            )
        self.assertIn("C79-UNDERPROVISIONED-RS-CCZ", str(ctx_kreg.exception))

        with self.assertRaises(ValueError) as ctx_unp:
            uhr.certify_uhr_two_tier_rs_ccz_factory(
                {
                    "scheme": "uhr-two-tier-rs-ccz",
                    "K_reg": 30,
                    "outer_stages": 1,
                    "delivery_mode": "unpack_to_inner_uhr",
                    "bank_accept_prob_lower": "9/10",
                },
                Fraction(1, 10000),
                Fraction(1, 100000),
                outer_code={"n_outer": 5, "d_outer": 3},
                k_in=30,
            )
        self.assertIn("UNCOSTED-UHR-UNPACK", str(ctx_unp.exception))

        # 7. Girth violation refused on PP104
        with self.assertRaises(ValueError) as ctx_g:
            uhr.verify_moore_girth8_bound(fc_codes.load("pp104"), require_girth8=True)
        self.assertIn("GIRTH-BOUND-VIOLATED", str(ctx_g.exception))

        # 8. Native CCZ: t_cl=0, heuristic formula, overlapping CCZ partition, and float inputs refused
        with self.assertRaises(ValueError) as ctx_tcl:
            uhr.certify_uhr_native_ccz_factory(
                {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": "1/1000"},
                window_ler_x="1/100000",
                window_ler_z="1/100000",
                t_cl_x=1,
                t_cl_z=0,
                window_ticks_x=20,
                window_ticks_z=20,
            )
        self.assertIn("INSUFFICIENT-CIRCUIT-TCL", str(ctx_tcl.exception))

        with self.assertRaises(ValueError) as ctx_heur:
            uhr.certify_uhr_native_ccz_factory(
                {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": "1/1000", "heuristic_formula": True},
                window_ler_x="1/100000",
                window_ler_z="1/100000",
                t_cl_x=1,
                t_cl_z=1,
                window_ticks_x=20,
                window_ticks_z=20,
            )
        self.assertIn("HEURISTIC-FORMULA-FORBIDDEN", str(ctx_heur.exception))

        gprw = uhr.load_gprw_64_6_4_css()
        with self.assertRaises(ValueError) as ctx_ovr:
            uhr.verify_active_ccz_partition(gprw["witness"]["logical_cubic_tensor"], (0, 1, 2), (0, 1, 2), (0, 1, 2))
        self.assertIn("COUPLED-CCZ-CROSS-TERMS", str(ctx_ovr.exception))

        with self.assertRaises(ValueError):
            uhr.certify_uhr_native_ccz_factory(
                {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": "1/1000"},
                window_ler_x=json.loads("0.0001"),  # type: ignore[arg-type]
                window_ler_z="1/100000",
                t_cl_x=1,
                t_cl_z=1,
                window_ticks_x=20,
                window_ticks_z=20,
            )

        # 9. Fold-H self_dual_f64 refused on non-BB code PP104
        with self.assertRaises(ValueError) as ctx_fh:
            verify_bb_fold_h_outer_code({"s_data": 30, "n_outer": 5, "d_outer": 3}, {"mode": "self_dual_f64"}, bb_code="pp104")
        self.assertIn("C80-NON-SELF-DUAL-FOLD-H", str(ctx_fh.exception))

    def test_p5_determinism_and_digest(self) -> None:
        from ftqc_uhr_gadgets.__main__ import run_check

        r1 = run_check()
        r2 = run_check()
        self.assertEqual(r1["sha256"], r2["sha256"])
        self.assertEqual(r1, r2)

    def test_p6_exact_bayes_conservativeness(self) -> None:
        # Check Theorem T2 Bayes upper bound dominates worst-case adversarial channel error mixing
        p_s = Fraction(1, 50)
        eta = Fraction(1, 10)
        k_out = 4
        p_acc, next_err = uhr.uhr_rs_stoch_step_exact(p_s, eta, k_out)
        # Adversarial channel mixes an error event of weight eta ONLY onto accepted runs:
        # true P(bad_j & accept) <= p_fail_sym_raw * (1 - p_s)^{8*(k_out-1)} + eta, P(accept) >= p_acc
        p_sym_ideal = (Fraction(1, 1) - p_s) ** 8
        self.assertEqual(p_acc, (p_sym_ideal ** k_out) - eta)
        # Crucially, eta contributes >= eta / p_acc > eta (which legacy un-divided + cliff_stage missed!)
        self.assertGreater(next_err, eta)
        self.assertGreater(next_err, Fraction(eta.numerator * p_acc.denominator, eta.denominator * p_acc.numerator))

    def test_p7_end_to_end_v4_algorithm_cert(self) -> None:
        from ftqc_compose.test_depth_and_factory_controls import _A1_PROBLEM_SPEC, _QASM_A1_CQ_ADD8

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            man_path, reg_info = _build_temp_uhr_registry(td_path.joinpath("reg"), p_str="1/100000")
            with registry_scope(man_path):
                base_logic = [
                    {
                        "kind": "qasm3-arith",
                        "name": "a1_cq_add8",
                        "qasm3": _QASM_A1_CQ_ADD8,
                        "problem_spec": dict(_A1_PROBLEM_SPEC),
                    }
                ]
                tau_op = 25
                delta_lat = 10
                t_fac = 10000
                t_act = 7 * tau_op + 6 * (1 + delta_lat)  # 175 + 66 = 241 exact D_v2
                d_tot = t_fac + t_act
                deps = []
                cur_m = t_fac + 7 * tau_op
                for _ in range(6):
                    t_f = cur_m + 1 + delta_lat
                    deps.append({"t_meas": cur_m, "t_fix": t_f})
                    cur_m = t_f

                q_non_fac_g1 = 2000
                q_fac_g1 = 250000
                q_peak_g1 = q_non_fac_g1 + q_fac_g1
                n_w_g1 = 2 * ((d_tot + 17) // 18)

                # Case A: windowed-cluster-cert + uhr-transversal-cnot-distill (with uhr_convolved_injection & stage2_staged_prep)
                spec_g1 = {
                    "kind": "algorithm-cert",
                    "schema_version": 4,
                    "cert_schema": "ftqc_algo_cert-4",
                    "strict_competition": True,
                    "algorithm": "CQ-Add-8",
                    "interface": "Track-II-S",
                    "calls": 1,
                    "closed_box": True,
                    "noise_model": "IID-Dep",
                    "p": "1/100000",
                    "hardware": "Clifford+T",
                    "connectivity": "All-to-All",
                    "target_eps": "9/10",
                    "strict_less": True,
                    "intrinsic": {"mode": "exact-zero"},
                    "logical_checks": base_logic,
                    "schedule": {
                        "mode": "macro-boxes",
                        "clock_unit": "physical_ticks",
                        "Q_peak": q_peak_g1,
                        "D_ticks": d_tot,
                        "live_intervals": [[0, q_non_fac_g1, 0, d_tot, "data"]],
                        "boxes": [
                            {
                                "name": "data_warmup",
                                "kind": "idle",
                                "q_start": 0,
                                "q_end": q_non_fac_g1,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": q_non_fac_g1 * t_fac,
                            },
                            {
                                "name": "uhr_fac0",
                                "kind": "factory",
                                "q_start": q_non_fac_g1,
                                "q_end": q_peak_g1,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": q_fac_g1 * t_fac,
                                "produces": {
                                    "kind": "ccz",
                                    "deliveries": 2,
                                    "outputs_per_delivery": 4,
                                    "accept_prob_lower": "1/2",
                                    "retry_cap": 4,
                                    "retry_mode": "parallel",
                                    "unit_qubits": 30000,
                                    "unit_ticks": 4000,
                                    "batch_correlated": True,
                                    "account_rejection": True,
                                },
                            },
                            {
                                "name": "active_compute",
                                "kind": "active",
                                "q_start": 0,
                                "q_end": q_non_fac_g1,
                                "t_start": t_fac,
                                "t_end": d_tot,
                                "locations": q_non_fac_g1 * t_act,
                                "consumes": [{"kind": "ccz", "count": 7, "batch_mode": "batch"}],
                            },
                        ],
                    },
                    "lowering_map": {
                        "nonclifford_op_ticks": tau_op,
                        "reaction_latency_ticks": delta_lat,
                        "pipeline_depth": 1,
                        "pipeline_buffer_qubits": 0,
                        "contended_buffer_qubits_per_stage": 1,
                        "min_logical_depth_ticks": d_tot,
                        "live_duration_ticks": d_tot,
                        "conditional_dependencies": deps,
                        "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                        "resource_to_magic_units": {"ccz": 1},
                        "min_cluster_windows": 2 * n_w_g1,
                        "block_packing": {"required_logical_qubits": 17, "k_block": 30, "n_blocks": 2, "min_bridge_qubits": 0},
                    },
                    "ft_bound": {
                        "engine": "windowed-cluster-cert",
                        "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1},
                        "certified_cluster_terms": [
                            {"registry_id": reg_info["pp104_mem_x"]["id"], "registry_sha256": reg_info["pp104_mem_x"]["sha256"], "count": n_w_g1, "sector": "X", "window_ticks": 18},
                            {"registry_id": reg_info["pp104_mem_z"]["id"], "registry_sha256": reg_info["pp104_mem_z"]["sha256"], "count": n_w_g1, "sector": "Z", "window_ticks": 18},
                        ],
                        "consumed_resources": {"ccz": 7},
                        "qldpc_factories": {
                            "ccz": {
                                "scheme": "uhr-transversal-cnot-distill",
                                "code": "bb18",
                                "preset": "bh_14_to_cube_8",
                                "schedule": "group_lp",
                                "stage2_staged_prep": True,
                                "stage0_seed": {
                                    "mode": "uhr_convolved_injection",
                                    "code": "pp104",
                                    "coupling_polys": {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
                                    "single_program": [0],
                                },
                                "cnot2_registry_id": reg_info["bb18_cnot2_z"]["id"],
                                "cnot2_registry_sha256": reg_info["bb18_cnot2_z"]["sha256"],
                                "cnot2_registry_id_x": reg_info["bb18_cnot2_x"]["id"],
                                "cnot2_registry_sha256_x": reg_info["bb18_cnot2_x"]["sha256"],
                                "mem_registry_id_z": reg_info["bb18_mem_z"]["id"],
                                "mem_registry_sha256_z": reg_info["bb18_mem_z"]["sha256"],
                                "mem_registry_id_x": reg_info["bb18_mem_x"]["id"],
                                "mem_registry_sha256_x": reg_info["bb18_mem_x"]["sha256"],
                            }
                        },
                    },
                }
                cert_g1 = algorithm_cert_result(spec_g1)
                self.assertEqual(cert_g1["cert_schema"], "ftqc_algo_cert-4")

                # Negative A1: missing X-sector cnot2 refused
                spec_missing_x = json.loads(json.dumps(spec_g1))
                del spec_missing_x["ft_bound"]["qldpc_factories"]["ccz"]["cnot2_registry_id_x"]
                del spec_missing_x["ft_bound"]["qldpc_factories"]["ccz"]["cnot2_registry_sha256_x"]
                with self.assertRaises(ValueError) as ctx_sx:
                    algorithm_cert_result(spec_missing_x)
                self.assertIn("MISSING-SECTOR-REGISTRY", str(ctx_sx.exception))

                # Negative A2: inflated window_ticks > verified registry window_ticks refused (circuit bb18_cnot2_x wt=21 vs 40)
                spec_inf_wt = json.loads(json.dumps(spec_g1))
                spec_inf_wt["ft_bound"]["certified_cluster_terms"].append(
                    {"registry_id": reg_info["bb18_cnot2_x"]["id"], "registry_sha256": reg_info["bb18_cnot2_x"]["sha256"], "count": 1, "sector": "X", "window_ticks": 40}
                )
                with self.assertRaises(ValueError) as ctx_wt:
                    algorithm_cert_result(spec_inf_wt)
                self.assertIn("WINDOW-TICKS-INFLATED", str(ctx_wt.exception))

                # Case B: windowed-cluster-cert + uhr-native-ccz (GPRW [[64,6,(16,4)]])
                spec_g3 = json.loads(json.dumps(spec_g1))
                spec_g3["schedule"]["boxes"][1]["produces"] = {
                    "kind": "ccz",
                    "deliveries": 4,
                    "outputs_per_delivery": 2,
                    "accept_prob_lower": "1",
                    "retry_cap": 1,
                    "retry_mode": "parallel",
                    "unit_qubits": 500,
                    "unit_ticks": 100,
                    "batch_correlated": True,
                    "account_rejection": True,
                }
                spec_g3["ft_bound"]["qldpc_factories"] = {
                    "ccz": {
                        "scheme": "uhr-native-ccz",
                        "factory_kind": "gprw_64_6_4_css",
                        "window_registry_id_x": reg_info["bb18_mem_x"]["id"],
                        "window_registry_sha256_x": reg_info["bb18_mem_x"]["sha256"],
                        "window_registry_id_z": reg_info["bb18_mem_z"]["id"],
                        "window_registry_sha256_z": reg_info["bb18_mem_z"]["sha256"],
                    }
                }
                cert_g3 = algorithm_cert_result(spec_g3)
                self.assertEqual(cert_g3["cert_schema"], "ftqc_algo_cert-4")
                self.assertEqual(cert_g3["ft_bound_summary"]["qldpc_factories"]["ccz"]["outputs_per_batch"], 2)

                # Case C: concat-rs-uhr + path2_transversal_rs + uhr-two-tier-rs-ccz (with live inner_ccz_registry_id!)
                q_non_fac_g2 = 10000
                q_fac_g2 = 400000
                q_peak_g2 = q_non_fac_g2 + q_fac_g2
                n_w_g2 = 5 * ((d_tot + 18 - 1) // 18)
                spec_g2 = {
                    "kind": "algorithm-cert",
                    "schema_version": 4,
                    "cert_schema": "ftqc_algo_cert-4",
                    "strict_competition": True,
                    "algorithm": "CQ-Add-8",
                    "interface": "Track-II-S",
                    "calls": 1,
                    "closed_box": True,
                    "noise_model": "IID-Dep",
                    "p": "1/100000",
                    "hardware": "Clifford+T",
                    "connectivity": "All-to-All",
                    "target_eps": "9/10",
                    "strict_less": True,
                    "intrinsic": {"mode": "exact-zero"},
                    "logical_checks": base_logic,
                    "schedule": {
                        "mode": "macro-boxes",
                        "clock_unit": "physical_ticks",
                        "Q_peak": q_peak_g2,
                        "D_ticks": d_tot,
                        "live_intervals": [[0, q_non_fac_g2, 0, d_tot, "data"]],
                        "boxes": [
                            {
                                "name": "data_warmup",
                                "kind": "idle",
                                "q_start": 0,
                                "q_end": q_non_fac_g2,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": q_non_fac_g2 * t_fac,
                            },
                            {
                                "name": "uhr_tt_0",
                                "kind": "factory",
                                "q_start": q_non_fac_g2,
                                "q_end": q_peak_g2,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": q_fac_g2 * t_fac,
                                "produces": {
                                    "kind": "ccz",
                                    "deliveries": 7,
                                    "outputs_per_delivery": 1,
                                    "accept_prob_lower": "1/2",
                                    "retry_cap": 4,
                                    "retry_mode": "sequential",
                                    "unit_qubits": 350000,
                                    "unit_ticks": 250,
                                    "batch_correlated": True,
                                    "account_rejection": True,
                                },
                            },
                            {
                                "name": "active_compute",
                                "kind": "active",
                                "q_start": 0,
                                "q_end": q_non_fac_g2,
                                "t_start": t_fac,
                                "t_end": d_tot,
                                "locations": q_non_fac_g2 * t_act,
                                "consumes": [{"kind": "ccz", "count": 7, "batch_mode": "batch"}],
                            },
                        ],
                    },
                    "lowering_map": {
                        "nonclifford_op_ticks": tau_op,
                        "reaction_latency_ticks": delta_lat,
                        "pipeline_depth": 1,
                        "pipeline_buffer_qubits": 0,
                        "contended_buffer_qubits_per_stage": 1,
                        "min_logical_depth_ticks": d_tot,
                        "live_duration_ticks": d_tot,
                        "conditional_dependencies": deps,
                        "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                        "lowering_path": "path2_transversal_rs",
                        "min_cluster_windows": 2 * n_w_g2,
                        "resource_to_magic_units": {"ccz": 1},
                        "block_packing": {"required_logical_qubits": 17, "k_block": 30, "n_blocks": 5},
                    },
                    "ft_bound": {
                        "engine": "concat-rs-uhr",
                        "mode": "path2_transversal_rs",
                        "calls": 1,
                        "outer_code": {"s_data": 30, "n_outer": 5, "d_outer": 3},
                        "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1},
                        "logical_gate_lowering": {
                            "path": "path2_transversal_rs",
                            "bb_code": "pp104",
                            "w1_option": "2b_qalg_codewords",
                            "q_alg": 1,
                            "n_ccz_per_call": 7,
                            "n_cx_per_call": 2,
                            "n_h_per_call": 0,
                            "D_CCZ": 7,
                            "D_CX": 2,
                            "D_H": 0,
                            "T_tcx": 21,
                            "T_meas": 1,
                            "Delta_lat": 10,
                            "T_tele": 88,
                            "T_fold_h": 21,
                        },
                        "certified_cluster_terms": [
                            {"registry_id": reg_info["bb18_cnot2_x"]["id"], "registry_sha256": reg_info["bb18_cnot2_x"]["sha256"], "role": "tcx_gate", "count": 10, "sector": "X"},
                            {"registry_id": reg_info["bb18_cnot2_z"]["id"], "registry_sha256": reg_info["bb18_cnot2_z"]["sha256"], "role": "tcx_gate", "count": 10, "sector": "Z"},
                            {"registry_id": reg_info["pp104_mem_x"]["id"], "registry_sha256": reg_info["pp104_mem_x"]["sha256"], "role": "spectator_idle", "count": n_w_g2, "sector": "X", "window_ticks": 18},
                            {"registry_id": reg_info["pp104_mem_z"]["id"], "registry_sha256": reg_info["pp104_mem_z"]["sha256"], "role": "spectator_idle", "count": n_w_g2, "sector": "Z", "window_ticks": 18},
                        ],
                        "consumed_resources": {"ccz": 7},
                        "qldpc_factories": {
                            "ccz": {
                                "scheme": "uhr-two-tier-rs-ccz",
                                "K_reg": 30,
                                "outer_stages": 1,
                                "delivery_mode": "direct_outer_rs",
                                "bank_accept_prob_lower": "9/10",
                                "inner_ccz_registry_id": reg_info["gprw64_fac"]["id"],
                                "inner_ccz_registry_sha256": reg_info["gprw64_fac"]["sha256"],
                            }
                        },
                    },
                }
                rec_g2 = compose_receipt(spec_g2)
                self.assertEqual(rec_g2["claim"]["ft_engine"], "concat-rs-uhr")
                self.assertEqual(rec_g2["result"]["ft_bound_summary"]["ft_engine_version"], "concat-rs-uhr-1")

                # Negative C1: unverified inner_ccz_error_upper without registry/inner_factory refused
                spec_g2_bad = json.loads(json.dumps(spec_g2))
                del spec_g2_bad["ft_bound"]["qldpc_factories"]["ccz"]["inner_ccz_registry_id"]
                del spec_g2_bad["ft_bound"]["qldpc_factories"]["ccz"]["inner_ccz_registry_sha256"]
                spec_g2_bad["ft_bound"]["qldpc_factories"]["ccz"]["inner_ccz_error_upper"] = "1/1000000000"
                with self.assertRaises(ValueError) as ctx_seed:
                    algorithm_cert_result(spec_g2_bad)
                self.assertIn("UNVERIFIED-TIER1-SEED", str(ctx_seed.exception))

    def test_p8_cli_and_cluster_oracle_smoke(self) -> None:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(TOOLS_DIR)
        proc = subprocess.run(
            [sys.executable, "-m", "ftqc_uhr_gadgets", "check"],
            capture_output=True,
            text=True,
            env=env,
            check=True,
        )
        parsed = json.loads(proc.stdout)
        self.assertEqual(parsed["schema"], "ftqc_uhr_gadgets-receipt-1")
        self.assertEqual(parsed["status"], "PASS")
        self.assertEqual(len(parsed["sha256"]), 64)

        # Cross-check parse_exact_probability agrees with certified Fraction parsing
        self.assertGreater(parse_exact_probability(parsed["native_ccz_err_upper"], allow_zero=False, max_half=False), Fraction(0, 1))


if __name__ == "__main__":
    unittest.main()
