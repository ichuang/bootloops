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
import re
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
from ftqc_compose.qldpc_magic_factories import (
    bb_two_block_automorphism_perms,
    certify_qldpc_transversal_cnot_distill,
    stage0_seed_contract,
    two_block_automorphism_perms as compose_two_block_aut_perms,
)
from ftqc_decoders.two_block_cnot import build_two_block_transversal_cnot_circuit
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


_JUDGE_NON_RAT_RE = re.compile(
    r"^[+-]?(?:\d+\.\d*|\.\d+)(?:[eE][+-]?\d+)?$|^[+-]?\d+[eE][+-]?\d+$"
)
_JUDGE_ALLOWED_DEC = frozenset({
    "result.eps_alg_sci",
    "result.eps_ft_sci",
    "result.eps_total_sci",
    "result.eps_total_decimal",
})


def _assert_receipt_judge_clean(rec: dict, label: str) -> None:
    def _walk(obj: object, path: str) -> None:
        if isinstance(obj, float):
            raise AssertionError(f"{label}.{path}: float forbidden ({obj!r})")
        if isinstance(obj, str):
            if _JUDGE_NON_RAT_RE.match(obj) and path not in _JUDGE_ALLOWED_DEC:
                raise AssertionError(f"{label}.{path}={obj!r} violates judge rational rule")
            return
        if isinstance(obj, dict):
            for k, v in obj.items():
                _walk(v, f"{path}.{k}" if path else str(k))
        elif isinstance(obj, list):
            for v in obj:
                _walk(v, f"{path}[]")

    _walk(rec, "")


def _build_temp_uhr_registry(root: Path, *, p_str: str = "1/100000") -> tuple[Path, dict[str, dict[str, str]]]:
    """Create fast deterministic `r_cert=1, detector_range=1` registry fixtures for v4 end-to-end tests."""
    (root.joinpath("entries")).mkdir(parents=True, exist_ok=True)
    dec_cg = {"algorithm": "cluster_grow", "detector_range": 1}
    dec_cg_osd = {"algorithm": "cluster_grow", "detector_range": 1, "osd_search_depth": 180}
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
        ("gprw64_mem_x", "GPRW_64_6_4_2CCZ", "X", "static", "memory", 20, 1),
        ("gprw64_mem_z", "GPRW_64_6_4_2CCZ", "Z", "static", "memory", 20, 1),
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
            cobj = uhr.load_uhr_css_code(cname)
            prob = DecodingProblem.from_css_code(cobj, sector=sec, prior=p_str)
            d_use = dec_cg_osd if "GPRW" in cname.upper() else dec_cg
            cert = certify_cluster_peierls(prob, d_use, p_str, max_cluster_size=max_w, noise="depolarizing")
            sched_use = "static"
        cert["window_ticks"] = wticks
        cert["sector"] = sec
        cert["code"] = cname
        cert["circuit_kind"] = kind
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
            "code": cname,
            "sector": sec,
            "circuit_kind": kind,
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
        moved = [pkg_dir.parent.joinpath(f) for f in ("ftqc_decoders/interleaved_schedules.py", "ftqc_compose/convolved_seed.py")]
        py_files = sorted(pkg_dir.glob("*.py")) + moved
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

        # 10. M1: bad_hook=True with tick_plan=None on registered PP104 must NOT return clean registry schedule
        bh_res = uhr.build_interleaved_pp_round_layers("pp104", tick_plan=None, bad_hook=True, verify=False)
        self.assertEqual(bh_res["schedule_source"], "bad_hook_sequential")

        # 11. M2: convolved seed refuses uncosted 0/1 handoff_error_exact at p > 0 and supports sector='X'
        with self.assertRaises(ValueError) as ctx_h0:
            uhr.verify_uhr_convolved_injection(
                "pp104",
                {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
                single_program=(0,),
                physical_p="1/1000",
                stage0_spec={"mode": "d0_injection", "d0": 3, "handoff_error_exact": "0/1"},
            )
        self.assertIn("STAGE0-HANDOFF-UNCOSTED", str(ctx_h0.exception))
        conv_x = uhr.verify_uhr_convolved_injection(
            "pp104",
            {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
            single_program=(0,),
            sector="X",
            physical_p="1/1000",
        )
        self.assertEqual(conv_x["sector"], "X")

        # 12. C5.5: uhr-native-ccz refuses n_windows below 3*ceil(unit_ticks / wt)
        with self.assertRaises(ValueError) as ctx_ww3:
            uhr.certify_uhr_native_ccz_factory(
                {"scheme": "uhr-native-ccz", "factory_kind": "gprw_64_6_4_css", "physical_p": "1/1000", "unit_ticks": 100, "n_windows_x": 3},
                window_ler_x="1/100000",
                window_ler_z="1/100000",
                t_cl_x=1,
                t_cl_z=1,
                window_ticks_x=20,
                window_ticks_z=20,
            )
        self.assertIn("WINDOW-WALL-UNDERCOUNT", str(ctx_ww3.exception))

        # 13. C3: non-abelian 2BGA NA2BGA_60 X & Z pullback verified + forged observable permutation refused fail-closed
        c_na_z, _ = build_two_block_transversal_cnot_circuit("na2bga_60", rounds=1, basis="Z", schedule="group_lp")
        p_na_z = problem_from_circuit_for_cluster(c_na_z, prior="1/1000", sector="Z")
        perms_na_z = uhr.two_block_automorphism_perms(c_na_z, p_na_z, "na2bga_60", "Z")
        self.assertEqual(len(perms_na_z), 2)
        from dataclasses import replace

        obs_bad = list(p_na_z.observable_rows)
        obs_bad[0] = obs_bad[0] ^ 1
        mech_bad = list(p_na_z.mech_observables)
        mech_bad[0] = mech_bad[0] ^ 1
        bad_prob = replace(p_na_z, observable_rows=tuple(obs_bad), mech_observables=tuple(mech_bad))
        with self.assertRaises(RefusalError):
            uhr.two_block_automorphism_perms(c_na_z, bad_prob, "na2bga_60", "Z")

    def test_p5_determinism_and_digest(self) -> None:
        from ftqc_uhr_gadgets.__main__ import run_check

        r1 = run_check()
        r2 = run_check()
        self.assertEqual(r1["sha256"], r2["sha256"])
        self.assertEqual(r1, r2)

    def test_p6_exact_bayes_conservativeness(self) -> None:
        # Check exact SPEC.md Rev 2 T2 recursion on (p_s=1/10, eta=0, k=2) and (p_s=1/50, eta=1/10, k=4)
        pa_1, pe_1 = uhr.uhr_rs_stoch_step_exact(Fraction(1, 10), Fraction(0, 1), 2)
        self.assertEqual(pa_1, Fraction(8, 10) ** 8)
        self.assertEqual(pe_1, Fraction(1, 1))

        p_s = Fraction(1, 50)
        eta = Fraction(1, 10)
        k_out = 4
        p_acc, next_err = uhr.uhr_rs_stoch_step_exact(p_s, eta, k_out)
        q_acc_all = (Fraction(1, 1) - min(Fraction(1, 1), Fraction(k_out, 1) * p_s)) ** 8
        self.assertEqual(p_acc, q_acc_all - eta)
        self.assertGreater(next_err, eta)
        self.assertGreater(next_err, Fraction(eta.numerator * p_acc.denominator, eta.denominator * p_acc.numerator))

        # Check batches_per_sym scales min_fac_t in certify_uhr_two_tier_rs_ccz_factory
        f_fast = uhr.certify_uhr_two_tier_rs_ccz_factory(
            {
                "scheme": "uhr-two-tier-rs-ccz",
                "K_reg": 30,
                "outer_stages": 1,
                "delivery_mode": "direct_outer_rs",
                "bank_accept_prob_lower": "9/10",
                "inner_factory_unit_qubits": 1000,
                "inner_factory_unit_ticks": 100,
            },
            Fraction(1, 10000),
            Fraction(1, 100000),
            outer_code={"n_outer": 5, "d_outer": 3},
            k_in=30,
            inner_outputs_per_batch=30,
        )
        f_split = uhr.certify_uhr_two_tier_rs_ccz_factory(
            {
                "scheme": "uhr-two-tier-rs-ccz",
                "K_reg": 30,
                "outer_stages": 1,
                "delivery_mode": "direct_outer_rs",
                "bank_accept_prob_lower": "9/10",
                "inner_factory_unit_qubits": 1000,
                "inner_factory_unit_ticks": 100,
            },
            Fraction(1, 10000),
            Fraction(1, 100000),
            outer_code={"n_outer": 5, "d_outer": 3},
            k_in=30,
            inner_outputs_per_batch=2,
        )
        self.assertEqual(f_fast["batches_per_sym"], 1)
        self.assertEqual(f_split["batches_per_sym"], 15)
        self.assertGreater(f_split["unit_ticks"], 10 * f_fast["unit_ticks"])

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

                # Case A: windowed-cluster-cert + uhr-transversal-cnot-distill (matched bb18 + stage2_staged_prep)
                q_non_fac_g1 = 2000
                q_fac_g1 = 250000
                q_peak_g1 = q_non_fac_g1 + q_fac_g1
                n_w_g1 = 5 * ((d_tot + 19) // 20)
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
                        "window_ticks": 20,
                        "window_ticks_certified": True,
                        "conditional_dependencies": deps,
                        "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                        "resource_to_magic_units": {"ccz": 1},
                        "min_cluster_windows": 2 * n_w_g1,
                        "block_packing": {"required_logical_qubits": 17, "k_block": 4, "n_blocks": 5, "min_bridge_qubits": 0},
                    },
                    "ft_bound": {
                        "engine": "windowed-cluster-cert",
                        "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1},
                        "certified_cluster_terms": [
                            {"registry_id": reg_info["bb18_mem_x"]["id"], "registry_sha256": reg_info["bb18_mem_x"]["sha256"], "count": n_w_g1, "sector": "X", "window_ticks": 20},
                            {"registry_id": reg_info["bb18_mem_z"]["id"], "registry_sha256": reg_info["bb18_mem_z"]["sha256"], "count": n_w_g1, "sector": "Z", "window_ticks": 20},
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
                                    "mode": "d0_injection",
                                    "d0": 3,
                                    "handoff_qubits": 16,
                                    "handoff_ticks": 8,
                                    "handoff_error_exact": "1/10000",
                                },
                                "cnot2_registry_id_z": reg_info["bb18_cnot2_z"]["id"],
                                "cnot2_registry_sha256_z": reg_info["bb18_cnot2_z"]["sha256"],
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
                rec_g1 = compose_receipt(spec_g1)
                self.assertEqual(rec_g1["result"]["cert_schema"], "ftqc_algo_cert-4")
                _assert_receipt_judge_clean(rec_g1, "rec_g1")

                # Separately test uhr_convolved_injection direct PP104 certification + negative code mismatch
                c_conv_g1 = certify_qldpc_transversal_cnot_distill(
                    {
                        "scheme": "uhr-transversal-cnot-distill",
                        "preset": "bh_14_to_cube_8",
                        "physical_p": "1/1000000",
                        "stage2_staged_prep": True,
                        "stage0_seed": {
                            "mode": "uhr_convolved_injection",
                            "code": "pp104",
                            "coupling_polys": {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
                            "single_program": [0],
                        },
                    },
                    cnot2_ler_exact="1/100000000",
                    mem_ler_exact="1/100000000",
                    block_n=182,
                    block_k=4,
                    cnot2_ticks=25,
                    mem_ticks=24,
                )
                self.assertNotIn("output_error_sci", c_conv_g1)

                spec_g1_bad_s0 = json.loads(json.dumps(spec_g1))
                spec_g1_bad_s0["ft_bound"]["qldpc_factories"]["ccz"]["stage0_seed"] = {
                    "mode": "uhr_convolved_injection",
                    "code": "pp104",
                    "coupling_polys": {"f_exps_list": [[0, 1]], "g_exps_list": [[0]]},
                    "single_program": [0],
                }
                with self.assertRaises(ValueError) as ctx_s0:
                    algorithm_cert_result(spec_g1_bad_s0)
                self.assertIn("STAGE0-CODE-MISMATCH", str(ctx_s0.exception))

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

                # Negative C5.1: uhr-two-tier-rs-ccz inside windowed-cluster-cert requires delivery_mode='unpack_to_inner_uhr'
                spec_g1_bad_dm = json.loads(json.dumps(spec_g1))
                spec_g1_bad_dm["schedule"]["boxes"][1]["produces"]["outputs_per_delivery"] = 4
                spec_g1_bad_dm["ft_bound"]["qldpc_factories"] = {
                    "ccz": {
                        "scheme": "uhr-two-tier-rs-ccz",
                        "code": "bb18",
                        "outer_code": {"n_outer": 5, "d_outer": 3},
                        "K_reg": 4,
                        "outer_stages": 1,
                        "delivery_mode": "direct_outer_rs",
                        "bank_accept_prob_lower": "9/10",
                        "inner_ccz_registry_id": reg_info["gprw64_fac"]["id"],
                        "inner_ccz_registry_sha256": reg_info["gprw64_fac"]["sha256"],
                        "cnot2_registry_id_z": reg_info["bb18_cnot2_z"]["id"],
                        "cnot2_registry_sha256_z": reg_info["bb18_cnot2_z"]["sha256"],
                        "cnot2_registry_id_x": reg_info["bb18_cnot2_x"]["id"],
                        "cnot2_registry_sha256_x": reg_info["bb18_cnot2_x"]["sha256"],
                        "mem_registry_id_z": reg_info["bb18_mem_z"]["id"],
                        "mem_registry_sha256_z": reg_info["bb18_mem_z"]["sha256"],
                        "mem_registry_id_x": reg_info["bb18_mem_x"]["id"],
                        "mem_registry_sha256_x": reg_info["bb18_mem_x"]["sha256"],
                    }
                }
                with self.assertRaises(ValueError) as ctx_dm:
                    algorithm_cert_result(spec_g1_bad_dm)
                self.assertIn("INVALID-UHR-DELIVERY-MODE", str(ctx_dm.exception))

                # Case B: windowed-cluster-cert + uhr-native-ccz (matched GPRW_64_6_4_2CCZ static r=1)
                n_w_g3 = 3 * ((d_tot + 19) // 20)
                spec_g3 = json.loads(json.dumps(spec_g1))
                spec_g3["schedule"]["boxes"][1]["produces"] = {
                    "kind": "ccz",
                    "deliveries": 4,
                    "outputs_per_delivery": 2,
                    "accept_prob_lower": "1",
                    "retry_cap": 1,
                    "retry_mode": "parallel",
                    "unit_qubits": 366,
                    "unit_ticks": 100,
                    "batch_correlated": True,
                    "account_rejection": True,
                }
                spec_g3["lowering_map"]["min_cluster_windows"] = 2 * n_w_g3
                spec_g3["lowering_map"]["block_packing"] = {
                    "required_logical_qubits": 17,
                    "k_block": 6,
                    "n_blocks": 3,
                    "min_bridge_qubits": 0,
                }
                spec_g3["ft_bound"]["certified_cluster_terms"] = [
                    {"registry_id": reg_info["gprw64_mem_x"]["id"], "registry_sha256": reg_info["gprw64_mem_x"]["sha256"], "count": n_w_g3, "sector": "X", "window_ticks": 20},
                    {"registry_id": reg_info["gprw64_mem_z"]["id"], "registry_sha256": reg_info["gprw64_mem_z"]["sha256"], "count": n_w_g3, "sector": "Z", "window_ticks": 20},
                ]
                spec_g3["ft_bound"]["qldpc_factories"] = {
                    "ccz": {
                        "scheme": "uhr-native-ccz",
                        "factory_kind": "gprw_64_6_4_css",
                        "unit_qubits": 366,
                        "unit_ticks": 100,
                        "n_windows_x": 300,
                        "n_windows_z": 300,
                        "window_registry_id_x": reg_info["gprw64_mem_x"]["id"],
                        "window_registry_sha256_x": reg_info["gprw64_mem_x"]["sha256"],
                        "window_registry_id_z": reg_info["gprw64_mem_z"]["id"],
                        "window_registry_sha256_z": reg_info["gprw64_mem_z"]["sha256"],
                    }
                }
                rec_g3 = compose_receipt(spec_g3)
                self.assertEqual(rec_g3["result"]["cert_schema"], "ftqc_algo_cert-4")
                self.assertEqual(rec_g3["result"]["ft_bound_summary"]["qldpc_factories"]["ccz"]["outputs_per_batch"], 2)
                _assert_receipt_judge_clean(rec_g3, "rec_g3")

                # Negative C5.3: uhr-native-ccz with mismatched bb18 code refused
                spec_g3_bad_code = json.loads(json.dumps(spec_g3))
                spec_g3_bad_code["ft_bound"]["qldpc_factories"]["ccz"]["window_registry_id_x"] = reg_info["bb18_mem_x"]["id"]
                spec_g3_bad_code["ft_bound"]["qldpc_factories"]["ccz"]["window_registry_sha256_x"] = reg_info["bb18_mem_x"]["sha256"]
                with self.assertRaises(ValueError) as ctx_g3c:
                    algorithm_cert_result(spec_g3_bad_code)
                self.assertIn("REGISTRY-PARAM-MISMATCH", str(ctx_g3c.exception))

                # Case C: concat-rs-uhr + path2_transversal_rs + uhr-two-tier-rs-ccz (matched bb18 s_data=4, batches_per_sym=2)
                q_non_fac_g2 = 10000
                q_fac_g2 = 400000
                q_peak_g2 = q_non_fac_g2 + q_fac_g2
                n_w_g2 = 5 * ((d_tot + 19) // 20)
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
                        "window_ticks": 20,
                        "window_ticks_certified": True,
                        "conditional_dependencies": deps,
                        "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                        "lowering_path": "path2_transversal_rs",
                        "min_cluster_windows": 2 * n_w_g2,
                        "resource_to_magic_units": {"ccz": 1},
                        "block_packing": {"required_logical_qubits": 17, "k_block": 4, "n_blocks": 5},
                    },
                    "ft_bound": {
                        "engine": "concat-rs-uhr",
                        "mode": "path2_transversal_rs",
                        "calls": 1,
                        "outer_code": {"s_data": 4, "n_outer": 5, "d_outer": 3},
                        "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1},
                        "logical_gate_lowering": {
                            "path": "path2_transversal_rs",
                            "bb_code": "bb18",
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
                            {"registry_id": reg_info["bb18_mem_x"]["id"], "registry_sha256": reg_info["bb18_mem_x"]["sha256"], "role": "spectator_idle", "count": n_w_g2, "sector": "X", "window_ticks": 20},
                            {"registry_id": reg_info["bb18_mem_z"]["id"], "registry_sha256": reg_info["bb18_mem_z"]["sha256"], "role": "spectator_idle", "count": n_w_g2, "sector": "Z", "window_ticks": 20},
                        ],
                        "consumed_resources": {"ccz": 7},
                        "qldpc_factories": {
                            "ccz": {
                                "scheme": "uhr-two-tier-rs-ccz",
                                "s_data": 4,
                                "K_reg": 4,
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
                self.assertEqual(rec_g2["result"]["ft_bound_summary"]["qldpc_factories"]["ccz"]["batches_per_sym"], 2)
                _assert_receipt_judge_clean(rec_g2, "rec_g2")

                # Negative C1: unverified inner_ccz_error_upper without registry/inner_factory refused
                spec_g2_bad = json.loads(json.dumps(spec_g2))
                del spec_g2_bad["ft_bound"]["qldpc_factories"]["ccz"]["inner_ccz_registry_id"]
                del spec_g2_bad["ft_bound"]["qldpc_factories"]["ccz"]["inner_ccz_registry_sha256"]
                spec_g2_bad["ft_bound"]["qldpc_factories"]["ccz"]["inner_ccz_error_upper"] = "1/1000000000"
                with self.assertRaises(ValueError) as ctx_seed:
                    algorithm_cert_result(spec_g2_bad)
                self.assertIn("UNVERIFIED-TIER1-SEED", str(ctx_seed.exception))

                # Negative C5.3 (Path 2): mismatched bb18 tcx_gate against bb_code=pp104 refused
                spec_g2_bad_code = json.loads(json.dumps(spec_g2))
                spec_g2_bad_code["ft_bound"]["logical_gate_lowering"]["bb_code"] = "pp104"
                with self.assertRaises(ValueError) as ctx_p2c:
                    algorithm_cert_result(spec_g2_bad_code)
                self.assertIn("REGISTRY-PARAM-MISMATCH", str(ctx_p2c.exception))

                # Zero-noise PP104 s_data=30 + psi_cz_teleport Path 2 check
                n_w_p0 = 5 * ((d_tot + 17) // 18)
                spec_g2_p0 = json.loads(json.dumps(spec_g2))
                spec_g2_p0["p"] = "0"
                spec_g2_p0["lowering_map"]["window_ticks"] = 18
                spec_g2_p0["lowering_map"]["min_cluster_windows"] = 2 * n_w_p0
                spec_g2_p0["lowering_map"]["block_packing"] = {"required_logical_qubits": 17, "k_block": 30, "n_blocks": 5}
                spec_g2_p0["ft_bound"]["outer_code"] = {"s_data": 30, "n_outer": 5, "d_outer": 3}
                spec_g2_p0["ft_bound"]["logical_gate_lowering"].update({
                    "bb_code": "pp104",
                    "n_h_per_call": 1,
                    "D_H": 1,
                    "T_tcx": 25,
                    "T_tele": 104,
                    "T_fold_h": 127,
                    "fold_h": {"mode": "psi_cz_teleport", "ancilla_blocks": 5, "cat_verify_rounds": 3, "psi_cz_error_upper": "0"},
                })
                spec_g2_p0["ft_bound"]["certified_cluster_terms"] = [
                    {"registry_id": reg_info["pp104_mem_x"]["id"], "registry_sha256": reg_info["pp104_mem_x"]["sha256"], "role": "tcx_gate", "count": 10, "sector": "X", "code": "pp104", "window_ticks": 18},
                    {"registry_id": reg_info["pp104_mem_z"]["id"], "registry_sha256": reg_info["pp104_mem_z"]["sha256"], "role": "tcx_gate", "count": 10, "sector": "Z", "code": "pp104", "window_ticks": 18},
                    {"registry_id": reg_info["pp104_mem_x"]["id"], "registry_sha256": reg_info["pp104_mem_x"]["sha256"], "role": "spectator_idle", "count": n_w_p0, "sector": "X", "window_ticks": 18},
                    {"registry_id": reg_info["pp104_mem_z"]["id"], "registry_sha256": reg_info["pp104_mem_z"]["sha256"], "role": "spectator_idle", "count": n_w_p0, "sector": "Z", "window_ticks": 18},
                ]
                spec_g2_p0["ft_bound"]["qldpc_factories"]["ccz"].update({
                    "s_data": 30,
                    "K_reg": 30,
                    "phys_q_per_blk": 182,
                    "t_tcx": 25,
                    "t_mem": 18,
                })
                rec_g2_p0 = compose_receipt(spec_g2_p0)
                _assert_receipt_judge_clean(rec_g2_p0, "rec_g2_p0")


    def test_p7_pooled_corridor_pricing_and_refusals(self) -> None:
        """Verify corridor-priced retry_mode='pooled' on surface factories inside v4 qLDPC/concat-rs-uhr and refusals on underallocation or qLDPC factories."""
        from ftqc_compose.rs_over_bb_gates import analyze_circuit_gates_and_cuts, verify_lg1_transfer
        from ftqc_compose.surface_magic_factory import certify_surface_ccz_factory
        from ftqc_compose.test_depth_and_factory_controls import _A1_PROBLEM_SPEC, _QASM_A1_CQ_ADD8

        p_str = "1/200000"
        fac_der = certify_surface_ccz_factory(
            {"physical_p": p_str, "noise": "depolarizing", "d0": 3, "d1": 5, "d2": 7, "output_kind": "ccz"}
        )
        uq = int(fac_der["unit_qubits"])
        ut = int(fac_der["unit_ticks"]) if "unit_rounds" in fac_der else 6 * int(fac_der["unit_ticks"])
        p_acc_s = str(fac_der["accept_prob_lower"])

        # Balanced pooled strip parameters: deliv=7, k_out=3 -> 21 patches
        cd = 7
        cw = 7
        cl = 1
        mux_q = cw * cl * (2 * cd * cd)
        drain_t = 6 * ((7 * 3 + cw - 1) // cw) * cd  # 6 * 3 * 7 = 126
        pool_sz = 10
        fac_span_q = pool_sz * uq + mux_q
        t_fac = ut + drain_t

        tau_op = 1
        delta_lat = 10
        t_act = 7 * tau_op + 6 * (1 + delta_lat)
        d_tot = t_fac + t_act
        deps = []
        cur_m = t_fac + 7 * tau_op
        for _ in range(6):
            t_f = cur_m + 1 + delta_lat
            deps.append({"t_meas": cur_m, "t_fix": t_f})
            cur_m = t_f

        with tempfile.TemporaryDirectory() as td:
            td_path = Path(td)
            man_path, reg_info = _build_temp_uhr_registry(td_path.joinpath("reg"), p_str=p_str)
            with registry_scope(man_path):
                base_logic = [
                    {
                        "kind": "qasm3-arith",
                        "name": "a1_cq_add8",
                        "qasm3": _QASM_A1_CQ_ADD8,
                        "problem_spec": dict(_A1_PROBLEM_SPEC),
                    }
                ]
                q_non_wcc = 2000
                n_w = 5 * ((d_tot + 19) // 20)
                spec_wcc_pool = {
                    "kind": "algorithm-cert",
                    "schema_version": 4,
                    "cert_schema": "ftqc_algo_cert-4",
                    "strict_competition": True,
                    "closed_box": True,
                    "uncosted": [],
                    "assumed_contracts": [],
                    "algorithm": "CQ-Add-8",
                    "interface": "Track-II-S",
                    "calls": 1,
                    "noise_model": "IID-Dep",
                    "p": p_str,
                    "hardware": "Clifford+T",
                    "connectivity": "All-to-All",
                    "target_eps": "9/10",
                    "strict_less": True,
                    "intrinsic": {"mode": "exact-zero"},
                    "logical_checks": base_logic,
                    "schedule": {
                        "mode": "macro-boxes",
                        "clock_unit": "physical_ticks",
                        "Q_peak": q_non_wcc + fac_span_q,
                        "D_ticks": d_tot,
                        "live_intervals": [[0, q_non_wcc, 0, d_tot, "data_bb18"]],
                        "boxes": [
                            {
                                "name": "data_warmup",
                                "kind": "idle",
                                "q_start": 0,
                                "q_end": q_non_wcc,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": q_non_wcc * t_fac,
                            },
                            {
                                "name": "surf_pool_0",
                                "kind": "factory",
                                "q_start": q_non_wcc,
                                "q_end": q_non_wcc + fac_span_q,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": fac_span_q * t_fac,
                                "produces": {
                                    "kind": "ccz",
                                    "deliveries": 7,
                                    "outputs_per_delivery": 1,
                                    "accept_prob_lower": p_acc_s,
                                    "retry_cap": 1,
                                    "retry_mode": "pooled",
                                    "pool_size": pool_sz,
                                    "pool_mux_qubits": mux_q,
                                    "pool_drain_ticks": drain_t,
                                    "corr_width": cw,
                                    "corr_length": cl,
                                    "corridor_distance": cd,
                                    "output_patches_per_delivery": 3,
                                    "unit_qubits": uq,
                                    "unit_ticks": ut,
                                    "batch_correlated": False,
                                    "account_rejection": True,
                                },
                            },
                            {
                                "name": "active_compute",
                                "kind": "active",
                                "q_start": 0,
                                "q_end": q_non_wcc,
                                "t_start": t_fac,
                                "t_end": d_tot,
                                "locations": q_non_wcc * t_act,
                                "consumes": [{"kind": "ccz", "count": 7}],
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
                        "window_ticks": 20,
                        "window_ticks_certified": True,
                        "conditional_dependencies": deps,
                        "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                        "resource_to_magic_units": {"ccz": 1},
                        "min_cluster_windows": 2 * n_w,
                        "block_packing": {"required_logical_qubits": 17, "k_block": 4, "n_blocks": 5, "min_bridge_qubits": 0},
                    },
                    "ft_bound": {
                        "engine": "windowed-cluster-cert",
                        "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1},
                        "certified_cluster_terms": [
                            {"registry_id": reg_info["bb18_mem_x"]["id"], "registry_sha256": reg_info["bb18_mem_x"]["sha256"], "count": n_w, "sector": "X", "window_ticks": 20},
                            {"registry_id": reg_info["bb18_mem_z"]["id"], "registry_sha256": reg_info["bb18_mem_z"]["sha256"], "count": n_w, "sector": "Z", "window_ticks": 20},
                        ],
                        "consumed_resources": {"ccz": 7},
                        "qldpc_factories": {"ccz": {"scheme": "surface-ccz", "d0": 3, "d1": 5, "d2": 7}},
                    },
                }

                rec_wcc_pool = compose_receipt(spec_wcc_pool)
                _assert_receipt_judge_clean(rec_wcc_pool, "rec_wcc_pool")
                ccz_sum = rec_wcc_pool["result"]["ft_bound_summary"]["qldpc_factories"]["ccz"]
                self.assertIn("pool_corridor_error_upper", ccz_sum)
                pcorr = Fraction(ccz_sum["pool_corridor_error_upper"])
                self.assertGreater(pcorr, Fraction(0, 1))

                # Compare against parallel factory with same footprint & identical factory outputs
                spec_wcc_par = json.loads(json.dumps(spec_wcc_pool))
                spec_wcc_par["schedule"]["Q_peak"] = q_non_wcc + 7 * 4 * uq
                spec_wcc_par["schedule"]["D_ticks"] = ut + t_act
                spec_wcc_par["schedule"]["live_intervals"][0][3] = ut + t_act
                spec_wcc_par["schedule"]["boxes"][0].update({"t_end": ut, "locations": q_non_wcc * ut})
                spec_wcc_par["schedule"]["boxes"][1].update({
                    "q_end": q_non_wcc + 7 * 4 * uq,
                    "t_end": ut,
                    "locations": 7 * 4 * uq * ut,
                    "produces": {
                        "kind": "ccz",
                        "deliveries": 7,
                        "outputs_per_delivery": 1,
                        "accept_prob_lower": p_acc_s,
                        "retry_cap": 4,
                        "retry_mode": "parallel",
                        "unit_qubits": uq,
                        "unit_ticks": ut,
                        "batch_correlated": False,
                        "account_rejection": True,
                    },
                })
                spec_wcc_par["schedule"]["boxes"][2].update({
                    "t_start": ut,
                    "t_end": ut + t_act,
                    "locations": q_non_wcc * t_act,
                })
                spec_wcc_par["lowering_map"]["min_logical_depth_ticks"] = ut + t_act
                spec_wcc_par["lowering_map"]["live_duration_ticks"] = ut + t_act
                spec_wcc_par["lowering_map"]["conditional_dependencies"] = [
                    {"t_meas": d["t_meas"] - drain_t, "t_fix": d["t_fix"] - drain_t}
                    for d in deps
                ]
                rec_wcc_par = compose_receipt(spec_wcc_par)
                self.assertGreater(
                    Fraction(rec_wcc_pool["result"]["ft_bound_summary"]["magic_error_upper"]),
                    Fraction(rec_wcc_par["result"]["ft_bound_summary"]["magic_error_upper"]),
                )

                # Negative controls in windowed-cluster-cert
                bad_patches = json.loads(json.dumps(spec_wcc_pool))
                bad_patches["schedule"]["boxes"][1]["produces"]["output_patches_per_delivery"] = 2
                bad_patches["schedule"]["boxes"][1]["produces"]["pool_drain_ticks"] = 6 * ((7 * 2 + cw - 1) // cw) * cd
                with self.assertRaisesRegex(ValueError, "POOL-CORRIDOR-UNDERALLOCATED"):
                    algorithm_cert_result(bad_patches)

                bad_cd = json.loads(json.dumps(spec_wcc_pool))
                bad_cd["schedule"]["boxes"][1]["produces"]["corridor_distance"] = 5
                with self.assertRaisesRegex(ValueError, "POOL-CORRIDOR-UNDERALLOCATED"):
                    algorithm_cert_result(bad_cd)

                bad_drain = json.loads(json.dumps(spec_wcc_pool))
                bad_drain["schedule"]["boxes"][1]["produces"]["pool_drain_ticks"] = drain_t // 2
                with self.assertRaisesRegex(ValueError, "POOL-DRAIN-UNDERALLOCATED"):
                    algorithm_cert_result(bad_drain)

                # Negative: non-surface qLDPC G1 factory must refuse retry_mode='pooled'
                drain_g1 = 6 * ((2 * 12 + cw - 1) // cw) * cd
                t_fac_g1 = 4000 + drain_g1
                d_tot_g1 = t_fac_g1 + t_act
                bad_g1_pool = json.loads(json.dumps(spec_wcc_pool))
                bad_g1_pool["schedule"]["Q_peak"] = q_non_wcc + 8 * 30000 + mux_q
                bad_g1_pool["schedule"]["D_ticks"] = d_tot_g1
                bad_g1_pool["schedule"]["live_intervals"][0][3] = d_tot_g1
                bad_g1_pool["schedule"]["boxes"][0].update({"t_end": t_fac_g1, "locations": q_non_wcc * t_fac_g1})
                bad_g1_pool["schedule"]["boxes"][1].update({
                    "q_end": bad_g1_pool["schedule"]["Q_peak"],
                    "t_end": t_fac_g1,
                    "locations": (8 * 30000 + mux_q) * t_fac_g1,
                })
                bad_g1_pool["schedule"]["boxes"][1]["produces"].update({
                    "deliveries": 2,
                    "outputs_per_delivery": 4,
                    "accept_prob_lower": "1/2",
                    "batch_correlated": True,
                    "unit_qubits": 30000,
                    "unit_ticks": 4000,
                    "pool_size": 8,
                    "output_patches_per_delivery": 12,
                    "pool_drain_ticks": drain_g1,
                })
                bad_g1_pool["schedule"]["boxes"][2].update({"t_start": t_fac_g1, "t_end": d_tot_g1})
                bad_g1_pool["lowering_map"]["min_logical_depth_ticks"] = d_tot_g1
                bad_g1_pool["lowering_map"]["live_duration_ticks"] = d_tot_g1
                bad_g1_pool["lowering_map"]["conditional_dependencies"] = [
                    {"t_meas": d["t_meas"] + (t_fac_g1 - t_fac), "t_fix": d["t_fix"] + (t_fac_g1 - t_fac)}
                    for d in deps
                ]
                bad_g1_pool["ft_bound"]["qldpc_factories"] = {
                    "ccz": {
                        "scheme": "uhr-transversal-cnot-distill",
                        "code": "bb18",
                        "preset": "bh_14_to_cube_8",
                        "schedule": "group_lp",
                        "stage2_staged_prep": True,
                        "stage0_seed": {
                            "mode": "d0_injection",
                            "d0": 3,
                            "handoff_qubits": 16,
                            "handoff_ticks": 8,
                            "handoff_error_exact": "1/10000",
                        },
                        "cnot2_registry_id_z": reg_info["bb18_cnot2_z"]["id"],
                        "cnot2_registry_sha256_z": reg_info["bb18_cnot2_z"]["sha256"],
                        "cnot2_registry_id_x": reg_info["bb18_cnot2_x"]["id"],
                        "cnot2_registry_sha256_x": reg_info["bb18_cnot2_x"]["sha256"],
                        "mem_registry_id_z": reg_info["bb18_mem_z"]["id"],
                        "mem_registry_sha256_z": reg_info["bb18_mem_z"]["sha256"],
                        "mem_registry_id_x": reg_info["bb18_mem_x"]["id"],
                        "mem_registry_sha256_x": reg_info["bb18_mem_x"]["sha256"],
                    }
                }
                with self.assertRaisesRegex(ValueError, "POOL-CORRIDOR-UNSUPPORTED-FOR-QLDPC-FACTORY"):
                    algorithm_cert_result(bad_g1_pool)

                # Clean & negative tests for concat-rs-uhr (path1_fetch_alu, strict_v4) + pooled surface factory
                cuts_a1 = analyze_circuit_gates_and_cuts(_QASM_A1_CQ_ADD8, q_hot=4, s_data=4)
                n_outer = 9  # k_outer=5 (5*4=20>=17), d_outer=3 -> n_outer=9
                phys_per_blk = 144
                d_hot = 11
                q_hot = int(cuts_a1["q_hot_capacity"])
                lg1_spec = {
                    "d_hot": d_hot,
                    "w_blk": n_outer,
                    "r_maj": 3,
                    "b": 1,
                    "phys_q_per_bb": phys_per_blk,
                    "bridge_qubits": phys_per_blk + phys_per_blk + ((2 * d_hot * d_hot * 5 + 3) // 4),
                    "unit_ticks": 60,
                    "bridge_bank": {
                        "retry_cap": 6,
                        "slots_per_bank": 1,
                        "accept_prob_lower": "999/1000",
                        "cond_error_upper": "1/1000000000",
                        "bank_qubits": phys_per_blk,
                        "bank_ticks": 60,
                    },
                }
                q_cold = n_outer * phys_per_blk
                q_hot_phys = (q_hot * (2 * d_hot * d_hot) * 5 + 3) // 4
                q_non_p1 = q_cold + q_hot_phys + lg1_spec["bridge_qubits"]
                n_w_p1 = n_outer * ((d_tot + 19) // 20)
                spec_p1_pool = {
                    "kind": "algorithm-cert",
                    "schema_version": 4,
                    "cert_schema": "ftqc_algo_cert-4",
                    "strict_competition": True,
                    "closed_box": True,
                    "uncosted": [],
                    "assumed_contracts": [],
                    "algorithm": "CQ-Add-8",
                    "interface": "Track-II-S",
                    "calls": 1,
                    "noise_model": "IID-Dep",
                    "p": p_str,
                    "hardware": "Clifford+T",
                    "connectivity": "All-to-All",
                    "target_eps": "9/10",
                    "strict_less": True,
                    "intrinsic": {"mode": "exact-zero"},
                    "logical_checks": base_logic,
                    "schedule": {
                        "mode": "macro-boxes",
                        "clock_unit": "physical_ticks",
                        "Q_peak": q_non_p1 + fac_span_q,
                        "D_ticks": d_tot,
                        "live_intervals": [[0, q_non_p1, 0, d_tot, "path1_bb18"]],
                        "boxes": [
                            {
                                "name": "data_warmup",
                                "kind": "idle",
                                "q_start": 0,
                                "q_end": q_non_p1,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": q_non_p1 * t_fac,
                            },
                            {
                                "name": "surf_pool_p1",
                                "kind": "factory",
                                "q_start": q_non_p1,
                                "q_end": q_non_p1 + fac_span_q,
                                "t_start": 0,
                                "t_end": t_fac,
                                "locations": fac_span_q * t_fac,
                                "produces": dict(spec_wcc_pool["schedule"]["boxes"][1]["produces"], kind="ccz_d2"),
                            },
                            {
                                "name": "active_compute",
                                "kind": "active",
                                "q_start": 0,
                                "q_end": q_non_p1,
                                "t_start": t_fac,
                                "t_end": d_tot,
                                "locations": q_non_p1 * t_act,
                                "consumes": [{"kind": "ccz_d2", "count": 7}],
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
                        "window_ticks": 20,
                        "window_ticks_certified": True,
                        "lowering_path": "path1_fetch_alu",
                        "conditional_dependencies": deps,
                        "magic_resource_weights": {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1},
                        "resource_to_magic_units": {"ccz_d2": 1},
                        "min_cluster_windows": 2 * n_w_p1,
                        "block_packing": {"required_logical_qubits": 17, "k_block": 4, "n_blocks": n_outer, "min_bridge_qubits": lg1_spec["bridge_qubits"]},
                    },
                    "ft_bound": {
                        "engine": "concat-rs-uhr",
                        "mode": "path1_fetch_alu",
                        "calls": 1,
                        "num_ec_cycles": (d_tot + 19) // 20,
                        "unconditional": True,
                        "use_all_orders": True,
                        "use_sampled_f_factor": False,
                        "surgery_bridge_qubits": lg1_spec["bridge_qubits"],
                        "decoder": {"algorithm": "equivariant_localized", "base": {"algorithm": "cluster_grow", "detector_range": 1}, "detector_range": 1},
                        "outer_code": {"s_data": 4, "n_outer": n_outer, "d_outer": 3},
                        "certified_cluster_terms": [
                            {"registry_id": reg_info["bb18_mem_x"]["id"], "registry_sha256": reg_info["bb18_mem_x"]["sha256"], "role": "data_window", "count": n_w_p1, "sector": "X", "window_ticks": 20},
                            {"registry_id": reg_info["bb18_mem_z"]["id"], "registry_sha256": reg_info["bb18_mem_z"]["sha256"], "role": "data_window", "count": n_w_p1, "sector": "Z", "window_ticks": 20},
                        ],
                        "consumed_resources": {"ccz_d2": 7},
                        "qldpc_factories": {"ccz_d2": {"scheme": "surface-ccz", "d0": 3, "d1": 5, "d2": 7}},
                        "logical_gate_lowering": {
                            "path": "path1_fetch_alu",
                            "n_transfers": int(cuts_a1["N_min_xfer"]),
                            "n_min_xfer_per_call": int(cuts_a1["N_min_xfer"]),
                            "lg1_transfer": lg1_spec,
                            "hot_alu": {
                                "d_hot": d_hot,
                                "q_hot": q_hot,
                                "clifford_windows": 50,
                                "memory_windows": 50,
                            },
                        },
                    },
                }

                rec_p1_pool = compose_receipt(spec_p1_pool)
                _assert_receipt_judge_clean(rec_p1_pool, "rec_p1_pool")
                self.assertIn("pool_corridor_error_upper", rec_p1_pool["result"]["ft_bound_summary"]["qldpc_factories"]["ccz_d2"])

                p1_bad_mixed = json.loads(json.dumps(spec_p1_pool))
                p1_bad_mixed["schedule"]["boxes"][1]["produces"]["unit_ticks"] = int(fac_der["unit_rounds"])
                with self.assertRaisesRegex(ValueError, "MIXED-CLOCK-FACTORY-UNIT"):
                    algorithm_cert_result(p1_bad_mixed)

                p1_bad_cd = json.loads(json.dumps(spec_p1_pool))
                p1_bad_cd["schedule"]["boxes"][1]["produces"]["corridor_distance"] = 5
                with self.assertRaisesRegex(ValueError, "POOL-CORRIDOR-UNDERALLOCATED"):
                    algorithm_cert_result(p1_bad_cd)

                p1_bad_drain = json.loads(json.dumps(spec_p1_pool))
                p1_bad_drain["schedule"]["boxes"][1]["produces"]["pool_drain_ticks"] = drain_t // 2
                with self.assertRaisesRegex(ValueError, "POOL-DRAIN-UNDERALLOCATED"):
                    algorithm_cert_result(p1_bad_drain)

                # Negative: non-surface uhr-two-tier-rs-ccz G2 factory must refuse retry_mode='pooled'
                bad_g2_pool = json.loads(json.dumps(spec_wcc_pool))
                g2_drain = 6 * ((2 * 90 + cw - 1) // cw) * cd
                g2_ut = 1200000
                g2_tfac = g2_ut + g2_drain
                g2_dtot = g2_tfac + t_act
                bad_g2_pool["schedule"]["Q_peak"] = q_non_wcc + 8 * 150000 + mux_q
                bad_g2_pool["schedule"]["D_ticks"] = g2_dtot
                bad_g2_pool["schedule"]["live_intervals"][0][3] = g2_dtot
                bad_g2_pool["schedule"]["boxes"][0].update({"t_end": g2_tfac, "locations": q_non_wcc * g2_tfac})
                bad_g2_pool["schedule"]["boxes"][1].update({
                    "q_end": bad_g2_pool["schedule"]["Q_peak"],
                    "t_end": g2_tfac,
                    "locations": (8 * 150000 + mux_q) * g2_tfac,
                })
                bad_g2_pool["schedule"]["boxes"][1]["produces"].update({
                    "deliveries": 1,
                    "outputs_per_delivery": 12,
                    "accept_prob_lower": "1/2",
                    "batch_correlated": True,
                    "unit_qubits": 150000,
                    "unit_ticks": g2_ut,
                    "pool_size": 8,
                    "output_patches_per_delivery": 36,
                    "pool_drain_ticks": g2_drain,
                })
                bad_g2_pool["schedule"]["boxes"][2].update({"t_start": g2_tfac, "t_end": g2_dtot})
                bad_g2_pool["lowering_map"]["min_logical_depth_ticks"] = g2_dtot
                bad_g2_pool["lowering_map"]["live_duration_ticks"] = g2_dtot
                bad_g2_pool["lowering_map"]["conditional_dependencies"] = [
                    {"t_meas": d["t_meas"] + (g2_tfac - t_fac), "t_fix": d["t_fix"] + (g2_tfac - t_fac)}
                    for d in deps
                ]
                bad_g2_pool["ft_bound"]["qldpc_factories"] = {
                    "ccz": {
                        "scheme": "uhr-two-tier-rs-ccz",
                        "code": "bb18",
                        "outer_code": {"n_outer": 5, "d_outer": 3},
                        "K_reg": 4,
                        "outer_stages": 1,
                        "delivery_mode": "unpack_to_inner_uhr",
                        "eps_unenc": "1/100000",
                        "bank_retry_cap": 4,
                        "bank_accept_prob_lower": "1/2",
                        "inner_ccz_registry_id": reg_info["gprw64_fac"]["id"],
                        "inner_ccz_registry_sha256": reg_info["gprw64_fac"]["sha256"],
                        "cnot2_registry_id_z": reg_info["bb18_cnot2_z"]["id"],
                        "cnot2_registry_sha256_z": reg_info["bb18_cnot2_z"]["sha256"],
                        "cnot2_registry_id_x": reg_info["bb18_cnot2_x"]["id"],
                        "cnot2_registry_sha256_x": reg_info["bb18_cnot2_x"]["sha256"],
                        "mem_registry_id_z": reg_info["bb18_mem_z"]["id"],
                        "mem_registry_sha256_z": reg_info["bb18_mem_z"]["sha256"],
                        "mem_registry_id_x": reg_info["bb18_mem_x"]["id"],
                        "mem_registry_sha256_x": reg_info["bb18_mem_x"]["sha256"],
                    }
                }
                with self.assertRaisesRegex(ValueError, "POOL-CORRIDOR-UNSUPPORTED-FOR-QLDPC-FACTORY"):
                    algorithm_cert_result(bad_g2_pool)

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
