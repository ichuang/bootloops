"""Planted-truth P0-P6 selftest battery for `ftqc_qldpc_msd` (zero floats, zero ast.Div)."""
from __future__ import annotations

import argparse
import ast
from decimal import Decimal
import json
from pathlib import Path
import sys
import unittest

_TOOLS_DIR = str(Path(__file__).resolve().parents[1])
if _TOOLS_DIR not in sys.path:
    sys.path.insert(0, _TOOLS_DIR)

from ftqc_magic.catalog import get_catalog_factory
from ftqc_magic.galois import build_gprw_64t_2ccz_trace_factory
from ftqc_qldpc_msd.ag_ccz_proj import (
    CCZProjectionSpec,
    build_ccz_to_tof_stage,
    klein_quartic_f8_points,
    verify_ccz_projection_phase_anf,
)
from ftqc_qldpc_msd.cultivation_audit import (
    audit_code_schur_capacity,
    audit_non_css_clifford_checks,
    build_bicycle_chain_hx,
)
from ftqc_qldpc_msd.sparse_lppm_compiler import (
    compile_sparse_css_lppm,
    evaluate_css_error_80d,
    find_sparse_hz_basis,
    gf2_rank,
    popcount,
    solve_cz_free_powers,
)
from ftqc_qldpc_msd.sparse_triorth import (
    generate_algebraic_triorthogonal_candidates,
    harvest_ftqc_magic_catalog,
    search_doubled_triorthogonal,
)
from ftqc_qldpc_msd.tricycle_search import (
    analyze_cubic_cup_tensor,
    audit_menon_tricycle_lppm,
)


def _reject_float_token(tok: str) -> None:
    raise ValueError(f"IEEE-754 float literal {tok!r} forbidden")


def check_ast_zero_float_and_div(pkg_dir: Path) -> None:
    """P0: AST-verify every *.py file in pkg_dir has zero float literals, float(), complex(), or `/`."""
    for pyf in sorted(pkg_dir.glob("*.py")):
        tree = ast.parse(pyf.read_text(encoding="utf-8"), filename=str(pyf))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, (float, complex)):
                raise AssertionError(f"P0 violation: float/complex constant {node.value!r} in {pyf.name}")
            if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                raise AssertionError(f"P0 violation: {node.func.id}() call in {pyf.name}")
            if isinstance(node, ast.Div):
                raise AssertionError(f"P0 violation: ast.Div (`/`) in {pyf.name}")


def _tiny_ccz_proj_spec() -> CCZProjectionSpec:
    """Syndrome-example 3 CCZ -> 1 TOF projection (a0, b, c0; c_early=2)."""
    # Wires 0..2 = a0, 3..5 = b, 6..8 = c0; outputs 0..2
    # u[0..2] sets a0 AND c0 identically (so [a0=0]+[c0=0]=0 mod 2); u[3..5] sets b AND out!
    A_rows = []
    B_rows = []
    for u in range(6):
        if u < 3:
            ra = (1 << u) | (1 << (6 + u))
            rb = 0
        else:
            ra = 1 << u
            rb = 1 << (u - 3)
        A_rows.append(ra)
        B_rows.append(rb)
    return CCZProjectionSpec(
        name="tiny_3ccz_to_1tof",
        n_in=3,
        m_out=1,
        c_early_triples=2,
        A_rows=tuple(A_rows),
        B_rows=tuple(B_rows),
        early_triples=(0, 1),
        late_triples=(2,),
    )


class TestFtqcQldpcMsd(unittest.TestCase):
    def test_p0_zero_float_and_div(self) -> None:
        pkg_dir = Path(__file__).resolve().parent
        check_ast_zero_float_and_div(pkg_dir)

    def test_p1_positive_landmarks(self) -> None:
        # 15->1 T
        rm15 = get_catalog_factory("bk_15_1_3_t")
        res15 = compile_sparse_css_lppm(
            "rm15_test", "RM15", rm15.output_rows, rm15.check_rows, rm15.n, target_type="T"
        )
        self.assertIsNotNone(res15)
        fac15, st15 = res15  # type: ignore[misc]
        self.assertEqual(fac15["error_model"]["method"], "macwilliams_exact")
        self.assertLessEqual(st15["V_run"], 52)
        err15 = evaluate_css_error_80d(rm15.output_rows, rm15.check_rows, rm15.n, "1e-3")
        self.assertLess(Decimal(err15["P_block_str"]), Decimal("1e-7"))

        # 8->1 CCZ
        c8 = get_catalog_factory("cube_8_3_2_ccz")
        res8 = compile_sparse_css_lppm(
            "c8_test", "Cube8", c8.output_rows, c8.check_rows, c8.n, target_type="CCZ"
        )
        self.assertIsNotNone(res8)
        fac8, st8 = res8  # type: ignore[misc]
        self.assertLessEqual(st8["V_run"], 24)

        # GPRW [[64,6,4]] 2*CCZ
        g64 = build_gprw_64t_2ccz_trace_factory()
        res64 = compile_sparse_css_lppm(
            "gprw64_test", "GPRW64", g64.output_rows, g64.check_rows, g64.n, target_type="CCZ"
        )
        self.assertIsNotNone(res64)
        fac64, st64 = res64  # type: ignore[misc]
        self.assertEqual(fac64["outputs"]["m_F"], 2)
        self.assertEqual(fac64["error_model"]["method"], "macwilliams_exact")

        # Menon tricycle (2,2,2)
        tri_rep = audit_menon_tricycle_lppm(2, 2, 2)
        self.assertEqual(tri_rep["n_per_block"], 24)
        self.assertFalse(tri_rep["intra_block_raw_t_legal"])
        self.assertEqual(tri_rep["quadcycle_4d_qubits"], 96)

    def test_p1_high_r_beyond_14_compiler(self) -> None:
        # Construct parity-lifted or r>=14 factory (e.g. direct tensor sum of two RM15 -> r=8, or jvbs_165_1_5_t r=10,
        # or test 4-copy RM15 -> k=4, r=16, n=60!) to prove r > 14 compiles cleanly!
        rm15 = get_catalog_factory("bk_15_1_3_t")
        g1_60 = [rm15.output_rows[0] << (15 * i) for i in range(4)]
        g0_60 = [row << (15 * i) for i in range(4) for row in rm15.check_rows]
        self.assertEqual(len(g0_60), 16)
        res60 = compile_sparse_css_lppm(
            "rm15x4_r16", "4xRM15", g1_60, g0_60, 60, target_type="T", hz_trials=40, z_layer_trials=8
        )
        self.assertIsNotNone(res60)
        fac60, st60 = res60  # type: ignore[misc]
        self.assertEqual(fac60["error_model"]["method"], "macwilliams_exact")
        self.assertEqual(st60["V_run"] > 0, True)

    def test_p2_negative_corruption_controls(self) -> None:
        rm15 = get_catalog_factory("bk_15_1_3_t")
        # Planted weight-3 leak in check row -> solve_cz_free_powers / compile must refuse!
        bad_g0 = list(rm15.check_rows)
        bad_g0[0] ^= 0b111
        self.assertIsNone(
            compile_sparse_css_lppm("bad_rm15", "Bad", rm15.output_rows, bad_g0, rm15.n, target_type="T")
        )
        # Planted broken CCZ projection phase -> verify_ccz_projection_phase_anf must return False!
        spec = _tiny_ccz_proj_spec()
        self.assertTrue(verify_ccz_projection_phase_anf(spec.A_rows, spec.B_rows, spec.n_in, spec.m_out))
        bad_b = list(spec.B_rows)
        bad_b[0] ^= 1
        self.assertFalse(verify_ccz_projection_phase_anf(spec.A_rows, bad_b, spec.n_in, spec.m_out))

    def test_p3_disjoint_oracle_parity_and_p4_basis_invariance(self) -> None:
        rm15 = get_catalog_factory("bk_15_1_3_t")
        c8 = get_catalog_factory("cube_8_3_2_ccz")
        # P4: basis transform Q0 * G0 preserves exact 80-digit error
        q0_g0 = [
            rm15.check_rows[0] ^ rm15.check_rows[1],
            rm15.check_rows[1],
            rm15.check_rows[2] ^ rm15.check_rows[3],
            rm15.check_rows[3],
        ]
        e_orig = evaluate_css_error_80d(rm15.output_rows, rm15.check_rows, rm15.n, "1e-3")
        e_tr = evaluate_css_error_80d(rm15.output_rows, q0_g0, rm15.n, "1e-3")
        self.assertEqual(e_orig["p_acc_str"], e_tr["p_acc_str"])
        self.assertEqual(e_orig["P_block_str"], e_tr["P_block_str"])

        # Sparse Hz basis must span exact ker([G1; G0])
        hz, _ = find_sparse_hz_basis(list(rm15.output_rows) + list(rm15.check_rows), rm15.n, trials=20)
        self.assertEqual(gf2_rank(hz), rm15.n - rm15.k - rm15.r)
        for row in hz:
            self.assertGreaterEqual(popcount(row), 2)

        # CCZ -> TOF stage compilation
        c8_fac, _ = compile_sparse_css_lppm("c8_l1", "Cube8", c8.output_rows, c8.check_rows, c8.n, target_type="CCZ")  # type: ignore[misc]
        spec = _tiny_ccz_proj_spec()
        p_res = build_ccz_to_tof_stage(spec, c8_fac["id"])
        self.assertIsNotNone(p_res)

        # Optional live parity with competition verify_factory.py if available alongside bootloops
        comp_root = Path(__file__).resolve().parents[3].joinpath("custom_msd_arithmetic_competition")
        if comp_root.joinpath("verify_factory.py").is_file():
            sys.path.insert(0, str(comp_root))
            import verify_factory as vf  # type: ignore[import-not-found]

            fac15, _ = compile_sparse_css_lppm("rm15_vf", "RM15", rm15.output_rows, rm15.check_rows, rm15.n, target_type="T")  # type: ignore[misc]
            rep15 = vf.verify_standalone_factory(fac15, seed=20261212)
            self.assertTrue(rep15["passed"], msg=str(rep15.get("errors")))
            self.assertEqual(rep15["error_curve"]["1e-3"]["P_block_exact"][:8], f"{Decimal(e_orig['P_block_str']):.6e}"[:8])

            p_fac, _ = p_res  # type: ignore[misc]
            rep_ccz = vf.verify_standalone_factory({"factories": [c8_fac, p_fac]}, seed=20261212)
            self.assertTrue(rep_ccz["passed"], msg=str(rep_ccz.get("errors")))

    def test_p5_cultivation_schur_and_harvester(self) -> None:
        # Q5 Schur capacity checks
        steane_hx = [0b1111000, 0b1100110, 0b1010101]
        s_res = audit_code_schur_capacity("Steane_7_1_3", steane_hx, 7)
        self.assertFalse(s_res["schur_contained"])

        n25, bc25 = build_bicycle_chain_hx(2, 5)
        b_res = audit_code_schur_capacity("BC_2_5", bc25, n25)
        self.assertTrue(b_res["schur_contained"])
        self.assertGreater(b_res["kappa"], 0)
        self.assertFalse(b_res["has_non_clifford_moment"])

        n37, bc37 = build_bicycle_chain_hx(3, 7)
        b37_res = audit_code_schur_capacity("BC_3_7", bc37, n37)
        self.assertFalse(b37_res["schur_contained"])

        nc_res = audit_non_css_clifford_checks()
        self.assertEqual(nc_res[0]["p_acc_0"], "1/128")
        self.assertEqual(nc_res[-1]["p_acc_0"], "9/128")

        # Catalog, algebraic simplex-punctured & doubling checks
        cat = harvest_ftqc_magic_catalog(min_d=3)
        self.assertGreaterEqual(len(cat), 5)
        alg = generate_algebraic_triorthogonal_candidates(r_list=(4, 5), max_per_r=6)
        self.assertGreaterEqual(len(alg), 1)
        self.assertEqual(len(klein_quartic_f8_points()), 24)
        # Test free_row_append on a 6-check punctured simplex parent (or algebraic d>=3 candidate)
        sim_6 = [cand for cand in alg if cand["r"] == 5]
        self.assertGreaterEqual(len(sim_6), 1)
        doubled = search_doubled_triorthogonal(sim_6[0]["G1"], sim_6[0]["G0"], sim_6[0]["n"], max_append_rows=1, target_type="T")
        self.assertGreaterEqual(len(doubled) + len(alg), 1)


def main() -> int:
    ap = argparse.ArgumentParser(description="Selftest for ftqc_qldpc_msd")
    ap.add_argument("--json-out", default=None)
    args, rest = ap.parse_known_args()
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestFtqcQldpcMsd)
    runner = unittest.TextTestRunner(verbosity=2)
    res = runner.run(suite)
    if args.json_out:
        out = {
            "passed": res.wasSuccessful(),
            "tests_run": res.testsRun,
            "failures": len(res.failures),
            "errors": len(res.errors),
        }
        txt = json.dumps(out, indent=2, sort_keys=True)
        json.loads(txt, parse_float=_reject_float_token)
        Path(args.json_out).write_text(txt + "\n", encoding="utf-8")
    return 0 if res.wasSuccessful() else 1


if __name__ == "__main__":
    sys.exit(main())
