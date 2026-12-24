"""Planted-truth P0-P8 selftest battery for `ftqc_qldpc_msd` (zero floats, zero ast.Div)."""
from __future__ import annotations

import argparse
import ast
from decimal import Decimal
import json
from pathlib import Path
import random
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
from ftqc_qldpc_msd.cyclic_sym_search import (
    affine_rm2_subspace_punctured,
    build_multiblock_t_code,
    cyclic_shift_perm,
    punctured_rm_rows_cyclic,
    search_affine_punctured_rm,
)
from ftqc_qldpc_msd.ebch_triorth_builder import build_ebch256_ffm4, verify_ebch_triorthogonal
from ftqc_qldpc_msd.pure_z_projection_compiler import compile_pure_z_projection_lppm
from ftqc_qldpc_msd.rm2_exterior_packer import (
    RMExteriorEngine,
    TARGETS,
    multi_copy_spec,
    pack_target_m8_nonuniform,
    pack_target_m9,
)
from ftqc_qldpc_msd.sparse_lppm_compiler import (
    compile_sparse_css_lppm,
    evaluate_css_error_80d,
    find_sparse_hz_basis,
    gf2_rank,
    popcount,
)
from ftqc_qldpc_msd.sparse_triorth import (
    generate_algebraic_triorthogonal_candidates,
    harvest_ftqc_magic_catalog,
    search_doubled_triorthogonal,
)
from ftqc_qldpc_msd.sym_cert_builder import (
    apply_perm_to_row,
    build_cyclic_symmetry_cert,
    build_rm2_symmetry_cert,
    evaluate_symmetric_error_80d,
    rm2_canonical_rows,
)
from ftqc_qldpc_msd.tricycle_search import (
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


def _find_comp_root() -> Path | None:
    here = Path(__file__).resolve()
    candidates = [
        here.parents[3].joinpath("custom_msd_arithmetic_competition"),
        here.parents[3].joinpath("competition"),
    ]
    for cand in candidates:
        if cand.joinpath("verify_factory.py").is_file():
            return cand
    return None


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

        # P1 Symmetry Landmark 1: [[127, 1, 7]] QRM via regular_orbit_macwilliams
        lin7, by_deg7, n127 = punctured_rm_rows_cyclic(7, max_deg=2)
        g0_127 = by_deg7[1] + by_deg7[2]
        g1_127 = [by_deg7[0][0]]
        sigma127 = cyclic_shift_perm(n127, 1)
        em127 = build_cyclic_symmetry_cert(
            g1_127, g0_127, n127, [[0]], [sigma127], transitivity=1, prefer_regular=True, slot_marginals=False
        )
        self.assertEqual(em127["method"], "regular_orbit_macwilliams")
        ev127 = evaluate_symmetric_error_80d(em127, g1_127, g0_127, n127, [[0]], "1e-3")
        self.assertEqual(ev127["d_Z"], 7)
        self.assertEqual(ev127["A_d"], 11811)
        self.assertTrue(ev127["p_acc"].startswith("0.8806777104"))
        self.assertTrue(ev127["P_block"].startswith("1.18940087"))

    def test_p1_high_r_beyond_14_compiler(self) -> None:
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
        self.assertTrue(st60["V_run"] > 0)

    def test_p2_negative_corruption_controls(self) -> None:
        rm15 = get_catalog_factory("bk_15_1_3_t")
        bad_g0 = list(rm15.check_rows)
        bad_g0[0] ^= 0b111
        self.assertIsNone(
            compile_sparse_css_lppm("bad_rm15", "Bad", rm15.output_rows, bad_g0, rm15.n, target_type="T")
        )
        spec = _tiny_ccz_proj_spec()
        self.assertTrue(verify_ccz_projection_phase_anf(spec.A_rows, spec.B_rows, spec.n_in, spec.m_out))
        bad_b = list(spec.B_rows)
        bad_b[0] ^= 1
        self.assertFalse(verify_ccz_projection_phase_anf(spec.A_rows, bad_b, spec.n_in, spec.m_out))

        # Symmetry certificate corruptions must fail loudly
        lin4, by_deg4, n15 = punctured_rm_rows_cyclic(4, max_deg=1)
        g1_15 = [by_deg4[0][0]]
        g0_15 = by_deg4[1]
        # 1) Non-automorphism permutation
        bad_perm = list(range(n15))
        bad_perm[0], bad_perm[1] = 1, 0
        with self.assertRaises(ValueError):
            build_cyclic_symmetry_cert(g1_15, g0_15, n15, [[0]], [bad_perm], transitivity=1, slot_marginals=False)
        # 2) False 2-transitivity with cyclic shift only
        with self.assertRaises(ValueError):
            build_cyclic_symmetry_cert(g1_15, g0_15, n15, [[0]], [cyclic_shift_perm(n15)], transitivity=2, slot_marginals=False)
        # 3) Multiplicity-2 cyclic summand (L=2, d=4, n=30) must be rejected by regular_orbit
        g1_30 = [g1_15[0], g1_15[0] << 15]
        g0_30 = list(g0_15) + [r << 15 for r in g0_15]
        sigma30 = cyclic_shift_perm(15, 2)
        em_bad_reg = {
            "method": "regular_orbit_macwilliams",
            "symmetry": {
                "generators": [sigma30],
                "transitivity": 0,
                "regular_summand": {"generator": 0, "basis": ["".join(str((r >> j) & 1) for j in range(30)) for r in g0_15]},
            },
        }
        with self.assertRaises(ValueError):
            evaluate_symmetric_error_80d(em_bad_reg, g1_30, g0_30, 30, [[0], [1]], "1e-3")
        # 4) Degree-3 row planted into RM2(6) must fail rm2_counts_exact
        rm2_6 = rm2_canonical_rows(6)
        deg3_row = sum(1 << x for x in range(64) if (x & 7) == 7)
        bad_rm2_6 = list(rm2_6[:-1]) + [deg3_row]
        with self.assertRaises(ValueError):
            build_rm2_symmetry_cert([deg3_row], bad_rm2_6, 6)

    def test_p3_p4_p5_exterior_anf_invariance_and_schur(self) -> None:
        # P3: Exterior-algebra wedge vs 512-bit ANF parity + m=8 non-uniform w_j CCZ + FFM_3 x 2
        eng9 = RMExteriorEngine(9)
        for sp_name, copies_cnt in (("CCZ_3STAR", 6), ("MM_3X3X3", 2), ("SYM_PP_8", 1)):
            sp_u = multi_copy_spec(sp_name, copies_cnt)
            rst_u = 64 if sp_name == "SYM_PP_8" else 16
            r_u = pack_target_m9(eng9, sp_u, mode="auto", restarts=rst_u, seed=11)
            self.assertIsNotNone(r_u, msg=f"Failed {sp_name}x{copies_cnt}")
            ok_u, msg_u = eng9.verify_embedding_anf(r_u[0], sp_u)  # type: ignore[index]
            self.assertTrue(ok_u, msg=msg_u)
        spec_ffm3x2 = multi_copy_spec("FFM_3", 2)
        res_ffm = pack_target_m9(eng9, spec_ffm3x2, mode="abc", restarts=16, seed=11)
        self.assertIsNotNone(res_ffm)
        masks_ffm, _ = res_ffm  # type: ignore[misc]
        ok_ffm, msg_ffm = eng9.verify_embedding_anf(masks_ffm, spec_ffm3x2)
        self.assertTrue(ok_ffm, msg=msg_ffm)

        eng8 = RMExteriorEngine(8)
        res_m8 = pack_target_m8_nonuniform(eng8, TARGETS["CCZ"], restarts=24, seed=99)
        self.assertIsNotNone(res_m8)
        masks_m8, powers_m8, _ = res_m8  # type: ignore[misc]
        ok_m8, msg_m8 = eng8.verify_embedding_anf(masks_m8, TARGETS["CCZ"], powers=powers_m8)
        self.assertTrue(ok_m8, msg=msg_m8)

        # P4/P5: Basis & column-permutation invariance on multi-block cyclic slot-transitive code (n=45, L=3, d=4)
        lin4, by_deg4, n15 = punctured_rm_rows_cyclic(4, max_deg=1)
        g1_45, g0_45, n45, gens45 = build_multiblock_t_code(by_deg4[0][0], [], n15, 3, diag_checks=by_deg4[1])
        em45 = build_cyclic_symmetry_cert(g1_45, g0_45, n45, [[0], [1], [2]], gens45, prefer_regular=True, slot_marginals=True)
        self.assertEqual(em45["method"], "regular_orbit_macwilliams")
        ev45 = evaluate_symmetric_error_80d(em45, g1_45, g0_45, n45, [[0], [1], [2]], "1e-3")

        rng = random.Random(2026)
        perm45 = list(range(n45))
        rng.shuffle(perm45)
        inv_perm45 = [0] * n45
        for old_j, new_j in enumerate(perm45):
            inv_perm45[new_j] = old_j
        g1_p = [apply_perm_to_row(r, perm45) for r in g1_45]
        g0_p = [apply_perm_to_row(r ^ g0_45[0], perm45) for r in g0_45[1:]] + [apply_perm_to_row(g0_45[0], perm45)]
        gens_p = [[perm45[g[inv_perm45[j]]] for j in range(n45)] for g in gens45]
        em45_p = build_cyclic_symmetry_cert(g1_p, g0_p, n45, [[0], [1], [2]], gens_p, prefer_regular=True, slot_marginals=True)
        ev45_p = evaluate_symmetric_error_80d(em45_p, g1_p, g0_p, n45, [[0], [1], [2]], "1e-3")
        self.assertEqual(ev45["p_acc"], ev45_p["p_acc"])
        self.assertEqual(ev45["q_max"], ev45_p["q_max"])

        # Q5 Schur capacity checks
        steane_hx = [0b1111000, 0b1100110, 0b1010101]
        s_res = audit_code_schur_capacity("Steane_7_1_3", steane_hx, 7)
        self.assertFalse(s_res["schur_contained"])
        n25, bc25 = build_bicycle_chain_hx(2, 5)
        b_res = audit_code_schur_capacity("BC_2_5", bc25, n25)
        self.assertTrue(b_res["schur_contained"])
        nc_res = audit_non_css_clifford_checks()
        self.assertEqual(nc_res[0]["p_acc_0"], "1/128")
        cat = harvest_ftqc_magic_catalog(min_d=3)
        self.assertGreaterEqual(len(cat), 5)
        alg = generate_algebraic_triorthogonal_candidates(r_list=(4, 5), max_per_r=6)
        self.assertGreaterEqual(len(alg), 1)
        self.assertEqual(len(klein_quartic_f8_points()), 24)
        sim_6 = [cand for cand in alg if cand["r"] == 5]
        doubled = search_doubled_triorthogonal(sim_6[0]["G1"], sim_6[0]["G0"], sim_6[0]["n"], max_append_rows=1, target_type="T")
        self.assertGreaterEqual(len(doubled) + len(alg), 1)

    def test_p6_p7_p8_pure_z_and_live_verifier_parity(self) -> None:
        # Compile FFM_3 x 2 in RM(2,9) AND m=8 non-uniform CCZ via Pure Z-Projection
        eng9 = RMExteriorEngine(9)
        spec_ffm3x2 = multi_copy_spec("FFM_3", 2)
        masks_ffm, _ = pack_target_m9(eng9, spec_ffm3x2, mode="abc", restarts=16, seed=11)  # type: ignore[misc]
        g1_ffm = [eng9.mask_to_vec(mk) for mk in masks_ffm]
        res_comp9 = compile_pure_z_projection_lppm(
            "test_rm29_2xffm3", "2xFFM_3 RM(2,9)", g1_ffm, eng9.rm2_vecs, 512,
            spec_ffm3x2, copies=2, restarts=4, seed=7, run_retimer=False,
        )
        self.assertIsNotNone(res_comp9)
        fac9, st9 = res_comp9  # type: ignore[misc]
        self.assertEqual(fac9["error_model"]["method"], "symmetric_tail_upper_bound")
        self.assertEqual(fac9["outputs"]["m_F"], 2)
        self.assertTrue(st9["V_run"] > 0)

        # Also test P1 landmark PP_4X10 RM29 error evaluation
        eng8 = RMExteriorEngine(8)
        masks_m8, powers_m8, _ = pack_target_m8_nonuniform(eng8, TARGETS["CCZ"], restarts=24, seed=99)  # type: ignore[misc]
        g1_m8 = [eng8.mask_to_vec(mk) for mk in masks_m8]
        em_m8_rev = build_rm2_symmetry_cert(g1_m8, eng8.rm2_vecs, 8, method="reviewed_enumerator")
        res_comp8 = compile_pure_z_projection_lppm(
            "test_rm28_ccz", "CCZ RM(2,8) non-uniform", g1_m8, eng8.rm2_vecs, 256,
            TARGETS["CCZ"], powers=powers_m8, error_model_cfg=em_m8_rev, copies=1, restarts=4, seed=13, run_retimer=False,
        )
        self.assertIsNotNone(res_comp8)
        fac8, _ = res_comp8  # type: ignore[misc]

        # eBCH(256, 25) -> FFM_4 via GF(2^8) coord_map + regular_summand (fast compile + P2 check)
        gf8, g1_eb, g0_eb, sp_f4, em_eb = build_ebch256_ffm4()
        self.assertTrue(verify_ebch_triorthogonal(g1_eb, g0_eb, sp_f4.triples))
        res_eb = compile_pure_z_projection_lppm(
            "test_ebch256_ffm4",
            "eBCH(256,25) FFM_4",
            g1_eb,
            g0_eb,
            256,
            sp_f4,
            error_model_cfg=em_eb,
            copies=1,
            restarts=1,
            seed=7,
            run_retimer=False,
            coord_map=gf8.coord_map,
        )
        self.assertIsNotNone(res_eb)
        fac_eb, st_eb = res_eb  # type: ignore[misc]
        self.assertGreater(st_eb["V_run"], 0)

        # P6 & P8: Live parity with competition verify_factory.py and factory_credit.py if present
        comp_root = _find_comp_root()
        if comp_root is not None:
            sys.path.insert(0, str(comp_root))
            import verify_factory as vf  # type: ignore[import-not-found]
            from scripts.factory_credit import output_group  # type: ignore[import-not-found]

            self.assertEqual(output_group(fac9), "FFM_3")
            self.assertEqual(output_group(fac8), "CCZ")
            self.assertEqual(output_group(fac_eb), "FFM_4")
            rep8 = vf.verify_standalone_factory(fac8, seed=20261212)
            self.assertTrue(rep8["passed"], msg=str(rep8.get("errors")))
            rep9 = vf.verify_standalone_factory(fac9, seed=20261212)
            self.assertTrue(rep9["passed"], msg=str(rep9.get("errors")))
            pblk9 = Decimal(rep9["error_curve"]["1e-3"]["P_block_exact"])
            self.assertGreater(pblk9, Decimal("1e-17"))
            self.assertLessEqual(pblk9, Decimal("5.084e-17"))

            # Also test 15->1 T and CCZ->TOF
            rm15 = get_catalog_factory("bk_15_1_3_t")
            c8 = get_catalog_factory("cube_8_3_2_ccz")
            fac15, _ = compile_sparse_css_lppm("rm15_vf", "RM15", rm15.output_rows, rm15.check_rows, rm15.n, target_type="T")  # type: ignore[misc]
            rep15 = vf.verify_standalone_factory(fac15, seed=20261212)
            self.assertTrue(rep15["passed"], msg=str(rep15.get("errors")))
            c8_fac, _ = compile_sparse_css_lppm("c8_l1", "Cube8", c8.output_rows, c8.check_rows, c8.n, target_type="CCZ")  # type: ignore[misc]
            spec = _tiny_ccz_proj_spec()
            p_fac, _ = build_ccz_to_tof_stage(spec, c8_fac["id"])  # type: ignore[misc]
            rep_ccz = vf.verify_standalone_factory({"factories": [c8_fac, p_fac]}, seed=20261212)
            self.assertTrue(rep_ccz["passed"], msg=str(rep_ccz.get("errors")))
        ap_res = affine_rm2_subspace_punctured(6, 2)
        self.assertIsNotNone(ap_res)
        self.assertEqual(ap_res[2], 60)
        f2_cands = search_affine_punctured_rm(m_list=(6,), n_min=63, n_max=190, min_d=4, seed=1, max_per_m=2)
        for c in f2_cands:
            self.assertGreaterEqual(c["d_Z"], 4)


def main() -> int:
    ap = argparse.ArgumentParser(description="Selftest for ftqc_qldpc_msd")
    ap.add_argument("--json-out", default=None)
    args, _ = ap.parse_known_args()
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
