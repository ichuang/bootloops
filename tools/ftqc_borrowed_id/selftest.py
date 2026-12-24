"""Self-certification battery (`<= 20 s`) for `ftqc_borrowed_id` (`P0`-`P7`, LRAT, `ftqc`, surface)."""

from __future__ import annotations

import ast
from fractions import Fraction
import json
from pathlib import Path
import sys
import time
from typing import Callable


def _ensure_tools_root() -> Path:
    tools_root = Path(__file__).resolve().parents[1]
    s = str(tools_root)
    if s not in sys.path:
        sys.path.insert(0, s)
    return tools_root


_ensure_tools_root()

from ftqc_borrowed_id.borrowed_id import (  # noqa: E402
    SGJ_CATALOG_NAMES,
    BorrowedIdRefusalError,
    BorrowedIdentityFactory,
    build_malleable_parent_cuts,
    get_sgj_catalog_factory,
)
from ftqc_borrowed_id.catalytic import (  # noqa: E402
    certify_catalytic_8_4_2_compressed,
    certify_catalytic_10_2_2,
    certify_catalytic_11_1_2,
)
from ftqc_borrowed_id.certify import build_receipt, verify_receipt  # noqa: E402
from ftqc_borrowed_id.phase_poly import LevelLPhasePoly  # noqa: E402
from ftqc_borrowed_id.sat_d3 import (  # noqa: E402
    encode_multi_output_d3_cnf,
    find_cadical_binary,
    solve_multi_output_d3_with_lrat,
)
from ftqc_magic.sgj_schemes import SGJ_ALL_SURFACE_SCHEMES
from ftqc_borrowed_id.surface_compile import certify_malleable_parent_surface, certify_surface_sgj_factory


def leg_p0_zero_float_and_div() -> str:
    pkg_dir = Path(__file__).resolve().parent
    issues = []
    for p in sorted(pkg_dir.glob("*.py")):
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        for node in ast.walk(tree):
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                issues.append((p.name, node.lineno, "float literal"))
            elif isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in ("float", "complex"):
                issues.append((p.name, node.lineno, f"{node.func.id}() call"))
            elif isinstance(node, ast.Div):
                issues.append((p.name, node.lineno, "ast.Div (/)"))
    assert not issues, f"AST float/Div violation: {issues}"
    return f"0 violations across {len(list(pkg_dir.glob('*.py')))} modules"


def leg_p1_p2_catalog_and_statevector() -> str:
    sv_checked = 0
    for name in SGJ_CATALOG_NAMES:
        fac = get_sgj_catalog_factory(name)
        res = fac.evaluate_at_p("1/1000")
        assert int(res["distance"]) >= 2, f"{name}: unexpected d={res['distance']}"
        if fac.n_wires <= 11:
            sv = fac.verify_statevector_exact()
            assert sv.get("verified_statevector_exact") is True, f"{name}: statevector mismatch {sv}"
            sv_checked += 1
    assert len(SGJ_CATALOG_NAMES) == 22
    assert len(SGJ_ALL_SURFACE_SCHEMES) == 19
    return f"22 catalog factories verified ({sv_checked} statevector-checked)"


def leg_p3_catalytic_bounds() -> str:
    c10 = certify_catalytic_10_2_2("1/1000")
    assert c10["p_acc_monomial_coeffs"][:6] == ["1", "-10", "58", "-192", "400", "-544"]
    assert c10["unnorm_joint_err_bernstein"][:5] == ["0", "0", "13", "24", "32"]
    assert c10["unnorm_q2_err_bernstein"][:5] == ["0", "0", "9", "16", "20"]
    assert c10["unnorm_q3_err_bernstein"][:5] == ["0", "0", "9", "16", "20"]
    assert c10["n_inputs"] == 10
    col = c10["nine_p_impossibility_collisions"]
    assert (col["+-"]["fault_a"], col["+-"]["fault_b"]) == (8, 9)
    assert (col["-+"]["fault_a"], col["-+"]["fault_b"]) == (0, 7)
    assert (col["--"]["fault_a"], col["--"]["fault_b"]) == (2, 6)
    assert c10["correlation_mode"] == "BATCH_CORRELATED"

    c11 = certify_catalytic_11_1_2("1/1000")
    assert c11["p_acc_monomial_coeffs"][:6] == ["1", "-11", "59", "-176", "320", "-368"]
    assert c11["unnorm_err_bernstein"][:5] == ["0", "0", "4", "13", "20"]
    assert c11["leading_harmful_coeff_A2"] == "4"

    c84 = certify_catalytic_8_4_2_compressed("1/1000")
    assert c84["identical_z_fault_channel_to_8_3_2"] is True
    assert c84["leading_harmful_count"] == 28
    return "10_2_2 (13p^2/9p^2 & 9p-refuted), 11_1_2 (4p^2), 8_4_2-compressed (28p^2)"


def leg_p4_malleable_cuts() -> str:
    cuts24 = build_malleable_parent_cuts(2, 4, 2)
    assert [(c.k, c.r, c.n_inputs) for c in cuts24] == [(3, 1, 4), (2, 2, 6), (1, 3, 7)]
    cuts35 = build_malleable_parent_cuts(3, 5, 2)
    assert [(c.k, c.r, c.n_inputs) for c in cuts35] == [(4, 1, 8), (3, 2, 12), (2, 3, 14), (1, 4, 15)]
    for cfac in cuts24 + cuts35:
        ev = cfac.evaluate_at_p("1/1000")
        assert int(ev["distance"]) >= 2
        sv = cfac.verify_statevector_exact()
        assert sv.get("verified_statevector_exact") is True, f"cut {cfac.name}: {sv}"
    return "3 cuts on (2,4,2) and 4 cuts on (3,5,2) statevector-certified"


def leg_p5_cross_lineage_ftqc_magic() -> str:
    from ftqc_magic.catalog import get_catalog_factory as magic_get_factory

    p_str = "1/1000"
    for magic_key, sgj_key in [("cube_8_3_2_ccz", "sgj_8_3_2_ccz"), ("bk_15_1_3_t", "sgj_15_1_3_t")]:
        mfac = magic_get_factory(magic_key)
        mcontract, _minfo = mfac.evaluate_at_p(p_str)
        sfac = get_sgj_catalog_factory(sgj_key)
        sres = sfac.evaluate_at_p(p_str)
        assert int(mcontract.distance) == int(sres["distance"])
        assert int(mcontract.leading_order_coeff) == int(sres["leading_harmful_count"])
        assert mcontract.acceptance_lower == Fraction(sres["acceptance_lower_exact"])
        assert mcontract.conditional_infidelity_upper == Fraction(sres["conditional_infidelity_upper_exact"])
    return "bit-exact parity with ftqc_magic on [[8,3,2]] and [[15,1,3]]"


def leg_p6_refusals_and_ftqc_verify() -> str:
    from ftqc.verify import verify_receipt as ftqc_verify

    # 1. Trivial stabilizer output refusal & non-Clifford check leak refusal
    bad_triv = BorrowedIdentityFactory(k=1, r=1, l=3, columns=(0b10, 0b11), coeffs=(2, 2), name="bad_triv")
    try:
        bad_triv.verify_algebraic_structure()
        raise AssertionError("Expected TRIVIAL-STABILIZER-OUTPUT refusal")
    except BorrowedIdRefusalError as exc:
        assert exc.code == "TRIVIAL-STABILIZER-OUTPUT"

    bad_leak = BorrowedIdentityFactory(k=1, r=1, l=3, columns=(0b10, 0b11), coeffs=(1, 7), name="bad_leak")
    try:
        bad_leak.verify_algebraic_structure()
        raise AssertionError("Expected NON-CLIFFORD-CHECK-LEAK refusal")
    except BorrowedIdRefusalError as exc:
        assert exc.code == "NON-CLIFFORD-CHECK-LEAK"

    # 1b. l=4 third-level target (gen_deg==0, nc_deg>0) allowed; l=4 Clifford (nc_deg==0) refused
    good_l4_3rd = BorrowedIdentityFactory(
        k=3,
        r=1,
        l=4,
        columns=(0b1000, 0b1001, 0b1010, 0b1011, 0b1100, 0b1101, 0b1110, 0b1111),
        coeffs=(2, 2, 2, 2, 2, 2, 2, 2),
        name="l4_3rd_level_ccz",
    )
    alg_l4 = good_l4_3rd.verify_algebraic_structure()
    assert alg_l4["third_level_target_in_higher_l"] is True and alg_l4["dominant_non_clifford_degree"] == 3

    bad_l4_cliff = BorrowedIdentityFactory(k=1, r=1, l=4, columns=(0b10, 0b11), coeffs=(4, 4), name="bad_l4_cliff")
    try:
        bad_l4_cliff.verify_algebraic_structure()
        raise AssertionError("Expected TRIVIAL-STABILIZER-OUTPUT on l=4 Clifford")
    except BorrowedIdRefusalError as exc:
        assert exc.code == "TRIVIAL-STABILIZER-OUTPUT"

    # 2. Check deg-1 leak refusal
    bad_chk = BorrowedIdentityFactory(k=1, r=1, l=3, columns=(0b10,), coeffs=(1,), name="bad_chk")
    try:
        bad_chk.verify_algebraic_structure()
        raise AssertionError("Expected NON-CLIFFORD-CHECK-LEAK refusal")
    except BorrowedIdRefusalError as exc:
        assert exc.code == "NON-CLIFFORD-CHECK-LEAK"

    # 3. Planted float refusal + ftqc verify roundtrip & tamper rejection
    spec = {"kind": "borrowed_id", "catalog": "sgj_8_3_2_ccz", "physical_p": "1/1000", "recycle": True}
    rec = build_receipt(spec, crosscheck_statevector=True)
    rep_ok = ftqc_verify(rec, spec_obj_or_path=spec, mode="exact")
    assert rep_ok["verified"] is True and rep_ok["verdict"] == "EXACT"

    tampered = json.loads(json.dumps(rec))
    tampered["result"]["leading_harmful_count"] = 0
    rep_bad = ftqc_verify(tampered, spec_obj_or_path=spec, mode="exact")
    assert rep_bad["verified"] is False and rep_bad["refusal_category"] == "BORROWED-ID-REFUSED"

    float_rec = json.loads(json.dumps(rec))
    float_rec.update(json.loads('{"bad_float": 0.5}'))
    rep_flt = ftqc_verify(float_rec, spec_obj_or_path=spec, mode="exact")
    assert rep_flt["verified"] is False
    return "refusals & ftqc_verify EXACT + tamper/float rejection verified"


def leg_p7_lrat_and_surface() -> str:
    from ftqc_codes import lrat as codes_lrat

    # Always run independent LRAT check + byte-tamper test on an embedded UNSAT CNF/LRAT
    cnf_txt = "p cnf 1 2\n1 0\n-1 0\n"
    proof_txt = "3 0 1 2 0\n"
    st = codes_lrat.check(cnf_txt, proof_txt.encode("utf-8"))
    assert int(st["steps"]) >= 1
    try:
        codes_lrat.check(cnf_txt, b"3 0 99 0\n")
        raise AssertionError("Expected ProofError on tampered LRAT proof")
    except codes_lrat.ProofError:
        pass

    cad_msg = "SKIP (live CaDiCaL binary absent)"
    cad = find_cadical_binary()
    if cad is not None:
        tgt_t = LevelLPhasePoly(k=1, l=3, phases=(0, 1))
        inst_u = encode_multi_output_d3_cnf(1, 3, tgt_t, d_min=3, n_max=None)
        res_u = solve_multi_output_d3_with_lrat(inst_u, timeout_sec=15, solver_bin=cad)
        assert res_u["status"] == "unsat" and res_u["lrat_verified"] is True
        cad_msg = f"live CaDiCaL UNSAT+LRAT verified ({res_u['lrat_info']['steps']} steps)"

    # Fast closed-box surface checks (d0=3, d_fac=5, r_inj=2 at p=1/10000) + malleable parent surface
    s10 = certify_surface_sgj_factory({
        "scheme": "surface-sgj10-2t",
        "physical_p": "1/10000",
        "d0": 3,
        "d_fac": 5,
        "r_inj": 2,
    })
    assert s10["heuristic_used"] is False and s10["batch_correlated"] is True
    assert s10["outputs_per_delivery"] == 2 and s10["output_patches_per_delivery"] == 2
    assert s10["unit_ticks"] == 6 * s10["unit_rounds"]
    assert s10["produces"]["unit_ticks"] == 6 * s10["produces"]["unit_rounds"]
    from ftqc_borrowed_id.surface_compile import _quantize_rel_up
    assert _quantize_rel_up(Fraction(1, 3)) == Fraction(1, 3)
    try:
        _quantize_rel_up(Fraction(3, 5))
        raise AssertionError("Expected QUANTIZE-PROB-OVERFLOW for > 1/2")
    except ValueError as _qexc:
        assert "QUANTIZE-PROB-OVERFLOW" in str(_qexc)

    s2 = certify_surface_sgj_factory({
        "scheme": "surface-sgj11-to-cube8-ccz",
        "physical_p": "1/10000",
        "d0": 3,
        "d1": 5,
        "d2": 5,
        "r_inj": 2,
    })
    assert s2["heuristic_used"] is False and s2["outputs_per_delivery"] == 1
    assert s2["output_patches_per_delivery"] == 3

    mp = certify_malleable_parent_surface({
        "l": 2,
        "n_wires": 4,
        "s": 2,
        "d0": 3,
        "d_fac": 5,
        "r_inj": 2,
        "physical_p": "1/10000",
    })
    assert mp["grid_tiles"]["total_tiles"] == 12 and mp["n_cuts"] == 3
    return f"LRAT tamper/verify + {cad_msg} + surface & malleable OK"


def main() -> int:
    t0 = time.monotonic()
    legs: list[tuple[str, Callable[[], str]]] = [
        ("P0_zero_float_and_div", leg_p0_zero_float_and_div),
        ("P1_P2_catalog_statevector", leg_p1_p2_catalog_and_statevector),
        ("P3_catalytic_bounds", leg_p3_catalytic_bounds),
        ("P4_malleable_cuts", leg_p4_malleable_cuts),
        ("P5_cross_lineage_ftqc_magic", leg_p5_cross_lineage_ftqc_magic),
        ("P6_refusals_and_ftqc_verify", leg_p6_refusals_and_ftqc_verify),
        ("P7_lrat_and_surface", leg_p7_lrat_and_surface),
    ]
    for label, fn in legs:
        lt0 = time.monotonic()
        detail = fn()
        dt = time.monotonic() - lt0
        print(f"PASS {label} ({dt:.2f}s): {detail}")
    total_dt = time.monotonic() - t0
    print(f"ALL {len(legs)} LEGS PASSED in {total_dt:.2f}s")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
