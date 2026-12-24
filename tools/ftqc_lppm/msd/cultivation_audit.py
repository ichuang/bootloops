"""Q5: Schur-square capacity & non-CSS Clifford-check boundary auditor.

Pure integer / Fraction / Z[omega_8] arithmetic (zero floats, zero ast.Div).
"""
from __future__ import annotations

from fractions import Fraction
from typing import Any, Dict, List, Sequence, Tuple

from ftqc_magic.ir import PhasePolynomialTarget
from ftqc_magic.limits import (
    SignedStabilizerFactory,
    build_bgm_3t_to_cs_factory,
    build_bgm_6t_to_cccz_factory,
    build_bgm_9t_to_1t_factory,
)
from ftqc_magic.matrix import BinaryFactory, parent_capacity

from .sparse_lppm_compiler import gf2_rank, popcount


def build_bicycle_chain_hx(ell: int, m: int) -> Tuple[int, List[int]]:
    """Construct exact X-check matrix H_X of Bicycle-Chain code BC(ell, m) on n = 2*ell*m qubits."""
    # BC(ell, m) from Yu et al. (2026): two blocks of size ell*m with cyclic ring Z_{ell*m}
    # Let N = ell*m; standard self-dual bicycle-chain checks A = 1 + x + x^ell (or similar cyclic polynomial)
    # Specifically for BC(ell, m) in Steane/Yu et al.: H_X = [A | B] where A = 1 + x + x^a, B = 1 + x^b + x^c
    # Here we test the canonical Yu et al. BC(ell, 7) / BC(ell, 5) cyclic family on Z_{ell*m}:
    N = ell * m
    n = 2 * N

    def cyc_row(shifts_a: Sequence[int], shifts_b: Sequence[int], pos: int) -> int:
        row = 0
        for s in shifts_a:
            row ^= 1 << ((pos + s) % N)
        for s in shifts_b:
            row ^= 1 << (N + ((pos + s) % N))
        return row

    # Standard Yu et al. (2026) BC(ell, m) polynomial a = 1 + y^3 + x y^2 + x y^4, H_X = [A | A^T]
    N = ell * m
    n = 2 * N
    monomials = ((0, 0), (0, 3), (1, 2), (1, 4))

    def qidx(beta: int, i: int, j: int) -> int:
        return beta * N + (i % ell) * m + (j % m)

    rows: List[int] = []
    for i0 in range(ell):
        for j0 in range(m):
            row = 0
            for dx, dy in monomials:
                row ^= 1 << qidx(0, i0 + dx, j0 + dy)
                row ^= 1 << qidx(1, i0 - dx, j0 - dy)
            rows.append(row)
    return n, rows


def audit_code_schur_capacity(
    name: str,
    check_rows: Sequence[int],
    n: int,
) -> Dict[str, Any]:
    """Audit Schur-square capacity kappa(S) and whether any non-Clifford moment exists in V(S)."""
    r_s = gf2_rank(check_rows)
    try:
        cap = parent_capacity(list(check_rows), n)
    except Exception as exc:
        return {
            "name": name,
            "n": n,
            "rank_S": r_s,
            "schur_contained": False,
            "kappa": 0,
            "has_non_clifford_moment": False,
            "reason": str(exc),
        }
    q_basis = list(cap.get("quotient_basis", ()))
    kappa = len(q_basis)
    has_nc = False
    if kappa > 0:
        try:
            fac = BinaryFactory(
                k=kappa,
                r=r_s,
                n=n,
                output_rows=tuple(q_basis),
                check_rows=tuple(check_rows[:r_s]),
                gamma=(1,) * n,
                name=name,
            )
            fac.verify_algebraic_structure(require_non_idle_outputs=True)
            has_nc = True
        except Exception:
            # Also check 1-row subsets in case some directions are non-Clifford and others idle
            for vec in q_basis:
                if (popcount(vec) & 1) == 1:
                    has_nc = True
                    break
    return {
        "name": name,
        "n": n,
        "rank_S": r_s,
        "schur_contained": True,
        "kappa": kappa,
        "has_non_clifford_moment": has_nc,
        "reason": "OK" if has_nc else "IDLE-OUTPUT-DIRECTION (Clifford-only quotient)",
    }


def audit_non_css_clifford_checks(p_num: int = 1, p_den: int = 1000) -> List[Dict[str, Any]]:
    """Audit exact rational acceptance and conditional error of non-CSS signed stabilizer factories."""
    p = Fraction(p_num, p_den)
    results: List[Dict[str, Any]] = []
    for builder, label, tgt_name, d_claim in (
        (build_bgm_9t_to_1t_factory, "bgm_9_1_2_t", "T", 2),
        (build_bgm_6t_to_cccz_factory, "bgm_6_4_1_cccz", "CCCZ", 1),
        (build_bgm_3t_to_cs_factory, "bgm_3_2_1_cs", "CS", 1),
    ):
        fac = builder()
        target = PhasePolynomialTarget.named(tgt_name)
        contract, rep = fac.certify_collapse(target, claimed_distance=d_claim, p_input=p)
        p_acc_0 = Fraction(int(rep["g00_scaled"]["a"]), int(rep["denom_scale"]))
        results.append(
            {
                "name": label,
                "n": fac.n,
                "k": fac.k,
                "p_acc_0": str(p_acc_0),
                "acceptance_at_p": str(contract.acceptance_lower),
                "infidelity_at_p": str(contract.conditional_infidelity_upper),
                "distance": int(rep["exact_distance"]),
                "lppm_affine_legal": False,
            }
        )
    # Also audit Steane [[7,1,3]] CSS exact acceptance on |T>^7:
    steane_hx = [0b1111000, 0b1100110, 0b1010101]
    stabs: List[str] = []
    for row in steane_hx:
        stabs.append("+" + "".join("X" if (row >> j) & 1 else "I" for j in range(7)))
        stabs.append("+" + "".join("Z" if (row >> j) & 1 else "I" for j in range(7)))
    steane_css = SignedStabilizerFactory(
        n=7,
        k=1,
        stabilizers=tuple(stabs),
        logical_paulis=(("+" + "X" * 7, "+" + "Z" * 7),),
        name="steane_7_1_3_css_on_t7",
    )
    _, rep_s = steane_css.certify_collapse(PhasePolynomialTarget.named("T"), claimed_distance=1, p_input=p)
    p_acc_steane = Fraction(int(rep_s["g00_scaled"]["a"]), int(rep_s["denom_scale"]))
    results.append(
        {
            "name": "steane_7_1_3_css_on_t7",
            "n": 7,
            "k": 1,
            "p_acc_0": str(p_acc_steane),
            "distance": int(rep_s["exact_distance"]),
            "lppm_affine_legal": False,
        }
    )
    return results
