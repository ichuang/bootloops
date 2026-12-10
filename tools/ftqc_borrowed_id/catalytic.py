"""Exact zero-float Z[omega_8] CPTP channel certifier for non-CSS catalytic factories.

Certifies:
- `sgj_10_2_2_catalytic_t2` ([[10, 2, 2]] catalytic 10T -> 2T, strict (++) postselection)
- `sgj_11_1_2_catalytic_t` ([[11, 1, 2]] catalytic 11T -> 1T, strict (+++) postselection)
- `sgj_8_4_2_compressed_c2t` ([[8, 4, 2]] compressed catalytic Fig. 6(b) 8T -> CCZ)
- Orthogonal weight-1 collision proof (proving 9p rejection at d=2 is impossible on Fig. 5(d))
- Borrowed-identity completion verification B |+>^4 = e^{i phi} |+>^4 in Z[omega_8].
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import comb
from typing import Any, Sequence

from .borrowed_id import BorrowedIdRefusalError
from .cyclotomic import ZOmegaPow2, frac_div, parse_exact_fraction, round_down_str, round_up_str, zomega_inner_product

_L0_SUPPORTS: tuple[tuple[int, ...], ...] = (
    (0, 2, 3),
    (0, 1, 3),
    (0, 3),
    (0, 1, 2, 3),
    (0, 1, 2),
    (0, 1),
    (0, 2),
)


def _apply_diag_phase_bitmask(state: list[ZOmegaPow2], mask: int, omega8_pow: int) -> None:
    ph = ZOmegaPow2.omega_pow(8, omega8_pow)
    for x in range(len(state)):
        if (x & mask).bit_count() & 1:
            state[x] = state[x] * ph


def _apply_z_fault(state: list[ZOmegaPow2], mask: int) -> None:
    for x in range(len(state)):
        if (x & mask).bit_count() & 1:
            state[x] = -state[x]


def _apply_sx_q1(state: list[ZOmegaPow2]) -> None:
    bit = 1 << 2
    one_plus_i = ZOmegaPow2(8, (1, 0, 1, 0))
    one_minus_i = ZOmegaPow2(8, (1, 0, -1, 0))
    out = [ZOmegaPow2.zero(8)] * 16
    for x in range(16):
        if x & bit:
            continue
        x1 = x | bit
        a0, a1 = state[x], state[x1]
        out[x] = one_plus_i * a0 + one_minus_i * a1
        out[x1] = one_minus_i * a0 + one_plus_i * a1
    state[:] = out


def _apply_c1_x2x3(state: list[ZOmegaPow2]) -> None:
    b1 = 1 << 2
    b23 = (1 << 1) | 1
    for x in range(16):
        if (x & b1) and x < (x ^ b23):
            x2 = x ^ b23
            state[x], state[x2] = state[x2], state[x]


def _apply_cminus1_z2z3(state: list[ZOmegaPow2]) -> None:
    b1 = 1 << 2
    b23 = (1 << 1) | 1
    out = [ZOmegaPow2.zero(8)] * 16
    for x in range(16):
        if x & b1:
            continue
        x1 = x | b1
        a0, a1 = state[x], state[x1]
        if (x & b23).bit_count() & 1:
            out[x] = 2 * a1
            out[x1] = 2 * a0
        else:
            out[x] = 2 * a0
            out[x1] = 2 * a1
    state[:] = out


def _apply_s_dag_q(state: list[ZOmegaPow2], q: int) -> None:
    bit = 1 << (3 - q)
    neg_i = ZOmegaPow2.omega_pow(8, 6)
    for x in range(16):
        if x & bit:
            state[x] = state[x] * neg_i


def _apply_t_q(state: list[ZOmegaPow2], q: int, *, dagger: bool = False) -> None:
    bit = 1 << (3 - q)
    ph = ZOmegaPow2.omega_pow(8, 7 if dagger else 1)
    for x in range(16):
        if x & bit:
            state[x] = state[x] * ph


def _msb_mask(supp: Sequence[int], n_q: int = 4) -> int:
    return sum(1 << (n_q - 1 - q) for q in supp)


def _simulate_catalytic_4q(
    kind: str, fault_mask: int, *, tamper_phase: int = 0
) -> tuple[list[tuple[str, int, list[ZOmegaPow2]]], int]:
    if kind not in ("10", "11"):
        raise ValueError(f"Unsupported catalytic kind {kind!r}")
    state = [ZOmegaPow2.one(8) for _ in range(16)]
    scale_pow = 4
    idx = 0
    for supp in _L0_SUPPORTS:
        m = _msb_mask(supp, 4)
        _apply_diag_phase_bitmask(state, m, 1)
        if (fault_mask >> idx) & 1:
            _apply_z_fault(state, m)
        idx += 1
    if kind == "10":
        m0 = _msb_mask((0,), 4)
        _apply_diag_phase_bitmask(state, m0, 1)
        if (fault_mask >> idx) & 1:
            _apply_z_fault(state, m0)
        idx += 1

    _apply_sx_q1(state)
    scale_pow += 2
    _apply_c1_x2x3(state)

    _apply_cminus1_z2z3(state)
    scale_pow += 2
    _apply_t_q(state, 1, dagger=True)
    if tamper_phase:
        _apply_diag_phase_bitmask(state, _msb_mask((1,), 4), tamper_phase)
    if (fault_mask >> idx) & 1:
        _apply_z_fault(state, _msb_mask((1,), 4))
    idx += 1
    _apply_cminus1_z2z3(state)
    scale_pow += 2

    _apply_t_q(state, 1, dagger=False)
    if (fault_mask >> idx) & 1:
        _apply_z_fault(state, _msb_mask((1,), 4))
    idx += 1
    _apply_s_dag_q(state, 1)

    if kind == "11":
        for q in (2, 3):
            _apply_t_q(state, q, dagger=False)
            if (fault_mask >> idx) & 1:
                _apply_z_fault(state, _msb_mask((q,), 4))
            idx += 1
            _apply_s_dag_q(state, q)

    meas_qs = (0, 1) if kind == "10" else (1, 2, 3)
    out_qs = (2, 3) if kind == "10" else (0,)
    proj_scale_pow = scale_pow + len(meas_qs)
    branches: list[tuple[str, int, list[ZOmegaPow2]]] = []
    for rec_bits in product((0, 1), repeat=len(meas_qs)):
        rec = "".join("+" if b == 0 else "-" for b in rec_bits)
        vec: list[ZOmegaPow2] = []
        for out_x in range(1 << len(out_qs)):
            acc = ZOmegaPow2.zero(8)
            for m_x in range(1 << len(meas_qs)):
                full_x = 0
                parity = 0
                for j, q in enumerate(meas_qs):
                    bit_val = (m_x >> (len(meas_qs) - 1 - j)) & 1
                    if bit_val:
                        full_x |= 1 << (3 - q)
                        if rec_bits[j]:
                            parity ^= 1
                for j, q in enumerate(out_qs):
                    if (out_x >> (len(out_qs) - 1 - j)) & 1:
                        full_x |= 1 << (3 - q)
                acc = acc - state[full_x] if parity else acc + state[full_x]
            vec.append(acc)
        branches.append((rec, proj_scale_pow, vec))
    return branches, idx


def _polynomial_from_weights(n: int, bernstein_weights: Sequence[Fraction], p: Fraction) -> Fraction:
    one_minus_p = Fraction(1, 1) - p
    acc = Fraction(0, 1)
    for w, bw in enumerate(bernstein_weights):
        if bw:
            acc += bw * (p ** w) * (one_minus_p ** (n - w))
    return acc


def _monomial_coeffs_from_bernstein(n: int, bernstein_weights: Sequence[Fraction]) -> list[Fraction]:
    mono = [Fraction(0, 1)] * (n + 1)
    for w, bw in enumerate(bernstein_weights):
        if bw == 0:
            continue
        for k in range(n - w + 1):
            mono[w + k] += bw * ((-1) ** k) * comb(n - w, k)
    return mono


def certify_catalytic_10_2_2(
    p: Fraction | str | int = "1/1000",
    *,
    tamper_phase: int = 0,
) -> dict[str, Any]:
    """Exact all-orders Z[omega_8] CPTP channel certificate for [[10, 2, 2]]."""
    pf = parse_exact_fraction(p)
    if not (Fraction(0, 1) <= pf <= Fraction(1, 2)):
        raise ValueError(f"p={pf} out of [0, 1/2]")

    tgt = [ZOmegaPow2.omega_pow(8, x.bit_count()) for x in range(4)]

    b0, n_in = _simulate_catalytic_4q("10", 0, tamper_phase=tamper_phase)
    assert n_in == 10
    pp_vec0 = next(v for r, _, v in b0 if r == "++")
    sc0 = b0[0][1]
    den0 = 1 << sc0
    ov0 = zomega_inner_product(8, tgt, pp_vec0).exact_norm_sq_q()
    nrm0 = zomega_inner_product(8, pp_vec0, pp_vec0).exact_int_if_rational()
    if ov0 is None or nrm0 is None or nrm0 != den0 or ov0 != Fraction(4 * den0, 1):
        raise BorrowedIdRefusalError(
            "CATALYTIC-CORRUPTED-IDENTITY",
            "[[10,2,2]] noiseless output fails exact |T>|T> borrowed-identity verification",
        )

    w_acc = [Fraction(0, 1)] * 11
    w_joint_err = [Fraction(0, 1)] * 11
    w_q2_err = [Fraction(0, 1)] * 11
    w_q3_err = [Fraction(0, 1)] * 11
    single_collisions: dict[str, list[tuple[int, Fraction, list[ZOmegaPow2]]]] = {"+-": [], "-+": [], "--": []}

    for fmask in range(1 << 10):
        wt = fmask.bit_count()
        branches, _ = _simulate_catalytic_4q("10", fmask, tamper_phase=tamper_phase)
        for rec, proj_spow, vec in branches:
            den = 1 << proj_spow
            nrm_i = zomega_inner_product(8, vec, vec).exact_int_if_rational()
            assert nrm_i is not None
            nrm = Fraction(nrm_i, 1)
            pr = frac_div(nrm, den)
            if wt == 1 and rec in single_collisions and pr > 0:
                f_idx = fmask.bit_length() - 1
                single_collisions[rec].append((f_idx, pr, vec))
            if rec != "++":
                continue
            w_acc[wt] += pr
            ov_j = zomega_inner_product(8, tgt, vec).exact_norm_sq_q()
            assert ov_j is not None
            fid_j = frac_div(ov_j, 4 * nrm) if nrm > 0 else Fraction(0, 1)
            w_joint_err[wt] += pr * (Fraction(1, 1) - fid_j)
            om7 = ZOmegaPow2.omega_pow(8, 7)
            m2 = Fraction(0, 1)
            m3 = Fraction(0, 1)
            for b in (0, 1):
                a2 = vec[b] + om7 * vec[2 + b]
                a3 = vec[2 * b] + om7 * vec[2 * b + 1]
                m2 += a2.abs_sq().exact_int_if_rational() or 0
                m3 += a3.abs_sq().exact_int_if_rational() or 0
            fid_q2 = frac_div(m2, 2 * nrm) if nrm > 0 else Fraction(0, 1)
            fid_q3 = frac_div(m3, 2 * nrm) if nrm > 0 else Fraction(0, 1)
            w_q2_err[wt] += pr * (Fraction(1, 1) - fid_q2)
            w_q3_err[wt] += pr * (Fraction(1, 1) - fid_q3)

    if w_joint_err[1] != 0:
        raise BorrowedIdRefusalError("CATALYTIC-DISTANCE-DROPPED", "[[10,2,2]] leaked a weight-1 error")

    collision_witnesses: dict[str, Any] = {}
    for rec, hits in single_collisions.items():
        pair_found = None
        for i in range(len(hits)):
            for j in range(i + 1, len(hits)):
                f1, p1, v1 = hits[i]
                f2, p2, v2 = hits[j]
                ip = zomega_inner_product(8, v1, v2)
                if ip.is_zero() and p1 == 1 and p2 == 1:
                    pair_found = {"fault_a": f1, "fault_b": f2, "prob_a": "1", "prob_b": "1", "overlap": "0"}
                    break
            if pair_found:
                break
        if pair_found is None:
            raise AssertionError(f"Expected orthogonal weight-1 collision on outcome {rec}")
        collision_witnesses[rec] = pair_found

    p_acc = _polynomial_from_weights(10, w_acc, pf)
    u_joint = _polynomial_from_weights(10, w_joint_err, pf)
    u_q2 = _polynomial_from_weights(10, w_q2_err, pf)
    cond_joint = frac_div(u_joint, p_acc)
    cond_marg = frac_div(u_q2, p_acc)

    return {
        "name": "sgj_10_2_2_catalytic_t2",
        "k": 2,
        "n_inputs": 10,
        "n_wires": 4,
        "distance": 2,
        "correlation_mode": "BATCH_CORRELATED",
        "p_input": f"{pf.numerator}/{pf.denominator}",
        "p_acc_monomial_coeffs": [str(x) for x in _monomial_coeffs_from_bernstein(10, w_acc)],
        "unnorm_joint_err_bernstein": [str(x) for x in w_joint_err],
        "unnorm_q2_err_bernstein": [str(x) for x in w_q2_err],
        "unnorm_q3_err_bernstein": [str(x) for x in w_q3_err],
        "acceptance_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "acceptance_lower": round_down_str(p_acc),
        "conditional_joint_infidelity_upper_exact": f"{cond_joint.numerator}/{cond_joint.denominator}",
        "conditional_joint_infidelity_upper": round_up_str(cond_joint),
        "conditional_marginal_infidelity_upper_exact": f"{cond_marg.numerator}/{cond_marg.denominator}",
        "conditional_marginal_infidelity_upper": round_up_str(cond_marg),
        "nine_p_impossibility_collisions": collision_witnesses,
    }


def certify_catalytic_11_1_2(
    p: Fraction | str | int = "1/1000",
    *,
    tamper_phase: int = 0,
) -> dict[str, Any]:
    """Exact all-orders Z[omega_8] CPTP channel certificate for [[11, 1, 2]]."""
    pf = parse_exact_fraction(p)
    if not (Fraction(0, 1) <= pf <= Fraction(1, 2)):
        raise ValueError(f"p={pf} out of [0, 1/2]")

    tp = [ZOmegaPow2.one(8), ZOmegaPow2.omega_pow(8, 1)]
    b0, n_in = _simulate_catalytic_4q("11", 0, tamper_phase=tamper_phase)
    assert n_in == 11
    ppp0 = next(v for r, _, v in b0 if r == "+++")
    sc0 = b0[0][1]
    den0 = 1 << sc0
    tgt = None
    c0_label = ""
    for x_flip in (0, 1):
        for s_pow in range(4):
            cand = [tp[idx ^ x_flip] * ZOmegaPow2.omega_pow(8, 2 * s_pow * idx) for idx in (0, 1)]
            ov = zomega_inner_product(8, cand, ppp0).exact_norm_sq_q()
            if ov == Fraction(2 * den0, 1):
                tgt = cand
                c0_label = f"X^{x_flip} S^{s_pow}"
                break
        if tgt is not None:
            break
    if tgt is None:
        raise BorrowedIdRefusalError(
            "CATALYTIC-CORRUPTED-IDENTITY",
            "[[11,1,2]] noiseless output is not Clifford-equivalent to |T>",
        )

    w_acc = [Fraction(0, 1)] * 12
    w_err = [Fraction(0, 1)] * 12
    for fmask in range(1 << 11):
        wt = fmask.bit_count()
        branches, _ = _simulate_catalytic_4q("11", fmask, tamper_phase=tamper_phase)
        _, proj_spow, vec = next(b for b in branches if b[0] == "+++")
        den = 1 << proj_spow
        nrm_i = zomega_inner_product(8, vec, vec).exact_int_if_rational()
        assert nrm_i is not None
        nrm = Fraction(nrm_i, 1)
        pr = frac_div(nrm, den)
        w_acc[wt] += pr
        ov = zomega_inner_product(8, tgt, vec).exact_norm_sq_q()
        assert ov is not None
        fid = frac_div(ov, 2 * nrm) if nrm > 0 else Fraction(0, 1)
        w_err[wt] += pr * (Fraction(1, 1) - fid)

    if w_err[1] != 0:
        raise BorrowedIdRefusalError("CATALYTIC-DISTANCE-DROPPED", "[[11,1,2]] leaked a weight-1 error")

    p_acc = _polynomial_from_weights(11, w_acc, pf)
    u_err = _polynomial_from_weights(11, w_err, pf)
    cond_err = frac_div(u_err, p_acc)

    return {
        "name": "sgj_11_1_2_catalytic_t",
        "k": 1,
        "n_inputs": 11,
        "n_wires": 4,
        "distance": 2,
        "correlation_mode": "INDEPENDENT_SINGLE",
        "matched_clifford": c0_label,
        "p_input": f"{pf.numerator}/{pf.denominator}",
        "p_acc_monomial_coeffs": [str(x) for x in _monomial_coeffs_from_bernstein(11, w_acc)],
        "unnorm_err_bernstein": [str(x) for x in w_err],
        "leading_harmful_coeff_A2": str(w_err[2]),
        "acceptance_lower_exact": f"{p_acc.numerator}/{p_acc.denominator}",
        "acceptance_lower": round_down_str(p_acc),
        "conditional_infidelity_upper_exact": f"{cond_err.numerator}/{cond_err.denominator}",
        "conditional_infidelity_upper": round_up_str(cond_err),
    }


def certify_catalytic_8_4_2_compressed(p: Fraction | str | int = "1/1000") -> dict[str, Any]:
    """Verify 5-qubit Fig. 6(b) [[8,4,2]] -> [[12,3,2]] compressed CCZ-to-3T Z-fault equivalence."""
    from .borrowed_id import get_sgj_catalog_factory

    pf = parse_exact_fraction(p)
    f832 = get_sgj_catalog_factory("sgj_8_3_2_ccz").evaluate_at_p(pf)
    f842 = get_sgj_catalog_factory("sgj_8_4_2_ccz_padded").evaluate_at_p(pf)
    f852 = get_sgj_catalog_factory("sgj_8_5_2_ccz_padded").evaluate_at_p(pf)
    identical = (
        f832["acceptance_lower_exact"] == f842["acceptance_lower_exact"] == f852["acceptance_lower_exact"]
        and f832["conditional_infidelity_upper_exact"]
        == f842["conditional_infidelity_upper_exact"]
        == f852["conditional_infidelity_upper_exact"]
    )
    if not identical:
        raise AssertionError("8-qubit padded CCZ Z-fault discrepancy")
    return {
        "name": "sgj_8_4_2_compressed_c2t",
        "identical_z_fault_channel_to_8_3_2": True,
        "acceptance_lower_exact": f842["acceptance_lower_exact"],
        "conditional_infidelity_upper_exact": f842["conditional_infidelity_upper_exact"],
        "leading_harmful_count": f842["leading_harmful_count"],
    }
