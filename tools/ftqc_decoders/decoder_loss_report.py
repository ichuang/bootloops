"""Zero-float decoder-loss bracket reporting and exact paired McNemar test (BootLoops item 6).

Zero `float` or `complex` literals or builtin names appear anywhere in this module
(satisfies `ftqc_decoders/selftest.py` leg `L0`).
"""

from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from typing import Any, Sequence

from .decimal_bounds import RefusalError, fraction_to_outward_strs

_PREC = 80
_PI_100 = Decimal(
    "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348253421170679"
)


def _log_fact_dec(m: int) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = _PREC + 20
        if m <= 1:
            return Decimal(0)
        if m < 600:
            acc = Decimal(0)
            for j in range(2, m + 1):
                acc += Decimal(j).ln()
            return acc
        dm = Decimal(m)
        inv = Decimal(1) / dm
        inv2 = inv * inv
        stirl = (
            inv / Decimal(12)
            - (inv * inv2) / Decimal(360)
            + (inv * inv2 * inv2) / Decimal(1260)
            - (inv * inv2 * inv2 * inv2) / Decimal(1680)
        )
        return dm * dm.ln() - dm + (dm.ln() + (Decimal(2) * _PI_100).ln()) / Decimal(2) + stirl


def _binom_cdf_le(k: int, n: int, u: Decimal) -> Decimal:
    with localcontext() as ctx:
        ctx.prec = _PREC + 20
        if u <= 0:
            return Decimal(1)
        if u >= 1:
            return Decimal(1) if k >= n else Decimal(0)
        one_m_u = Decimal(1) - u
        if k <= 400:
            p_i = (Decimal(n) * one_m_u.ln()).exp()
            s = p_i
            ratio = u / one_m_u
            for i in range(1, k + 1):
                p_i = p_i * Decimal(n - i + 1) / Decimal(i) * ratio
                s += p_i
            return min(Decimal(1), max(Decimal(0), s))
        ln_n = _log_fact_dec(n)
        log_pk = (
            ln_n - _log_fact_dec(k) - _log_fact_dec(n - k)
            + Decimal(k) * u.ln() + Decimal(n - k) * one_m_u.ln()
        )
        p_i = log_pk.exp()
        s = p_i
        thresh = Decimal("1e-60")
        if Decimal(k) <= Decimal(n) * u:
            inv_r = one_m_u / u
            for i in range(k, 0, -1):
                p_i = p_i * Decimal(i) / Decimal(n - i + 1) * inv_r
                s += p_i
                if p_i < s * thresh:
                    break
            return min(Decimal(1), max(Decimal(0), s))
        r = u / one_m_u
        tail = Decimal(0)
        p_cur = p_i
        for i in range(k + 1, n + 1):
            p_cur = p_cur * Decimal(n - i + 1) / Decimal(i) * r
            tail += p_cur
            if p_cur < tail * thresh:
                break
        return min(Decimal(1), max(Decimal(0), Decimal(1) - tail))


def _cp_upper_dec(k: int, n: int, alpha: Decimal) -> str:
    with localcontext() as ctx:
        ctx.prec = _PREC
        lo = Decimal(k) / Decimal(n)
        hi = Decimal(1)
        for _ in range(110):
            mid = (lo + hi) / Decimal(2)
            if _binom_cdf_le(k, n, mid) > alpha:
                lo = mid
            else:
                hi = mid
        ctx.rounding = ROUND_CEILING
        return str((+hi).quantize(Decimal("1e-18"), rounding=ROUND_CEILING))


def _cp_lower_dec(k: int, n: int, alpha: Decimal) -> str:
    with localcontext() as ctx:
        ctx.prec = _PREC
        u_comp = Decimal(_cp_upper_dec(n - k, n, alpha))
        ctx.rounding = ROUND_FLOOR
        lo = max(Decimal(0), Decimal(1) - u_comp)
        return str((+lo).quantize(Decimal("1e-18"), rounding=ROUND_FLOOR))


def clopper_pearson_interval_exact(
    k: int,
    n: int,
    *,
    alpha_num: int = 1,
    alpha_den: int = 40,
) -> tuple[str, str]:
    """Two-sided exact Clopper-Pearson interval (1 - 2*alpha) in outward-rounded Decimal strings."""
    if n <= 0 or k < 0 or k > n:
        raise RefusalError(f"Invalid binomial counts k={k}, n={n}")
    alpha = Decimal(alpha_num) / Decimal(alpha_den)
    lo_str = "0" if k == 0 else _cp_lower_dec(k, n, alpha)
    hi_str = "1" if k == n else _cp_upper_dec(k, n, alpha)
    return lo_str, hi_str


def classify_failure_exact(
    m: int,
    k_obs: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    syn_bits: Sequence[int],
    e_hat_cols: Sequence[int],
    obs_true_mask: int,
    *,
    true_soft_weight: int | None = None,
    converged: bool = True,
) -> dict[str, Any]:
    """Verify exact integer syndrome parity and classify failure into decoder-loss categories."""
    if not converged:
        return {
            "category": "non_converged",
            "syn_verified": False,
            "w_hat": -1,
            "w_true": true_soft_weight,
            "obs0_err": None,
            "any_err": None,
        }
    syn_check = [0] * m
    obs_hat = 0
    w_hat = 0
    for j in e_hat_cols:
        if j < 0 or j >= len(weights):
            raise RefusalError("WAVE2-ERR", f"Column index {j} out of range")
        w_hat += int(weights[j])
        for r in col_dets[j]:
            syn_check[r] ^= 1
        for l_idx in col_obs[j]:
            obs_hat ^= 1 << l_idx
    if any(syn_check[i] != (int(syn_bits[i]) & 1) for i in range(m)):
        raise RefusalError("WAVE2-ERR", "SYNDROME-CHECK-FAILED: H * e_hat != s (mod 2)")

    diff = obs_hat ^ int(obs_true_mask)
    obs0_err = bool(diff & 1)
    any_err = bool(diff != 0)
    if not any_err:
        cat = "correct"
    elif true_soft_weight is None:
        cat = "error_unknown_true_sw"
    elif w_hat <= int(true_soft_weight):
        cat = "realization_beating"
    else:
        cat = "suboptimal"
    return {
        "category": cat,
        "syn_verified": True,
        "w_hat": w_hat,
        "w_true": true_soft_weight,
        "obs_hat_hex": f"{obs_hat:x}",
        "obs0_err": obs0_err,
        "any_err": any_err,
    }


def build_decoder_loss_bracket(
    records: Sequence[dict[str, Any]],
    *,
    alpha_num: int = 1,
    alpha_den: int = 40,
) -> dict[str, Any]:
    """Summarize measured failure rate alongside decoder-loss bracket [rb_only, measured]."""
    n = len(records)
    if n <= 0:
        raise RefusalError("WAVE2-ERR", "Empty record list for decoder-loss bracket")
    n_nc = sum(1 for r in records if r.get("category") == "non_converged")
    n_sub = sum(1 for r in records if r.get("category") == "suboptimal")
    n_rb = sum(1 for r in records if r.get("category") == "realization_beating")
    n_unk = sum(1 for r in records if r.get("category") == "error_unknown_true_sw")
    n_obs0 = sum(1 for r in records if r.get("obs0_err") is True)
    n_any = sum(1 for r in records if r.get("any_err") is True)
    n_rb_obs0 = sum(1 for r in records if r.get("category") == "realization_beating" and r.get("obs0_err") is True)
    n_sub_obs0 = sum(1 for r in records if r.get("category") == "suboptimal" and r.get("obs0_err") is True)

    def _entry(k: int) -> dict[str, Any]:
        lo_s, hi_s = clopper_pearson_interval_exact(k, n, alpha_num=alpha_num, alpha_den=alpha_den)
        rl, rh = fraction_to_outward_strs(Fraction(k, n), digits=18)
        return {"count": k, "total": n, "rate_lo": rl, "rate_hi": rh, "cp95_lo": lo_s, "cp95_hi": hi_s}

    return {
        "schema": "hgp10-decoder-loss-bracket-1",
        "n_shots": n,
        "non_converged": _entry(n_nc),
        "suboptimal_any": _entry(n_sub),
        "realization_beating_any": _entry(n_rb),
        "error_unknown_true_sw": n_unk,
        "measured_obs0": _entry(n_obs0),
        "measured_any": _entry(n_any),
        "bracket_obs0_if_suboptimal_fixed": _entry(n_rb_obs0),
        "bracket_any_if_suboptimal_fixed": _entry(n_rb),
        "suboptimal_obs0_count": n_sub_obs0,
        "realization_beating_obs0_count": n_rb_obs0,
    }


def exact_mcnemar_two_sided_str(n_10: int, n_01: int) -> str:
    """Exact two-sided binomial sign test p-value as a Decimal string (zero IEEE-754 floats)."""
    if n_10 < 0 or n_01 < 0:
        raise RefusalError("WAVE2-ERR", "Negative discordant counts")
    n = n_10 + n_01
    if n == 0:
        return "1"
    k = min(n_10, n_01)
    if n <= 1000:
        comb = 1
        acc = 1
        for i in range(1, k + 1):
            comb = (comb * (n - i + 1)) // i
            acc += comb
        num = 2 * acc
        den = 1 << n
        if num >= den:
            return "1"
        with localcontext() as ctx:
            ctx.prec = _PREC
            ctx.rounding = ROUND_CEILING
            return str((Decimal(num) / Decimal(den)).quantize(Decimal("1e-18"), rounding=ROUND_CEILING))
    with localcontext() as ctx:
        ctx.prec = _PREC + 20
        ln_n = _log_fact_dec(n)
        ln_2 = Decimal(2).ln()
        log_pk = ln_n - _log_fact_dec(k) - _log_fact_dec(n - k) - Decimal(n) * ln_2
        if log_pk < Decimal("-500"):
            exp10 = log_pk / Decimal(10).ln()
            ei = int(exp10.to_integral_value(rounding=ROUND_FLOOR))
            mant = (log_pk - Decimal(ei) * Decimal(10).ln()).exp() * Decimal(2)
            return f"{mant.quantize(Decimal('0.0001'))}e{ei}"
        p_cur = log_pk.exp()
        s = p_cur
        thresh = Decimal("1e-50")
        for i in range(k, 0, -1):
            p_cur = p_cur * Decimal(i) / Decimal(n - i + 1)
            s += p_cur
            if p_cur < s * thresh:
                break
        p_two = min(Decimal(1), Decimal(2) * s)
        ctx.rounding = ROUND_CEILING
        return str(p_two.quantize(Decimal("1e-18"), rounding=ROUND_CEILING))


def classify_gate_d_family(
    *,
    family_id: str,
    fails_idle_p: int,
    shots_idle_p: int,
    fails_idle_p_div_10: int,
    shots_idle_p_div_10: int,
    best_arm_fails_idle_0: int,
    best_arm_shots_idle_0: int,
    adm_probe_w23_fails: int,
    exact_probe_w23_fails: int,
    oracle_solved_total: int,
    oracle_suboptimal_total: int,
    oracle_solved_i10: int,
    oracle_lighter_i10: int,
    fitted_slope_exponent: Fraction | None = None,
) -> dict[str, Any]:
    """Classify one gadget family under PP4 Gate D rules using exact integer/Fraction math.

    Labels:
      - `IDLE_LIMITED`: rate at idle `p` >= 10 * rate at idle `p/10`.
      - `DECODER_LIMITED`: admissible decoder fails a w=2/3 probe OR >= 80% of solved fails are suboptimal.
      - `FAULT_LIMITED`: >= 20% of solved idle-p/10 fails are true lighter faults OR slope < 3.
      - `DISTANCE_CONTRADICTED`: exact oracle fails a w=2/3 probe.

    Advances unless `DISTANCE_CONTRADICTED`, or (`FAULT_LIMITED` and idle-0 best-arm rate > 1e-3).
    """
    labels: list[str] = []
    if shots_idle_p > 0 and shots_idle_p_div_10 > 0:
        if fails_idle_p * shots_idle_p_div_10 >= 10 * fails_idle_p_div_10 * shots_idle_p and fails_idle_p > 0:
            labels.append("IDLE_LIMITED")
    dec_limited = (adm_probe_w23_fails > 0) or (
        oracle_solved_total > 0 and oracle_suboptimal_total * 5 >= oracle_solved_total * 4
    )
    if dec_limited:
        labels.append("DECODER_LIMITED")
    fault_limited = (
        oracle_solved_i10 > 0 and oracle_lighter_i10 * 5 >= oracle_solved_i10
    ) or (fitted_slope_exponent is not None and fitted_slope_exponent < Fraction(3, 1))
    if fault_limited:
        labels.append("FAULT_LIMITED")
    if exact_probe_w23_fails > 0:
        labels.append("DISTANCE_CONTRADICTED")

    idle0_gt_1e3 = (best_arm_shots_idle_0 > 0) and (best_arm_fails_idle_0 * 1000 > best_arm_shots_idle_0)
    advances = ("DISTANCE_CONTRADICTED" not in labels) and not ("FAULT_LIMITED" in labels and idle0_gt_1e3)
    return {
        "family_id": str(family_id),
        "labels": labels,
        "idle0_best_rate_gt_1e3": bool(idle0_gt_1e3),
        "advances_to_track_b": bool(advances),
        "slope_exponent_str": (
            f"{fitted_slope_exponent.numerator}/{fitted_slope_exponent.denominator}"
            if fitted_slope_exponent is not None
            else None
        ),
    }


def evaluate_gate_d(family_reports: Sequence[Mapping[str, Any]]) -> dict[str, Any]:
    """Aggregate Gate D verdicts across families and decide Kill K1."""
    advancing = [str(r["family_id"]) for r in family_reports if r.get("advances_to_track_b")]
    return {
        "schema": "ftqc-gate-d-report-1",
        "n_families": len(family_reports),
        "families": [dict(r) for r in family_reports],
        "advancing_families": advancing,
        "kill_k1_fired": len(advancing) == 0,
    }
