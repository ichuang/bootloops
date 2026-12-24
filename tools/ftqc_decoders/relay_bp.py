"""Clean-room zero-float Disordered-Memory Relay Belief Propagation (`Relay-BP`).

Implements the message-passing equations of:
  * T. Muller / T. Maurer et al. (IBM Quantum), "Improved belief propagation is sufficient
    for real-time decoding of quantum memory", arXiv:2506.01779 (2025).
  * Table 7 parameterization used by J. Blue, Z. He, H. Zhou, and I. L. Chuang,
    "Full Extractors for Logical Processing in Hypergraph Product Codes",
    arXiv:2606.03507v2 (2026).

Modes:
  * `memory_mode="legacy"` (default): preserves original `ftqc_decoders` behavior exactly.
  * `memory_mode="dmem"`: exact integer DMem-BP with uniform leg-0 memory `gamma0`,
    disordered per-variable rational memory strengths `gamma_v in [gamma_min, gamma_max]`
    anchored at channel prior `L_0` (`Lambda_v(t) = floor(((g_den - g_v) * L_0[v] + g_v * M_v(t-1)) / g_den)`),
    deterministic `SplitMix64` (or `SHA-256`) PRNG, `parallel` or check-layered `serial`
    schedules, and explicit 64-bit signed overflow guard matching `accel/relay_bp_exact.cpp`.

Zero `float` or `complex` literals or builtin names appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
from math import lcm
from typing import Any

from .bp_osd import DecodeResult, run_bp_nms
from .decimal_bounds import RefusalError
from .dem import DecodingProblem, bit_positions

_MASK64 = (1 << 64) - 1
_I62_LIMIT = 1 << 62

BLUE_2026_TABLE7_PARAMS: dict[str, Any] = {
    "algorithm": "relay_bp",
    "gamma0": "7/20",
    "pre_iters": 200,
    "num_relays": 10,
    "iters_per_relay": 200,
    "gamma_min": "1/5",
    "gamma_max": "3/5",
    "alpha": "3/4",
    "stop_n_solutions": 1,
    "memory_mode": "dmem",
    "schedule": "serial",
    "prng": "splitmix64",
}


def _splitmix64(x: int) -> int:
    """Platform-independent 64-bit unsigned SplitMix64 mixing function (exact mod 2^64)."""
    x = (x + 0x9E3779B97F4A7C15) & _MASK64
    x = ((x ^ (x >> 30)) * 0xBF58476D1CE4E5B9) & _MASK64
    x = ((x ^ (x >> 27)) * 0x94D049BB133111EB) & _MASK64
    return (x ^ (x >> 31)) & _MASK64


def _deterministic_memory_numerators(
    seed: int,
    leg: int,
    num_vars: int,
    num_min: int,
    num_max: int,
    prng: str = "sha256",
) -> list[int]:
    """Deterministic platform-independent integer PRNG over `[num_min, num_max]`."""
    span = num_max - num_min + 1
    if span == 1:
        return [num_min] * num_vars
    if prng == "splitmix64":
        leg_mix = (seed & _MASK64) ^ (((leg & _MASK64) * 0x9E3779B97F4A7C15) & _MASK64)
        return [num_min + (_splitmix64(leg_mix ^ ((v + 1) & _MASK64)) % span) for v in range(num_vars)]
    if prng == "sha256":
        out: list[int] = []
        counter = 0
        while len(out) < num_vars:
            digest = hashlib.sha256(f"relay_bp:{seed}:{leg}:{counter}".encode("ascii")).digest()
            for k in range(0, 32, 4):
                if len(out) >= num_vars:
                    break
                word = int.from_bytes(digest[k : k + 4], "little")
                out.append(num_min + (word % span))
            counter += 1
        return out
    raise RefusalError("INVALID-PRNG", f"prng must be 'sha256' or 'splitmix64', got {prng!r}")


def _clamp_int(val: int, lo: int, hi: int) -> int:
    if val > hi:
        return hi
    if val < lo:
        return lo
    return val


def _check_dmem_overflow_guard(
    cap_msg: int,
    g_den: int,
    g0_num: int,
    g_num_min: int,
    g_num_max: int,
    a_num: int,
    a_den: int,
    sum_abs_l0: int,
    num_vars: int,
    max_col_deg: int,
    max_check_deg: int,
) -> None:
    """Enforce strict signed 64-bit overflow bounds matching `accel/relay_bp_exact.cpp`."""
    if cap_msg <= 0 or g_den <= 0 or a_num <= 0 or a_den <= 0:
        raise RefusalError("FIXED-POINT-OVERFLOW-RISK", "Fixed-point parameters must be strictly positive")
    max_g_coeff = max(
        abs(g_den - g0_num) + abs(g0_num),
        abs(g_den - g_num_min) + abs(g_num_min),
        abs(g_den - g_num_max) + abs(g_num_max),
    )
    if (
        g_den >= _I62_LIMIT
        or a_den >= _I62_LIMIT
        or sum_abs_l0 >= _I62_LIMIT
        or num_vars * cap_msg >= _I62_LIMIT
        or max_g_coeff * cap_msg >= _I62_LIMIT
        or a_den * (cap_msg + 1) >= _I62_LIMIT
        or (2 * a_num) * (cap_msg + 1) >= _I62_LIMIT
        or (max_col_deg + 1) * cap_msg >= _I62_LIMIT
        or (max_check_deg + 1) * cap_msg >= _I62_LIMIT
        or (cap_msg + 1) >= _I62_LIMIT
    ):
        raise RefusalError(
            "FIXED-POINT-OVERFLOW-RISK",
            f"Parameters exceed int64 safety bound 2^62 (cap={cap_msg}, g_den={g_den}, max_g_coeff={max_g_coeff}, max_col_deg={max_col_deg})",
        )


def _decode_relay_bp_dmem(
    problem: DecodingProblem,
    syndrome: int,
    *,
    pre_iters: int,
    num_relays: int,
    iters_per_relay: int,
    gamma0: Fraction,
    gamma_min: Fraction,
    gamma_max: Fraction,
    alpha: Fraction,
    stop_n_solutions: int,
    seed: int,
    schedule: str,
    prng: str,
    cap_msg: int | None,
    return_posteriors: bool,
) -> DecodeResult:
    """Exact integer DMem-BP with bit-exact parity against `accel/relay_bp_exact.cpp`."""
    if schedule not in ("parallel", "serial"):
        raise RefusalError("INVALID-BP-SCHEDULE", f"schedule must be 'parallel' or 'serial', got {schedule!r}")
    if prng not in ("sha256", "splitmix64"):
        raise RefusalError("INVALID-PRNG", f"prng must be 'sha256' or 'splitmix64', got {prng!r}")
    if not (Fraction(0) < alpha <= Fraction(1)):
        raise RefusalError("INVALID-NMS-ALPHA", f"alpha must lie in (0, 1], got {alpha}")
    if pre_iters < 0 or num_relays < 0 or iters_per_relay < 0:
        raise RefusalError("INVALID-BP-ITERS", "Iteration counts must be >= 0")

    m = problem.num_checks
    n = problem.num_mechanisms
    l0 = list(problem.weights)
    max_l0 = max((abs(w) for w in l0), default=1024)
    if cap_msg is None and max_l0 * 32 >= _I62_LIMIT:
        raise RefusalError("FIXED-POINT-OVERFLOW-RISK", f"max |L0| * 32 exceeds 2^62 bound (max_l0={max_l0})")
    c_cap = max_l0 * 32 if cap_msg is None else int(cap_msg)
    if c_cap < max_l0:
        raise RefusalError("FIXED-POINT-OVERFLOW-RISK", f"cap_msg={c_cap} is smaller than max |L0|={max_l0}")

    g_den = 256 * lcm(gamma0.denominator, gamma_min.denominator, gamma_max.denominator)
    g0_num = int(gamma0 * g_den)
    g_num_min = int(gamma_min * g_den)
    g_num_max = int(gamma_max * g_den)
    a_num = alpha.numerator
    a_den = alpha.denominator

    check_vars = [bit_positions(r) for r in problem.check_rows]
    var_checks = [bit_positions(c) for c in problem.mech_detectors]
    max_check_deg = max((len(vs) for vs in check_vars), default=0)
    max_col_deg = max((len(cs) for cs in var_checks), default=0)

    _check_dmem_overflow_guard(
        c_cap, g_den, g0_num, g_num_min, g_num_max, a_num, a_den,
        sum(abs(w) for w in l0), n, max_col_deg, max_check_deg,
    )

    if syndrome == 0:
        stats0: dict[str, Any] = {
            "memory_mode": "dmem",
            "schedule": schedule,
            "prng": prng,
            "leg_converged": 0,
            "iter_converged": 0,
            "total_iterations": 0,
            "solutions_found": 1,
            "min_unsat_checks": 0,
            "cap_msg": c_cap,
            "g_den": g_den,
        }
        if return_posteriors:
            stats0["best_posteriors"] = list(l0)
            stats0["last_posteriors"] = list(l0)
        return DecodeResult(
            decoder="relay_bp",
            error_mask=0,
            converged=True,
            observable_mask=0,
            hamming_weight=0,
            soft_weight=0,
            stats=stats0,
        )

    pos_in_check: list[dict[int, int]] = [
        {v: idx for idx, v in enumerate(check_vars[c])} for c in range(m)
    ]
    syn_bits = [(syndrome >> c) & 1 for c in range(m)]
    l0_clamped = [_clamp_int(w, -c_cap, c_cap) for w in l0]

    solutions: list[tuple[int, int, int, int, int]] = []  # (soft_w, ham_w, e_mask, leg, it)
    total_iters = 0
    m_prev = list(l0_clamped)
    best_unsat = m + 1
    best_post = list(l0_clamped)
    last_post = list(l0_clamped)

    def count_unsat(e_mask: int) -> int:
        return (problem.syndrome_of(e_mask) ^ syndrome).bit_count()

    # Leg 0 uses uniform gamma0; legs 1..num_relays draw disordered gamma_v.
    leg_schedule: list[tuple[int, int, list[int]]] = []
    if pre_iters > 0:
        leg_schedule.append((0, pre_iters, [g0_num] * n))
    for leg in range(1, num_relays + 1):
        if iters_per_relay > 0:
            gammas = _deterministic_memory_numerators(seed, leg, n, g_num_min, g_num_max, prng=prng)
            leg_schedule.append((leg, iters_per_relay, gammas))

    for leg_id, n_iters, gammas in leg_schedule:
        msg_c2v: list[list[int]] = [[0 for _ in check_vars[c]] for c in range(m)]
        if schedule == "parallel":
            init_lam = [
                _clamp_int(((g_den - gammas[v]) * l0_clamped[v] + gammas[v] * m_prev[v]) // g_den, -c_cap, c_cap)
                for v in range(n)
            ]
            msg_v2c: list[list[int]] = [[init_lam[v] for v in check_vars[c]] for c in range(m)]
            l_post = list(init_lam)
            for it in range(1, n_iters + 1):
                total_iters += 1
                lam_vec = [
                    _clamp_int(((g_den - gammas[v]) * l0_clamped[v] + gammas[v] * m_prev[v]) // g_den, -c_cap, c_cap)
                    for v in range(n)
                ]
                for c in range(m):
                    vs = check_vars[c]
                    deg = len(vs)
                    if deg == 0:
                        continue
                    v2c_row = msg_v2c[c]
                    c2v_row = msg_c2v[c]
                    total_neg = syn_bits[c]
                    min1 = c_cap + 1
                    min2 = c_cap + 1
                    min1_idx = -1
                    for k_i in range(deg):
                        val = v2c_row[k_i]
                        if val < 0:
                            total_neg ^= 1
                            mag = -val
                        else:
                            mag = val
                        if mag < min1:
                            min2 = min1
                            min1 = mag
                            min1_idx = k_i
                        elif mag < min2:
                            min2 = mag
                    for k_i in range(deg):
                        val = v2c_row[k_i]
                        other_neg = total_neg ^ (1 if val < 0 else 0)
                        best_mag = min2 if k_i == min1_idx else min1
                        sc = (a_num * best_mag) // a_den
                        if sc > c_cap:
                            sc = c_cap
                        c2v_row[k_i] = -sc if other_neg else sc

                e_hat = 0
                for v in range(n):
                    tot = lam_vec[v]
                    for c in var_checks[v]:
                        tot += msg_c2v[c][pos_in_check[c][v]]
                    l_post[v] = tot
                    m_prev[v] = _clamp_int(tot, -c_cap, c_cap)
                    if tot < 0:
                        e_hat |= 1 << v

                unsat = count_unsat(e_hat)
                if unsat < best_unsat:
                    best_unsat = unsat
                    best_post = list(l_post)
                last_post = list(l_post)
                if unsat == 0:
                    solutions.append((problem.soft_weight_of(e_hat), e_hat.bit_count(), e_hat, leg_id, it))
                    break

                for v in range(n):
                    tot_v = l_post[v]
                    for c in var_checks[v]:
                        idx_cv = pos_in_check[c][v]
                        msg_v2c[c][idx_cv] = _clamp_int(tot_v - msg_c2v[c][idx_cv], -c_cap, c_cap)
        else:
            # Check-layered serial schedule with exact unclamped sum invariant:
            # `l_post[v] == lam[v] + sum_{c in N(v)} msg_c2v[c][pos]`.
            prev_lam = [0] * n
            l_post = [0] * n
            for it in range(1, n_iters + 1):
                total_iters += 1
                for v in range(n):
                    lam_v = _clamp_int(
                        ((g_den - gammas[v]) * l0_clamped[v] + gammas[v] * m_prev[v]) // g_den,
                        -c_cap,
                        c_cap,
                    )
                    l_post[v] += lam_v - prev_lam[v]
                    prev_lam[v] = lam_v

                for c in range(m):
                    vs = check_vars[c]
                    deg = len(vs)
                    if deg == 0:
                        continue
                    c2v_row = msg_c2v[c]
                    v2c_buf = [0] * deg
                    total_neg = syn_bits[c]
                    min1 = c_cap + 1
                    min2 = c_cap + 1
                    min1_idx = -1
                    for k_i in range(deg):
                        v = vs[k_i]
                        val = _clamp_int(l_post[v] - c2v_row[k_i], -c_cap, c_cap)
                        v2c_buf[k_i] = val
                        if val < 0:
                            total_neg ^= 1
                            mag = -val
                        else:
                            mag = val
                        if mag < min1:
                            min2 = min1
                            min1 = mag
                            min1_idx = k_i
                        elif mag < min2:
                            min2 = mag
                    for k_i in range(deg):
                        v = vs[k_i]
                        val = v2c_buf[k_i]
                        other_neg = total_neg ^ (1 if val < 0 else 0)
                        best_mag = min2 if k_i == min1_idx else min1
                        sc = (a_num * best_mag) // a_den
                        if sc > c_cap:
                            sc = c_cap
                        new_c2v = -sc if other_neg else sc
                        l_post[v] += new_c2v - c2v_row[k_i]
                        c2v_row[k_i] = new_c2v

                e_hat = 0
                for v in range(n):
                    tot = l_post[v]
                    m_prev[v] = _clamp_int(tot, -c_cap, c_cap)
                    if tot < 0:
                        e_hat |= 1 << v

                unsat = count_unsat(e_hat)
                if unsat < best_unsat:
                    best_unsat = unsat
                    best_post = list(l_post)
                last_post = list(l_post)
                if unsat == 0:
                    solutions.append((problem.soft_weight_of(e_hat), e_hat.bit_count(), e_hat, leg_id, it))
                    break

        if len(solutions) >= stop_n_solutions:
            break

    if solutions:
        solutions.sort()
        best_sw, best_hw, best_e, best_leg, best_it = solutions[0]
        stats_ok: dict[str, Any] = {
            "memory_mode": "dmem",
            "schedule": schedule,
            "prng": prng,
            "leg_converged": best_leg,
            "iter_converged": best_it,
            "total_iterations": total_iters,
            "solutions_found": len(solutions),
            "min_unsat_checks": 0,
            "cap_msg": c_cap,
            "g_den": g_den,
        }
        if return_posteriors:
            stats_ok["best_posteriors"] = best_post
            stats_ok["last_posteriors"] = last_post
        return DecodeResult(
            decoder="relay_bp",
            error_mask=best_e,
            converged=True,
            observable_mask=problem.observable_of(best_e),
            hamming_weight=best_hw,
            soft_weight=best_sw,
            stats=stats_ok,
        )

    e_fail = 0
    for v in range(n):
        if best_post[v] < 0:
            e_fail |= 1 << v
    stats_fail: dict[str, Any] = {
        "memory_mode": "dmem",
        "schedule": schedule,
        "prng": prng,
        "leg_converged": None,
        "iter_converged": None,
        "total_iterations": total_iters,
        "solutions_found": 0,
        "min_unsat_checks": best_unsat,
        "cap_msg": c_cap,
        "g_den": g_den,
    }
    if return_posteriors:
        stats_fail["best_posteriors"] = best_post
        stats_fail["last_posteriors"] = last_post
    return DecodeResult(
        decoder="relay_bp",
        error_mask=e_fail,
        converged=False,
        observable_mask=problem.observable_of(e_fail),
        hamming_weight=e_fail.bit_count(),
        soft_weight=problem.soft_weight_of(e_fail),
        stats=stats_fail,
    )


def decode_relay_bp(
    problem: DecodingProblem,
    syndrome: int,
    *,
    pre_iters: int = 20,
    num_relays: int = 16,
    iters_per_relay: int = 20,
    gamma0: Fraction | None = None,
    gamma_min: Fraction = Fraction(-1, 4),
    gamma_max: Fraction = Fraction(3, 4),
    alpha: Fraction = Fraction(3, 4),
    stop_n_solutions: int = 1,
    seed: int = 20260601,
    memory_mode: str = "legacy",
    schedule: str = "parallel",
    prng: str = "sha256",
    cap_msg: int | None = None,
    return_posteriors: bool = False,
) -> DecodeResult:
    """Decode `syndrome` via clean-room zero-float `Relay-BP` (no `OSD`/`LSD` elimination)."""
    if syndrome < 0 or (syndrome >> problem.num_checks):
        raise RefusalError("SYNDROME-OUT-OF-RANGE", f"Syndrome exceeds {problem.num_checks} checks")
    if gamma_min > gamma_max:
        raise RefusalError("INVALID-GAMMA-WINDOW", f"gamma_min={gamma_min} > gamma_max={gamma_max}")
    if stop_n_solutions < 1:
        raise RefusalError("INVALID-STOP-SOLUTIONS", "stop_n_solutions must be >= 1")
    if memory_mode not in ("legacy", "dmem"):
        raise RefusalError("INVALID-MEMORY-MODE", f"memory_mode must be 'legacy' or 'dmem', got {memory_mode!r}")

    if memory_mode == "dmem":
        g0 = Fraction(0, 1) if gamma0 is None else Fraction(gamma0)
        return _decode_relay_bp_dmem(
            problem,
            syndrome,
            pre_iters=pre_iters,
            num_relays=num_relays,
            iters_per_relay=iters_per_relay,
            gamma0=g0,
            gamma_min=Fraction(gamma_min),
            gamma_max=Fraction(gamma_max),
            alpha=Fraction(alpha),
            stop_n_solutions=stop_n_solutions,
            seed=seed,
            schedule=schedule,
            prng=prng,
            cap_msg=cap_msg,
            return_posteriors=return_posteriors,
        )

    if syndrome == 0:
        return DecodeResult(
            decoder="relay_bp",
            error_mask=0,
            converged=True,
            observable_mask=0,
            hamming_weight=0,
            soft_weight=0,
            stats={"leg_converged": 0, "total_iterations": 0, "solutions_found": 1},
        )

    # Legacy mode: Leg 0 initial standard NMS pre-run
    e0, conv0, post_prev, it0 = run_bp_nms(
        problem, syndrome, max_iters=pre_iters, schedule="parallel", alpha=alpha
    )
    solutions: list[tuple[int, int, int, int]] = []  # (soft_weight, hamming_weight, error_mask, leg_id)
    if conv0:
        solutions.append((problem.soft_weight_of(e0), e0.bit_count(), e0, 0))
        if len(solutions) >= stop_n_solutions:
            st0: dict[str, Any] = {"leg_converged": 0, "total_iterations": it0, "solutions_found": 1}
            if return_posteriors:
                st0["best_posteriors"] = list(post_prev)
                st0["last_posteriors"] = list(post_prev)
            return DecodeResult(
                decoder="relay_bp",
                error_mask=e0,
                converged=True,
                observable_mask=problem.observable_of(e0),
                hamming_weight=e0.bit_count(),
                soft_weight=problem.soft_weight_of(e0),
                stats=st0,
            )

    m = problem.num_checks
    n = problem.num_mechanisms
    check_vars = [bit_positions(r) for r in problem.check_rows]
    var_checks = [bit_positions(c) for c in problem.mech_detectors]
    pos_in_check: list[dict[int, int]] = [
        {v: idx for idx, v in enumerate(check_vars[c])} for c in range(m)
    ]
    syn_bits = [(syndrome >> c) & 1 for c in range(m)]
    l0 = list(problem.weights)
    c_cap = max(l0, default=1024) * 32 if cap_msg is None else int(cap_msg)

    # Common integer denominator for gamma disorder grid (`G_DEN = 256` mixed with exact bounds)
    g_den = 256 * gamma_min.denominator * gamma_max.denominator
    g_num_min = int(gamma_min * g_den)
    g_num_max = int(gamma_max * g_den)
    a_num = alpha.numerator
    a_den = alpha.denominator

    total_iters = it0
    last_leg_posterior = list(post_prev)

    for leg in range(1, num_relays + 1):
        gammas = _deterministic_memory_numerators(seed, leg, n, g_num_min, g_num_max, prng=prng)
        # Relay reference bias blends channel prior `l0` with clamped previous-leg posterior
        l_ref = [
            max(-c_cap // 2, min(c_cap // 2, (l0[v] + last_leg_posterior[v]) // 2))
            for v in range(n)
        ]
        l_post = list(l_ref)
        msg_v2c: list[list[int]] = [[l_ref[v] for v in check_vars[c]] for c in range(m)]
        msg_c2v: list[list[int]] = [[0 for _ in check_vars[c]] for c in range(m)]

        leg_hit = False
        for _it in range(1, iters_per_relay + 1):
            total_iters += 1
            for c in range(m):
                vs = check_vars[c]
                deg = len(vs)
                if deg == 0:
                    continue
                v2c_row = msg_v2c[c]
                c2v_row = msg_c2v[c]
                total_neg = syn_bits[c]
                min1 = c_cap + 1
                min2 = c_cap + 1
                min1_idx = -1
                for k_i in range(deg):
                    val = v2c_row[k_i]
                    if val < 0:
                        total_neg ^= 1
                        mag = -val
                    else:
                        mag = val
                    if mag < min1:
                        min2 = min1
                        min1 = mag
                        min1_idx = k_i
                    elif mag < min2:
                        min2 = mag
                for k_i in range(deg):
                    val = v2c_row[k_i]
                    other_neg = total_neg ^ (1 if val < 0 else 0)
                    best_mag = min2 if k_i == min1_idx else min1
                    sc = (a_num * best_mag) // a_den
                    if sc > c_cap:
                        sc = c_cap
                    c2v_row[k_i] = -sc if other_neg else sc

            e_hat = 0
            for v in range(n):
                g_num = gammas[v]
                # Disordered memory prior: `(1 - gamma_v) * l_ref[v] + gamma_v * l_post_prev[v]`
                mem_prior = ((g_den - g_num) * l_ref[v] + g_num * l_post[v]) // g_den
                tot = mem_prior
                for c in var_checks[v]:
                    tot += msg_c2v[c][pos_in_check[c][v]]
                if tot > c_cap:
                    tot = c_cap
                elif tot < -c_cap:
                    tot = -c_cap
                l_post[v] = tot
                if tot < 0:
                    e_hat |= 1 << v

                for c in var_checks[v]:
                    idx_cv = pos_in_check[c][v]
                    raw_out = tot - msg_c2v[c][idx_cv]
                    if raw_out > c_cap:
                        raw_out = c_cap
                    elif raw_out < -c_cap:
                        raw_out = -c_cap
                    msg_v2c[c][idx_cv] = raw_out

            if problem.syndrome_of(e_hat) == syndrome:
                solutions.append((problem.soft_weight_of(e_hat), e_hat.bit_count(), e_hat, leg))
                leg_hit = True
                break

        last_leg_posterior = l_post
        if leg_hit and len(solutions) >= stop_n_solutions:
            break

    if solutions:
        solutions.sort()
        best_sw, best_hw, best_e, best_leg = solutions[0]
        st_ok: dict[str, Any] = {
            "leg_converged": best_leg,
            "total_iterations": total_iters,
            "solutions_found": len(solutions),
        }
        if return_posteriors:
            st_ok["best_posteriors"] = list(last_leg_posterior)
            st_ok["last_posteriors"] = list(last_leg_posterior)
        return DecodeResult(
            decoder="relay_bp",
            error_mask=best_e,
            converged=True,
            observable_mask=problem.observable_of(best_e),
            hamming_weight=best_hw,
            soft_weight=best_sw,
            stats=st_ok,
        )

    e_fail = 0
    for v in range(n):
        if last_leg_posterior[v] < 0:
            e_fail |= 1 << v
    st_fail: dict[str, Any] = {
        "leg_converged": None,
        "total_iterations": total_iters,
        "solutions_found": 0,
    }
    if return_posteriors:
        st_fail["best_posteriors"] = list(last_leg_posterior)
        st_fail["last_posteriors"] = list(last_leg_posterior)
    return DecodeResult(
        decoder="relay_bp",
        error_mask=e_fail,
        converged=False,
        observable_mask=problem.observable_of(e_fail),
        hamming_weight=e_fail.bit_count(),
        soft_weight=problem.soft_weight_of(e_fail),
        stats=st_fail,
    )


# Frozen PX1 DMem-Relay-BP + Windowed Tesseract card-decoder preset
# Tuned strictly on seeds 2450000..2479999 in ANALYSIS-season0-bb288-ppmx-closure-2026-12-23
# (zero tuning on certified failures or holdout seeds 2480000..2539999).
PX1_DMEM_RELAY_PRESET: dict[str, Any] = {
    "preset_name": "dmem_relay_px1",
    "env_var": "UHR_TELE_PRESET",
    "campaign": "ANALYSIS-season0-bb288-ppmx-closure-2026-12-23",
    "hybrid_card_decoder_cpp_sha256": "1aa2d86fb55976e0422611e80d64109cd68fadd36609f01375fbd8d4ba2839c4",
    "tesseract_core_hpp_sha256": "fc4f3a3b400bec40bb021f4a419c394e3b9f3624635e10442e501f694b8a7c7a",
    "pre_rebase_gate_x_hybrid_sha256": "4fa41b10d0685d93e3cd583baa0365eff703b10e646f3d5d19d1637ab64e8c04",
    "tuning_seeds": "2450000..2479999",
    "tuning_dem_card": "bb_288_12_18_lpu_compact_free_measured (ppm_x_z, ppm_x_x)",
    "params": {
        "s0_iters": 80,
        "bp_iters": 60,
        "n_legs": 1201,
        "s_stop": 40,
        "alpha_nms_str": "1.0",
        "s1_damp_str": "0.85",
        "gamma0_str": "0.10",
        "gamma_min_str": "-0.14",
        "gamma_max_str": "0.76",
        "use_dmem": True,
        "dmem_parallel": False,
        "early_s2a": False,
        "s0_early": True,
        "hybrid_enable": False,
        "hybrid_window": 4000,
        "hybrid_window_mode": 2,
        "hybrid_window_trigger": 0,
    },
}
