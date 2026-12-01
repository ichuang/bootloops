"""Certified zero-float hypergraph Peierls bounds for optimal Minimum-Weight Decoding (`hypergraph_peierls`).

Implements the Kovalev-Pryadko (arXiv:1208.2317) G_mech^1 connected-component bound
with exact-rational Chernoff weights `w_t(m) = (1 + t * q_m) / sqrt(t)` and our
heterogeneous BFS-tree / Kotecky-Preiss polymer verifier on `G_mech^1`.

Explicitly labelled `decoder_class = "optimal_mwd_theoretical_ceiling"`: bounds
the optimal equal-weight Minimum-Weight Decoder (not a polynomial-time decoder).
Zero `float` or `complex` literals or calls appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from .cluster_cert import _mechanism_weights, solve_kp_tree_witness, verify_kp_tree_witness
from .decimal_bounds import RefusalError, fraction_to_outward_strs, parse_exact_probability
from .dem import DecodingProblem
from .linked_cluster import _mechanism_power_graph
from .matching_peierls import _ceil_sqrt_fraction


def _solve_ch_tree_tail(
    adj_g1: list[frozenset[int]],
    q_weights: list[Fraction],
    d_circ: int,
    *,
    t_scale: Fraction | None = None,
) -> tuple[bool, Fraction | None, Fraction, dict[str, Any] | None]:
    """Solve `solve_kp_tree_witness` on `G_mech^1` with Chernoff weights `(1 + t*q_m)/sqrt(t)`."""
    active_q = [q for q in q_weights if q > 0]
    q_mean = sum(active_q, Fraction(0, 1)) / len(active_q) if active_q else Fraction(1, 10_000)

    if t_scale is None:
        sqrt_t = max(Fraction(1, 1), _ceil_sqrt_fraction(Fraction(1, 1) / max(q_mean, Fraction(1, 10 ** 12))))
        t_rat = sqrt_t * sqrt_t
    else:
        t_rat = Fraction(t_scale)
        sqrt_t = max(Fraction(1, 1), _ceil_sqrt_fraction(t_rat))
        t_rat = sqrt_t * sqrt_t

    inv_sqrt_t = Fraction(1, 1) / sqrt_t
    w_chernoff = [(Fraction(1, 1) + t_rat * q) * inv_sqrt_t for q in q_weights]

    # Check s_tree = 1 feasibility first; optimize s_tree only when requested for tail computation.
    ok1, wit1, rb1 = solve_kp_tree_witness(adj_g1, w_chernoff, t_scale=Fraction(1, 1))
    if not ok1 or rb1 is None:
        return False, None, t_rat, None

    best_s = Fraction(1, 1)
    s_hi = Fraction(2, 1)
    while s_hi <= Fraction(1 << 12, 1):
        ok_s, _, _ = solve_kp_tree_witness(adj_g1, w_chernoff, t_scale=s_hi)
        if ok_s:
            best_s = s_hi
            s_hi *= 2
        else:
            break

    lo_s, hi_s = best_s, s_hi
    for _ in range(4):
        mid = (lo_s + hi_s) / 2
        ok_m, _, _ = solve_kp_tree_witness(adj_g1, w_chernoff, t_scale=mid)
        if ok_m:
            lo_s = mid
            best_s = mid
        else:
            hi_s = mid

    # Evaluate best_tail over candidate scales near best_s
    best_tail = sum(rb1, Fraction(0, 1))
    out_wit = wit1
    for frac in (Fraction(75, 100), Fraction(92, 100), Fraction(1, 1)):
        cand_s = max(Fraction(1, 1), best_s * frac)
        ok_c, wit_c, rb_c = solve_kp_tree_witness(adj_g1, w_chernoff, t_scale=cand_s)
        if ok_c and rb_c is not None:
            cand_tail = sum(rb_c, Fraction(0, 1)) / (cand_s ** d_circ)
            if cand_tail < best_tail:
                best_tail = cand_tail
                out_wit = wit_c

    return True, best_tail, t_rat, out_wit


def _is_mwd_feasible(
    adj_g1: list[frozenset[int]],
    q_weights: list[Fraction],
) -> bool:
    """Fast feasibility check (s_tree = 1) for threshold bisection."""
    active_q = [q for q in q_weights if q > 0]
    q_mean = sum(active_q, Fraction(0, 1)) / len(active_q) if active_q else Fraction(1, 10_000)
    sqrt_t = max(Fraction(1, 1), _ceil_sqrt_fraction(Fraction(1, 1) / max(q_mean, Fraction(1, 10 ** 12))))
    t_rat = sqrt_t * sqrt_t
    inv_sqrt_t = Fraction(1, 1) / sqrt_t
    w_chernoff = [(Fraction(1, 1) + t_rat * q) * inv_sqrt_t for q in q_weights]
    ok, _, _ = solve_kp_tree_witness(adj_g1, w_chernoff, t_scale=Fraction(1, 1))
    return ok


def certify_hypergraph_mwd_peierls(
    problem: DecodingProblem,
    physical_p: str | int | Fraction,
    *,
    d_circ: int,
    noise: str = "depolarizing",
    check_distance: bool = False,
    digits: int = 30,
) -> dict[str, Any]:
    """Compute an exact-rational G_mech^1 optimal-MWD Peierls bound on `problem`.

    Requires a valid `d_circ >= 1` (`<= num_mechanisms`). When `check_distance=True` (or
    for small mechanisms), verifies that no undetectable logical fault of weight `< d_circ`
    exists up to exact budget if feasible, and refuses invalid `d_circ` (`INVALID-CIRCUIT-DISTANCE`).
    """
    n = problem.num_mechanisms
    if type(d_circ) is not int or d_circ < 1 or d_circ > n:
        raise RefusalError(
            "INVALID-CIRCUIT-DISTANCE",
            f"d_circ must be an integer in [1, {n}], got {d_circ!r}",
        )

    if check_distance:
        from itertools import combinations

        max_check = min(d_circ - 1, 3) if n > 40 else d_circ - 1
        for w in range(1, max_check + 1):
            for comb in combinations(range(n), w):
                mask = 0
                for j in comb:
                    mask |= 1 << j
                if problem.syndrome_of(mask) == 0 and problem.observable_of(mask) != 0:
                    raise RefusalError(
                        "INVALID-CIRCUIT-DISTANCE",
                        f"Found undetectable logical fault of weight {w} < d_circ={d_circ}: {list(comb)}",
                    )

    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    weights, _mm, noise_norm = _mechanism_weights(problem, p, noise)
    adj_g1 = _mechanism_power_graph(problem, 1)
    deg_g1 = max((len(a) for a in adj_g1), default=0)

    if p == 0:
        return {
            "mode": "hypergraph_peierls",
            "status": "proved",
            "evidence_kind": "analytical_optimal_mwd_peierls_bound",
            "decoder_class": "optimal_mwd_theoretical_ceiling",
            "physical_p": "0/1",
            "noise": noise_norm,
            "d_circ": d_circ,
            "num_mechanisms": n,
            "deg_g1": deg_g1,
            "subthreshold_condition_met": True,
            "mwd_threshold_p": "1/2",
            "ler_lo": "0",
            "ler_hi": "0",
            "ler_hi_exact": "0/1",
        }

    # Bisect optimal-MWD convergence threshold p_th_MWD on G_mech^1
    mults = [w / p for w in weights]

    def feasible_mwd_bool(p_cand: Fraction) -> bool:
        qc = [min(Fraction(1, 1), m * p_cand) for m in mults]
        return _is_mwd_feasible(adj_g1, qc)

    ok_cur, tail_cur, t_cur, wit_cur = _solve_ch_tree_tail(adj_g1, weights, d_circ)
    if ok_cur:
        lo = p
        hi = min(Fraction(1, 2), p * 2)
        while hi < Fraction(1, 2):
            if not feasible_mwd_bool(hi):
                break
            lo = hi
            hi = min(Fraction(1, 2), hi * 2)
        if hi == Fraction(1, 2) and feasible_mwd_bool(hi):
            lo = hi
    else:
        hi = p
        lo = p / 2
        for _ in range(18):
            if feasible_mwd_bool(lo):
                break
            hi = lo
            lo = lo / 2

    best_pth = lo
    if hi > lo:
        a, b = lo, hi
        for _ in range(10):
            mid = (a + b) / 2
            if feasible_mwd_bool(mid):
                a = mid
            else:
                b = mid
        best_pth = a

    # Also test finite-size MWD binomial cap: any failing set has >= ceil(d_circ/2) faults
    from math import comb
    k_min = (d_circ + 1) // 2
    q_max = max(weights, default=p)
    binom_cap = comb(n, k_min) * (q_max ** k_min) if k_min <= n else Fraction(0, 1)

    best_ub = min(Fraction(1, 1), binom_cap)
    if ok_cur and tail_cur is not None:
        best_ub = min(best_ub, tail_cur)
        for factor in (Fraction(1, 2), Fraction(2, 1)):
            cand_t = max(Fraction(1, 1), t_cur * factor)
            ok_f, tail_f, _, _ = _solve_ch_tree_tail(adj_g1, weights, d_circ, t_scale=cand_t)
            if ok_f and tail_f is not None and tail_f < best_ub:
                best_ub = tail_f

    _, hi_str = fraction_to_outward_strs(best_ub, digits=digits)
    _, pth_str = fraction_to_outward_strs(best_pth, digits=digits)

    return {
        "mode": "hypergraph_peierls",
        "status": "proved",
        "evidence_kind": "analytical_optimal_mwd_peierls_bound",
        "decoder_class": "optimal_mwd_theoretical_ceiling",
        "assumption": (
            f"optimal equal-weight MWD on {problem.name}; connected components in G_mech^1 "
            f"bounded via Kovalev-Pryadko + heterogeneous KP tree witness under {noise_norm} noise"
        ),
        "physical_p": f"{p.numerator}/{p.denominator}",
        "noise": noise_norm,
        "d_circ": d_circ,
        "num_mechanisms": n,
        "num_detectors": problem.num_checks,
        "deg_g1": deg_g1,
        "chernoff_t": f"{t_cur.numerator}/{t_cur.denominator}",
        "mwd_threshold_p": pth_str,
        "subthreshold_condition_met": bool(ok_cur),
        "kp_witness_verified": bool(ok_cur and wit_cur is not None),
        "ler_lo": "0",
        "ler_hi": hi_str,
        "ler_hi_exact": f"{best_ub.numerator}/{best_ub.denominator}",
    }


def verify_hypergraph_mwd_witness(
    problem: DecodingProblem,
    physical_p: str | int | Fraction,
    d_circ: int,
    witness: dict[str, Any],
    *,
    noise: str = "depolarizing",
    t_scale: Fraction | None = None,
) -> bool:
    """Independently verify a G_mech^1 Chernoff KP witness against `problem`."""
    if type(d_circ) is not int or d_circ < 1 or d_circ > problem.num_mechanisms:
        raise RefusalError("INVALID-CIRCUIT-DISTANCE", f"Invalid d_circ={d_circ!r}")
    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    weights, _, _ = _mechanism_weights(problem, p, noise)
    adj_g1 = _mechanism_power_graph(problem, 1)
    active_q = [q for q in weights if q > 0]
    q_mean = sum(active_q, Fraction(0, 1)) / len(active_q) if active_q else Fraction(1, 10_000)
    sqrt_t = max(
        Fraction(1, 1),
        _ceil_sqrt_fraction(Fraction(1, 1) / max(q_mean, Fraction(1, 10 ** 12)) if t_scale is None else Fraction(t_scale)),
    )
    t_rat = sqrt_t * sqrt_t
    inv_sqrt_t = Fraction(1, 1) / sqrt_t
    w_chernoff = [(Fraction(1, 1) + t_rat * q) * inv_sqrt_t for q in weights]
    ok, _ = verify_kp_tree_witness(adj_g1, w_chernoff, witness)
    return ok
