"""Exact logical eigenvalues of small decoding problems by the web (dual) expansion.

For a decoding problem with D detectors and a decoder, let g(s) = (-1)^(kappa . prediction(s))
and ghat(u) = sum_s g(s) (-1)^(u . s) its Walsh transform.  Under independent faults with
probabilities p_m,

    lambda = E[(-1)^(kappa . residual)] = 2^-D sum_u ghat(u) prod_{m crossed by u} (1 - 2 p_m),

where u crosses mechanism m when (u . detectors(m) + kappa . observables(m)) is odd.  Proof:
expand g in characters and use E[(-1)^(v . F)] = prod_{m in v} (1 - 2 p_m) for independent
faults.  Every syndrome is decoded once, so the result is exact to all orders in the fault
probabilities, with no truncation in weight: it is feasible when 2^D decodes are.

With one probability p on every mechanism the sum depends on u only through the number b(u)
of crossed mechanisms, and the polynomial of shell sums

    sum_F x^|F| (-1)^(kappa . residual(F)) = 2^-D sum_b G[b] (1 + x)^(M - b) (1 - x)^b,
    G[b] = sum over u with b(u) = b of ghat(u),

gives the signed count a_w of fault sets at every weight w.  From these follow the
coefficients of log(lambda) in the activity x = p / (1 - p); for a memory they become affine
in the number of rounds when the decoder acts independently on separated fault clusters,
and their differences between consecutive round numbers are the coefficients of the logical
decay rate per round.

Arithmetic is exact (integers and fractions.Fraction).
"""

from __future__ import annotations

from fractions import Fraction
from math import comb
from typing import Any

from .decimal_bounds import RefusalError, fraction_to_outward_strs, parse_exact_probability
from .dem import DecodingProblem


def prediction_signs(problem: DecodingProblem, decoder: str | dict[str, Any], kappa: int) -> list[int]:
    """g(s) = +1 or -1 for every syndrome s; a syndrome the decoder does not solve predicts 0."""
    from .effective_distance import run_decoder

    out = [1] * (1 << problem.num_checks)
    for s in range(1, 1 << problem.num_checks):
        r = run_decoder(problem, s, decoder)
        pred = r.observable_mask if (r.converged and problem.syndrome_of(r.error_mask) == s) else 0
        if (pred & kappa).bit_count() & 1:
            out[s] = -1
    return out


def walsh(values: list[int]) -> list[int]:
    """Unnormalized Walsh-Hadamard transform of a list of length 2^D."""
    a = list(values)
    n, h = len(a), 1
    while h < n:
        for i in range(0, n, 2 * h):
            for j in range(i, i + h):
                x, y = a[j], a[j + h]
                a[j], a[j + h] = x + y, x - y
        h *= 2
    return a


def crossings(problem: DecodingProblem, kappa: int, u: int) -> list[int]:
    """Mechanisms crossed by the web made of detector combination u and observable kappa."""
    return [m for m in range(problem.num_mechanisms)
            if ((problem.mech_detectors[m] & u).bit_count() + (problem.mech_observables[m] & kappa).bit_count()) & 1]


def log_series(shell: list[int], mechanisms: int, order: int) -> list[Fraction]:
    """Coefficients c_0..c_order of log(lambda) in x = p/(1-p), from the shell sums."""
    a = [Fraction(v) for v in shell] + [Fraction(0)] * (order + 1)
    L = [Fraction(0)] * (order + 1)
    for n in range(1, order + 1):
        L[n] = a[n] - sum(Fraction(k, n) * L[k] * a[n - k] for k in range(1, n))
    return [Fraction(0)] + [L[n] - mechanisms * Fraction((-1) ** (n + 1), n) for n in range(1, order + 1)]


def exact_eigenvalue(
    problem: DecodingProblem,
    decoder: str | dict[str, Any],
    *,
    physical_p: str | int | Fraction | None = None,
    kappa: int = 1,
    series_order: int = 6,
    max_detectors: int = 16,
    digits: int = 30,
) -> dict[str, Any]:
    """Exact logical eigenvalue and flip probability of observable parity `kappa`.

    With `physical_p` every mechanism has that probability and the receipt also carries the
    shell sums and the series of log(lambda); without it the problem's own priors are used."""
    D, M = problem.num_checks, problem.num_mechanisms
    if D > max_detectors:
        raise RefusalError("TOO-MANY-DETECTORS", f"{D} detectors need 2^{D} decodes; the cap is {max_detectors}")
    if kappa <= 0 or kappa >> problem.num_observables:
        raise RefusalError("INVALID-OBSERVABLE-MASK", "kappa must select at least one observable")
    if series_order < 1:
        raise RefusalError("INVALID-SERIES-ORDER", "series_order must be >= 1")
    ghat = walsh(prediction_signs(problem, decoder, kappa))
    out: dict[str, Any] = {
        "mode": "exact_eigenvalue",
        "evidence_kind": "exact_web_expansion",
        "decoder": decoder,
        "observable_mask": kappa,
        "mechanisms": M,
        "detectors": D,
        "syndromes_decoded": 1 << D,
        "webs_with_weight": sum(1 for v in ghat if v),
        "noise": "independent faults",
    }
    if physical_p is None:
        lam = Fraction(0)
        damp = [1 - 2 * Fraction(p) for p in problem.priors]
        for u, v in enumerate(ghat):
            if v:
                term = Fraction(v)
                for m in crossings(problem, kappa, u):
                    term *= damp[m]
                lam += term
        lam /= 1 << D
        out["rates"] = "the problem's priors"
    else:
        p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
        G = [0] * (M + 1)
        for u, v in enumerate(ghat):
            if v:
                G[len(crossings(problem, kappa, u))] += v
        shell = []
        for w in range(M + 1):
            tot = sum(G[b] * sum((-1) ** j * comb(b, j) * comb(M - b, w - j) for j in range(0, min(b, w) + 1))
                      for b in range(M + 1) if G[b])
            if tot % (1 << D):
                raise RefusalError("SHELL-SUM-NOT-INTEGER", f"shell sum at weight {w} is not an integer")
            shell.append(tot >> D)
        lam = sum((shell[w] * p ** w * (1 - p) ** (M - w) for w in range(M + 1)), Fraction(0))
        dual = sum((G[b] * (1 - 2 * p) ** b for b in range(M + 1)), Fraction(0)) / (1 << D)
        if lam != dual:
            raise RefusalError("EXPANSIONS-DISAGREE", "fault and web expansions give different values")
        order = min(series_order, M)
        first = next((w for w in range(1, M + 1) if shell[w] != comb(M, w)), None)
        out.update(
            physical_p=f"{p.numerator}/{p.denominator}",
            rates="one probability on every mechanism",
            shell_sums=[str(v) for v in shell],
            corrected_through_weight=(first - 1) if first is not None else M,
            log_series_in_activity=[str(c) for c in log_series(shell, M, order)],
            web_histogram={str(b): str(G[b]) for b in range(M + 1) if G[b]},
        )
    flip = (1 - lam) / 2
    if not 0 <= flip <= 1:
        raise RefusalError("PROBABILITY-RANGE", "flip probability outside [0, 1]")
    lo, hi = fraction_to_outward_strs(flip, digits=digits)
    out.update(eigenvalue=f"{lam.numerator}/{lam.denominator}",
               flip_probability=f"{flip.numerator}/{flip.denominator}", ler_lo=lo, ler_hi=hi)
    return out


def per_round_series(coefficients: list[list[str]]) -> dict[str, Any]:
    """Differences of the log-series coefficients of memories with consecutive round numbers.
    A coefficient is settled when its last two differences agree exactly."""
    rows = [[Fraction(c) for c in row] for row in coefficients]
    if len(rows) < 3 or len({len(r) for r in rows}) != 1:
        raise RefusalError("SERIES-INPUT", "need the series of at least three consecutive round numbers, same order")
    out = []
    for n in range(1, len(rows[0])):
        d = [rows[i + 1][n] - rows[i][n] for i in range(len(rows) - 1)]
        out.append({"order": n, "per_round": str(d[-1]), "settled": d[-1] == d[-2]})
    return {"per_round_coefficients": out, "settled_through": max((r["order"] for r in out if r["settled"]), default=0)}
