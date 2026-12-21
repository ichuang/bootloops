"""Zero-float two-stage Relay-BP decoder pipeline for HGP full extractors.

Composes Stage 1 (seeded `Relay-BP` in exact integer `dmem` mode, Table 7 of
Blue et al., arXiv:2606.03507v2) with an admissible open-source Stage 2 fallback:
  * `none`: Relay-BP alone (records both strict convergence and raw Appendix-G hard decision)
  * `osd_0`: GF(2) column-RREF Ordered Statistics Decoding order 0
  * `osd_cs_10`: OSD Combination Sweep (all weight-1 + pairs on top 10 free columns)
  * `osd_e_10`: Exhaustive OSD-E over all `2^10 = 1024` combinations on top 10 free columns
  * `highs_ilp`: Exact integer program via HiGHS (`scipy.optimize.milp`)
  * `cpsat_ilp`: Exact integer program via OR-Tools CP-SAT
  * `sat_mwd`: Certified `CaDiCaL` + LRAT minimum-Hamming-weight decoder

Zero `float` or `complex` literals or builtin names appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
import os
from pathlib import Path
import shutil
import subprocess
import time
from typing import Any

from .bp_osd import DecodeResult, _osd_postprocess
from .decimal_bounds import RefusalError
from .dem import DecodingProblem, bit_positions
from .open_ilp import decode_open_ilp
from .relay_bp import BLUE_2026_TABLE7_PARAMS, decode_relay_bp
from .sat_mwd import decode_sat_mwd

VALID_STAGE2 = (
    "none",
    "osd_0",
    "osd_cs_10",
    "osd_e_10",
    "highs_ilp",
    "cpsat_ilp",
    "sat_mwd",
)


def find_relay_bp_exact_bin() -> str | None:
    """Locate compiled `relay_bp_exact` binary via env var, package accel dir, or PATH."""
    env_bin = os.environ.get("FTQC_RELAY_BP_EXACT")
    if env_bin and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return env_bin
    local_bin = Path(__file__).resolve().parent / "accel" / "relay_bp_exact"
    if local_bin.is_file() and os.access(local_bin, os.X_OK):
        return str(local_bin)
    return shutil.which("relay_bp_exact")


def _osd_exhaustive_postprocess(
    problem: DecodingProblem,
    syndrome: int,
    posterior_scores: list[int],
    *,
    exhaustive_depth: int = 10,
) -> tuple[int, bool, dict[str, Any]]:
    """Exact OSD-E(depth): tests all `2^depth` subsets of the least-reliable free columns.

    Matches `accel/relay_bp_exact.cpp` bit-for-bit using tie-break `(soft_weight, hamming_weight, e_mask)`.
    """
    n = problem.num_mechanisms
    ordered_cols = sorted(range(n), key=lambda j: (posterior_scores[j], j))

    basis_vec: dict[int, tuple[int, int]] = {}
    pivot_cols: list[int] = []
    free_kernel_masks: list[int] = []
    for col_j in ordered_cols:
        v = problem.mech_detectors[col_j]
        comb_mask = 1 << col_j
        for piv_bit in sorted(basis_vec.keys(), reverse=True):
            if (v >> piv_bit) & 1:
                bv, bm = basis_vec[piv_bit]
                v ^= bv
                comb_mask ^= bm
        if v == 0:
            free_kernel_masks.append(comb_mask)
        else:
            new_piv = v.bit_length() - 1
            for pb in list(basis_vec.keys()):
                bv, bm = basis_vec[pb]
                if (bv >> new_piv) & 1:
                    basis_vec[pb] = (bv ^ v, bm ^ comb_mask)
            basis_vec[new_piv] = (v, comb_mask)
            pivot_cols.append(col_j)

    rem_syn = syndrome
    e_osd0 = 0
    for piv_bit in sorted(basis_vec.keys(), reverse=True):
        if (rem_syn >> piv_bit) & 1:
            bv, bm = basis_vec[piv_bit]
            rem_syn ^= bv
            e_osd0 ^= bm

    if rem_syn != 0:
        return 0, False, {
            "post_stage": "osd_e_infeasible",
            "eliminated_rank": len(pivot_cols),
            "candidates_evaluated": 0,
        }

    depth = min(len(free_kernel_masks), exhaustive_depth)
    top_kernels = free_kernel_masks[:depth]
    best_e = e_osd0
    best_key = (problem.soft_weight_of(e_osd0), e_osd0.bit_count(), e_osd0)
    candidates = 1
    for w in range(1, depth + 1):
        for comb_indices in combinations(range(depth), w):
            cand = e_osd0
            for idx_f in comb_indices:
                cand ^= top_kernels[idx_f]
            candidates += 1
            ck = (problem.soft_weight_of(cand), cand.bit_count(), cand)
            if ck < best_key:
                best_key = ck
                best_e = cand

    return best_e, True, {
        "post_stage": f"osd_e_{exhaustive_depth}",
        "eliminated_rank": len(pivot_cols),
        "max_cluster_rank": len(pivot_cols),
        "exhaustive_depth": depth,
        "candidates_evaluated": candidates,
    }


def export_problem_txt(problem: DecodingProblem, path: Path) -> None:
    """Export `DecodingProblem` in exact integer `RELAY_EXACT_V1` text format for C++ accel."""
    lines = [f"RELAY_EXACT_V1 {problem.num_checks} {problem.num_mechanisms} {problem.num_observables}"]
    for j in range(problem.num_mechanisms):
        dets = bit_positions(problem.mech_detectors[j])
        obs = bit_positions(problem.mech_observables[j])
        p = problem.priors[j]
        if p.numerator <= 0:
            ptok = "0/1"
        elif p.numerator >= p.denominator:
            ptok = "1/1"
        elif p.numerator < (1 << 64) and p.denominator < (1 << 64):
            ptok = f"{p.numerator}/{p.denominator}"
        else:
            t_ceil = ((p.numerator << 64) + p.denominator - 1) // p.denominator
            if t_ceil >= (1 << 64):
                ptok = "1/1"
            else:
                ptok = f"T:{t_ceil}"
        lines.append(
            f"{problem.weights[j]} {ptok} "
            f"D {len(dets)}" + ("" if not dets else " " + " ".join(str(d) for d in dets)) +
            f" L {len(obs)}" + ("" if not obs else " " + " ".join(str(o) for o in obs))
        )
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def decode_two_stage(
    problem: DecodingProblem,
    syndrome: int,
    *,
    stage2: str = "highs_ilp",
    seed: int = 20260601,
    gamma0: str | Fraction = BLUE_2026_TABLE7_PARAMS["gamma0"],
    pre_iters: int = BLUE_2026_TABLE7_PARAMS["pre_iters"],
    num_relays: int = BLUE_2026_TABLE7_PARAMS["num_relays"],
    iters_per_relay: int = BLUE_2026_TABLE7_PARAMS["iters_per_relay"],
    gamma_min: str | Fraction = BLUE_2026_TABLE7_PARAMS["gamma_min"],
    gamma_max: str | Fraction = BLUE_2026_TABLE7_PARAMS["gamma_max"],
    alpha: str | Fraction = BLUE_2026_TABLE7_PARAMS["alpha"],
    stop_n_solutions: int = BLUE_2026_TABLE7_PARAMS["stop_n_solutions"],
    schedule: str = BLUE_2026_TABLE7_PARAMS["schedule"],
    prng: str = BLUE_2026_TABLE7_PARAMS["prng"],
    ilp_timeout_sec: int = 60,
    ilp_tie_break: bool = False,
    osd_search_depth: int = 10,
    record_timing: bool = False,
) -> DecodeResult:
    """Decode `syndrome` with Stage-1 DMem Relay-BP and optional Stage-2 fallback."""
    if syndrome < 0 or (syndrome >> problem.num_checks):
        raise RefusalError("SYNDROME-OUT-OF-RANGE", f"Syndrome exceeds {problem.num_checks} checks")
    if stage2 not in VALID_STAGE2:
        raise RefusalError("INVALID-STAGE2", f"stage2 must be one of {VALID_STAGE2}, got {stage2!r}")

    label = f"relay_bp_table7+{stage2}"
    t1_start = time.monotonic_ns()
    s1 = decode_relay_bp(
        problem,
        syndrome,
        pre_iters=pre_iters,
        num_relays=num_relays,
        iters_per_relay=iters_per_relay,
        gamma0=Fraction(gamma0),
        gamma_min=Fraction(gamma_min),
        gamma_max=Fraction(gamma_max),
        alpha=Fraction(alpha),
        stop_n_solutions=stop_n_solutions,
        seed=seed,
        memory_mode="dmem",
        schedule=schedule,
        prng=prng,
        return_posteriors=True,
    )
    t1_ns = time.monotonic_ns() - t1_start

    base_stats: dict[str, Any] = {
        "stage1_converged": s1.converged,
        "stage1_leg_converged": s1.stats.get("leg_converged"),
        "stage1_iter_converged": s1.stats.get("iter_converged"),
        "stage1_total_iterations": s1.stats.get("total_iterations"),
        "stage1_min_unsat_checks": s1.stats.get("min_unsat_checks"),
        "stage2_invoked": False,
        "stage2_backend": stage2,
        "stage1_raw_observable_mask": s1.observable_mask,
        "schedule": schedule,
        "prng": prng,
    }
    if record_timing:
        base_stats["stage1_ns"] = t1_ns
        base_stats["stage2_ns"] = 0

    if s1.converged or stage2 == "none":
        return DecodeResult(
            decoder=label,
            error_mask=s1.error_mask,
            converged=s1.converged,
            observable_mask=s1.observable_mask,
            hamming_weight=s1.hamming_weight,
            soft_weight=s1.soft_weight,
            stats=base_stats,
        )

    posteriors = s1.stats["best_posteriors"]
    t2_start = time.monotonic_ns()
    if stage2 == "osd_0":
        e2, conv2, s2_stats = _osd_postprocess(
            problem, syndrome, posteriors, osd_order=0, osd_search_depth=osd_search_depth
        )
        res2 = DecodeResult(
            decoder=label,
            error_mask=e2,
            converged=conv2 and (problem.syndrome_of(e2) == syndrome),
            observable_mask=problem.observable_of(e2) if conv2 else 0,
            hamming_weight=e2.bit_count() if conv2 else 0,
            soft_weight=problem.soft_weight_of(e2) if conv2 else 0,
            stats=s2_stats,
        )
    elif stage2 == "osd_cs_10":
        e2, conv2, s2_stats = _osd_postprocess(
            problem, syndrome, posteriors, osd_order=2, osd_search_depth=osd_search_depth
        )
        res2 = DecodeResult(
            decoder=label,
            error_mask=e2,
            converged=conv2 and (problem.syndrome_of(e2) == syndrome),
            observable_mask=problem.observable_of(e2) if conv2 else 0,
            hamming_weight=e2.bit_count() if conv2 else 0,
            soft_weight=problem.soft_weight_of(e2) if conv2 else 0,
            stats=s2_stats,
        )
    elif stage2 == "osd_e_10":
        e2, conv2, s2_stats = _osd_exhaustive_postprocess(
            problem, syndrome, posteriors, exhaustive_depth=osd_search_depth
        )
        res2 = DecodeResult(
            decoder=label,
            error_mask=e2,
            converged=conv2 and (problem.syndrome_of(e2) == syndrome),
            observable_mask=problem.observable_of(e2) if conv2 else 0,
            hamming_weight=e2.bit_count() if conv2 else 0,
            soft_weight=problem.soft_weight_of(e2) if conv2 else 0,
            stats=s2_stats,
        )
    elif stage2 == "highs_ilp":
        res2 = decode_open_ilp(
            problem,
            syndrome,
            backend="highs",
            timeout_sec=ilp_timeout_sec,
            seed=seed,
            tie_break=ilp_tie_break,
        )
    elif stage2 == "cpsat_ilp":
        res2 = decode_open_ilp(
            problem,
            syndrome,
            backend="cpsat",
            timeout_sec=ilp_timeout_sec,
            seed=seed,
            tie_break=ilp_tie_break,
        )
    else:
        res2 = decode_sat_mwd(problem, syndrome, timeout_sec=ilp_timeout_sec)

    t2_ns = time.monotonic_ns() - t2_start
    if record_timing:
        base_stats["stage2_ns"] = t2_ns
    base_stats["stage2_invoked"] = True
    base_stats["stage2_stats"] = res2.stats

    return DecodeResult(
        decoder=label,
        error_mask=res2.error_mask,
        converged=res2.converged,
        observable_mask=res2.observable_mask,
        hamming_weight=res2.hamming_weight,
        soft_weight=res2.soft_weight,
        stats=base_stats,
    )
