"""Certified Peierls upper bounds for Stitched Surface codes with corridor hyperedges.

Implements Theorem C2DG-1' (Pivot 1 + E6) strictly in exact rational arithmetic:
- FORBIDS naive edge-splitting and probability duplication of degree >= 3 hyperedges
  (which X0 proved can undercount MWPM by 20x-9,700x).
- Supports explicit, disjoint solver semantics:
  1. decoder="hybrid_mwpm": splits mechanisms strictly as E = E_{<=2} U E_{>2},
     certifies MatchingGraph on E_{<=2} for every observable obs_index via
     matching_peierls.certify_matching_peierls, and adds the exact linear union
     sum_{h in E_{>2}} q_h once per block. Sound for polynomial-time MWPM.
  2. decoder="hypergraph_mwd": calls hypergraph_peierls.certify_hypergraph_mwd_peierls
     directly on the unsplit hypergraph DecodingProblem, explicitly tagged as
     optimal MWD ceiling (bound_valid_for_mwpm=False).

Zero IEEE-754 float literals and zero ast.Div nodes.
"""

from __future__ import annotations

from fractions import Fraction
from math import gcd
from typing import Any, Mapping, Sequence

from .decimal_bounds import fraction_to_outward_strs
from .dem import DecodingProblem
from .hypergraph_peierls import certify_hypergraph_mwd_peierls
from .matching_peierls import (
    _RATE_KEYS,
    certify_matching_peierls,
    extract_matching_graph_from_problem,
)


def _exact_frac(val: Fraction | int | str, label: str = "value") -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (Fraction, int, str)):
        raise ValueError(f"float/bool forbidden in exact stitched_peierls ({label})")
    return Fraction(val)


def _rat_gcd(fracs: Sequence[Fraction]) -> Fraction:
    """Largest positive rational g such that every nonzero q / g is an integer."""
    nonzero = [q for q in fracs if q > 0]
    if not nonzero:
        return Fraction(0, 1)
    lcm_den = 1
    for q in nonzero:
        lcm_den = (lcm_den * q.denominator) // gcd(lcm_den, q.denominator)
    ints = [(q.numerator * (lcm_den // q.denominator)) for q in nonzero]
    g_num = ints[0]
    for v in ints[1:]:
        g_num = gcd(g_num, v)
    return Fraction(g_num, lcm_den)


def _submask_rows(rows: Sequence[int], indices: Sequence[int]) -> tuple[int, ...]:
    """Filter column indices `indices` out of row bitmasks into dense `0..len(indices)-1`."""
    out_rows: list[int] = []
    for row_mask in rows:
        new_mask = 0
        for new_idx, old_idx in enumerate(indices):
            if (row_mask >> old_idx) & 1:
                new_mask |= 1 << new_idx
        out_rows.append(new_mask)
    return tuple(out_rows)


def resolve_mechanism_weights(
    problem: DecodingProblem,
    physical_p: Fraction | int | str | None,
    *,
    noise: str = "depolarizing",
    noise_rates: Mapping[str, Fraction | int | str] | None = None,
) -> list[Fraction]:
    """Resolve exact per-mechanism fault probabilities without float arithmetic."""
    m = problem.num_mechanisms
    meta = problem.source_meta or {}

    if noise_rates is not None:
        rates = {k: _exact_frac(noise_rates[k], f"noise_rates.{k}") for k in _RATE_KEYS}
        if all(v == 0 for v in rates.values()):
            return [Fraction(0, 1)] * m
        rate_classes = meta.get("rate_classes")
        if isinstance(rate_classes, Sequence) and len(rate_classes) == m:
            return [min(Fraction(1, 1), rates[str(rate_classes[j])]) for j in range(m)]
        if physical_p is None:
            physical_p = max(rates.values())

    if physical_p is None:
        return [min(Fraction(1, 1), _exact_frac(pr, f"priors[{j}]")) for j, pr in enumerate(problem.priors)]

    p_ref = _exact_frac(physical_p, "physical_p")
    if p_ref < 0 or p_ref > 1:
        raise ValueError(f"physical_p must lie in [0, 1], got {p_ref}")
    if p_ref == 0:
        return [Fraction(0, 1)] * m

    dep_mults = meta.get("dep_multiplicities")
    loc_mults = meta.get("location_multiplicities")
    if noise == "depolarizing" and isinstance(dep_mults, Sequence) and len(dep_mults) == m:
        return [min(Fraction(1, 1), _exact_frac(str(dep_mults[j]), "dep_mult") * p_ref) for j in range(m)]
    if isinstance(loc_mults, Sequence) and len(loc_mults) == m:
        return [min(Fraction(1, 1), Fraction(int(loc_mults[j]), 1) * p_ref) for j in range(m)]
    return [p_ref] * m


def split_dem_by_weight(
    problem: DecodingProblem,
    weights: Sequence[Fraction],
) -> dict[str, Any]:
    """Partition mechanisms into graphlike/undetectable (w_det <= 2) vs hyperedges (w_det >= 3)."""
    if len(weights) != problem.num_mechanisms:
        raise ValueError("weights length mismatch")
    le2_indices: list[int] = []
    gt2_indices: list[int] = []
    for j in range(problem.num_mechanisms):
        if problem.mech_detectors[j].bit_count() <= 2:
            le2_indices.append(j)
        else:
            gt2_indices.append(j)

    hyperedge_tail = sum((weights[j] for j in gt2_indices), Fraction(0, 1))

    le2_prob: DecodingProblem | None = None
    if le2_indices:
        c_sub = _submask_rows(problem.check_rows, le2_indices)
        o_sub = _submask_rows(problem.observable_rows, le2_indices)
        sub_weights = [weights[j] for j in le2_indices]
        # parse_exact_probability requires 0 < prior <= 1/2
        half = Fraction(1, 2)
        priors_sub = [
            Fraction(1, 1000) if w <= 0 else (half if w > half else w)
            for w in sub_weights
        ]
        le2_meta: dict[str, Any] = {
            "source_parent": problem.name,
            "filtered_mechanism_indices": le2_indices,
        }
        if isinstance(problem.source_meta, Mapping) and "rate_classes" in problem.source_meta:
            rc = problem.source_meta["rate_classes"]
            le2_meta["rate_classes"] = [rc[j] for j in le2_indices]
        le2_prob = DecodingProblem.from_matrices(
            c_sub,
            o_sub,
            len(le2_indices),
            name=f"{problem.name}_le2",
            priors=priors_sub,
            source_meta=le2_meta,
        )

    return {
        "le2_indices": le2_indices,
        "gt2_indices": gt2_indices,
        "le2_problem": le2_prob,
        "le2_weights": [weights[j] for j in le2_indices],
        "hyperedge_tail": min(Fraction(1, 1), hyperedge_tail),
        "all_zero": all(w == 0 for w in weights),
    }


def _weighted_hypergraph_problem(
    problem: DecodingProblem,
    weights: Sequence[Fraction],
    *,
    noise: str,
) -> tuple[DecodingProblem, Fraction]:
    """Attach Catch-#4 compliant rational/integer multiplicities to DecodingProblem."""
    if all(w == 0 for w in weights):
        return problem, Fraction(0, 1)

    half = Fraction(1, 2)
    nom_priors = [
        Fraction(1, 1000) if w <= 0 else (half if w > half else w)
        for w in weights
    ]

    if noise == "depolarizing":
        nz = [w for w in weights if w > 0]
        p_ref = nz[0]
        dep_strs: list[str] = []
        for w in weights:
            if w == 0:
                dep_strs.append("0")
            else:
                q_ratio = Fraction(w.numerator * p_ref.denominator, w.denominator * p_ref.numerator)
                dep_strs.append(f"{q_ratio.numerator}/{q_ratio.denominator}")
        new_meta = dict(problem.source_meta or {})
        new_meta["dep_multiplicities"] = dep_strs
        out_prob = DecodingProblem.from_matrices(
            problem.check_rows,
            problem.observable_rows,
            problem.num_mechanisms,
            name=problem.name,
            priors=nom_priors,
            source_meta=new_meta,
        )
        return out_prob, p_ref

    # local-stochastic / adversarial-pauli requires integer location_multiplicities (Catch #4)
    p_gcd = _rat_gcd(weights)
    loc_mults = [
        (w.numerator * p_gcd.denominator) // (w.denominator * p_gcd.numerator)
        if w > 0 else 0
        for w in weights
    ]
    new_meta = dict(problem.source_meta or {})
    new_meta["location_multiplicities"] = loc_mults
    out_prob = DecodingProblem.from_matrices(
        problem.check_rows,
        problem.observable_rows,
        problem.num_mechanisms,
        name=problem.name,
        priors=nom_priors,
        source_meta=new_meta,
    )
    return out_prob, p_gcd


def certify_stitched_peierls(
    problems_by_sector: DecodingProblem | Mapping[str, DecodingProblem],
    physical_p: Fraction | int | str | None,
    *,
    decoder: str = "hybrid_mwpm",
    d_circ: int | None = None,
    noise: str = "depolarizing",
    noise_rates: Mapping[str, Fraction | int | str] | None = None,
    obs_indices: Sequence[int] | None = None,
    l_exact: int | None = None,
    mgf_mode: str = "bernoulli",
    optimize_chernoff_t: bool = True,
    check_distance: bool = False,
    digits: int = 30,
    split_hyperedges: bool = False,
    duplicate_hyperedge_probs: bool = False,
) -> dict[str, Any]:
    """Certify exact rational logical failure upper bound for Stitched / hyperedge DEMs."""
    if split_hyperedges or duplicate_hyperedge_probs:
        raise ValueError(
            "C61-UNSOUND-HYPEREDGE-SPLIT: edge splitting and probability duplication of "
            "degree >= 3 hyperedges are mathematically unsound under MWPM (Pivot 1)"
        )
    if decoder not in ("hybrid_mwpm", "hypergraph_mwd"):
        raise ValueError(f"unsupported stitched decoder {decoder!r}")

    if isinstance(problems_by_sector, DecodingProblem):
        sec_map = {"ALL": problems_by_sector}
    else:
        sec_map = {str(k): v for k, v in problems_by_sector.items()}
    if not sec_map:
        raise ValueError("problems_by_sector must be non-empty")

    total_matching = Fraction(0, 1)
    total_hyperedge = Fraction(0, 1)
    total_mwd = Fraction(0, 1)
    all_subthreshold = True
    sector_summaries: dict[str, Any] = {}
    min_d_circ: int | None = None
    total_hyps = 0
    total_le2 = 0

    for sec, prob in sorted(sec_map.items()):
        weights = resolve_mechanism_weights(
            prob,
            physical_p,
            noise=noise,
            noise_rates=noise_rates,
        )
        all_zero = all(w == 0 for w in weights)

        if decoder == "hybrid_mwpm":
            part = split_dem_by_weight(prob, weights)
            total_hyps += len(part["gt2_indices"])
            total_le2 += len(part["le2_indices"])
            total_hyperedge += part["hyperedge_tail"]
            obs_list = tuple(obs_indices) if obs_indices is not None else tuple(range(prob.num_observables))

            if all_zero:
                sector_summaries[sec] = {
                    "decoder": "hybrid_mwpm",
                    "num_le2": len(part["le2_indices"]),
                    "num_gt2": len(part["gt2_indices"]),
                    "hyperedge_tail_exact": "0/1",
                    "matching_union_exact": "0/1",
                    "obs_bounds": {str(oi): "0/1" for oi in obs_list},
                    "subthreshold": True,
                }
                if d_circ is not None:
                    min_d_circ = int(d_circ) if min_d_circ is None else min(min_d_circ, int(d_circ))
                continue

            sec_match_sum = Fraction(0, 1)
            obs_bounds: dict[str, str] = {}
            sec_sub = True
            sec_d_min: int | None = None
            le2_prob = part["le2_problem"]
            le2_weights = part["le2_weights"]

            for oi in obs_list:
                if oi < 0 or oi >= prob.num_observables:
                    raise ValueError(f"obs_index {oi} out of range [0, {prob.num_observables})")
                if le2_prob is None:
                    obs_bounds[str(oi)] = "0/1"
                    continue
                keep_j = [idx for idx, w in enumerate(le2_weights) if w > 0]
                if not keep_j:
                    obs_bounds[str(oi)] = "0/1"
                    continue
                act_weights = [le2_weights[idx] for idx in keep_j]
                if any(w > Fraction(1, 2) for w in act_weights):
                    obs_bounds[str(oi)] = "1/1"
                    sec_match_sum += Fraction(1, 1)
                    sec_sub = False
                    continue
                c_act = _submask_rows(le2_prob.check_rows, keep_j)
                o_act = _submask_rows(le2_prob.observable_rows, keep_j)
                if o_act[oi] == 0:
                    obs_bounds[str(oi)] = "0/1"
                    continue
                prob_act = DecodingProblem.from_matrices(
                    c_act,
                    o_act,
                    len(keep_j),
                    name=f"{prob.name}_{sec}_obs{oi}",
                    priors=act_weights,
                )
                mg = extract_matching_graph_from_problem(prob_act, physical_p=None, noise=noise, obs_index=oi)
                res = certify_matching_peierls(
                    mg,
                    l_exact=l_exact,
                    mgf_mode=mgf_mode if noise == "depolarizing" else "legacy",
                    optimize_chernoff_t=optimize_chernoff_t,
                    digits=digits,
                )
                obs_eps = Fraction(res["ler_hi_exact"])
                obs_bounds[str(oi)] = res["ler_hi_exact"]
                sec_match_sum += obs_eps
                if not bool(res.get("subthreshold_condition_met", False)):
                    sec_sub = False
                dc_val = res.get("d_circ")
                if dc_val is not None:
                    sec_d_min = int(dc_val) if sec_d_min is None else min(sec_d_min, int(dc_val))

            if d_circ is not None:
                eff_dc = int(d_circ) if sec_d_min is None else min(int(d_circ), sec_d_min)
                min_d_circ = eff_dc if min_d_circ is None else min(min_d_circ, eff_dc)
            elif sec_d_min is not None:
                min_d_circ = sec_d_min if min_d_circ is None else min(min_d_circ, sec_d_min)

            total_matching += sec_match_sum
            if not sec_sub:
                all_subthreshold = False
            sector_summaries[sec] = {
                "decoder": "hybrid_mwpm",
                "num_le2": len(part["le2_indices"]),
                "num_gt2": len(part["gt2_indices"]),
                "hyperedge_tail_exact": f"{part["hyperedge_tail"].numerator}/{part["hyperedge_tail"].denominator}",
                "matching_union_exact": f"{sec_match_sum.numerator}/{sec_match_sum.denominator}",
                "obs_bounds": obs_bounds,
                "d_circ": sec_d_min,
                "subthreshold": sec_sub,
            }
        else:
            if d_circ is None or int(d_circ) < 2:
                raise ValueError("hypergraph_mwd requires explicit integer d_circ >= 2")
            req_d = int(d_circ)
            min_d_circ = req_d if min_d_circ is None else min(min_d_circ, req_d)
            hyp_cnt = sum(1 for j in range(prob.num_mechanisms) if prob.mech_detectors[j].bit_count() >= 3)
            total_hyps += hyp_cnt
            total_le2 += prob.num_mechanisms - hyp_cnt
            if all_zero:
                sector_summaries[sec] = {
                    "decoder": "hypergraph_mwd",
                    "d_circ": req_d,
                    "ler_hi_exact": "0/1",
                    "subthreshold": True,
                }
                continue

            prob_w, p_arg = _weighted_hypergraph_problem(prob, weights, noise=noise)
            res = certify_hypergraph_mwd_peierls(
                prob_w,
                p_arg,
                d_circ=req_d,
                noise=noise,
                check_distance=check_distance,
                digits=digits,
            )
            eps_sec = Fraction(res["ler_hi_exact"])
            total_mwd += eps_sec
            sec_sub = bool(res.get("subthreshold_condition_met", False))
            if not sec_sub:
                all_subthreshold = False
            sector_summaries[sec] = {
                "decoder": "hypergraph_mwd",
                "d_circ": int(res.get("d_circ", req_d)),
                "deg_g1": res.get("deg_g1"),
                "mwd_threshold_p": res.get("mwd_threshold_p"),
                "ler_hi_exact": res["ler_hi_exact"],
                "subthreshold": sec_sub,
            }

    if decoder == "hybrid_mwpm":
        total_ub = min(Fraction(1, 1), total_matching + total_hyperedge)
        bound_mwpm = True
        dec_class = "hybrid_mwpm_graphlike_plus_hyperedge_union"
    else:
        total_ub = min(Fraction(1, 1), total_mwd)
        bound_mwpm = False
        dec_class = "optimal_mwd_theoretical_ceiling"

    if total_ub >= Fraction(1, 1):
        all_subthreshold = False

    _, hi_str = fraction_to_outward_strs(total_ub, digits=digits)
    return {
        "mode": "stitched_peierls",
        "status": "proved",
        "decoder": decoder,
        "decoder_class": dec_class,
        "bound_valid_for_mwpm": bound_mwpm,
        "bound_valid_for_mwd": True,
        "noise_model": noise,
        "d_circ": min_d_circ,
        "num_le2": total_le2,
        "num_hyperedges": total_hyps,
        "matching_union_exact": f"{total_matching.numerator}/{total_matching.denominator}",
        "hyperedge_tail_exact": f"{total_hyperedge.numerator}/{total_hyperedge.denominator}",
        "subthreshold_condition_met": all_subthreshold,
        "sectors": sector_summaries,
        "ler_lo": "0",
        "ler_hi": hi_str,
        "ler_hi_exact": f"{total_ub.numerator}/{total_ub.denominator}",
    }


__all__ = [
    "certify_stitched_peierls",
    "resolve_mechanism_weights",
    "split_dem_by_weight",
]
