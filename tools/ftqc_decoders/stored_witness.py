"""Re-verify a stored matching-graph witness."""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from ftqc_decoders.decimal_bounds import parse_exact_probability
from ftqc_decoders.matching_peierls import MatchingGraph, certify_matching_peierls


def check_forbidden_mwd_ceiling(obj: Any, path: str = "spec") -> None:
    """Recursively refuse `hypergraph_peierls` or `optimal_mwd_theoretical_ceiling` (`C101`)."""
    banned = {"hypergraph_peierls", "optimal_mwd_theoretical_ceiling"}
    if isinstance(obj, dict):
        for k, v in obj.items():
            if str(k) in banned:
                raise ValueError(f"AFT-MWD-CEILING-FORBIDDEN: forbidden key {k!r} at {path}")
            if isinstance(v, str) and v in banned:
                raise ValueError(f"AFT-MWD-CEILING-FORBIDDEN: forbidden value {v!r} at {path}.{k}")
            check_forbidden_mwd_ceiling(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            if isinstance(item, str) and item in banned:
                raise ValueError(f"AFT-MWD-CEILING-FORBIDDEN: forbidden item {item!r} at {path}[{idx}]")
            check_forbidden_mwd_ceiling(item, f"{path}[{idx}]")


def verify_stored_aft_witness(
    payload: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
) -> dict[str, Any]:
    """Re-verify an `aft_lop_cert` (`ftqc_aft-circuit-1`) stored witness algebraically."""
    check_forbidden_mwd_ceiling(payload, "aft_lop_registry")
    if payload.get("schema") != "ftqc_aft-circuit-1":
        raise ValueError(f"CLUSTER-UNVERIFIED: expected ftqc_aft-circuit-1, got {payload.get('schema')!r}")
    res = payload.get("result")
    wit = payload.get("witness")
    if not isinstance(res, dict) or not isinstance(wit, dict):
        raise ValueError("AFT-RESOLVENT-UNVERIFIED: registry aft_lop_cert requires result and witness")

    want_noise = str(res.get("noise_model", ""))
    if want_noise != noise_model:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: aft_lop noise {want_noise!r} != {noise_model!r}")
    rec_p = parse_exact_probability(res["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    if rec_p < physical_p:
        raise ValueError(f"NOISE-RATE-MISMATCH: aft_lop physical_p={rec_p} < requested {physical_p}")

    wkind = wit.get("kind")
    if wkind == "matching_graph_exact":
        edge_probs: dict[tuple[int, int, int], Fraction] = {}
        for row in wit["edges"]:
            u, v, obs, pr = int(row[0]), int(row[1]), int(row[2]), Fraction(str(row[3]))
            ek = (-1, v, obs) if u == -1 else (min(u, v), max(u, v), obs)
            edge_probs[ek] = pr
        dec_noise = "depolarizing" if noise_model == "IID-Dep" else "local-stochastic"
        mgf = "bernoulli" if noise_model == "IID-Dep" else "legacy"
        mg = MatchingGraph(
            name=str(res["name"]),
            num_detectors=int(wit["num_detectors"]),
            edge_probs=edge_probs,
            undetectable_logical_prob=Fraction(str(wit["undetectable_logical_prob"])),
            edge_witness={k: [] for k in edge_probs},
            undetectable_witness=[],
            num_locations=int(res["num_locations"]),
            noise_model=dec_noise,
            sector="LOP",
            obs_index=0,
        )
        mp = certify_matching_peierls(mg, mgf_mode=mgf)
        d_circ = int(mp["d_circ"] or 0)
        if d_circ < int(res["distance"]):
            raise ValueError(f"AFT-DISTANCE-COLLAPSE: replayed d_circ={d_circ} < {res['distance']}")
        ler_re = Fraction(mp["ler_hi_exact"])
        if ler_re > Fraction(str(res["ler_hi_exact"])):
            raise ValueError(
                f"REGISTRY-PARAM-MISMATCH: replayed ler_hi={ler_re} > claimed {res['ler_hi_exact']}"
            )
        return {
            "d_circ": d_circ,
            "ler_exact": max(ler_re, Fraction(str(res["ler_hi_exact"]))),
            "window_ticks": int(res["window_ticks"]),
            "physical_qubits_per_block": int(res["physical_qubits_per_block"]),
            "r_se": int(res["r_se"]),
            "active_support_size": int(res["active_support_size"]),
        }

    raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: unsupported witness kind {wkind!r}")
