"""Two-stage open-source decoder driver (Stage 1: IBM Rust Relay-BP / C++17 fallback;
Stage 2: Per-component residual HiGHS ILP).

Supports two Stage-1 modes:
  - `exact`: Exact DEM with Table 7 `RelayDecoderF32` (`gamma0=0.35, pre_iter=200,
    num_sets=10, set_max_iter=200, stop_nconv=1, gamma_dist_interval=(0.2, 0.6)`).
    Default for CSS Z-memory (with Z-only detector split).
  - `cascade`: Tier 1a marginalized `H_mg` (`60 + 5x60` Relay-BP) -> Tier 1b exact `H_ex`
    (Table 7 Relay-BP on Tier-1a non-converged shots only) -> Tier 2 per-component residual
    HiGHS ILP on Tier-1b non-converged shots only.

Also retains `export_dem_merged` and `solve_ilp_stage2_batch` for compatibility with
`relay_bp_hgp.cpp`.
"""

from __future__ import annotations

import hashlib
import math
import time
from collections import deque
from pathlib import Path
from typing import Any

import numpy as np
from scipy import sparse
from scipy.optimize import Bounds, LinearConstraint, milp
import stim


def marginalize_circuit_xz(circ: stim.Circuit) -> stim.Circuit:
    """Replace DEPOLARIZE2(p) and DEPOLARIZE1(p) with independent X/Z marginals for Stage-1 BP."""
    out = stim.Circuit()
    for inst in circ:
        if inst.name == "REPEAT":
            out.append(stim.CircuitRepeatBlock(inst.repeat_count, marginalize_circuit_xz(inst.body_copy())))
        elif inst.name == "DEPOLARIZE2":
            pm = 8.0 * float(inst.gate_args_copy()[0]) / 15.0
            seen: set[int] = set()
            uqs: list[int] = []
            for t in inst.targets_copy():
                q = t.value
                if q not in seen:
                    seen.add(q)
                    uqs.append(q)
            if uqs:
                out.append("X_ERROR", uqs, pm)
                out.append("Z_ERROR", uqs, pm)
        elif inst.name == "DEPOLARIZE1":
            pm = 2.0 * float(inst.gate_args_copy()[0]) / 3.0
            qs = [t.value for t in inst.targets_copy()]
            if qs:
                out.append("X_ERROR", qs, pm)
                out.append("Z_ERROR", qs, pm)
        else:
            out.append(inst)
    return out


def dem_to_csc_matrices(
    dem: stim.DetectorErrorModel,
    keep_dets: set[int] | None = None,
) -> tuple[sparse.csc_matrix, sparse.csc_matrix, np.ndarray, np.ndarray]:
    """Flatten & merge duplicate `(det_tuple, obs_tuple)` mechanisms into CSC `(H, O, priors, det_idx)`."""
    flat = dem.flattened()
    if keep_dets is not None:
        det_idx_list = sorted(keep_dets)
        det_remap: dict[int, int] | None = {old: new for new, old in enumerate(det_idx_list)}
        n_dets = len(det_idx_list)
        det_idx = np.asarray(det_idx_list, dtype=np.int32)
    else:
        det_remap = None
        n_dets = flat.num_detectors
        det_idx = np.arange(n_dets, dtype=np.int32)

    n_obs = flat.num_observables
    merged: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    for inst in flat:
        if inst.type != "error":
            continue
        p = float(inst.args_copy()[0])
        if p <= 0.0:
            continue
        dets: set[int] = set()
        obs: set[int] = set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                d_id = t.val
                if det_remap is not None:
                    if d_id not in det_remap:
                        continue
                    d_id = det_remap[d_id]
                if d_id in dets:
                    dets.remove(d_id)
                else:
                    dets.add(d_id)
            elif t.is_logical_observable_id():
                o_id = t.val
                if o_id in obs:
                    obs.remove(o_id)
                else:
                    obs.add(o_id)
        if not dets and not obs:
            continue
        key = (tuple(sorted(dets)), tuple(sorted(obs)))
        prev = merged.get(key, 0.0)
        merged[key] = prev * (1.0 - p) + p * (1.0 - prev)

    items = sorted(merged.items())
    n_vars = len(items)
    priors = np.empty(n_vars, dtype=np.float64)
    h_rows: list[int] = []
    h_cols: list[int] = []
    o_rows: list[int] = []
    o_cols: list[int] = []
    for vi, ((dt, ot), p) in enumerate(items):
        priors[vi] = p
        for d in dt:
            h_rows.append(d)
            h_cols.append(vi)
        for o in ot:
            o_rows.append(o)
            o_cols.append(vi)
    H = sparse.csc_matrix(
        (np.ones(len(h_rows), dtype=np.uint8), (h_rows, h_cols)),
        shape=(n_dets, n_vars),
    )
    O = sparse.csc_matrix(
        (np.ones(len(o_rows), dtype=np.uint8), (o_rows, o_cols)),
        shape=(n_obs, n_vars),
    )
    return H, O, priors, det_idx


def _expand_hops(
    H_csr: sparse.csr_matrix,
    H_csc: sparse.csc_matrix,
    seed_dets: list[int],
    hops: int,
) -> tuple[list[int], list[int]]:
    """Expand detector-variable-detector neighborhood `hops` layers from `seed_dets`."""
    active_dets = set(seed_dets)
    frontier_dets = set(active_dets)
    active_vars: set[int] = set()
    for _ in range(hops):
        new_vars: set[int] = set()
        for d in frontier_dets:
            rs, re = H_csr.indptr[d], H_csr.indptr[d + 1]
            for v in H_csr.indices[rs:re]:
                vi = int(v)
                if vi not in active_vars:
                    new_vars.add(vi)
        active_vars |= new_vars
        if not new_vars:
            break
        next_dets: set[int] = set()
        for v in new_vars:
            cs, ce = H_csc.indptr[v], H_csc.indptr[v + 1]
            for d in H_csc.indices[cs:ce]:
                di = int(d)
                if di not in active_dets:
                    next_dets.add(di)
        active_dets |= next_dets
        frontier_dets = next_dets
        if not frontier_dets:
            break
    return sorted(active_dets), sorted(active_vars)


def _solve_sub_milp(
    H_csc: sparse.csc_matrix,
    priors: np.ndarray,
    u: np.ndarray,
    e_bp: np.ndarray,
    d_list: list[int],
    v_list: list[int],
    time_limit_sec: float,
) -> tuple[np.ndarray | None, int]:
    """Solve `H_sub @ delta = u_sub (mod 2)` minimizing flip cost `w * (1 - 2 * e_bp)`."""
    if not d_list or not v_list:
        return None, -1
    H_sub = H_csc[d_list, :][:, v_list].astype(np.float64)
    u_sub = u[d_list].astype(np.float64)
    n_ds, n_vs = H_sub.shape
    p_clip = np.clip(priors[v_list], 1e-15, 0.499999)
    w_sub = np.log((1.0 - p_clip) / p_clip)
    w_eff = w_sub * (1.0 - 2.0 * e_bp[v_list].astype(np.float64))
    k_ub = np.maximum(0, np.asarray(H_sub.sum(axis=1)).ravel() // 2).astype(np.float64)
    A = sparse.hstack([H_sub, sparse.diags([-2.0] * n_ds, format="csc")], format="csc")
    c_obj = np.concatenate([w_eff, np.zeros(n_ds)])
    integrality = np.ones(n_vs + n_ds, dtype=np.int8)
    bounds = Bounds(np.zeros(n_vs + n_ds), np.concatenate([np.ones(n_vs), k_ub]))
    res = milp(
        c=c_obj,
        integrality=integrality,
        bounds=bounds,
        constraints=LinearConstraint(A, u_sub, u_sub),
        options={"time_limit": time_limit_sec, "mip_rel_gap": 0.0},
    )
    if res.x is None:
        return None, int(res.status)
    return np.rint(res.x[:n_vs]).astype(np.uint8), int(res.status)


def solve_ilp_residual_components(
    H_csr: sparse.csr_matrix,
    H_csc: sparse.csc_matrix,
    priors: np.ndarray,
    det: np.ndarray,
    e_bp: np.ndarray,
    *,
    max_hops: int = 3,
    time_limit_sec: float = 15.0,
) -> tuple[np.ndarray, bool, int]:
    """Repair BP residual syndrome `u = det ^ (H @ e_bp mod 2)` per connected 2-hop component.

    Escalates only a failed/infeasible component from 2-hop to `max_hops`.
    Returns `(e_final, all_solved, max_component_vars)`.
    """
    u = (det ^ ((H_csr @ e_bp) & 1)).astype(np.uint8)
    seed_dets = [int(x) for x in np.flatnonzero(u)]
    if not seed_dets:
        return e_bp.copy(), True, 0

    # Map each unsatisfied detector to its 1-hop variables; two seeds merge if they share a 2-hop detector
    seed_owner: dict[int, int] = {}
    parent = list(range(len(seed_dets)))

    def find(a: int) -> int:
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    def union(a: int, b: int) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    # Two seeds share a component iff their 2-hop detector neighborhoods overlap (BFS owner map)
    for si, sd in enumerate(seed_dets):
        d1, _v1 = _expand_hops(H_csr, H_csc, [sd], 2)
        for d in d1:
            prev = seed_owner.get(d)
            if prev is None:
                seed_owner[d] = si
            else:
                union(si, prev)

    comps: dict[int, list[int]] = {}
    for si, sd in enumerate(seed_dets):
        comps.setdefault(find(si), []).append(sd)

    e_final = e_bp.copy()
    all_solved = True
    max_vars = 0
    deadline = time.monotonic() + time_limit_sec

    for comp_seeds in comps.values():
        if time.monotonic() >= deadline:
            all_solved = False
            break
        solved_comp = False
        for hops in range(2, max_hops + 1):
            remaining = deadline - time.monotonic()
            if remaining <= 0.0:
                break
            d_list, v_list = _expand_hops(H_csr, H_csc, comp_seeds, hops)
            max_vars = max(max_vars, len(v_list))
            if len(v_list) > 15000:
                break
            delta_sub, status = _solve_sub_milp(
                H_csc, priors, u, e_final, d_list, v_list, max(0.5, remaining)
            )
            if delta_sub is not None and status == 0:
                e_final[v_list] ^= delta_sub
                rem = (det ^ ((H_csr @ e_final) & 1)).astype(np.uint8)
                if not rem[comp_seeds].any():
                    solved_comp = True
                    break
        if not solved_comp:
            all_solved = False
            break

    if all_solved:
        assert np.array_equal((H_csr @ e_final) & 1, det), "Residual ILP failed syndrome check!"
    return e_final, all_solved, max_vars


def _corrupt_priors(priors: np.ndarray, stride: int) -> np.ndarray:
    if stride <= 0:
        return priors
    out = priors.copy()
    out[::stride] = 0.45
    return out


def _apply_obs_check(
    O_csr: sparse.csr_matrix,
    e_vec: np.ndarray,
    true_obs: np.ndarray,
) -> tuple[np.ndarray, int, int, int]:
    po = ((O_csr @ e_vec) & 1).astype(np.uint8)
    diff = po ^ true_obs
    o0 = int(diff[0]) if len(diff) > 0 else 0
    blk = int(diff[1:].any()) if len(diff) > 1 else 0
    any_e = int(diff.any())
    return po, o0, blk, any_e


def decode_batch_relay_and_ilp(
    H_ex: sparse.csc_matrix,
    O_ex: sparse.csc_matrix,
    priors_ex: np.ndarray,
    dets: np.ndarray,
    obs: np.ndarray,
    *,
    H_mg: sparse.csc_matrix | None = None,
    O_mg: sparse.csc_matrix | None = None,
    priors_mg: np.ndarray | None = None,
    decoder_mode: str = "exact",
    seed: int = 0,
    prior_corrupt_stride: int = 0,
    ilp_time_limit_sec: float = 15.0,
    max_ilp_shots: int = 500,
    skip_ilp: bool = False,
) -> dict[str, Any]:
    """Decode `dets` with IBM Rust `relay-bp` + per-component residual HiGHS ILP.

    Returns a strict zero-float dictionary of integer counts, millisecond timings, and
    `pred_obs_sha256` for two-host determinism verification (`P6`).
    """
    import relay_bp

    if decoder_mode not in ("exact", "cascade"):
        raise ValueError(f"Unknown decoder_mode {decoder_mode!r}")
    if decoder_mode == "cascade" and (H_mg is None or O_mg is None or priors_mg is None):
        raise ValueError("cascade mode requires H_mg, O_mg, and priors_mg")

    n_shots = int(dets.shape[0])
    dets_u8 = np.ascontiguousarray(dets, dtype=np.uint8)
    obs_u8 = np.ascontiguousarray(obs, dtype=np.uint8)

    H_ex_csc = H_ex.tocsc()
    H_ex_csr = H_ex.tocsr()
    O_ex_csr = O_ex.tocsr()
    p_ex_w = _corrupt_priors(np.asarray(priors_ex, dtype=np.float64), prior_corrupt_stride)

    dec_t1b = relay_bp.RelayDecoderF32(
        H_ex_csc,
        error_priors=p_ex_w,
        gamma0=0.35,
        pre_iter=200,
        num_sets=10,
        set_max_iter=200,
        stop_nconv=1,
        gamma_dist_interval=(0.2, 0.6),
        seed=int(seed),
    )

    if decoder_mode == "cascade":
        assert H_mg is not None and O_mg is not None and priors_mg is not None
        H_mg_csc = H_mg.tocsc()
        H_mg_csr = H_mg.tocsr()
        O_mg_csr = O_mg.tocsr()
        p_mg_w = _corrupt_priors(np.asarray(priors_mg, dtype=np.float64), prior_corrupt_stride)
        dec_t1a = relay_bp.RelayDecoderF32(
            H_mg_csc,
            error_priors=p_mg_w,
            gamma0=0.35,
            pre_iter=60,
            num_sets=5,
            set_max_iter=60,
            stop_nconv=1,
            gamma_dist_interval=(0.2, 0.6),
            seed=int(seed),
        )
    else:
        H_mg_csc = H_mg_csr = O_mg_csr = p_mg_w = dec_t1a = None

    n_zero_syn = 0
    n_t1a_conv = 0
    n_t1b_conv = 0
    n_conv = 0
    n_nonconv = 0
    n_s1_obs0 = 0
    n_s1_blk = 0
    n_s1_any = 0
    n_conv_obs0 = 0
    n_conv_blk = 0
    n_conv_any = 0
    n_s2_solved = 0
    n_s2_timeout = 0
    n_s2_obs0 = 0
    n_s2_blk = 0
    n_s2_any = 0
    total_bp_iters = 0
    t1a_ns = 0
    t1b_ns = 0
    t2_ns = 0
    ilp_capped = False

    pred_hash = hashlib.sha256()
    n_ilp_attempted = 0

    for sh in range(n_shots):
        d_vec = dets_u8[sh]
        o_true = obs_u8[sh]
        if not d_vec.any():
            n_zero_syn += 1
            n_conv += 1
            if decoder_mode == "cascade":
                n_t1a_conv += 1
            else:
                n_t1b_conv += 1
            po = np.zeros(o_true.shape[0], dtype=np.uint8)
            diff = po ^ o_true
            o0 = int(diff[0]) if len(diff) > 0 else 0
            blk = int(diff[1:].any()) if len(diff) > 1 else 0
            any_e = int(diff.any())
            n_s1_obs0 += o0
            n_s1_blk += blk
            n_s1_any += any_e
            n_conv_obs0 += o0
            n_conv_blk += blk
            n_conv_any += any_e
            pred_hash.update(po.tobytes())
            continue

        used_exact = True
        e_best: np.ndarray
        e_t1a: np.ndarray | None = None
        conv = False
        po_best: np.ndarray

        if decoder_mode == "cascade":
            assert dec_t1a is not None and O_mg_csr is not None
            ts = time.monotonic_ns()
            r1a = dec_t1a.decode_detailed(d_vec)
            t1a_ns += time.monotonic_ns() - ts
            total_bp_iters += int(r1a.iterations)
            e_t1a = np.asarray(r1a.decoding, dtype=np.uint8)
            if r1a.success:
                n_t1a_conv += 1
                conv = True
                used_exact = False
                e_best = e_t1a
                po_best, o0, blk, any_e = _apply_obs_check(O_mg_csr, e_best, o_true)
            else:
                ts = time.monotonic_ns()
                r1b = dec_t1b.decode_detailed(d_vec)
                t1b_ns += time.monotonic_ns() - ts
                total_bp_iters += int(r1b.iterations)
                e_best = np.asarray(r1b.decoding, dtype=np.uint8)
                po_best, o0, blk, any_e = _apply_obs_check(O_ex_csr, e_best, o_true)
                if r1b.success:
                    n_t1b_conv += 1
                    conv = True
        else:
            ts = time.monotonic_ns()
            r1b = dec_t1b.decode_detailed(d_vec)
            t1b_ns += time.monotonic_ns() - ts
            total_bp_iters += int(r1b.iterations)
            e_best = np.asarray(r1b.decoding, dtype=np.uint8)
            po_best, o0, blk, any_e = _apply_obs_check(O_ex_csr, e_best, o_true)
            if r1b.success:
                n_t1b_conv += 1
                conv = True

        n_s1_obs0 += o0
        n_s1_blk += blk
        n_s1_any += any_e

        if conv:
            n_conv += 1
            n_conv_obs0 += o0
            n_conv_blk += blk
            n_conv_any += any_e
            pred_hash.update(po_best.tobytes())
        else:
            n_nonconv += 1
            if skip_ilp or n_ilp_attempted >= max_ilp_shots:
                if not skip_ilp:
                    ilp_capped = True
                n_s2_timeout += 1
                n_s2_obs0 += o0
                n_s2_blk += blk
                n_s2_any += any_e
                pred_hash.update(po_best.tobytes())
                continue

            n_ilp_attempted += 1
            ts2 = time.monotonic_ns()
            s2_deadline = time.monotonic() + ilp_time_limit_sec
            # Choose H_ex if residual cluster is modest, else warm-start H_mg fallback from e_t1a
            e_fin, solved, max_v = solve_ilp_residual_components(
                H_ex_csr,
                H_ex_csc,
                p_ex_w,
                d_vec,
                e_best,
                max_hops=3,
                time_limit_sec=ilp_time_limit_sec,
            )
            po_fin, o0_f, blk_f, any_f = _apply_obs_check(O_ex_csr, e_fin, o_true)
            rem_s2 = s2_deadline - time.monotonic()
            if (
                not solved
                and rem_s2 > 0.5
                and decoder_mode == "cascade"
                and e_t1a is not None
                and H_mg_csr is not None
                and H_mg_csc is not None
                and p_mg_w is not None
                and O_mg_csr is not None
            ):
                e_mg_fin, solved_mg, _ = solve_ilp_residual_components(
                    H_mg_csr,
                    H_mg_csc,
                    p_mg_w,
                    d_vec,
                    e_t1a,
                    max_hops=3,
                    time_limit_sec=rem_s2,
                )
                if solved_mg:
                    solved = True
                    po_fin, o0_f, blk_f, any_f = _apply_obs_check(O_mg_csr, e_mg_fin, o_true)
            t2_ns += time.monotonic_ns() - ts2
            if solved:
                n_s2_solved += 1
            else:
                n_s2_timeout += 1
            n_s2_obs0 += o0_f
            n_s2_blk += blk_f
            n_s2_any += any_f
            pred_hash.update(po_fin.tobytes())

    return {
        "decoder_mode": decoder_mode,
        "n_shots": n_shots,
        "n_zero_syn": n_zero_syn,
        "n_t1a_conv": n_t1a_conv,
        "n_t1b_conv": n_t1b_conv,
        "n_conv": n_conv,
        "n_nonconv": n_nonconv,
        "n_stage1_obs0_err": n_s1_obs0,
        "n_stage1_block_err": n_s1_blk,
        "n_stage1_any_err": n_s1_any,
        "n_conv_obs0_err": n_conv_obs0,
        "n_conv_block_err": n_conv_blk,
        "n_conv_any_err": n_conv_any,
        "n_conv_any_err": n_conv_any,
        "n_stage2_solved": n_s2_solved,
        "n_stage2_timeout": n_s2_timeout,
        "n_stage2_obs0_err": n_s2_obs0,
        "n_stage2_block_err": n_s2_blk,
        "n_stage2_any_err": n_s2_any,
        "n_2stage_obs0_err": n_conv_obs0 + n_s2_obs0,
        "n_2stage_block_err": n_conv_blk + n_s2_blk,
        "n_2stage_any_err": n_conv_any + n_s2_any,
        "ilp_capped": bool(ilp_capped),
        "total_bp_iters": total_bp_iters,
        "stage1a_ms": t1a_ns // 1000000,
        "stage1b_ms": t1b_ns // 1000000,
        "stage2_ms": t2_ns // 1000000,
        "pred_obs_sha256": pred_hash.hexdigest(),
    }


def export_dem_merged(
    dem: stim.DetectorErrorModel,
    out_path: str | Path,
    *,
    keep_dets: set[int] | None = None,
) -> dict[str, Any]:
    """Flatten & merge duplicate `(det_tuple, obs_tuple)` mechanisms into `HGP1_DEM_V1`."""
    flat = dem.flattened()
    det_remap = {old: new for new, old in enumerate(sorted(keep_dets))} if keep_dets is not None else None
    n_dets = len(det_remap) if det_remap is not None else flat.num_detectors
    n_obs = flat.num_observables
    merged: dict[tuple[tuple[int, ...], tuple[int, ...]], float] = {}
    for inst in flat:
        if inst.type != "error":
            continue
        p = float(inst.args_copy()[0])
        if p <= 0.0:
            continue
        dets: set[int] = set()
        obs: set[int] = set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                d_id = t.val
                if det_remap is not None:
                    if d_id not in det_remap:
                        continue
                    d_id = det_remap[d_id]
                if d_id in dets:
                    dets.remove(d_id)
                else:
                    dets.add(d_id)
            elif t.is_logical_observable_id():
                o_id = t.val
                if o_id in obs:
                    obs.remove(o_id)
                else:
                    obs.add(o_id)
        if not dets and not obs:
            continue
        key = (tuple(sorted(dets)), tuple(sorted(obs)))
        prev = merged.get(key, 0.0)
        merged[key] = prev * (1.0 - p) + p * (1.0 - prev)

    items = sorted(merged.items())
    out = Path(out_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", encoding="ascii") as fh:
        fh.write(f"HGP1_DEM_V1 {n_dets} {n_obs} {len(items)}\n")
        for (dets_t, obs_t), p in items:
            fh.write(f"{p:.12e} {len(dets_t)}")
            for d_id in dets_t:
                fh.write(f" {d_id}")
            fh.write(f" {len(obs_t)}")
            for o_id in obs_t:
                fh.write(f" {o_id}")
            fh.write("\n")

    return {
        "n_dets": n_dets,
        "n_obs": n_obs,
        "n_vars_merged": len(items),
        "items": items,
    }


def solve_ilp_stage2_batch(
    dem_path: str | Path,
    nonconv_path: str | Path,
    *,
    time_limit_sec: float = 30.0,
    prior_corrupt_stride: int = 0,
) -> dict[str, Any]:
    """Decode every non-converged shot in `nonconv_path` using HiGHS ILP (`scipy.optimize.milp`)."""
    with Path(dem_path).open("r", encoding="ascii") as fh:
        hdr = fh.readline().split()
        assert hdr[0] == "HGP1_DEM_V1"
        n_dets, n_obs, n_vars = int(hdr[1]), int(hdr[2]), int(hdr[3])
        weights = np.zeros(n_vars, dtype=np.float64)
        rows_idx: list[int] = []
        cols_idx: list[int] = []
        v_obs: list[list[int]] = []
        for v in range(n_vars):
            toks = fh.readline().split()
            p = max(1e-15, min(0.499999, float(toks[0])))
            if prior_corrupt_stride > 0 and (v % prior_corrupt_stride == 0):
                p = 0.45
            weights[v] = math.log((1.0 - p) / p)
            kd = int(toks[1])
            pos = 2
            for _ in range(kd):
                rows_idx.append(int(toks[pos]))
                cols_idx.append(v)
                pos += 1
            ko = int(toks[pos])
            pos += 1
            v_obs.append([int(toks[pos + j]) for j in range(ko)])

    n_tot = n_vars + n_dets
    c_obj = np.zeros(n_tot, dtype=np.float64)
    c_obj[:n_vars] = weights
    integrality = np.ones(n_tot, dtype=np.int8)
    lb = np.zeros(n_tot, dtype=np.float64)
    ub = np.ones(n_tot, dtype=np.float64)
    det_deg = np.zeros(n_dets, dtype=np.int32)
    for r in rows_idx:
        det_deg[r] += 1
    ub[n_vars:] = np.maximum(0, det_deg // 2).astype(np.float64)

    all_rows = rows_idx + list(range(n_dets))
    all_cols = cols_idx + [n_vars + i for i in range(n_dets)]
    all_vals = [1.0] * len(rows_idx) + [-2.0] * n_dets
    A = sparse.csc_matrix((all_vals, (all_rows, all_cols)), shape=(n_dets, n_tot))
    bounds = Bounds(lb, ub)

    det_bytes = (n_dets + 7) // 8
    obs_bytes = (n_obs + 7) // 8
    rec_size = 8 + det_bytes + obs_bytes
    raw = Path(nonconv_path).read_bytes() if Path(nonconv_path).exists() else b""
    n_nc = len(raw) // rec_size
    n_solved = 0
    n_timeout = 0
    n_obs0_err = 0
    n_block_err = 0

    for idx in range(n_nc):
        off = idx * rec_size
        det_buf = raw[off + 8 : off + 8 + det_bytes]
        obs_buf = raw[off + 8 + det_bytes : off + rec_size]
        s_vec = np.zeros(n_dets, dtype=np.float64)
        for c in range(n_dets):
            if (det_buf[c // 8] >> (c % 8)) & 1:
                s_vec[c] = 1.0
        cons = LinearConstraint(A, s_vec, s_vec)
        res = milp(
            c=c_obj,
            integrality=integrality,
            bounds=bounds,
            constraints=cons,
            options={"time_limit": time_limit_sec, "mip_rel_gap": 0.0},
        )
        if res.x is None:
            n_timeout += 1
            n_obs0_err += 1
            continue
        if res.status == 0:
            n_solved += 1
        else:
            n_timeout += 1
        e_sol = np.rint(res.x[:n_vars]).astype(np.int8)
        pred_obs = [0] * n_obs
        for v in np.flatnonzero(e_sol):
            for o in v_obs[int(v)]:
                pred_obs[o] ^= 1
        obs0_bad = False
        block_bad = False
        for o in range(n_obs):
            truth = (obs_buf[o // 8] >> (o % 8)) & 1
            if truth != pred_obs[o]:
                if o == 0:
                    obs0_bad = True
                else:
                    block_bad = True
        if obs0_bad:
            n_obs0_err += 1
        if block_bad:
            n_block_err += 1

    return {
        "n_nonconv": n_nc,
        "n_stage2_solved": n_solved,
        "n_stage2_timeout": n_timeout,
        "n_stage2_obs0_err": n_obs0_err,
        "n_stage2_block_err": n_block_err,
    }
