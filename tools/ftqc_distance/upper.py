"""Heuristic upper-bound witness search backends.

Every candidate witness returned by any heuristic backend is strictly verified
by dual-lineage replay (referee exact integer XOR + Stim noiseless forward
Pauli propagation) before it can be reported as a certified upper bound.

Backends:
  - stim:             Stim search_for_undetectable_logical_errors (configurable limits)
  - bposd:            BP-OSD random-eta (ldpc package)
  - isd:              Randomized / evolutionary ISD (QDistEvol-style pure-Python GF(2))
  - sqetch:           GPU sketched Prange ISD (yarn/sqetch, CUDA PyTorch)
  - tropidist_window: tropidist search restricted to a round window (upper bound only)
"""
from __future__ import annotations

import random
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from .replay import replay_referee_dem


def _xor_rows_rref(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    perm: Sequence[int],
) -> Optional[List[int]]:
    """Fast GF(2) information-set / Prange-style elimination on H; return lightest logical codeword."""
    n_cols = len(perm)
    # Build column bitmasks over H rows (sparse dict or python big ints)
    # Represent each row as an integer bitmask of positions in `perm`.
    # For large n_det (> 2000) we still do sparse row elimination cleanly using sets?
    # Better: column-wise Gaussian elimination using Python ints over detector+obs rows,
    # keeping track of each column's combination of original columns.
    # For speed, work on a random subset if n_cols is huge, or standard pivoted elimination.
    col_det = [0] * n_cols
    col_obs = [0] * n_cols
    for p_idx, orig_idx in enumerate(perm):
        dets, o = columns[orig_idx]
        m = 0
        for d in dets:
            m |= 1 << d
        col_det[p_idx] = m
        col_obs[p_idx] = int(o)

    # Basis of detector syndromes: pivot_bit -> (det_mask, obs_mask, col_comb_mask)
    pivots: Dict[int, Tuple[int, int, int]] = {}
    best: Optional[List[int]] = None

    for p_idx in range(n_cols):
        dm = col_det[p_idx]
        om = col_obs[p_idx]
        cm = 1 << p_idx
        while dm:
            lsb = dm & -dm
            piv = pivots.get(lsb)
            if piv is None:
                pivots[lsb] = (dm, om, cm)
                break
            pdm, pom, pcm = piv
            dm ^= pdm
            om ^= pom
            cm ^= pcm
        else:
            # Syndrome reduced to 0! Check if observable flips.
            if om != 0:
                wt = cm.bit_count()
                if best is None or wt < len(best):
                    # Extract original column indices
                    chosen: List[int] = []
                    x = cm
                    while x:
                        b = x & -x
                        pos = b.bit_length() - 1
                        chosen.append(perm[pos])
                        x ^= b
                    best = sorted(chosen)
    return best


def search_isd_evolutionary(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    trials: int = 200,
    seed: int = 0,
    max_seconds: int = 60,
    sub_cols: Optional[int] = None,
) -> Dict[str, Any]:
    """QDistEvol-style randomized/evolutionary ISD upper-bound search (pure Python GF(2))."""
    t0 = time.time_ns()
    rng = random.Random(seed)
    n_cols = len(columns)
    all_idx = list(range(n_cols))

    best_wit: Optional[List[int]] = None
    best_wt: Optional[int] = None
    elite_pool: List[List[int]] = []
    completed_trials = 0

    for tr in range(trials):
        if max_seconds > 0 and (time.time_ns() - t0) >= max_seconds * 1_000_000_000:
            break
        # Evolutionary bias: put elite support columns at the front (pivot priority)
        # so they are eliminated first, biasing kernel words toward low weight!
        perm = list(all_idx)
        rng.shuffle(perm)
        if elite_pool and rng.random() < 0.5:
            fav = set(rng.choice(elite_pool))
            # Mutate slightly by dropping 1-2 columns
            if len(fav) > 2:
                drop_k = rng.randint(1, min(3, len(fav) - 1))
                for _ in range(drop_k):
                    fav.pop()
            front = [i for i in perm if i in fav]
            back = [i for i in perm if i not in fav]
            rng.shuffle(front)
            perm = front + back

        if sub_cols is not None and sub_cols < len(perm):
            perm = perm[:sub_cols]

        cand = _xor_rows_rref(n_det, n_obs, columns, perm)
        completed_trials += 1
        if cand is not None:
            ok, _, _ = replay_referee_dem(columns, n_det, n_obs, cand)
            if ok:
                wt = len(cand)
                if best_wt is None or wt < best_wt:
                    best_wt = wt
                    best_wit = cand
                if len(elite_pool) < 16 or wt <= len(elite_pool[-1]):
                    elite_pool.append(cand)
                    elite_pool.sort(key=len)
                    elite_pool = elite_pool[:16]

    elapsed_ms = (time.time_ns() - t0) // 1_000_000
    return {
        "engine": "isd",
        "trials_completed": completed_trials,
        "seed": seed,
        "found": best_wit is not None,
        "weight": best_wt,
        "dem_indices": best_wit,
        "elapsed_ms": elapsed_ms,
    }


def search_stim_undetectable(
    stim_text: str,
    columns: Sequence[Tuple[Sequence[int], int]],
    n_det: int,
    n_obs: int,
    *,
    dont_explore_det_above: int = 6,
    dont_explore_deg_above: int = 6,
    dont_explore_increasing: bool = False,
) -> Dict[str, Any]:
    """Run Stim's undetectable logical error search (heuristic upper bound)."""
    t0 = time.time_ns()
    try:
        import stim
    except ImportError:
        return {"engine": "stim", "found": False, "error": "stim not installed", "elapsed_ms": 0}

    try:
        sc = stim.Circuit(stim_text)
        err = sc.search_for_undetectable_logical_errors(
            dont_explore_detection_event_sets_with_size_above=dont_explore_det_above,
            dont_explore_edges_with_degree_above=dont_explore_deg_above,
            dont_explore_edges_increasing_symptom_degree=dont_explore_increasing,
        )
    except Exception as exc:
        elapsed_ms = (time.time_ns() - t0) // 1_000_000
        return {
            "engine": "stim",
            "found": False,
            "error": str(exc)[:300],
            "elapsed_ms": elapsed_ms,
        }

    # Map each ExplainedError's dem_error_terms back to exact column indices
    sig_to_idx: Dict[Tuple[Tuple[int, ...], int], int] = {
        (tuple(sorted(d)), int(o)): i for i, (d, o) in enumerate(columns)
    }
    dem_indices: List[int] = []
    unmapped = 0
    for ee in err:
        ds: Set[int] = set()
        oi = 0
        for term in ee.dem_error_terms:
            target = term.dem_target
            if target.is_relative_detector_id():
                dv = target.val
                if dv in ds:
                    ds.remove(dv)
                else:
                    ds.add(dv)
            elif target.is_logical_observable_id():
                oi ^= 1 << target.val
        key = (tuple(sorted(ds)), oi)
        idx = sig_to_idx.get(key)
        if idx is None:
            unmapped += 1
        else:
            dem_indices.append(idx)

    # Toggle duplicates mod 2
    parity: Set[int] = set()
    for idx in dem_indices:
        if idx in parity:
            parity.remove(idx)
        else:
            parity.add(idx)
    cand = sorted(parity)
    ok = False
    if cand and unmapped == 0:
        ok, _, _ = replay_referee_dem(columns, n_det, n_obs, cand)

    elapsed_ms = (time.time_ns() - t0) // 1_000_000
    return {
        "engine": "stim",
        "found": ok,
        "weight": len(cand) if ok else None,
        "dem_indices": cand if ok else None,
        "stim_reported_len": len(err),
        "unmapped_terms": unmapped,
        "elapsed_ms": elapsed_ms,
    }


def search_bposd_random_eta(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    num_trials: int = 200,
    seed: int = 0,
    max_seconds: int = 60,
    osd_order: int = 2,
) -> Dict[str, Any]:
    """BP-OSD random-eta heuristic upper bound (Bravyi et al. §6) using `ldpc`."""
    t0 = time.time_ns()
    try:
        import numpy as np
        from scipy.sparse import csc_matrix
        from ldpc import BpOsdDecoder
    except ImportError as exc:
        return {"engine": "bposd", "found": False, "error": f"missing dep: {exc}", "elapsed_ms": 0}

    n_cols = len(columns)
    rows: List[int] = []
    cols: List[int] = []
    obs_rows: Dict[int, List[int]] = {}
    for c_idx, (dets, o) in enumerate(columns):
        for r in dets:
            rows.append(r)
            cols.append(c_idx)
        for j in range(n_obs):
            if (o >> j) & 1:
                obs_rows.setdefault(j, []).append(c_idx)

    if not obs_rows:
        return {"engine": "bposd", "found": False, "error": "no logical observable columns", "elapsed_ms": 0}

    # Build sparse parity matrix H (n_det x n_cols) and target logical rows
    data = np.ones(len(rows), dtype=np.uint8)
    H = csc_matrix((data, (rows, cols)), shape=(n_det, n_cols), dtype=np.uint8)
    rng = np.random.default_rng(seed)

    best_wit: Optional[List[int]] = None
    best_wt: Optional[int] = None
    completed = 0

    obs_keys = sorted(obs_rows.keys())
    for tr in range(num_trials):
        if max_seconds > 0 and (time.time_ns() - t0) >= max_seconds * 1_000_000_000:
            break
        # Pick one observable row and ask BP-OSD for a low-weight vector satisfying H e = 0, L_j e = 1
        oj = obs_keys[tr % len(obs_keys)]
        l_cols = obs_rows[oj]
        l_row = csc_matrix(
            (np.ones(len(l_cols), dtype=np.uint8), ([0] * len(l_cols), l_cols)),
            shape=(1, n_cols),
            dtype=np.uint8,
        )
        from scipy.sparse import vstack
        H_aug = vstack([H, l_row], format="csc")
        syndrome = np.zeros(n_det + 1, dtype=np.uint8)
        syndrome[n_det] = 1

        # Random LLR perturbation (Bravyi et al. random-eta)
        err_rates = np.clip(rng.uniform(0.01, 0.25, size=n_cols), 1e-4, 0.45)
        dec = BpOsdDecoder(
            H_aug,
            channel_probs=err_rates,
            bp_method="minimum_sum",
            max_iter=30,
            osd_method="osd_cs" if osd_order > 0 else "osd_0",
            osd_order=osd_order,
        )
        sol = dec.decode(syndrome)
        cand = [int(i) for i in np.flatnonzero(sol)]
        completed += 1
        if cand:
            ok, _, _ = replay_referee_dem(columns, n_det, n_obs, cand)
            if ok:
                wt = len(cand)
                if best_wt is None or wt < best_wt:
                    best_wt = wt
                    best_wit = cand

    elapsed_ms = (time.time_ns() - t0) // 1_000_000
    return {
        "engine": "bposd",
        "trials_completed": completed,
        "seed": seed,
        "found": best_wit is not None,
        "weight": best_wt,
        "dem_indices": best_wit,
        "elapsed_ms": elapsed_ms,
    }


def search_sqetch_gpu(
    n_det: int,
    n_obs: int,
    columns: Sequence[Tuple[Sequence[int], int]],
    *,
    num_trials: int = 1024,
    seed: int = 0,
    k_sub: int = 12,
) -> Dict[str, Any]:
    """GPU sketched Prange ISD via yarn/sqetch (PyTorch CUDA)."""
    t0 = time.time_ns()
    try:
        import numpy as np
        import torch
        import sqetch
    except ImportError as exc:
        return {"engine": "sqetch", "found": False, "error": f"missing dep: {exc}", "elapsed_ms": 0}

    if not torch.cuda.is_available():
        return {"engine": "sqetch", "found": False, "error": "CUDA not available", "elapsed_ms": 0}

    n_cols = len(columns)
    H = np.zeros((n_det, n_cols), dtype=np.uint8)
    L = np.zeros((n_obs, n_cols), dtype=np.uint8)
    for c_idx, (dets, o) in enumerate(columns):
        for r in dets:
            H[r, c_idx] = 1
        for j in range(n_obs):
            if (o >> j) & 1:
                L[j, c_idx] = 1

    # Inspect sqetch API dynamically to stay compatible with its exact signature
    try:
        res = sqetch.estimate_distance(H, L, n_trials=num_trials, k_sub=k_sub, seed=seed)
    except TypeError:
        res = sqetch.estimate_distance(H, L)

    elapsed_ms = (time.time_ns() - t0) // 1_000_000
    best_wit: Optional[List[int]] = None
    best_wt: Optional[int] = None
    if isinstance(res, dict):
        w_vec = res.get("witness") or res.get("best_vector") or res.get("codeword")
        if w_vec is not None:
            cand = [int(i) for i in np.flatnonzero(np.asarray(w_vec, dtype=np.uint8))]
            ok, _, _ = replay_referee_dem(columns, n_det, n_obs, cand)
            if ok:
                best_wit = cand
                best_wt = len(cand)
        if best_wit is None and "distance" in res:
            return {
                "engine": "sqetch",
                "found": False,
                "reported_upper_unverified": int(res["distance"]),
                "error": "sqetch did not return replayable witness vector",
                "elapsed_ms": elapsed_ms,
            }
    return {
        "engine": "sqetch",
        "trials_completed": num_trials,
        "seed": seed,
        "found": best_wit is not None,
        "weight": best_wt,
        "dem_indices": best_wit,
        "elapsed_ms": elapsed_ms,
    }
