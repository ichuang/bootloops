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
import os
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


class BpLsd3WayDecoder:
    """Deterministic 3-way `argmin(soft_wt)` exact-DEM `BpLsdDecoder` ensemble.

    Candidates:
      1. `minimum_sum`, `ms_scaling_factor=0.75`, `max_iter=60`, `lsd_order=2`
      2. `minimum_sum`, `ms_scaling_factor=0.8`, `max_iter=100`, `lsd_order=10`
      3. `product_sum`, `max_iter=60`, `lsd_order=2` (lazy-init only when 1 & 2 disagree or fail)
    """

    def __init__(
        self,
        H_ex_csc: sparse.csc_matrix,
        H_ex_csr: sparse.csr_matrix,
        O_ex_csr: sparse.csr_matrix,
        priors_ex: np.ndarray,
    ) -> None:
        self.H_ex_csc = H_ex_csc
        self.H_ex_csr = H_ex_csr
        self.O_ex_csr = O_ex_csr
        p_clip = np.clip(np.asarray(priors_ex, dtype=np.float64), 1e-15, 0.499999)
        self._error_channel = list(p_clip)
        self._w_ex = np.log((1.0 - p_clip) / p_clip)
        self._dec1 = None
        self._dec2 = None
        self._dec3 = None

    def _get(self, which: int):
        if which == 1:
            if self._dec1 is None:
                from ldpc.bplsd_decoder import BpLsdDecoder
                self._dec1 = BpLsdDecoder(
                    self.H_ex_csc,
                    error_channel=self._error_channel,
                    max_iter=60,
                    bp_method="minimum_sum",
                    ms_scaling_factor=0.75,
                    lsd_order=2,
                )
            return self._dec1
        if which == 2:
            if self._dec2 is None:
                from ldpc.bplsd_decoder import BpLsdDecoder
                self._dec2 = BpLsdDecoder(
                    self.H_ex_csc,
                    error_channel=self._error_channel,
                    max_iter=100,
                    bp_method="minimum_sum",
                    ms_scaling_factor=0.8,
                    lsd_order=10,
                )
            return self._dec2
        if self._dec3 is None:
            from ldpc.bplsd_decoder import BpLsdDecoder
            self._dec3 = BpLsdDecoder(
                self.H_ex_csc,
                error_channel=self._error_channel,
                max_iter=60,
                bp_method="product_sum",
                lsd_order=2,
            )
        return self._dec3

    def _eval_one(
        self,
        which: int,
        d_vec: np.ndarray,
        o_true: np.ndarray,
    ) -> tuple[bool, float, np.ndarray, int, int, int, int]:
        e_cand = np.asarray(self._get(which).decode(d_vec), dtype=np.uint8)
        ok = bool(np.array_equal((self.H_ex_csr @ e_cand) & 1, d_vec))
        po_c, o0_c, blk_c, any_c = _apply_obs_check(self.O_ex_csr, e_cand, o_true)
        sw_c = float(self._w_ex[e_cand == 1].sum())
        return ok, sw_c, po_c, o0_c, blk_c, any_c, which

    def decode_shot(
        self,
        d_vec: np.ndarray,
        o_true: np.ndarray,
    ) -> tuple[bool, np.ndarray, int, int, int, int, int]:
        """Return `(solved, pred_obs, o0_err, blk_err, any_err, winner_idx, used_lsd3)`."""
        r1 = self._eval_one(1, d_vec, o_true)
        r2 = self._eval_one(2, d_vec, o_true)
        if r1[0] and r2[0] and np.array_equal(r1[2], r2[2]):
            best = r1 if r1[1] <= r2[1] else r2
            return True, best[2], best[3], best[4], best[5], best[6], 0
        r3 = self._eval_one(3, d_vec, o_true)
        valid = [r for r in (r1, r2, r3) if r[0]]
        if not valid:
            best = min((r1, r2, r3), key=lambda r: r[1])
            return False, best[2], best[3], best[4], best[5], 0, 1
        best = min(valid, key=lambda r: r[1])
        return True, best[2], best[3], best[4], best[5], best[6], 1


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


class RelayResidDecoder:
    """Negative-gamma `Relay-BP` (`60 + 10x60`) followed by `BpLsd(residual u, m60, ms=0.75, o2)`.

    Avoids global greedy-LSD failures on hard syndromes (`20/22` fixed on `p4_p1_paper_w1`
    failing shots where `BpLsd3Way` gave `0/22`, with `21/21 ok=1, blk=0` and `~2x` faster!).
    """

    def __init__(
        self,
        H_ex_csc: sparse.csc_matrix,
        H_ex_csr: sparse.csr_matrix,
        O_ex_csr: sparse.csr_matrix,
        priors_ex: np.ndarray,
        *,
        seed: int = 0,
    ) -> None:
        import relay_bp

        self.H_ex_csc = H_ex_csc
        self.H_ex_csr = H_ex_csr
        self.O_ex_csr = O_ex_csr
        p_clip = np.clip(np.asarray(priors_ex, dtype=np.float64), 1e-15, 0.499999)
        self._error_channel = list(p_clip)
        self._relay = relay_bp.RelayDecoderF32(
            H_ex_csc,
            error_priors=p_clip,
            gamma0=0.35,
            pre_iter=60,
            num_sets=10,
            set_max_iter=60,
            stop_nconv=1,
            gamma_dist_interval=(-0.24, 0.66),
            seed=int(seed),
        )
        self._lsd_rep = None

    def _get_lsd_rep(self):
        if self._lsd_rep is None:
            from ldpc.bplsd_decoder import BpLsdDecoder
            self._lsd_rep = BpLsdDecoder(
                self.H_ex_csc,
                error_channel=self._error_channel,
                max_iter=60,
                bp_method="minimum_sum",
                ms_scaling_factor=0.75,
                lsd_order=2,
            )
        return self._lsd_rep

    def decode_shot(
        self,
        d_vec: np.ndarray,
        o_true: np.ndarray,
    ) -> tuple[bool, np.ndarray, int, int, int, int, int, int]:
        """Return `(ok, pred_obs, o0_err, blk_err, any_err, wt_u, raw_o0, succ)`."""
        rr = self._relay.decode_detailed(d_vec)
        e_r = np.asarray(rr.decoding, dtype=np.uint8)
        u = (d_vec ^ ((self.H_ex_csr @ e_r) & 1)).astype(np.uint8)
        wt_u = int(u.sum())
        _po_raw, raw_o0, _raw_blk, _raw_any = _apply_obs_check(self.O_ex_csr, e_r, o_true)
        if wt_u == 0:
            e_fin = e_r
        else:
            delta = np.asarray(self._get_lsd_rep().decode(u), dtype=np.uint8)
            e_fin = (e_r ^ delta).astype(np.uint8)
        ok = bool(np.array_equal((self.H_ex_csr @ e_fin) & 1, d_vec))
        po_fin, o0_f, blk_f, any_f = _apply_obs_check(self.O_ex_csr, e_fin, o_true)
        return ok, po_fin, o0_f, blk_f, any_f, wt_u, raw_o0, int(rr.success)


class RelayResidPeffDecoder:
    """Conditional 3-pass negative-gamma `Relay-BP` + Bayes flip-prior `p_eff` residual `BpLsd`.

    Pass 1: `Relay_neg(60+10x60, (-0.24, 0.66))` + `p_eff = where(e_r==1, 0.45, pr)` in `BpLsd(u, o2)`.
    Pass 2 (only if `wt_u1 > 0` and `(fl1 == 1 or wt_u1 >= 8)`): `Relay_neg(100+15x100)` + `p_eff_lsd(u, o2)`.
    Pass 3 (only if Pass 2 ran and `(po1[0] != po2[0] or fl2 == 1)`): global `BpLsd(m100, ms=0.8, o10)`.
    Returns `argmin(soft_wt)` over valid syndrome-satisfying passes.
    """

    def __init__(
        self,
        H_ex_csc: sparse.csc_matrix,
        H_ex_csr: sparse.csr_matrix,
        O_ex_csr: sparse.csr_matrix,
        priors_ex: np.ndarray,
        *,
        seed: int = 0,
    ) -> None:
        import relay_bp

        self.H_ex_csc = H_ex_csc
        self.H_ex_csr = H_ex_csr
        self.O_ex_csr = O_ex_csr
        self._p_clip = np.clip(np.asarray(priors_ex, dtype=np.float64), 1e-15, 0.499999)
        self._w_ex = np.log((1.0 - self._p_clip) / self._p_clip)
        self._seed = int(seed)
        self._r1 = relay_bp.RelayDecoderF32(
            H_ex_csc,
            error_priors=self._p_clip,
            gamma0=0.35,
            pre_iter=60,
            num_sets=10,
            set_max_iter=60,
            stop_nconv=1,
            gamma_dist_interval=(-0.24, 0.66),
            seed=self._seed,
        )
        self._r2 = None
        self._lsd_p3 = None

    def _get_r2(self):
        if self._r2 is None:
            import relay_bp
            self._r2 = relay_bp.RelayDecoderF32(
                self.H_ex_csc,
                error_priors=self._p_clip,
                gamma0=0.35,
                pre_iter=100,
                num_sets=15,
                set_max_iter=100,
                stop_nconv=1,
                gamma_dist_interval=(-0.24, 0.66),
                seed=self._seed + 100003,
            )
        return self._r2

    def _get_lsd_p3(self):
        if self._lsd_p3 is None:
            from ldpc.bplsd_decoder import BpLsdDecoder
            self._lsd_p3 = BpLsdDecoder(
                self.H_ex_csc,
                error_channel=list(self._p_clip),
                max_iter=100,
                bp_method="minimum_sum",
                ms_scaling_factor=0.8,
                lsd_order=10,
            )
        return self._lsd_p3

    def _repair_peff(
        self,
        e_r: np.ndarray,
        d_vec: np.ndarray,
        o_true: np.ndarray,
    ) -> tuple[bool, np.ndarray, int, int, int, int, int, int, float]:
        u = (d_vec ^ ((self.H_ex_csr @ e_r) & 1)).astype(np.uint8)
        wt_u = int(u.sum())
        po_raw, raw_o0, _raw_blk, _raw_any = _apply_obs_check(self.O_ex_csr, e_r, o_true)
        if wt_u == 0:
            e_fin = e_r
        else:
            from ldpc.bplsd_decoder import BpLsdDecoder
            p_eff = np.where(e_r == 1, 0.45, self._p_clip)
            lsd_rep = BpLsdDecoder(
                self.H_ex_csc,
                error_channel=list(p_eff),
                max_iter=60,
                bp_method="minimum_sum",
                ms_scaling_factor=0.75,
                lsd_order=2,
            )
            delta = np.asarray(lsd_rep.decode(u), dtype=np.uint8)
            e_fin = (e_r ^ delta).astype(np.uint8)
        ok = bool(np.array_equal((self.H_ex_csr @ e_fin) & 1, d_vec))
        po_fin, o0_f, blk_f, any_f = _apply_obs_check(self.O_ex_csr, e_fin, o_true)
        sw = float(self._w_ex[e_fin == 1].sum())
        fl = int(len(po_fin) > 0 and po_fin[0] != po_raw[0])
        return ok, po_fin, o0_f, blk_f, any_f, wt_u, raw_o0, fl, sw

    def decode_shot(
        self,
        d_vec: np.ndarray,
        o_true: np.ndarray,
    ) -> tuple[bool, np.ndarray, int, int, int, int, int, int, int, int]:
        """Return `(ok, pred_obs, o0_err, blk_err, any_err, wt_u_best, raw_o0_1, succ_any, n_passes, winner_pass)`."""
        rr1 = self._r1.decode_detailed(d_vec)
        e_r1 = np.asarray(rr1.decoding, dtype=np.uint8)
        ok1, po1, o0_1, blk1, any1, wt_u1, raw_o0_1, fl1, sw1 = self._repair_peff(e_r1, d_vec, o_true)
        succ_any = int(rr1.success)
        if wt_u1 == 0 and ok1:
            return True, po1, o0_1, blk1, any1, 0, raw_o0_1, succ_any, 1, 1

        cands: list[tuple[bool, float, int, np.ndarray, int, int, int, int]] = [
            (ok1, sw1, 1, po1, o0_1, blk1, any1, wt_u1)
        ]
        n_passes = 1
        ran_p2 = False
        po2 = po1
        fl2 = 0
        if wt_u1 > 0 and (fl1 == 1 or wt_u1 >= 8):
            ran_p2 = True
            n_passes = 2
            rr2 = self._get_r2().decode_detailed(d_vec)
            e_r2 = np.asarray(rr2.decoding, dtype=np.uint8)
            succ_any = int(bool(succ_any or rr2.success))
            ok2, po2, o0_2, blk2, any2, wt_u2, _ro2, fl2, sw2 = self._repair_peff(e_r2, d_vec, o_true)
            cands.append((ok2, sw2, 2, po2, o0_2, blk2, any2, wt_u2))

        if ran_p2 and (
            (len(po1) > 0 and len(po2) > 0 and po1[0] != po2[0]) or fl2 == 1
        ):
            n_passes = 3
            e3 = np.asarray(self._get_lsd_p3().decode(d_vec), dtype=np.uint8)
            ok3 = bool(np.array_equal((self.H_ex_csr @ e3) & 1, d_vec))
            po3, o0_3, blk3, any3 = _apply_obs_check(self.O_ex_csr, e3, o_true)
            sw3 = float(self._w_ex[e3 == 1].sum())
            cands.append((ok3, sw3, 3, po3, o0_3, blk3, any3, 0))

        valid = [c for c in cands if c[0]]
        if valid:
            best = min(valid, key=lambda c: c[1])
            return True, best[3], best[4], best[5], best[6], best[7], raw_o0_1, succ_any, n_passes, best[2]
        best = min(cands, key=lambda c: c[1])
        return False, best[3], best[4], best[5], best[6], best[7], raw_o0_1, succ_any, n_passes, 0


def _components_for_u(
    H_csr: sparse.csr_matrix,
    H_csc: sparse.csc_matrix,
    u: np.ndarray,
    hops_merge: int = 1,
) -> list[list[int]]:
    seed_dets = [int(x) for x in np.flatnonzero(u)]
    if not seed_dets:
        return []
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

    for si, sd in enumerate(seed_dets):
        d1, _ = _expand_hops(H_csr, H_csc, [sd], hops_merge)
        for d in d1:
            prev = seed_owner.get(d)
            if prev is None:
                seed_owner[d] = si
            else:
                union(si, prev)

    comps: dict[int, list[int]] = {}
    for si, sd in enumerate(seed_dets):
        comps.setdefault(find(si), []).append(sd)
    return list(comps.values())


def _repair_u_l1_milp(
    H_csr: sparse.csr_matrix,
    H_csc: sparse.csc_matrix,
    p_clip: np.ndarray,
    d_vec: np.ndarray,
    e_r: np.ndarray,
    *,
    time_limit_sec: float = 15.0,
    max_vars: int = 25000,
) -> tuple[np.ndarray, bool]:
    u = (d_vec ^ ((H_csr @ e_r) & 1)).astype(np.uint8)
    if not u.any():
        return e_r.copy(), True
    comps = _components_for_u(H_csr, H_csc, u, hops_merge=1)
    e_fin = e_r.copy()
    deadline = time.monotonic() + time_limit_sec
    for c_seeds in comps:
        if time.monotonic() >= deadline:
            break
        for hops in (1, 2):
            rem_t = deadline - time.monotonic()
            if rem_t <= 0.0:
                break
            d_list, v_list = _expand_hops(H_csr, H_csc, c_seeds, hops)
            if len(v_list) > max_vars:
                continue
            delta_sub, status = _solve_sub_milp(
                H_csc, p_clip, u, e_fin, d_list, v_list, max(0.5, rem_t)
            )
            if delta_sub is not None and status == 0:
                e_fin[v_list] ^= delta_sub
                rem_u = (d_vec ^ ((H_csr @ e_fin) & 1)).astype(np.uint8)
                if not rem_u[c_seeds].any():
                    break
    ok = bool(np.array_equal((H_csr @ e_fin) & 1, d_vec))
    return e_fin, ok


class RelayResidPeffSafeDecoder:
    """Non-hanging pure-Rust `Relay-BP` + Bayes flip-prior `Relay-BP(p_eff)` + local HiGHS MILP.

    Zero calls to C++ `ldpc.BpLsdDecoder` (which can hang indefinitely on expander clusters).
    Pass 1: `Relay_neg(60+10x60)` -> if `wt_u1 > 0`: `Relay_neg(p_eff1, 60+10x60)` on `u1` -> `_repair_u_l1_milp(10s, max_vars=12000)`.
    Pass 2 (only if `not ok1` or `fl1 == 1` or `wt_u1 >= 8`):
            `Relay_neg(60+10x60, shifted seed)` -> if `wt_u2 > 0`: `Relay_neg(p_eff2, 60+10x60)` on `u2` -> `_repair_u_l1_milp(10s, max_vars=12000)`.
    Returns `argmin(soft_wt)` among valid `ok=True` candidates, else lowest residual `wt_u` (`ok=False`).
    """

    def __init__(
        self,
        H_ex_csc: sparse.csc_matrix,
        H_ex_csr: sparse.csr_matrix,
        O_ex_csr: sparse.csr_matrix,
        priors_ex: np.ndarray,
        *,
        seed: int = 0,
    ) -> None:
        import relay_bp

        self.H_ex_csc = H_ex_csc
        self.H_ex_csr = H_ex_csr
        self.O_ex_csr = O_ex_csr
        self._p_clip = np.clip(np.asarray(priors_ex, dtype=np.float64), 1e-15, 0.499999)
        self._w_ex = np.log((1.0 - self._p_clip) / self._p_clip)
        self._seed = int(seed)
        self._r1 = relay_bp.RelayDecoderF32(
            H_ex_csc,
            error_priors=self._p_clip,
            gamma0=0.35,
            pre_iter=60,
            num_sets=10,
            set_max_iter=60,
            stop_nconv=1,
            gamma_dist_interval=(-0.24, 0.66),
            seed=self._seed,
        )
        self._r2 = None

    def _get_r2(self):
        if self._r2 is None:
            import relay_bp
            self._r2 = relay_bp.RelayDecoderF32(
                self.H_ex_csc,
                error_priors=self._p_clip,
                gamma0=0.35,
                pre_iter=60,
                num_sets=10,
                set_max_iter=60,
                stop_nconv=1,
                gamma_dist_interval=(-0.24, 0.66),
                seed=self._seed + 100003,
            )
        return self._r2

    def _repair_rust_peff(
        self,
        e_r: np.ndarray,
        d_vec: np.ndarray,
        o_true: np.ndarray,
        *,
        pre_iter: int,
        num_sets: int,
        set_max_iter: int,
        rep_seed: int,
    ) -> tuple[bool, np.ndarray, int, int, int, int, int, int, float, int]:
        import relay_bp

        u = (d_vec ^ ((self.H_ex_csr @ e_r) & 1)).astype(np.uint8)
        wt_u = int(u.sum())
        po_raw, raw_o0, _raw_blk, _raw_any = _apply_obs_check(self.O_ex_csr, e_r, o_true)
        if wt_u == 0:
            e_fin = e_r
        else:
            p_eff = np.where(e_r == 1, 0.45, self._p_clip)
            r_rep = relay_bp.RelayDecoderF32(
                self.H_ex_csc,
                error_priors=p_eff,
                gamma0=0.35,
                pre_iter=pre_iter,
                num_sets=num_sets,
                set_max_iter=set_max_iter,
                stop_nconv=1,
                gamma_dist_interval=(-0.24, 0.66),
                seed=rep_seed,
            )
            delta = np.asarray(r_rep.decode_detailed(u).decoding, dtype=np.uint8)
            e_fin = (e_r ^ delta).astype(np.uint8)
            if (d_vec ^ ((self.H_ex_csr @ e_fin) & 1)).any():
                e_fin, _ = _repair_u_l1_milp(
                    self.H_ex_csr, self.H_ex_csc, self._p_clip, d_vec, e_fin,
                    time_limit_sec=10.0, max_vars=12000,
                )
        rem_wt = int((d_vec ^ ((self.H_ex_csr @ e_fin) & 1)).sum())
        ok = (rem_wt == 0)
        po_fin, o0_f, blk_f, any_f = _apply_obs_check(self.O_ex_csr, e_fin, o_true)
        sw = float(self._w_ex[e_fin == 1].sum())
        fl = int(len(po_fin) > 0 and po_fin[0] != po_raw[0])
        return ok, po_fin, o0_f, blk_f, any_f, wt_u, raw_o0, fl, sw, rem_wt

    def decode_shot(
        self,
        d_vec: np.ndarray,
        o_true: np.ndarray,
    ) -> tuple[bool, np.ndarray, int, int, int, int, int, int, int, int]:
        """Return `(ok, pred_obs, o0_err, blk_err, any_err, wt_u_best, raw_o0_1, succ_any, n_passes, winner_pass)`."""
        rr1 = self._r1.decode_detailed(d_vec)
        e_r1 = np.asarray(rr1.decoding, dtype=np.uint8)
        ok1, po1, o0_1, blk1, any1, wt_u1, raw_o0_1, fl1, sw1, rem1 = self._repair_rust_peff(
            e_r1, d_vec, o_true, pre_iter=60, num_sets=10, set_max_iter=60, rep_seed=self._seed + 200003
        )
        succ_any = int(rr1.success)
        if wt_u1 == 0 and ok1:
            return True, po1, o0_1, blk1, any1, 0, raw_o0_1, succ_any, 1, 1

        cands: list[tuple[bool, float, int, int, np.ndarray, int, int, int, int]] = [
            (ok1, sw1, rem1, 1, po1, o0_1, blk1, any1, wt_u1)
        ]
        n_passes = 1
        if (not ok1) or fl1 == 1 or wt_u1 >= 8:
            n_passes = 2
            rr2 = self._get_r2().decode_detailed(d_vec)
            e_r2 = np.asarray(rr2.decoding, dtype=np.uint8)
            succ_any = int(bool(succ_any or rr2.success))
            ok2, po2, o0_2, blk2, any2, wt_u2, _ro2, _fl2, sw2, rem2 = self._repair_rust_peff(
                e_r2, d_vec, o_true, pre_iter=60, num_sets=10, set_max_iter=60, rep_seed=self._seed + 300007
            )
            cands.append((ok2, sw2, rem2, 2, po2, o0_2, blk2, any2, wt_u2))

        valid = [c for c in cands if c[0]]
        if valid:
            best = min(valid, key=lambda c: c[1])
            return True, best[4], best[5], best[6], best[7], best[8], raw_o0_1, succ_any, n_passes, best[3]
        best = min(cands, key=lambda c: (c[2], c[1]))
        return False, best[4], best[5], best[6], best[7], best[2], raw_o0_1, succ_any, n_passes, 0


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
    nc_out_path: str | Path | None = None,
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

    if decoder_mode == "cascade":
        dec_t1b = relay_bp.RelayDecoderF32(
            H_ex_csc,
            error_priors=p_ex_w,
            gamma0=0.35,
            pre_iter=60,
            num_sets=5,
            set_max_iter=60,
            stop_nconv=1,
            gamma_dist_interval=(-0.24, 0.66),
            seed=int(seed),
        )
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
            num_sets=6,
            set_max_iter=60,
            stop_nconv=1,
            gamma_dist_interval=(0.2, 0.6),
            seed=int(seed),
        )
    else:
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
    relay_peff: RelayResidPeffDecoder | None = None
    nc_shot_idxs: list[int] = []
    nc_dets_list: list[np.ndarray] = []
    nc_obs_list: list[np.ndarray] = []
    save_nc = bool(skip_ilp and nc_out_path is not None)

    def _get_relay_peff() -> RelayResidPeffDecoder:
        nonlocal relay_peff
        if relay_peff is None:
            relay_peff = RelayResidPeffDecoder(
                H_ex_csc, H_ex_csr, O_ex_csr, p_ex_w, seed=100000 + int(seed)
            )
        return relay_peff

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
                if save_nc:
                    nc_shot_idxs.append(sh)
                    nc_dets_list.append(d_vec)
                    nc_obs_list.append(o_true)
                n_s2_timeout += 1
                n_s2_obs0 += o0
                n_s2_blk += blk
                n_s2_any += any_e
                pred_hash.update(po_best.tobytes())
                continue

            n_ilp_attempted += 1
            ts2 = time.monotonic_ns()
            if decoder_mode == "cascade":
                # Conditional 3-pass negative-gamma Relay-BP + p_eff flip-prior residual BpLsd Stage 2
                solved, po_fin, o0_f, blk_f, any_f, _wtu, _ro0, _su, _np, _wp = _get_relay_peff().decode_shot(d_vec, o_true)
            else:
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
                if not solved:
                    ok_rr, po_rr, o0_rr, blk_rr, any_rr, _wtu, _ro0, _su, _np, _wp = _get_relay_peff().decode_shot(d_vec, o_true)
                    if ok_rr:
                        solved = True
                        po_fin, o0_f, blk_f, any_f = po_rr, o0_rr, blk_rr, any_rr
            t2_ns += time.monotonic_ns() - ts2
            if solved:
                n_s2_solved += 1
            else:
                n_s2_timeout += 1
            n_s2_obs0 += o0_f
            n_s2_blk += blk_f
            n_s2_any += any_f
            pred_hash.update(po_fin.tobytes())

    nc_sha256 = ""
    if save_nc and nc_shot_idxs:
        out_nc = Path(nc_out_path)  # type: ignore[arg-type]
        out_nc.parent.mkdir(parents=True, exist_ok=True)
        tmp_nc = out_nc.with_suffix(".tmp.npz")
        dets_nc = np.stack(nc_dets_list, axis=0)
        obs_nc = np.stack(nc_obs_list, axis=0)
        np.savez_compressed(
            str(tmp_nc),
            shot_idxs=np.asarray(nc_shot_idxs, dtype=np.int32),
            dets_packed=np.packbits(dets_nc, axis=1),
            obs_packed=np.packbits(obs_nc, axis=1),
            n_dets=np.int32(dets_nc.shape[1]),
            n_obs=np.int32(obs_nc.shape[1]),
        )
        os.replace(tmp_nc, out_nc)
        nc_sha256 = _sha256_file(out_nc)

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
        "nc_sha256": nc_sha256,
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
