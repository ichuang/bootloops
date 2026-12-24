"""Stim Monte Carlo oracle P6 (plan E9) for the `concat-yoked2d` card.  Not a certified path.

Two levels.  (1) Component contexts, the ones `concat_card` prices, are sampled with Stim under the
contract circuit noise and decoded with PyMatching (weighted MWPM on Stim's DEM); each shot gives
the flip of the check outcome and the logical deposit on every patch of the context.  (2) Patch
level: `shots` yoked epochs (a memory block, then r_out repetitions of the four check layers, then
a noiseless flush) draw component shots from the pools and run the ERR-5 decoder: majority of the
r_out repetitions per check, abstain on an inconsistent voted syndrome, else minimum-weight
correction with uniform tie coins.  The failure count gives a Clopper-Pearson 99% upper bound.

Approximations, stated in the result: the Z- and X-readout contexts of a component are sampled
independently (the circuit gives each sector from one noise realisation), component shots are
drawn with replacement from finite pools, and PyMatching's weighted decoder replaces the
certified equal-weight matching.

Run: `uv run --with stim --with pymatching --with numpy python3 -m ftqc_compose.stim_oracle_yoked ...`
"""

from __future__ import annotations

import argparse
import json
import time
from fractions import Fraction
from typing import Any

import numpy as np
import pymatching
import stim

from ftqc_cards.uhr.surgery_compiler import _align_surviving_logicals

from . import concat_card as cc
from .yoke_bus import array_yoke_bus
from .yoked_surface import build_2d_yoked_code


def _dot(a: int, b: int) -> int:
    return (a & b).bit_count() & 1


def _solve_rows(rows: list[list[int]], rhs: np.ndarray, nvar: int) -> np.ndarray:
    """Solve rows * e = rhs (GF(2)) per shot; free variables set to 0.  rhs: (shots, len(rows))."""
    a = np.array(rows, dtype=np.uint8) % 2
    m = len(rows)
    aug = np.concatenate([a, np.eye(m, dtype=np.uint8)], axis=1)
    piv: list[int] = []
    r = 0
    for c in range(nvar):
        hit = [i for i in range(r, m) if aug[i, c]]
        if not hit:
            continue
        aug[[r, hit[0]]] = aug[[hit[0], r]]
        for i in range(m):
            if i != r and aug[i, c]:
                aug[i] ^= aug[r]
        piv.append(c)
        r += 1
    red = aug[:, nvar:]  # row ops applied to rhs
    rr = (rhs.astype(np.uint8) @ red.T) % 2
    if r < m and np.any(rr[:, r:]):
        raise RuntimeError("inconsistent observable flips")
    e = np.zeros((rhs.shape[0], nvar), dtype=np.uint8)
    for i, c in enumerate(piv):
        e[:, c] = rr[:, i]
    return e


def _sample_context(tc: Any, spec: Any, shots: int, seed: int) -> np.ndarray:
    circ = stim.Circuit(cc.circuit_stim_noisy_text(tc, spec))
    dem = circ.detector_error_model(decompose_errors=True)
    mat = pymatching.Matching.from_detector_error_model(dem)
    sampler = circ.compile_detector_sampler(seed=seed)
    det, obs = sampler.sample(shots, separate_observables=True)
    pred = mat.decode_batch(det)
    return (pred ^ obs).astype(np.uint8)


def _check_pool(w: int, d: int, axis: str, line: str, spec: Any, shots: int, seed: int) -> dict[str, np.ndarray]:
    """Per shot: outcome flip, X-deposits (flip Zbar) and Z-deposits (flip Xbar) on the w patches."""
    bc = array_yoke_bus(w, d, axis, line, 0)
    _t, surv_x, surv_z = _align_surviving_logicals(bc["n_base"], bc["hx_base"], bc["hz_base"], bc["x_bars"],
                                                   bc["z_bars"], bc["target_ops"], axis)
    prod = bc["target_ops"][0]
    out: dict[str, np.ndarray] = {}
    for ro in ("Z", "X"):
        tc = cc.build_yoke_check_context(w, d, axis, spec, readout_basis=ro, geometry="array", line=line)
        fl = _sample_context(tc, spec, shots, seed + (0 if ro == "Z" else 1))
        surv = surv_z if ro == "Z" else surv_x
        partner = bc["x_bars"] if ro == "Z" else bc["z_bars"]  # deposit of patch i flips obs P iff dot(P, partner_i)
        ops = list(surv) + ([prod] if ro == axis else [])
        rows = [[_dot(P, partner[i]) for i in range(w)] for P in ops]
        dep = _solve_rows(rows, fl[:, 1:], w)
        out["dep_" + ("X" if ro == "Z" else "Z")] = dep
        if ro == axis:
            out["outcome"] = fl[:, 0]
    return out


def _window_pool(d: int, rounds: int, spec: Any, shots: int, seed: int) -> dict[str, np.ndarray]:
    out = {}
    for ro in ("Z", "X"):
        tc = cc.build_patch_window_context(d, rounds, spec, readout_basis=ro)
        out["dep_" + ("X" if ro == "Z" else "Z")] = _sample_context(tc, spec, shots, seed + 7 + (ro == "X"))[:, 0]
    return out


def _minweight_tables(h: list[int], n: int) -> tuple[dict[int, np.ndarray], int]:
    """syndrome -> array of minimum-weight patterns (as bit vectors)."""
    best: dict[int, list[int]] = {}
    bw: dict[int, int] = {}
    for e in range(1 << n):
        s = sum(_dot(r, e) << j for j, r in enumerate(h))
        wt = e.bit_count()
        if s not in bw or wt < bw[s]:
            bw[s] = wt
            best[s] = [e]
        elif wt == bw[s]:
            best[s].append(e)
    return {s: np.array(v, dtype=np.int64) for s, v in best.items()}, len(h)


def run_oracle(w: int, d: int, contract: Any, *, shots: int, pool: int, r_out: int, seed: int) -> dict[str, Any]:
    spec, _ = cc.load_contract(contract)
    rng = np.random.default_rng(seed)
    t0 = time.time()
    lat = cc._ceil_div(spec.reaction_latency_ticks, cc.TICKS_PER_ROUND)
    rounds_B = max(d, lat)
    win = _window_pool(d, rounds_B, spec, pool, seed)
    fams = {("X", "row"): None, ("X", "col"): None, ("Z", "bicol"): None, ("Z", "birow"): None}
    for k_i, k in enumerate(fams):
        fams[k] = _check_pool(w, d, k[0], k[1], spec, pool, seed + 100 * (k_i + 1))
    t_pool = time.time() - t0
    code = build_2d_yoked_code(w)
    n = w * w
    hx = list(code["hx_rows"])  # X-type checks: detect Z deposits
    hz = list(code["hz_rows"])
    tabX, _ = _minweight_tables(hx, n)  # Z-deposit decoding
    tabZ, _ = _minweight_tables(hz, n)
    # patch lists of each check, per family, in the order of array_yoke_bus patch_origins
    members = {k: [cc.outer_check_patches(w, d, k[0], k[1], i) for i in range(w)] for k in fams}
    masks = {k: [sum(1 << (r * w + c) for r, c in m) for m in members[k]] for k in fams}
    # row order of hx/hz rows vs (family, index)
    def row_index(mask: int, rows: list[int]) -> int:
        return rows.index(mask)

    # state vectors: Z deposits (flip Xbar; detected by hx) and X deposits (detected by hz)
    stZ = np.zeros((shots, n), dtype=np.uint8)
    stX = np.zeros((shots, n), dtype=np.uint8)
    pidx = rng.integers(0, pool, size=(shots, n))
    stX ^= win["dep_X"][pidx]
    pidx = rng.integers(0, pool, size=(shots, n))
    stZ ^= win["dep_Z"][pidx]
    votesX = np.zeros((shots, len(hx)), dtype=np.int32)
    votesZ = np.zeros((shots, len(hz)), dtype=np.int32)
    for _rep in range(r_out):
        for k in (("X", "row"), ("X", "col"), ("Z", "bicol"), ("Z", "birow")):
            P = fams[k]
            for i, pats in enumerate(members[k]):
                cols = [r * w + c for r, c in pats]
                j = rng.integers(0, pool, size=shots)
                jz = rng.integers(0, pool, size=shots)
                if k[0] == "X":  # measures an Xbar product: sees Z deposits
                    bit = ((stZ[:, cols].sum(axis=1, dtype=np.int32) & 1) ^ P["outcome"][j]).astype(np.int32)
                    votesX[:, row_index(masks[k][i], hx)] += bit
                else:
                    bit = ((stX[:, cols].sum(axis=1, dtype=np.int32) & 1) ^ P["outcome"][j]).astype(np.int32)
                    votesZ[:, row_index(masks[k][i], hz)] += bit
                stZ[:, cols] ^= P["dep_Z"][j if k[0] == "X" else jz]
                stX[:, cols] ^= P["dep_X"][jz if k[0] == "X" else j]
    maj_X = (2 * votesX > r_out).astype(np.int64)
    maj_Z = (2 * votesZ > r_out).astype(np.int64)
    sX = (maj_X << np.arange(len(hx))).sum(axis=1)
    sZ = (maj_Z << np.arange(len(hz))).sum(axis=1)
    pow2 = (1 << np.arange(n)).astype(np.int64)

    def correct(st: np.ndarray, syn: np.ndarray, tab: dict[int, np.ndarray]) -> tuple[np.ndarray, int]:
        stv = (st.astype(np.int64) * pow2).sum(axis=1)
        abst = 0
        for s in np.unique(syn):
            sel = np.nonzero(syn == s)[0]
            if int(s) not in tab:
                abst += len(sel)
                continue
            cand = tab[int(s)]
            pick = cand[rng.integers(0, len(cand), size=len(sel))]
            stv[sel] ^= pick
        return stv, abst

    vZ, abZ = correct(stZ, sX, tabX)
    vX, abX = correct(stX, sZ, tabZ)

    def flush_fail(v: np.ndarray, hdet: list[int], hstab: list[int], tab: dict[int, np.ndarray]) -> np.ndarray:
        syn = np.zeros_like(v)
        for j, r in enumerate(hdet):
            syn |= (np.bitwise_count(v & r) & 1) << j
        out = v.copy()
        for s in np.unique(syn):
            sel = np.nonzero(syn == s)[0]
            cand = tab[int(s)]
            out[sel] ^= cand[rng.integers(0, len(cand), size=len(sel))]
        # residual has zero syndrome; failure iff it is not a stabilizer (not in span of hstab)
        from ftqc_codes import gf2

        ech = gf2.Echelon(list(hstab))
        uniq = {int(u): (int(u) not in ech) for u in np.unique(out)}
        return np.array([uniq[int(u)] for u in out], dtype=bool)

    failZ = flush_fail(vZ, hx, hz, tabX)
    failX = flush_fail(vX, hz, hx, tabZ)
    fails = int(np.count_nonzero(failZ | failX))
    from ftqc_cards.uhr.referee_bridge import clopper_pearson_upper

    ucb = clopper_pearson_upper(fails, shots, Fraction(1, 100))
    return {
        "w": w, "d_in": d, "shots": shots, "pool": pool, "r_out": r_out, "rounds_B": rounds_B, "seed": seed,
        "fails": fails, "fails_Z": int(np.count_nonzero(failZ)), "fails_X": int(np.count_nonzero(failX)),
        "abstain_X_checks": abZ, "abstain_Z_checks": abX,
        "ucb99": str(ucb),
        "component_rates": {
            "window_dep_X": float(win["dep_X"].mean()), "window_dep_Z": float(win["dep_Z"].mean()),
            **{f"{k[0]}_{k[1]}_{q}": float(fams[k][q].mean()) for k in fams for q in ("outcome",)},
            **{f"{k[0]}_{k[1]}_anydep": float(np.mean(fams[k]["dep_X"].any(axis=1) | fams[k]["dep_Z"].any(axis=1))) for k in fams},
        },
        "seconds_pools": round(t_pool, 1), "seconds_total": round(time.time() - t0, 1),
        "approximations": ["Z/X readout contexts sampled independently", "component shots resampled from pools",
                           "PyMatching weighted MWPM, not the certified equal-weight matching"],
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--w", type=int, default=4)
    ap.add_argument("--d", type=int, default=3)
    ap.add_argument("--contract", required=True)
    ap.add_argument("--shots", type=int, default=1_000_000)
    ap.add_argument("--pool", type=int, default=200_000)
    ap.add_argument("--r-out", type=int, default=3)
    ap.add_argument("--seed", type=int, default=20261217)
    ap.add_argument("--out")
    a = ap.parse_args()
    res = run_oracle(a.w, a.d, a.contract, shots=a.shots, pool=a.pool, r_out=a.r_out, seed=a.seed)
    txt = json.dumps(res, indent=1, sort_keys=True)
    print(txt)
    if a.out:
        with open(a.out, "w", encoding="utf-8") as fh:
            fh.write(txt + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
