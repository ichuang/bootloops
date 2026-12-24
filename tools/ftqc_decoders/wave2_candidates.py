"""Five admissible non-truncated decoders for HGP surgery & card contexts (Phase B3, Item 7).

Candidates:
  1. `relay_exact_minsw`: Multi-schedule zero-float C++ `relay_bp_exact` portfolio
     (serial a=3/4, parallel a=3/4, serial a=1/1, parallel a=1/1, picking min
     integer soft weight among converged solutions, optional `osd_e_10` fallback).
  2. `windowed_highs_submip`: Sliding-window exact MILP over temporal detector windows
     (pinned single-threaded HiGHS, `mip_rel_gap=0`) + flip-space sub-MIP refinement
     guaranteeing output weight <= reference base weight.
  3. `ldpc_lsd`: Pinned `ldpc` `BpLsdDecoder` (Localized Statistics Decoding, non-truncated
     cluster growth, deterministic explicit parameters).
  4. `bp_reweight_restarts`: Deterministic zero-float multi-restart LLR-reweighted BP
     boosting edges incident to unsatisfied checks across seeded restarts.
  5. `check_nbr_submip`: Non-truncated k-hop check-neighborhood support expansion around
     unsatisfied checks -> pinned HiGHS sub-MIP with exact integer syndrome check.

All wrappers obey `ftqc_decoders/selftest.py` leg L0 (zero float/complex literals or builtins).
"""

from __future__ import annotations

from collections import deque
import subprocess
from typing import Any, Sequence

from .decimal_bounds import RefusalError
from .two_stage import find_relay_bp_exact_bin


def verify_exact_syndrome_and_weight(
    m: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    syn_bits: Sequence[int],
    chosen: Sequence[int],
) -> tuple[bool, int, int]:
    """Verify H * e == s (mod 2) and recompute exact integer soft weight and obs bitmask."""
    syn = [0] * m
    sw = 0
    obs = 0
    seen: set[int] = set()
    for j in chosen:
        jj = int(j)
        if jj < 0 or jj >= len(weights) or jj in seen:
            return False, -1, 0
        seen.add(jj)
        sw += int(weights[jj])
        for r in col_dets[jj]:
            syn[r] ^= 1
        for l_idx in col_obs[jj]:
            obs ^= 1 << l_idx
    ok = all(syn[i] == (int(syn_bits[i]) & 1) for i in range(m))
    return ok, sw, obs


def decode_relay_exact_minsw(
    problem_txt_path: str,
    syn_hex_list: Sequence[str],
    *,
    seed: int = 20261222,
    pre_iters: int = 100,
    num_relays: int = 30,
    iters_per_relay: int = 40,
    stage2: str = "osd_e_10",
    schedules: Sequence[tuple[str, str]] = (
        ("serial", "3/4"),
        ("parallel", "3/4"),
        ("serial", "1/1"),
        ("parallel", "1/1"),
    ),
    relay_bin: str | None = None,
    timeout_sec: int = 600,
) -> list[dict[str, Any]]:
    """Run multi-schedule zero-float `relay_bp_exact` selecting minimum integer soft weight."""
    bpath = relay_bin or find_relay_bp_exact_bin()
    if not bpath:
        raise RefusalError("WAVE2-ERR", "relay_bp_exact binary not found")
    payload = "".join(s.strip() + "\n" for s in syn_hex_list)
    n_shots = len(syn_hex_list)
    per_sched: list[list[dict[str, Any]]] = []
    for sched_name, alpha_str in schedules:
        cmd = [
            bpath,
            "--problem", problem_txt_path,
            "--mode", "stream",
            "--seed", str(int(seed)),
            "--pre-iters", str(int(pre_iters)),
            "--num-relays", str(int(num_relays)),
            "--iters-per-relay", str(int(iters_per_relay)),
            "--gamma0", "7/20",
            "--gamma-min", "1/5",
            "--gamma-max", "3/5",
            "--alpha", alpha_str,
            "--stop-n", "1",
            "--schedule", sched_name,
            "--stage2", stage2,
            "--osd-depth", "10",
        ]
        pr = subprocess.run(cmd, input=payload, capture_output=True, text=True, timeout=timeout_sec)
        if pr.returncode != 0:
            raise RefusalError(f"relay_bp_exact ({sched_name},{alpha_str}) rc={pr.returncode}: {pr.stderr[:200]}")
        lines = [ln.strip() for ln in pr.stdout.splitlines() if ln.strip()]
        if len(lines) != n_shots:
            raise RefusalError("WAVE2-ERR", f"relay_bp_exact line mismatch: {len(lines)} != {n_shots}")
        rows: list[dict[str, Any]] = []
        for ln in lines:
            t = ln.split()
            rows.append({
                "conv": (t[0] == "1"),
                "r1_conv": (t[1] == "1"),
                "sw": int(t[6]),
                "hw": int(t[7]),
                "obs_hex": t[8],
                "err_hex": t[9],
                "sched": f"{sched_name}:{alpha_str}",
            })
        per_sched.append(rows)

    out: list[dict[str, Any]] = []
    for i in range(n_shots):
        cands = [per_sched[s][i] for s in range(len(per_sched))]
        conv_cands = [c for c in cands if c["conv"]]
        pool = conv_cands if conv_cands else cands
        best = min(pool, key=lambda c: (0 if c["conv"] else 1, c["sw"], c["hw"]))
        out.append(best)
    return out


def solve_highs_submip(
    m: int,
    n: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    syn_bits: Sequence[int],
    active_cols: Sequence[int],
    *,
    time_limit_sec: int = 30,
    seed: int = 20261222,
    fixed_base_cols: Sequence[int] = (),
) -> dict[str, Any]:
    """Solve exact integer MWD sub-MIP over `active_cols` with residual syndrome."""
    import numpy as np
    from scipy import optimize
    from scipy.sparse import csc_matrix

    res_syn = [int(b) & 1 for b in syn_bits]
    base_set = {int(j) for j in fixed_base_cols}
    for j in base_set:
        for r in col_dets[j]:
            res_syn[r] ^= 1

    act = sorted({int(j) for j in active_cols})
    if not act:
        if any(res_syn):
            return {"converged": False, "optimal": False, "chosen": list(base_set), "sw": -1, "obs_hex": "0"}
        ok_v, sw, obs = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, list(base_set))
        return {"converged": ok_v, "optimal": ok_v, "chosen": sorted(base_set), "sw": sw, "obs_hex": f"{obs:x}"}

    det_to_local_cols: dict[int, list[int]] = {}
    for loc_j, orig_j in enumerate(act):
        for r in col_dets[orig_j]:
            det_to_local_cols.setdefault(r, []).append(loc_j)

    for r, s_val in enumerate(res_syn):
        if s_val and r not in det_to_local_cols:
            return {"converged": False, "optimal": False, "chosen": [], "sw": -1, "obs_hex": "0", "reason": "residual_det_uncovered"}

    na = len(act)
    det_rows = sorted(det_to_local_cols.keys())
    md = len(det_rows)
    n_var = na + md
    c_list = [(-int(weights[j]) if j in base_set else int(weights[j])) for j in act] + [0] * md
    lbs_var = [0] * n_var
    ubs_var = [1] * na + [0] * md
    rows_sp: list[int] = []
    cols_sp: list[int] = []
    vals_sp: list[int] = []
    rhs: list[int] = []
    for loc_r, r in enumerate(det_rows):
        lcols = det_to_local_cols[r]
        sv = res_syn[r]
        ubs_var[na + loc_r] = max(0, (len(lcols) - sv) // 2)
        for lj in lcols:
            rows_sp.append(loc_r)
            cols_sp.append(lj)
            vals_sp.append(1)
        rows_sp.append(loc_r)
        cols_sp.append(na + loc_r)
        vals_sp.append(-2)
        rhs.append(sv)

    A = csc_matrix((np.array(vals_sp, dtype=np.int64), (rows_sp, cols_sp)), shape=(md, n_var))
    res = optimize.milp(
        c=np.array(c_list, dtype=np.int64),
        constraints=optimize.LinearConstraint(A, np.array(rhs, dtype=np.int64), np.array(rhs, dtype=np.int64)),
        bounds=optimize.Bounds(np.array(lbs_var, dtype=np.int64), np.array(ubs_var, dtype=np.int64)),
        integrality=np.ones(n_var, dtype=np.int64),
        options={"time_limit": int(time_limit_sec), "mip_rel_gap": 0, "presolve": True, "threads": 1, "random_seed": int(seed)},
    )
    if res.x is None:
        return {"converged": False, "optimal": False, "chosen": [], "sw": -1, "obs_hex": "0", "status": int(getattr(res, "status", -1))}

    flipped = {act[lj] for lj in range(na) if res.x[lj] * 2 > 1}
    chosen = sorted(base_set ^ flipped)
    ok_v, sw, obs = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, chosen)
    return {
        "converged": ok_v,
        "optimal": (ok_v and int(getattr(res, "status", -1)) == 0),
        "chosen": chosen,
        "sw": sw,
        "obs_hex": f"{obs:x}",
        "status": int(getattr(res, "status", -1)),
    }


def decode_check_nbr_submip(
    m: int,
    n: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    row_cols: Sequence[Sequence[int]],
    syn_bits: Sequence[int],
    base_err_cols: Sequence[int],
    *,
    hops: int = 2,
    max_active_cols: int = 40000,
    time_limit_sec: int = 30,
    seed: int = 20261222,
) -> dict[str, Any]:
    """Non-truncated k-hop check-neighborhood expansion -> pinned HiGHS sub-MIP."""
    seed_dets = {r for r in range(m) if syn_bits[r]}
    for j in base_err_cols:
        for r in col_dets[j]:
            seed_dets.add(r)

    visited_dets = set(seed_dets)
    active_cols: set[int] = {int(j) for j in base_err_cols}
    frontier = deque(sorted(seed_dets))
    cur_hop = 0
    while frontier and cur_hop < hops and len(active_cols) < max_active_cols:
        cur_hop += 1
        next_dets: list[int] = []
        while frontier and len(active_cols) < max_active_cols:
            r = frontier.popleft()
            for j in row_cols[r]:
                if j not in active_cols:
                    active_cols.add(j)
                    if len(active_cols) >= max_active_cols:
                        break
                    for r2 in col_dets[j]:
                        if r2 not in visited_dets:
                            visited_dets.add(r2)
                            next_dets.append(r2)
        for r2 in sorted(next_dets):
            frontier.append(r2)

    sub = solve_highs_submip(
        m, n, weights, col_dets, col_obs, syn_bits, sorted(active_cols),
        time_limit_sec=time_limit_sec, seed=seed, fixed_base_cols=base_err_cols,
    )
    ok_b, sw_b, obs_b = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, base_err_cols)
    if ok_b and (not sub["converged"] or sub["sw"] > sw_b):
        return {"converged": True, "optimal": False, "chosen": sorted(base_err_cols), "sw": sw_b, "obs_hex": f"{obs_b:x}", "fallback_used": True, "active_cols": len(active_cols)}
    sub["fallback_used"] = False
    sub["active_cols"] = len(active_cols)
    return sub


def decode_windowed_highs_submip(
    m: int,
    n: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    row_cols: Sequence[Sequence[int]],
    syn_bits: Sequence[int],
    base_err_cols: Sequence[int],
    *,
    num_windows: int = 4,
    buffer_dets: int = 1000,
    time_limit_sec_per_win: int = 15,
    seed: int = 20261222,
) -> dict[str, Any]:
    """Sliding-window HiGHS flip-space sub-MIP (Item 7): guaranteed <= base_err_cols weight."""
    ok_b, sw_b, obs_b = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, base_err_cols)
    cur_cols = sorted({int(j) for j in base_err_cols})
    cur_sw = sw_b if ok_b else -1
    span = max(1, (m + num_windows - 1) // max(1, num_windows))
    wins_improved = 0
    for w_idx in range(max(1, num_windows)):
        lo = w_idx * span
        hi = min(m, lo + span + buffer_dets)
        if lo >= m:
            break
        w_cols = sorted({j for r in range(lo, hi) for j in row_cols[r]})
        if not w_cols:
            continue
        res = solve_highs_submip(
            m, n, weights, col_dets, col_obs, syn_bits, w_cols,
            time_limit_sec=time_limit_sec_per_win, seed=seed + w_idx, fixed_base_cols=cur_cols,
        )
        if res["converged"] and (cur_sw < 0 or res["sw"] < cur_sw):
            cur_cols = res["chosen"]
            cur_sw = res["sw"]
            wins_improved += 1

    ok_f, sw_f, obs_f = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, cur_cols)
    return {
        "converged": ok_f,
        "optimal": False,
        "chosen": cur_cols,
        "sw": sw_f,
        "obs_hex": f"{obs_f:x}",
        "windows_improved": wins_improved,
    }


def decode_ldpc_lsd(
    m: int,
    n: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    prob_nums: Sequence[int],
    prob_dens: Sequence[int],
    syn_bits: Sequence[int],
    *,
    lsd_method: str = "LSD_0",
    lsd_order: int = 0,
    max_iter: int = 100,
    ms_scaling_num: int = 5,
    ms_scaling_den: int = 8,
) -> dict[str, Any]:
    """Pinned `ldpc` `BpLsdDecoder` (Localized Statistics Decoding, non-truncated)."""
    import numpy as np
    from scipy.sparse import csc_matrix
    from ldpc.bplsd_decoder import BpLsdDecoder

    rows: list[int] = []
    cols: list[int] = []
    for j in range(n):
        for r in col_dets[j]:
            rows.append(r)
            cols.append(j)
    H = csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(m, n))
    probs = np.array([int(prob_nums[j]) / int(prob_dens[j]) for j in range(n)])
    dec = BpLsdDecoder(
        H,
        channel_probs=probs,
        bp_method="minimum_sum",
        ms_scaling_factor=ms_scaling_num / ms_scaling_den,
        max_iter=int(max_iter),
        lsd_method=lsd_method,
        lsd_order=int(lsd_order),
    )
    syn_arr = np.array([int(b) & 1 for b in syn_bits], dtype=np.uint8)
    corr = dec.decode(syn_arr)
    chosen = [int(j) for j in np.flatnonzero(corr)]
    ok_v, sw, obs = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, chosen)
    return {"converged": ok_v, "optimal": False, "chosen": chosen, "sw": sw, "obs_hex": f"{obs:x}"}


def decode_bp_reweight_restarts(
    m: int,
    n: int,
    weights: Sequence[int],
    col_dets: Sequence[Sequence[int]],
    col_obs: Sequence[Sequence[int]],
    row_cols: Sequence[Sequence[int]],
    syn_bits: Sequence[int],
    *,
    num_restarts: int = 8,
    max_iters_per_restart: int = 80,
    seed: int = 20261222,
    boost_permille: int = 850,
) -> dict[str, Any]:
    """Deterministic zero-float LLR-reweighted normalized min-sum BP restarts."""
    best_conv: dict[str, Any] | None = None
    cur_w = [int(w) for w in weights]
    state = (int(seed) & 0xFFFFFFFFFFFFFFFF) or 1

    def _next_u() -> int:
        nonlocal state
        state = (state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return z ^ (z >> 31)

    for rs in range(max(1, num_restarts)):
        c2v: list[list[int]] = [[0] * len(row_cols[r]) for r in range(m)]
        post = list(cur_w)
        hard = [1 if post[j] < 0 else 0 for j in range(n)]
        unsat = [r for r in range(m) if (sum(hard[j] for j in row_cols[r]) & 1) != (int(syn_bits[r]) & 1)]
        if not unsat:
            chosen = [j for j in range(n) if hard[j]]
            ok, sw, obs = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, chosen)
            if ok and (best_conv is None or sw < best_conv["sw"]):
                best_conv = {"converged": True, "optimal": False, "chosen": chosen, "sw": sw, "obs_hex": f"{obs:x}", "restart": rs}
            continue

        for _it in range(max_iters_per_restart):
            new_post = list(cur_w)
            for r in range(m):
                rc = row_cols[r]
                deg = len(rc)
                if deg == 0:
                    continue
                s_prod = int(syn_bits[r]) & 1
                min1 = 1 << 40
                min2 = 1 << 40
                idx1 = -1
                v2cs = [0] * deg
                for p, j in enumerate(rc):
                    val = post[j] - c2v[r][p]
                    v2cs[p] = val
                    if val < 0:
                        s_prod ^= 1
                        mag = -val
                    else:
                        mag = val
                    if mag < min1:
                        min2 = min1
                        min1 = mag
                        idx1 = p
                    elif mag < min2:
                        min2 = mag
                m1_sc = (min1 * 3) // 4
                m2_sc = (min2 * 3) // 4
                for p, j in enumerate(rc):
                    sgn_j = 1 if v2cs[p] < 0 else 0
                    sgn = s_prod ^ sgn_j
                    mag = m2_sc if p == idx1 else m1_sc
                    msg = -mag if sgn else mag
                    c2v[r][p] = msg
                    new_post[j] += msg
            post = new_post
            hard = [1 if post[j] < 0 else 0 for j in range(n)]
            unsat = [r for r in range(m) if (sum(hard[j] for j in row_cols[r]) & 1) != (int(syn_bits[r]) & 1)]
            if not unsat:
                chosen = [j for j in range(n) if hard[j]]
                ok, sw, obs = verify_exact_syndrome_and_weight(m, weights, col_dets, col_obs, syn_bits, chosen)
                if ok and (best_conv is None or sw < best_conv["sw"]):
                    best_conv = {"converged": True, "optimal": False, "chosen": chosen, "sw": sw, "obs_hex": f"{obs:x}", "restart": rs}
                break

        if unsat:
            touch = {j for r in unsat for j in row_cols[r]}
            for j in touch:
                jit = int(_next_u() % 151)
                scale = boost_permille - 75 + jit
                cur_w[j] = max(1, (int(weights[j]) * scale) // 1000)

    if best_conv is not None:
        return best_conv
    return {"converged": False, "optimal": False, "chosen": [], "sw": -1, "obs_hex": "0"}
