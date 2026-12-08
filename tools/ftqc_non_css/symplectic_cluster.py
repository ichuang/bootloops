"""Exact G^R_loc connected-cluster enumeration & KP bounds for non-CSS stabilizer models.

Zero IEEE-754 floats; Python 3.10+ standard library + `fractions.Fraction` + `ftqc.provenance`.
Implements Theorem N1 (`R = max(det_range + 1, 2 * r_ball)`, `w_l = q_l`, exact
`W_checked`-subtracted Kotecky-Preiss remainder) and optional C++ shard acceleration.
"""

from __future__ import annotations

import json
import os
import subprocess
from fractions import Fraction
from pathlib import Path
from typing import Any, Sequence

from ftqc.provenance import bootloops_provenance, canonical, digest, reject_floats

from .ancilla_factory import NOISE_RATE_KEYS
from .bundle_dem import FaultBundleModel, _ceil_div, _to_fraction
from .symplectic import SymplecticCode

SCHEMA_SYMPLECTIC_CLUSTER = "ftqc_non_css-cluster-1"
CHANNEL_ORDER = ("p_prep", "p_meas", "p_1q", "p_idle", "p_2q")
CHANNEL_TO_IDX = {ch: i for i, ch in enumerate(CHANNEL_ORDER)}
_KP_SCALE = 10 ** 12


def _bits_to_list(mask: int) -> list[int]:
    out: list[int] = []
    u = int(mask)
    while u:
        lsb = u & -u
        out.append(lsb.bit_length() - 1)
        u ^= lsb
    return out


def _inv_fraction(den: Fraction) -> Fraction:
    if den == 0:
        raise ValueError("zero denominator in exact Fraction inversion")
    return Fraction(den.denominator, den.numerator)


def _div_fraction(num: Fraction, den: Fraction) -> Fraction:
    return num * _inv_fraction(den)


def _model_channels(model: FaultBundleModel) -> list[int]:
    raw = model.meta.get("loc_channels")
    if isinstance(raw, list) and len(raw) == model.n_locs:
        return [CHANNEL_TO_IDX[str(c)] for c in raw]
    return [CHANNEL_TO_IDX["p_2q"]] * model.n_locs


def model_cluster_digest(model: FaultBundleModel) -> str:
    """Topology & Pauli-map SHA-256 of `model`, independent of numerical `p`."""
    payload = {
        "n_locs": model.n_locs,
        "n_det": model.n_det,
        "n_obs": model.n_obs,
        "m_bits": list(model.m_bits),
        "s_table": [list(row) for row in model.s_table],
        "o_table": [list(row) for row in model.o_table],
        "loc_channels": _model_channels(model),
    }
    return digest(payload)


def validate_interaction_radius(det_range: int, r_ball: int, interaction_radius: int | None = None) -> int:
    """Enforce Theorem N1: `1 <= r_ball <= det_range` and `R >= max(det_range + 1, 2 * r_ball)`."""
    dr = int(det_range)
    rb = int(r_ball)
    if dr < 1 or rb < 1 or rb > dr:
        raise ValueError(
            f"SYMPLECTIC-CLUSTER-RADIUS-TOO-SMALL: require 1 <= r_ball ({rb}) <= det_range ({dr})"
        )
    req_r = max(dr + 1, 2 * rb)
    if interaction_radius is not None and int(interaction_radius) < req_r:
        raise ValueError(
            f"SYMPLECTIC-CLUSTER-RADIUS-TOO-SMALL: R={interaction_radius} < required max(r+1, 2*r_ball)={req_r}"
        )
    return req_r if interaction_radius is None else int(interaction_radius)


def build_g_r_loc_adj_bits(model: FaultBundleModel, radius: int) -> list[int]:
    """Compute exact `G^R_loc` bitmask adjacency lists from `model.g1_adj`."""
    r = int(radius)
    if r < 1:
        raise ValueError("radius must be >= 1")
    g1 = model.g1_adj
    if r == 1:
        return list(g1)
    n = model.n_locs
    out: list[int] = [0] * n
    for src in range(n):
        reach = 1 << src
        front = reach
        for _ in range(r):
            nxt = 0
            u = front
            while u:
                lsb = u & -u
                nxt |= g1[lsb.bit_length() - 1]
                u ^= lsb
            front = nxt & ~reach
            reach |= front
            if not front:
                break
        out[src] = reach & ~(1 << src)
    return out


def _det_ball_mask(model: FaultBundleModel, det_mask: int, hops: int) -> int:
    cur = int(det_mask)
    if hops <= 0 or cur == 0:
        return cur
    d_adj = model.det_graph_adj
    front = cur
    for _ in range(hops):
        nxt = 0
        u = front
        while u:
            lsb = u & -u
            nxt |= d_adj[lsb.bit_length() - 1]
            u ^= lsb
        front = nxt & ~cur
        cur |= front
        if not front:
            break
    return cur


def _solve_component_min_weight(
    model: FaultBundleModel,
    syn_comp: int,
    pool_locs: list[int],
    *,
    max_search_wt: int = 3,
) -> tuple[bool, int]:
    """Deterministic local min-weight XOR decoder inside `pool_locs` (exact C++ parity)."""
    if syn_comp == 0:
        return True, 0
    m = len(pool_locs)
    for l1 in pool_locs:
        st1 = model.s_table[l1]
        ot1 = model.o_table[l1]
        for b1 in range(1, 1 << model.m_bits[l1]):
            if st1[b1] == syn_comp:
                return True, ot1[b1]
    if max_search_wt < 2 or m < 2:
        return False, 0
    wt1_map: dict[int, tuple[int, int]] = {}
    for idx, l1 in enumerate(pool_locs):
        st1 = model.s_table[l1]
        ot1 = model.o_table[l1]
        for b1 in range(1, 1 << model.m_bits[l1]):
            wt1_map.setdefault(st1[b1], (idx, ot1[b1]))
    for idx2, l2 in enumerate(pool_locs):
        st2 = model.s_table[l2]
        ot2 = model.o_table[l2]
        for b2 in range(1, 1 << model.m_bits[l2]):
            hit = wt1_map.get(syn_comp ^ st2[b2])
            if hit is not None and hit[0] != idx2:
                return True, hit[1] ^ ot2[b2]
    if max_search_wt < 3 or m < 3:
        return False, 0
    for i in range(m):
        li = pool_locs[i]
        sti, oti = model.s_table[li], model.o_table[li]
        for j in range(i + 1, m):
            lj = pool_locs[j]
            stj, otj = model.s_table[lj], model.o_table[lj]
            for bi in range(1, 1 << model.m_bits[li]):
                for bj in range(1, 1 << model.m_bits[lj]):
                    hit = wt1_map.get(syn_comp ^ sti[bi] ^ stj[bj])
                    if hit is not None and hit[0] != i and hit[0] != j:
                        return True, oti[bi] ^ otj[bj] ^ hit[1]
    if max_search_wt < 4 or m < 4:
        return False, 0
    for i in range(m):
        li = pool_locs[i]
        sti, oti = model.s_table[li], model.o_table[li]
        for j in range(i + 1, m):
            lj = pool_locs[j]
            stj, otj = model.s_table[lj], model.o_table[lj]
            for k in range(j + 1, m):
                lk = pool_locs[k]
                stk, otk = model.s_table[lk], model.o_table[lk]
                for bi in range(1, 1 << model.m_bits[li]):
                    for bj in range(1, 1 << model.m_bits[lj]):
                        for bk in range(1, 1 << model.m_bits[lk]):
                            hit = wt1_map.get(syn_comp ^ sti[bi] ^ stj[bj] ^ stk[bk])
                            if hit is not None and hit[0] != i and hit[0] != j and hit[0] != k:
                                return True, oti[bi] ^ otj[bj] ^ otk[bk] ^ hit[1]
    return False, 0


def localized_symplectic_mwd(
    model: FaultBundleModel,
    syn: int,
    *,
    det_range: int = 1,
    r_ball: int = 1,
    max_search_wt: int = 3,
) -> int:
    """Decode `syn` component-by-component on `D^{det_range}` using `L_cand(S_j, r_ball)`."""
    validate_interaction_radius(det_range, r_ball)
    if syn == 0:
        return 0
    obs_hat = 0
    for sc in model.det_components(syn, radius=det_range):
        ball = _det_ball_mask(model, sc, r_ball - 1)
        pmask = 0
        u = ball
        while u:
            lsb = u & -u
            pmask |= model.det_adj[lsb.bit_length() - 1]
            u ^= lsb
        plocs = _bits_to_list(pmask)
        ok, co = _solve_component_min_weight(model, sc, plocs, max_search_wt=max_search_wt)
        if ok:
            obs_hat ^= co
    return obs_hat


def eval_symplectic_cluster_shard(
    model: FaultBundleModel,
    *,
    w_max: int,
    det_range: int = 1,
    r_ball: int = 1,
    max_search_wt: int = 3,
    shard_idx: int = 0,
    num_shards: int = 1,
) -> dict[str, Any]:
    """Pure-Python exact `G^R_loc` connected-cluster shard enumerator (exact C++ parity)."""
    wm = int(w_max)
    if wm < 1:
        raise ValueError("w_max must be >= 1")
    si = int(shard_idx)
    ns = int(num_shards)
    if ns < 1 or not (0 <= si < ns):
        raise ValueError("invalid shard specification")
    req_r = validate_interaction_radius(det_range, r_ball)
    gr_bits = build_g_r_loc_adj_bits(model, req_r)
    gr_lists = [_bits_to_list(m) for m in gr_bits]
    ch_idx = _model_channels(model)
    n = model.n_locs
    m_bits = model.m_bits
    s_table = model.s_table
    o_table = model.o_table

    dec_cache: dict[int, int] = {0: 0}

    def decode_cached(syn: int) -> int:
        val = dec_cache.get(syn)
        if val is not None:
            return val
        val = localized_symplectic_mwd(
            model, syn, det_range=det_range, r_ball=r_ball, max_search_wt=max_search_wt
        )
        dec_cache[syn] = val
        return val

    # per size -> dict[key_tuple, [checked, ls_fail, dep_fail_num]]
    per_size: dict[int, dict[tuple[int, ...], list[int]]] = {s: {} for s in range(1, wm + 1)}

    def eval_cluster(locs: list[int]) -> None:
        sz = len(locs)
        ech = [0, 0, 0, 0, 0]
        em = [0, 0, 0]
        for l in locs:
            ech[ch_idx[l]] += 1
            ml = m_bits[l]
            em[0 if ml == 1 else (1 if ml == 2 else 2)] += 1
        key = tuple(ech) + tuple(em)

        fail_cnt = 0

        def dfs_br(depth: int, cur_s: int, cur_o: int) -> None:
            nonlocal fail_cnt
            if depth == sz:
                if decode_cached(cur_s) != cur_o:
                    fail_cnt += 1
                return
            loc = locs[depth]
            st = s_table[loc]
            ot = o_table[loc]
            for b in range(1, 1 << m_bits[loc]):
                dfs_br(depth + 1, cur_s ^ st[b], cur_o ^ ot[b])

        dfs_br(0, 0, 0)
        acc = per_size[sz].get(key)
        if acc is None:
            acc = [0, 0, 0]
            per_size[sz][key] = acc
        acc[0] += 1
        if fail_cnt > 0:
            acc[1] += 1
            acc[2] += fail_cnt

    in_sub = [False] * n
    cand_seen = [False] * n
    sub: list[int] = []

    def esu(root: int, cand: list[int]) -> None:
        eval_cluster(sub)
        if len(sub) == wm:
            return
        for idx, w in enumerate(cand):
            next_cand = list(cand[idx + 1 :])
            local_added: list[int] = []
            in_sub[w] = True
            sub.append(w)
            for nb in gr_lists[w]:
                if nb > root and not in_sub[nb] and not cand_seen[nb]:
                    cand_seen[nb] = True
                    next_cand.append(nb)
                    local_added.append(nb)
            esu(root, next_cand)
            sub.pop()
            in_sub[w] = False
            for x in local_added:
                cand_seen[x] = False

    for root in range(si, n, ns):
        sub.clear()
        init_cand = [nb for nb in gr_lists[root] if nb > root]
        sub.append(root)
        in_sub[root] = True
        for nb in init_cand:
            cand_seen[nb] = True
        esu(root, init_cand)
        in_sub[root] = False
        for nb in init_cand:
            cand_seen[nb] = False

    formatted: dict[str, list[dict[str, Any]]] = {}
    for s in range(1, wm + 1):
        rows = []
        for k, v in sorted(per_size[s].items()):
            rows.append({
                "key": list(k),
                "checked": v[0],
                "ls_fail": v[1],
                "dep_fail_num": str(v[2]),
            })
        formatted[str(s)] = rows
    return {
        "shard_idx": si,
        "num_shards": ns,
        "w_max": wm,
        "monomial_counts_by_size": formatted,
    }


def export_model_for_cpp(
    model: FaultBundleModel,
    out_path: str | Path,
    *,
    det_range: int = 1,
    r_ball: int = 1,
    max_search_wt: int = 3,
) -> Path:
    """Write `SYMP_CLUSTER_MODEL_V1` text file for C++ `symplectic_cluster_enum`."""
    req_r = validate_interaction_radius(det_range, r_ball)
    ch_idx = _model_channels(model)
    p = Path(out_path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("w", encoding="utf-8") as fh:
        fh.write("SYMP_CLUSTER_MODEL_V1\n")
        fh.write(
            f"{model.n_locs} {model.n_det} {model.n_obs} {int(det_range)} {int(r_ball)} {req_r} {int(max_search_wt)}\n"
        )
        for l in range(model.n_locs):
            ml = model.m_bits[l]
            fh.write(f"{ml} {ch_idx[l]}\n")
            st = model.s_table[l]
            ot = model.o_table[l]
            for j in range(ml):
                g = 1 << j
                dbits = _bits_to_list(st[g])
                obits = _bits_to_list(ot[g])
                dstr = " ".join(str(x) for x in dbits)
                ostr = " ".join(str(x) for x in obits)
                fh.write(f"{len(dbits)}" + (f" {dstr}" if dstr else "") + f" {len(obits)}" + (f" {ostr}" if ostr else "") + "\n")
    return p


def _workspace_tmp_dir(base_dir: str | Path | None = None) -> Path:
    if base_dir is not None:
        p = Path(base_dir)
    else:
        p = Path(__file__).resolve().parents[2].joinpath("tmp")
    p.mkdir(parents=True, exist_ok=True)
    return p


def run_cpp_symplectic_cluster_shard(
    model: FaultBundleModel,
    *,
    w_max: int,
    det_range: int = 1,
    r_ball: int = 1,
    max_search_wt: int = 3,
    shard_idx: int = 0,
    num_shards: int = 1,
    threads: int = 4,
    work_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Run compiled C++ `symplectic_cluster_enum` binary on a shard (workspace-local tmp)."""
    bin_path = Path(__file__).resolve().parent.joinpath("accel", "symplectic_cluster_enum")
    if not bin_path.exists():
        raise FileNotFoundError(f"Missing C++ binary at {bin_path}")
    tdir = _workspace_tmp_dir(work_dir)
    pid = os.getpid()
    mpath = tdir.joinpath(f"symp_model_{pid}_{shard_idx}.txt")
    opath = tdir.joinpath(f"symp_shard_{pid}_{shard_idx}.json")
    try:
        export_model_for_cpp(model, mpath, det_range=det_range, r_ball=r_ball, max_search_wt=max_search_wt)
        cmd = [
            str(bin_path),
            str(mpath),
            str(int(w_max)),
            str(int(shard_idx)),
            str(int(num_shards)),
            str(int(threads)),
            str(opath),
        ]
        subprocess.run(cmd, check=True)
        res = json.loads(opath.read_text(encoding="utf-8"))
        mc = res.get("monomial_counts_by_size", {})
        for s_key in mc:
            mc[s_key] = sorted(mc[s_key], key=lambda r: tuple(int(x) for x in r["key"]))
        return res
    finally:
        for f in (mpath, opath):
            if f.exists():
                f.unlink()


def aggregate_symplectic_cluster_shards(
    shards: Sequence[dict[str, Any]],
    *,
    w_max: int | None = None,
) -> dict[str, list[dict[str, Any]]]:
    """Combine disjoint shards covering `0..num_shards-1` into exact aggregated monomial tables."""
    if not shards:
        raise ValueError("AGGREGATE-EMPTY: no shards provided")
    wm = int(shards[0]["w_max"] if w_max is None else w_max)
    ns = int(shards[0]["num_shards"])
    seen_idx: set[int] = set()
    agg: dict[int, dict[tuple[int, ...], list[int]]] = {s: {} for s in range(1, wm + 1)}
    for sh in shards:
        if int(sh["num_shards"]) != ns or int(sh["w_max"]) != wm:
            raise ValueError("SHARD-PARAM-MISMATCH: shard num_shards or w_max mismatch")
        idx = int(sh["shard_idx"])
        if idx in seen_idx or not (0 <= idx < ns):
            raise ValueError(f"SHARD-COVERAGE-ERROR: duplicate or out-of-range shard_idx={idx}")
        seen_idx.add(idx)
        mc = sh["monomial_counts_by_size"]
        for s in range(1, wm + 1):
            for row in mc.get(str(s), []):
                k = tuple(int(x) for x in row["key"])
                if len(k) != 8:
                    raise ValueError("INVALID-MONOMIAL-KEY: expected 8 ints")
                dst = agg[s].get(k)
                if dst is None:
                    dst = [0, 0, 0]
                    agg[s][k] = dst
                dst[0] += int(row["checked"])
                dst[1] += int(row["ls_fail"])
                dst[2] += int(row["dep_fail_num"])
    if len(seen_idx) != ns:
        raise ValueError(f"SHARD-COVERAGE-ERROR: got {len(seen_idx)}/{ns} shards")
    out: dict[str, list[dict[str, Any]]] = {}
    for s in range(1, wm + 1):
        out[str(s)] = [
            {
                "key": list(k),
                "checked": v[0],
                "ls_fail": v[1],
                "dep_fail_num": str(v[2]),
            }
            for k, v in sorted(agg[s].items())
        ]
    return out


def build_symplectic_cluster_receipt(
    code: SymplecticCode,
    model: FaultBundleModel,
    monomial_counts: dict[str, list[dict[str, Any]]],
    *,
    model_scope: str,
    w_max: int,
    det_range: int = 1,
    r_ball: int = 1,
    max_search_wt: int = 3,
    d_lb_input: int = 3,
    distance_binding: dict[str, Any] | None = None,
    physical_qubits_per_block: int | None = None,
    circuit_ticks: int | None = None,
    hook_audit: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Assemble a canonical, provenance-stamped `ftqc_non_css-cluster-1` receipt."""
    req_r = validate_interaction_radius(det_range, r_ball)
    gr_bits = build_g_r_loc_adj_bits(model, req_r)
    max_deg = max((m.bit_count() for m in gr_bits), default=0)
    ch_idx = _model_channels(model)
    ch_cnt = {ch: 0 for ch in CHANNEL_ORDER}
    for ci in ch_idx:
        ch_cnt[CHANNEL_ORDER[ci]] += 1
    p_q = int(physical_qubits_per_block if physical_qubits_per_block is not None else model.meta.get("n_qubits", code.n))
    t_c = int(circuit_ticks if circuit_ticks is not None else model.meta.get("n_ticks", 1))
    diag: dict[str, Any] = {
        "d_lb_input": int(d_lb_input),
        "orbit_symmetry_used": False,
        "channel_counts": ch_cnt,
        "interaction_max_degree": max_deg,
    }
    if distance_binding is not None:
        diag["distance_binding"] = distance_binding
    if hook_audit is not None:
        diag["two_round_hook_audit"] = hook_audit
    rec = {
        "schema": SCHEMA_SYMPLECTIC_CLUSTER,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "code": code.name,
            "code_sha256": code.canonical_sha256(),
            "model_scope": str(model_scope),
            "model_name": model.name,
            "model_sha256": model_cluster_digest(model),
            "det_range": int(det_range),
            "r_ball": int(r_ball),
            "interaction_radius": req_r,
            "max_search_wt": int(max_search_wt),
            "w_max": int(w_max),
            "physical_qubits_per_block": p_q,
            "circuit_ticks": t_c,
            "monomial_counts_by_size": {
                str(k): sorted(list(rows), key=lambda r: tuple(int(x) for x in r["key"]))
                for k, rows in sorted(monomial_counts.items(), key=lambda kv: int(kv[0]))
            },
        },
        "diagnostics": diag,
    }
    reject_floats(rec, "symplectic_cluster_receipt")
    return rec


def _normalize_rate_vec(
    rates_or_p: dict[str, Any] | Fraction | int | str,
) -> dict[str, Fraction]:
    if isinstance(rates_or_p, dict):
        return {k: _to_fraction(rates_or_p[k], f"noise_rates.{k}") for k in NOISE_RATE_KEYS}
    pv = _to_fraction(rates_or_p, "physical_p")
    return {k: pv for k in NOISE_RATE_KEYS}


def _verify_channel_kp_witness(
    gr_bits: list[int],
    ch_idx: list[int],
    weights: list[Fraction],
    t_scale: Fraction,
) -> tuple[bool, list[Fraction]]:
    """Solve & strictly verify exact integer-scaled channel-grouped KP tree witness on `G^R_loc`."""
    n = len(gr_bits)
    if t_scale < Fraction(1, 1):
        return False, []
    scale = _KP_SCALE
    scale_m1 = scale - 1

    # Collapse vertices by exact `(ch, nbr_ch0, ..., nbr_ch4)` signature so exact verification checks every class!
    chan_masks = [0] * 5
    for u in range(n):
        chan_masks[ch_idx[u]] |= 1 << u

    sig_to_id: dict[tuple[int, int, int, int, int, int], int] = {}
    u_cls = [0] * n
    cls_ch: list[int] = []
    cls_deg_vec: list[tuple[int, int, int, int, int]] = []
    cls_w: list[Fraction] = []
    for u in range(n):
        adj_u = gr_bits[u]
        dvec = (
            (adj_u & chan_masks[0]).bit_count(),
            (adj_u & chan_masks[1]).bit_count(),
            (adj_u & chan_masks[2]).bit_count(),
            (adj_u & chan_masks[3]).bit_count(),
            (adj_u & chan_masks[4]).bit_count(),
        )
        sig = (ch_idx[u],) + dvec
        cid = sig_to_id.get(sig)
        if cid is None:
            cid = len(cls_ch)
            sig_to_id[sig] = cid
            cls_ch.append(ch_idx[u])
            cls_deg_vec.append(dvec)
            cls_w.append(weights[u])
        elif weights[u] > cls_w[cid]:
            cls_w[cid] = weights[u]
        u_cls[u] = cid

    # Solve for 5 per-channel parameters `y_ch[0..4]` via damped fixed-point iteration `(t * w * prod (1 + y/S))`
    # Check per-class max degree per channel; channel fixed point over 5 variables is instantaneous!
    max_w_ch = [Fraction(0, 1)] * 5
    max_d_ch: list[list[int]] = [[0] * 5 for _ in range(5)]
    present_ch = [False] * 5
    for cid, ch in enumerate(cls_ch):
        present_ch[ch] = True
        if cls_w[cid] > max_w_ch[ch]:
            max_w_ch[ch] = cls_w[cid]
        dvec = cls_deg_vec[cid]
        for j in range(5):
            if dvec[j] > max_d_ch[ch][j]:
                max_d_ch[ch][j] = dvec[j]

    y_ch = [max(1, _ceil_div((t_scale * max_w_ch[c]).numerator * scale, (t_scale * max_w_ch[c]).denominator)) if present_ch[c] else 1 for c in range(5)]
    converged = False
    for _ in range(120):
        nxt = [1] * 5
        cap_hit = False
        max_diff = 0
        for cid, ch in enumerate(cls_ch):
            prod = scale
            dvec = cls_deg_vec[cid]
            for j in range(5):
                cnt = dvec[j]
                if cnt:
                    fac = scale + y_ch[j]
                    # Binary exponentiation with exact upward rounding at each step
                    base = fac
                    pw = scale
                    e = cnt
                    while e > 0:
                        if e & 1:
                            pw = (pw * base + scale_m1) // scale
                            if pw > 20 * scale:
                                cap_hit = True
                                break
                        e >>= 1
                        if e > 0:
                            base = (base * base + scale_m1) // scale
                            if base > 20 * scale:
                                base = 20 * scale
                    prod = (prod * pw + scale_m1) // scale
                if cap_hit or prod > 20 * scale:
                    cap_hit = True
                    break
            if cap_hit:
                break
            tw = t_scale * cls_w[cid]
            val = max(1, _ceil_div(tw.numerator * prod, tw.denominator))
            if val > 20 * scale:
                cap_hit = True
                break
            if val > nxt[ch]:
                nxt[ch] = val
        if cap_hit:
            return False, []
        for c in range(5):
            if present_ch[c]:
                diff = abs(nxt[c] - y_ch[c])
                if diff > max_diff:
                    max_diff = diff
        y_ch = nxt
        if max_diff == 0:
            converged = True
            break
    if not converged:
        y_ch = [max(1, _ceil_div(v * 1001, 1000)) for v in y_ch]

    # Strict verification over EVERY equivalence class & exact root bound computation over every vertex u
    t_num, t_den = t_scale.numerator, t_scale.denominator
    for cid, ch in enumerate(cls_ch):
        prod = scale
        dvec = cls_deg_vec[cid]
        for j in range(5):
            cnt = dvec[j]
            if cnt:
                fac = scale + y_ch[j]
                for _ in range(cnt):
                    prod = (prod * fac + scale_m1) // scale
        wu = cls_w[cid]
        if t_num * wu.numerator * prod > t_den * wu.denominator * y_ch[ch]:
            return False, []

    # Compute exact root_bounds[u] = t * w_u * prod_{v in N(u), v > u} (scale + y_v) / scale
    root_bounds: list[Fraction] = [Fraction(0, 1)] * n
    hi_mask = ((1 << n) - 1)
    for u in range(n):
        hi_mask ^= 1 << u
        gt_adj = gr_bits[u] & hi_mask
        prod_gt = scale
        if gt_adj:
            for j in range(5):
                if present_ch[j]:
                    cnt = (gt_adj & chan_masks[j]).bit_count()
                    if cnt:
                        fac = scale + y_ch[j]
                        for _ in range(cnt):
                            prod_gt = (prod_gt * fac + scale_m1) // scale
        root_bounds[u] = t_scale * weights[u] * Fraction(prod_gt, scale)
    return True, root_bounds


def verify_symplectic_cluster_receipt(
    model: FaultBundleModel,
    receipt: dict[str, Any],
    *,
    replay_full: bool = False,
) -> dict[str, Any]:
    """Verify structure, Theorem N1 radius law, size-1 & size-2 invariants, and optional full Python replay."""
    reject_floats(receipt, "symplectic_cluster_receipt")
    if receipt.get("schema") != SCHEMA_SYMPLECTIC_CLUSTER:
        raise ValueError(
            f"CLUSTER-UNVERIFIED: expected schema {SCHEMA_SYMPLECTIC_CLUSTER!r}, got {receipt.get('schema')!r}"
        )
    cl = receipt.get("claim")
    if not isinstance(cl, dict):
        raise ValueError("CLUSTER-UNVERIFIED: missing claim")
    if str(cl.get("model_sha256", "")) != model_cluster_digest(model):
        raise ValueError("SHARD-PROBLEM-MISMATCH: model_sha256 disagrees with reconstructed FaultBundleModel")

    dr = int(cl["det_range"])
    rb = int(cl["r_ball"])
    ir = int(cl["interaction_radius"])
    msw = int(cl["max_search_wt"])
    wm = int(cl["w_max"])
    if wm < 1:
        raise ValueError("CLUSTER-UNVERIFIED: w_max must be >= 1")
    req_r = validate_interaction_radius(dr, rb, ir)

    mc = cl.get("monomial_counts_by_size")
    if not isinstance(mc, dict):
        raise ValueError("CLUSTER-UNVERIFIED: missing monomial_counts_by_size")

    # Size-1 exhaustive check (O(n_locs) ms)
    s1_ref = eval_symplectic_cluster_shard(
        model, w_max=1, det_range=dr, r_ball=rb, max_search_wt=msw, shard_idx=0, num_shards=1
    )["monomial_counts_by_size"]["1"]
    s1_got = mc.get("1")
    if s1_got != s1_ref:
        raise ValueError("FORGED-CLUSTER-WEIGHT: size-1 monomial counts fail exact Python replay")

    # Size-2 exact edge count sanity check when w_max >= 2
    gr_bits = build_g_r_loc_adj_bits(model, req_r)
    if wm >= 2:
        s2_rows = mc.get("2")
        if not isinstance(s2_rows, list):
            raise ValueError("CLUSTER-UNVERIFIED: missing size-2 rows")
        expected_edges = sum(m.bit_count() for m in gr_bits) // 2
        got_edges = sum(int(row["checked"]) for row in s2_rows)
        if got_edges != expected_edges:
            raise ValueError(
                f"FORGED-CLUSTER-WEIGHT: size-2 checked cluster count {got_edges} != G^R_loc edges {expected_edges}"
            )

    for s in range(1, wm + 1):
        rows = mc.get(str(s))
        if not isinstance(rows, list):
            raise ValueError(f"CLUSTER-UNVERIFIED: missing size {s} entries")
        for row in rows:
            key = [int(x) for x in row["key"]]
            chk = int(row["checked"])
            lsf = int(row["ls_fail"])
            dfn = int(row["dep_fail_num"])
            if len(key) != 8 or any(x < 0 for x in key):
                raise ValueError("FORGED-CLUSTER-WEIGHT: invalid monomial key")
            if sum(key[:5]) != s or sum(key[5:]) != s:
                raise ValueError("FORGED-CLUSTER-WEIGHT: monomial degree sum != size s")
            if chk < 0 or lsf < 0 or dfn < 0 or lsf > chk:
                raise ValueError("FORGED-CLUSTER-WEIGHT: negative or inconsistent fail counts")
            max_br_per_cluster = (1 ** key[5]) * (3 ** key[6]) * (15 ** key[7])
            if dfn > chk * max_br_per_cluster:
                raise ValueError("FORGED-CLUSTER-WEIGHT: dep_fail_num exceeds branch multiplicity bound")

    if replay_full:
        full_ref = eval_symplectic_cluster_shard(
            model, w_max=wm, det_range=dr, r_ball=rb, max_search_wt=msw, shard_idx=0, num_shards=1
        )["monomial_counts_by_size"]
        for s in range(1, wm + 1):
            if mc.get(str(s)) != full_ref[str(s)]:
                raise ValueError(f"FORGED-CLUSTER-WEIGHT: full Python replay mismatch at size {s}")

    return {
        "verified": True,
        "code": str(cl["code"]),
        "w_max": wm,
        "interaction_radius": req_r,
        "n_locs": model.n_locs,
        "full_replayed": bool(replay_full),
    }


def _monomial_prob(key: Sequence[int], rates: dict[str, Fraction]) -> Fraction:
    res = Fraction(1, 1)
    for idx, ch in enumerate(CHANNEL_ORDER):
        e = int(key[idx])
        if e:
            res *= rates[ch] ** e
    return res


def _monomial_branch_den(key: Sequence[int]) -> int:
    return (3 ** int(key[6])) * (15 ** int(key[7]))


def evaluate_symplectic_cluster_polynomial(
    model: FaultBundleModel,
    receipt: dict[str, Any],
    rates_or_p_list: Sequence[dict[str, Any] | Fraction | int | str],
    *,
    noise: str = "depolarizing",
    replay_full: bool = False,
) -> list[dict[str, Any]]:
    """Evaluate exact rational LER upper bounds from `ftqc_non_css-cluster-1`."""
    verify_symplectic_cluster_receipt(model, receipt, replay_full=replay_full)
    noise_norm = str(noise).lower()
    if noise_norm in ("iid-dep", "depolarizing"):
        is_ls = False
    elif noise_norm in ("ls", "local-stochastic"):
        is_ls = True
    else:
        raise ValueError(f"UNSUPPORTED-NOISE-MODEL: {noise!r}")

    cl = receipt["claim"]
    wm = int(cl["w_max"])
    req_r = int(cl["interaction_radius"])
    mc = cl["monomial_counts_by_size"]
    gr_bits = build_g_r_loc_adj_bits(model, req_r)
    ch_idx = _model_channels(model)

    out: list[dict[str, Any]] = []
    for item in rates_or_p_list:
        rates = _normalize_rate_vec(item)
        if any(rates[k] < 0 or rates[k] > Fraction(1, 2) for k in NOISE_RATE_KEYS):
            raise ValueError("INVALID-NOISE-RATE: rates must lie in [0, 1/2]")
        w_vec = [rates[CHANNEL_ORDER[c]] for c in ch_idx]

        w_fail_by_s: dict[int, Fraction] = {}
        w_chk_by_s: dict[int, Fraction] = {}
        for s in range(1, wm + 1):
            wf = Fraction(0, 1)
            wc = Fraction(0, 1)
            for row in mc[str(s)]:
                key = [int(x) for x in row["key"]]
                mp = _monomial_prob(key, rates)
                wc += Fraction(int(row["checked"]), 1) * mp
                if is_ls:
                    if int(row["ls_fail"]):
                        wf += Fraction(int(row["ls_fail"]), 1) * mp
                else:
                    dfn = int(row["dep_fail_num"])
                    if dfn:
                        den = _monomial_branch_den(key)
                        wf += Fraction(dfn, den) * mp
            w_fail_by_s[s] = wf
            w_chk_by_s[s] = wc

        w_fail_sum = sum(w_fail_by_s.values(), Fraction(0, 1))
        if all(w == 0 for w in w_vec):
            out.append({
                "noise": noise_norm,
                "w_fail_exact": "0/1",
                "r_kp_exact": "0/1",
                "ler_hi_exact": "0/1",
                "t_scale": "1/1",
                "asymptotic_subthreshold_at_p": True,
                "w_fail_by_size": {str(s): "0/1" for s in range(1, wm + 1)},
            })
            continue

        # Search exponentially decreasing/increasing exact `t_scale` grid to find tightest valid KP bound
        best_r_kp: Fraction | None = None
        best_t = Fraction(1, 1)
        ok_t1, rb_t1 = _verify_channel_kp_witness(gr_bits, ch_idx, w_vec, Fraction(1, 1))
        if ok_t1:
            sub_1 = sum(w_chk_by_s[s] for s in range(1, wm + 1))
            r1 = sum(rb_t1, Fraction(0, 1)) - sub_1
            if r1 < 0:
                raise ValueError(
                    f"FORGED-CLUSTER-WEIGHT: root_sum < W_checked at t=1 ({sum(rb_t1, Fraction(0,1))} < {sub_1})"
                )
            best_r_kp = r1
            best_t = Fraction(1, 1)

            # Expand t_scale = 2^k, then refine midway up to failure threshold
            t_cur = Fraction(2, 1)
            last_ok_t = Fraction(1, 1)
            for _ in range(12):
                ok_k, rb_k = _verify_channel_kp_witness(gr_bits, ch_idx, w_vec, t_cur)
                if not ok_k:
                    break
                last_ok_t = t_cur
                sub_k = sum((t_cur ** s) * w_chk_by_s[s] for s in range(1, wm + 1))
                net_k = sum(rb_k, Fraction(0, 1)) - sub_k
                if net_k < 0:
                    raise ValueError("FORGED-CLUSTER-WEIGHT: root_sum < t^s * W_checked")
                r_k = _div_fraction(net_k, t_cur ** (wm + 1))
                if r_k < best_r_kp:
                    best_r_kp = r_k
                    best_t = t_cur
                t_cur *= 2

            # Binary-search tighten between last_ok_t and upper bound
            lo_t = last_ok_t
            hi_t = last_ok_t * 2
            for _ in range(5):
                mid = (lo_t + hi_t) * Fraction(1, 2)
                ok_m, rb_m = _verify_channel_kp_witness(gr_bits, ch_idx, w_vec, mid)
                if ok_m:
                    lo_t = mid
                    sub_m = sum((mid ** s) * w_chk_by_s[s] for s in range(1, wm + 1))
                    net_m = sum(rb_m, Fraction(0, 1)) - sub_m
                    if net_m < 0:
                        raise ValueError("FORGED-CLUSTER-WEIGHT: root_sum < t^s * W_checked")
                    r_m = _div_fraction(net_m, mid ** (wm + 1))
                    if r_m < best_r_kp:
                        best_r_kp = r_m
                        best_t = mid
                else:
                    hi_t = mid

        subthreshold = best_r_kp is not None
        r_kp_val = best_r_kp if best_r_kp is not None else Fraction(1, 1)
        ler_hi = min(Fraction(1, 1), w_fail_sum + r_kp_val)
        out.append({
            "noise": noise_norm,
            "w_fail_exact": f"{w_fail_sum.numerator}/{w_fail_sum.denominator}",
            "r_kp_exact": f"{r_kp_val.numerator}/{r_kp_val.denominator}",
            "ler_hi_exact": f"{ler_hi.numerator}/{ler_hi.denominator}",
            "t_scale": f"{best_t.numerator}/{best_t.denominator}",
            "asymptotic_subthreshold_at_p": subthreshold,
            "w_fail_by_size": {
                str(s): f"{w_fail_by_s[s].numerator}/{w_fail_by_s[s].denominator}"
                for s in range(1, wm + 1)
            },
        })
    return out
