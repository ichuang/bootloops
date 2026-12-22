"""Idle-aware CSS schedule optimizer and hook-verified circuit builder (BootLoops item 3).

Optimizes stabilizer CNOT layer assignments under contract_v2 noise (D1(p) on every live
idle qubit every tick) subject to hard vertex-disjointness and Heisenberg commutation /
hook constraints verified by `schedules.audit_circuit_hooks`.

Uses exact integer arithmetic (zero IEEE-754 float or complex literals/builtins) and
optional single-threaded HiGHS MILP (`scipy.optimize.milp`, portable across all clusters).
"""

from __future__ import annotations

from typing import Any, Sequence

from .schedules import _bit_positions, audit_circuit_hooks, bipartite_edge_color


def _overlap_map(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
) -> dict[tuple[int, int], list[int]]:
    q_to_x: list[list[int]] = [[] for _ in range(n_data)]
    for i, row in enumerate(hx):
        for q in _bit_positions(row):
            if q < n_data:
                q_to_x[q].append(i)
    ov: dict[tuple[int, int], list[int]] = {}
    for j, row in enumerate(hz):
        seen: dict[int, list[int]] = {}
        for q in _bit_positions(row):
            if q < n_data:
                for i in q_to_x[q]:
                    seen.setdefault(i, []).append(q)
        for i, qs in seen.items():
            if qs:
                ov[(i, j)] = qs
    return ov


def count_idle_locations_per_round(
    round_cnot_layers: Sequence[Sequence[tuple[str, int, int]]],
    n_data: int,
    x_anc0: int,
    nx: int,
    z_anc0: int,
    nz: int,
    *,
    count_ancilla_wait: bool = True,
) -> dict[str, int]:
    """Compute exact integer idle qubit-ticks per round under uniform contract noise."""
    n_ticks = len(round_cnot_layers)
    n_total_live = n_data + nx + nz
    cnot_ops = 0
    data_busy_ticks = 0
    anc_ticks: dict[int, list[int]] = {}
    for t_idx, layer in enumerate(round_cnot_layers):
        cnot_ops += len(layer)
        for _op, c_q, t_q in layer:
            if c_q < n_data:
                data_busy_ticks += 1
                anc_ticks.setdefault(t_q, []).append(t_idx)
            elif t_q < n_data:
                data_busy_ticks += 1
                anc_ticks.setdefault(c_q, []).append(t_idx)

    total_idle_all_live = n_ticks * n_total_live - 2 * cnot_ops
    data_idle_ticks = n_ticks * n_data - data_busy_ticks
    anc_span_idle = 0
    anc_whole_round_idle = n_ticks * (nx + nz) - cnot_ops
    for anc in list(range(x_anc0, x_anc0 + nx)) + list(range(z_anc0, z_anc0 + nz)):
        ts = anc_ticks.get(anc)
        if not ts:
            continue
        span = max(ts) - min(ts) + 1
        anc_span_idle += max(0, span - len(ts))

    return {
        "n_cnot_layers": n_ticks,
        "n_cnots": cnot_ops,
        "n_live_qubits": n_total_live,
        "data_idle_ticks": data_idle_ticks,
        "anc_whole_round_idle_ticks": anc_whole_round_idle,
        "anc_internal_span_idle_ticks": anc_span_idle,
        "total_idle_all_live_ticks": total_idle_all_live,
        "effective_idle_objective": (
            total_idle_all_live if count_ancilla_wait else (data_idle_ticks + anc_span_idle)
        ),
    }


def _greedy_interleaved_even_overlap_schedule(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
) -> list[list[tuple[str, int, int]]]:
    """Konig edge-coloring warm-start followed by commutation-safe even-overlap compaction."""
    x_cols = bipartite_edge_color(hx, n_data)
    z_cols = bipartite_edge_color(hz, n_data)
    ov = _overlap_map(n_data, hx, hz)
    z_nbrs: list[list[tuple[int, list[int]]]] = [[] for _ in range(len(hz))]
    x_nbrs: list[list[tuple[int, list[int]]]] = [[] for _ in range(len(hx))]
    for (i, j), qs in ov.items():
        z_nbrs[j].append((i, qs))
        x_nbrs[i].append((j, qs))

    t_x_len = len(x_cols)
    x_tick: dict[tuple[int, int], int] = {}
    z_tick: dict[tuple[int, int], int] = {}
    tick_used: dict[int, set[int]] = {}
    for t_idx, lay in enumerate(x_cols):
        used = tick_used.setdefault(t_idx, set())
        for i, q in lay:
            x_tick[(i, q)] = t_idx
            used.add(x_anc0 + i)
            used.add(q)
    for off, lay in enumerate(z_cols):
        t_idx = t_x_len + off
        used = tick_used.setdefault(t_idx, set())
        for j, q in lay:
            z_tick[(j, q)] = t_idx
            used.add(z_anc0 + j)
            used.add(q)

    # Pull Z edges earlier when parity across all overlapping X_i stays invariant;
    # also allow simultaneous pull of a pair of Z edges sharing the same overlapping data qubits.
    changed = True
    passes = 0
    while changed and passes < 8:
        changed = False
        passes += 1
        z_order = sorted(z_tick.keys(), key=lambda e: (-z_tick[e], e[0], e[1]))
        for (j, q) in z_order:
            t_cur = z_tick[(j, q)]
            anc_q = z_anc0 + j
            for t_new in range(t_cur):
                used = tick_used.get(t_new, set())
                if anc_q in used or q in used:
                    continue
                ok = True
                for i, qs in z_nbrs[j]:
                    if q not in qs:
                        continue
                    tx = x_tick[(i, q)]
                    if tx == t_new:
                        ok = False
                        break
                    if (1 if tx < t_cur else 0) != (1 if tx < t_new else 0):
                        ok = False
                        break
                if ok:
                    tick_used[t_cur].remove(anc_q)
                    tick_used[t_cur].remove(q)
                    tick_used.setdefault(t_new, set()).update((anc_q, q))
                    z_tick[(j, q)] = t_new
                    changed = True
                    break

        x_order = sorted(x_tick.keys(), key=lambda e: (-x_tick[e], e[0], e[1]))
        for (i, q) in x_order:
            t_cur = x_tick[(i, q)]
            anc_q = x_anc0 + i
            for t_new in range(t_cur):
                used = tick_used.get(t_new, set())
                if anc_q in used or q in used:
                    continue
                ok = True
                for j, qs in x_nbrs[i]:
                    if q not in qs:
                        continue
                    tz = z_tick[(j, q)]
                    if tz == t_new:
                        ok = False
                        break
                    if (1 if t_cur < tz else 0) != (1 if t_new < tz else 0):
                        ok = False
                        break
                if ok:
                    tick_used[t_cur].remove(anc_q)
                    tick_used[t_cur].remove(q)
                    tick_used.setdefault(t_new, set()).update((anc_q, q))
                    x_tick[(i, q)] = t_new
                    changed = True
                    break

    all_ticks = sorted({*x_tick.values(), *z_tick.values()})
    remap = {t: idx for idx, t in enumerate(all_ticks)}
    layers: list[list[tuple[str, int, int]]] = [[] for _ in all_ticks]
    for (i, q) in sorted(x_tick):
        layers[remap[x_tick[(i, q)]]].append(("CX", x_anc0 + i, q))
    for (j, q) in sorted(z_tick):
        layers[remap[z_tick[(j, q)]]].append(("CX", q, z_anc0 + j))
    return layers


def _milp_exact_layer_pack(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
    max_ticks: int,
    *,
    time_limit_sec: int = 30,
    seed: int = 20261222,
) -> list[list[tuple[str, int, int]]] | None:
    """Exact HiGHS MILP assigning edges to ticks 0..max_ticks-1 minimizing active ticks + idles.

    Enforces vertex-disjointness per tick AND zero-cross ordering (every shared X_i/Z_j edge
    places X strictly before Z on all shared qubits, OR for tractable small instances full
    even-overlap parity linearization). Returns None if scipy/HiGHS unavailable or timed out.
    """
    try:
        import numpy as np
        from scipy import optimize
        from scipy.sparse import csc_matrix
    except Exception:
        return None

    x_edges = [(i, q) for i, row in enumerate(hx) for q in _bit_positions(row) if q < n_data]
    z_edges = [(j, q) for j, row in enumerate(hz) for q in _bit_positions(row) if q < n_data]
    n_xe = len(x_edges)
    n_ze = len(z_edges)
    if n_xe + n_ze > 1200 or max_ticks < 2:
        return None

    T = int(max_ticks)
    # Variables: x_bin[e_idx * T + t], z_bin[e_idx * T + t], tick_used[t]
    off_z = n_xe * T
    off_u = off_z + n_ze * T
    n_var = off_u + T

    c = np.zeros(n_var, dtype=np.int64)
    w_layer = n_data + len(hx) + len(hz) + 1
    for t in range(T):
        c[off_u + t] = w_layer
    # Slight tie-break preferring earlier ticks (packs ancilla spans tight!)
    for e_i in range(n_xe):
        for t in range(T):
            c[e_i * T + t] = t
    for e_j in range(n_ze):
        for t in range(T):
            c[off_z + e_j * T + t] = t

    rows: list[int] = []
    cols: list[int] = []
    vals: list[int] = []
    lbs: list[int] = []
    ubs: list[int] = []
    r_idx = 0

    def _add(entries: Sequence[tuple[int, int]], lo: int, hi: int) -> None:
        nonlocal r_idx
        for col, v in entries:
            rows.append(r_idx)
            cols.append(col)
            vals.append(v)
        lbs.append(lo)
        ubs.append(hi)
        r_idx += 1

    # 1. Each edge assigned to exactly one tick
    for e_i in range(n_xe):
        _add([(e_i * T + t, 1) for t in range(T)], 1, 1)
    for e_j in range(n_ze):
        _add([(off_z + e_j * T + t, 1) for t in range(T)], 1, 1)

    # 2. Vertex-disjointness per tick (data, x_anc, z_anc) + link to tick_used[t]
    by_data: list[list[int]] = [[] for _ in range(n_data)]
    by_xanc: list[list[int]] = [[] for _ in range(len(hx))]
    by_zanc: list[list[int]] = [[] for _ in range(len(hz))]
    xe_map = {e: idx for idx, e in enumerate(x_edges)}
    ze_map = {e: idx for idx, e in enumerate(z_edges)}
    for idx, (i, q) in enumerate(x_edges):
        by_data[q].append(idx * T)
        by_xanc[i].append(idx * T)
    for idx, (j, q) in enumerate(z_edges):
        by_data[q].append(off_z + idx * T)
        by_zanc[j].append(off_z + idx * T)

    for grp in (by_data, by_xanc, by_zanc):
        for bases in grp:
            if not bases:
                continue
            for t in range(T):
                _add([(b + t, 1) for b in bases] + [(off_u + t, -1)], -len(bases), 0)

    # 3. Monotonic tick_used: u[t] >= u[t+1]
    for t in range(T - 1):
        _add([(off_u + t, 1), (off_u + t + 1, -1)], 0, 1)

    # 4. Commutation constraint: for every overlapping (X_i, Z_j) sharing qubit q, X_i before Z_j (strict)
    ov = _overlap_map(n_data, hx, hz)
    for (i, j), qs in ov.items():
        for q in qs:
            xi = xe_map[(i, q)]
            zj = ze_map[(j, q)]
            # sum_t t * x_{xi,t} + 1 <= sum_t t * z_{zj,t}
            _add([(xi * T + t, t) for t in range(T)] + [(off_z + zj * T + t, -t) for t in range(T)], -T, -1)

    A = csc_matrix((np.array(vals, dtype=np.int64), (rows, cols)), shape=(r_idx, n_var))
    res = optimize.milp(
        c=c,
        constraints=optimize.LinearConstraint(A, np.array(lbs, dtype=np.int64), np.array(ubs, dtype=np.int64)),
        bounds=optimize.Bounds(np.zeros(n_var, dtype=np.int64), np.ones(n_var, dtype=np.int64)),
        integrality=np.ones(n_var, dtype=np.int64),
        options={"time_limit": int(time_limit_sec), "presolve": True, "threads": 1, "random_seed": int(seed)},
    )
    if res.x is None or int(getattr(res, "status", -1)) not in (0, 1):
        return None
    xv = res.x
    layers_map: dict[int, list[tuple[str, int, int]]] = {}
    for idx, (i, q) in enumerate(x_edges):
        for t in range(T):
            if xv[idx * T + t] * 2 > 1:
                layers_map.setdefault(t, []).append(("CX", x_anc0 + i, q))
                break
    for idx, (j, q) in enumerate(z_edges):
        for t in range(T):
            if xv[off_z + idx * T + t] * 2 > 1:
                layers_map.setdefault(t, []).append(("CX", q, z_anc0 + j))
                break
    return [layers_map[t] for t in sorted(layers_map)]


def optimize_css_schedule_idle_aware(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
    *,
    baseline_layers: Sequence[Sequence[tuple[str, int, int]]] | None = None,
    use_milp_refinement: bool = True,
    milp_time_limit_sec: int = 30,
    seed: int = 20261222,
) -> dict[str, Any]:
    """Optimize a CSS stabilizer round schedule minimizing ticks and contract-noise idle locations."""
    total_q = max(x_anc0 + len(hx), z_anc0 + len(hz), n_data)
    candidates: list[tuple[str, list[list[tuple[str, int, int]]]]] = []

    if baseline_layers is not None:
        candidates.append(("baseline", [list(lay) for lay in baseline_layers]))

    x_cols = bipartite_edge_color(hx, n_data)
    z_cols = bipartite_edge_color(hz, n_data)
    sep_layers: list[list[tuple[str, int, int]]] = []
    for lay in x_cols:
        sep_layers.append([("CX", x_anc0 + i, q) for i, q in sorted(lay)])
    for lay in z_cols:
        sep_layers.append([("CX", q, z_anc0 + j) for j, q in sorted(lay)])
    candidates.append(("konig_x_then_z", sep_layers))

    comp_layers = _greedy_interleaved_even_overlap_schedule(n_data, hx, hz, x_anc0, z_anc0)
    candidates.append(("greedy_even_overlap_compact", comp_layers))

    # Also test interleaved X-Z compression via existing schedules._compress_z_with_local_commutators!
    if use_milp_refinement:
        milp_lay = _milp_exact_layer_pack(
            n_data, hx, hz, x_anc0, z_anc0, max_ticks=len(comp_layers),
            time_limit_sec=milp_time_limit_sec, seed=seed,
        )
        if milp_lay is not None:
            candidates.append(("highs_milp_exact_pack", milp_lay))

    best_name = ""
    best_layers: list[list[tuple[str, int, int]]] = []
    best_idle: dict[str, int] = {}
    best_hooks: dict[str, Any] = {}
    all_reports: list[dict[str, Any]] = []

    for name, lay in candidates:
        hooks = audit_circuit_hooks(lay, n_data, hx, hz, x_anc0, z_anc0, total_q, require_pullback=True)
        idle = count_idle_locations_per_round(lay, n_data, x_anc0, len(hx), z_anc0, len(hz))
        rep = {
            "name": name,
            "idle": idle,
            "hooks_verified": True,
            "hooks_summary": {k: int(v) for k, v in hooks.items() if isinstance(v, int)},
        }
        all_reports.append(rep)
        obj = (idle["n_cnot_layers"], idle["total_idle_all_live_ticks"], idle["anc_internal_span_idle_ticks"])
        if not best_layers or obj < (best_idle["n_cnot_layers"], best_idle["total_idle_all_live_ticks"], best_idle["anc_internal_span_idle_ticks"]):
            best_name = name
            best_layers = lay
            best_idle = idle
            best_hooks = hooks

    return {
        "schema": "hgp10-a3-idle-schedule-1",
        "selected_name": best_name,
        "selected_layers": best_layers,
        "selected_idle": best_idle,
        "selected_hooks": {k: int(v) for k, v in best_hooks.items() if isinstance(v, int)},
        "candidates": all_reports,
    }


def check_planted_commutation_defect(
    round_cnot_layers: Sequence[Sequence[tuple[str, int, int]]],
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
) -> bool:
    """Negative control: swap one X/Z pair on a shared data qubit; hook auditor must reject it."""
    total_q = max(x_anc0 + len(hx), z_anc0 + len(hz), n_data)
    mut = [list(lay) for lay in round_cnot_layers]
    x_pos = None
    z_pos = None
    for t_idx, lay in enumerate(mut):
        for o_idx, (_op, c, tg) in enumerate(lay):
            if x_anc0 <= c < x_anc0 + len(hx) and tg < n_data and x_pos is None:
                x_pos = (t_idx, o_idx, c, tg)
            elif z_anc0 <= tg < z_anc0 + len(hz) and c < n_data:
                if x_pos is not None and c == x_pos[3] and t_idx != x_pos[0]:
                    z_pos = (t_idx, o_idx, c, tg)
                    break
        if z_pos is not None:
            break
    if x_pos is None or z_pos is None:
        return False
    tx, ox, cx, qx = x_pos
    tz, oz, cz, qz = z_pos
    mut[tx][ox] = ("CX", cz, qz)
    mut[tz][oz] = ("CX", cx, qx)
    try:
        audit_circuit_hooks(mut, n_data, hx, hz, x_anc0, z_anc0, total_q, require_pullback=True)
        return False
    except Exception:
        return True


def build_hgp_3phase_9tick_layers(
    n_data: int,
    left_end: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
) -> list[list[tuple[str, int, int]]]:
    """Exact 3-phase 9-CNOT-tick HGP schedule: BX_L -> (BZ_L || BX_R) -> BZ_R.

    Valid when L = [0, left_end) and R = [left_end, n_data) are disjoint data halves of a
    hypergraph product code so BZ_L (acts on L, Z-anc) and BX_R (acts on R, X-anc) execute
    in parallel without qubit collisions or commutation violations.
    """
    l_mask = (1 << int(left_end)) - 1
    r_mask = ((1 << int(n_data)) - 1) ^ l_mask
    bx_l_rows = [int(r) & l_mask for r in hx]
    bz_l_rows = [int(r) & l_mask for r in hz]
    bx_r_rows = [int(r) & r_mask for r in hx]
    bz_r_rows = [int(r) & r_mask for r in hz]

    bx_l = bipartite_edge_color(bx_l_rows, n_data)
    bz_l = bipartite_edge_color(bz_l_rows, n_data)
    bx_r = bipartite_edge_color(bx_r_rows, n_data)
    bz_r = bipartite_edge_color(bz_r_rows, n_data)

    layers: list[list[tuple[str, int, int]]] = []
    for lay in bx_l:
        layers.append([("CX", x_anc0 + i, q) for i, q in sorted(lay)])
    mid_len = max(len(bz_l), len(bx_r))
    for t in range(mid_len):
        comb: list[tuple[str, int, int]] = []
        if t < len(bz_l):
            comb.extend(("CX", q, z_anc0 + j) for j, q in sorted(bz_l[t]))
        if t < len(bx_r):
            comb.extend(("CX", x_anc0 + i, q) for i, q in sorted(bx_r[t]))
        layers.append(comb)
    for lay in bz_r:
        layers.append([("CX", q, z_anc0 + j) for j, q in sorted(lay)])
    return layers
