"""General CSS single-product ancilla surgery builder and interleaved scheduler.

Zero IEEE-754 floats and zero `ast.Div` (`/`). Implements:
  - `synthesize_zheng_v3`: degree-capped ancilla surgery following Zheng, Jiang, and Xu
    (arXiv:2510.08523v1, Appendix E Algs. 1-2 and Eq. E5) with greedy 2-XOR weight reduction.
  - `synthesize_chord_single_product`: thin wrapper over
    `ftqc_cards.uhr.hybrid_bridge.build_tanner_chord_ladder_bridge`.
  - `verify_single_round_schedule`: exact disjointness, edge-coverage, and Heisenberg
    pullback parity verifier for interleaved CSS syndrome-extraction rounds.
  - `solve_interleaved_css_schedule`: PySAT (`Cadical153`) depth-minimizing interleaved
    scheduler with optional warm-start `fixed_layers` and Konig bipartite fallback.
  - `build_interleaved_surgery_stim`: deterministic base -> merged -> base Stim emitter
    with local final detectors and `2k - 1` non-redundant observables (Control P17/T7).
"""
from __future__ import annotations

import hashlib
import random
import threading
from typing import Any, Dict, List, Optional, Sequence, Tuple

__all__ = [
    "synthesize_zheng_v3",
    "synthesize_chord_single_product",
    "verify_single_round_schedule",
    "solve_interleaved_css_schedule",
    "build_interleaved_surgery_stim",
]


def _supp(mask: int) -> List[int]:
    out: List[int] = []
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def _gf2_pivots(rows: Sequence[int]) -> Dict[int, int]:
    piv: Dict[int, int] = {}
    for r in rows:
        cur = int(r)
        while cur:
            b = cur.bit_length() - 1
            if b in piv:
                cur ^= piv[b]
            else:
                piv[b] = cur
                break
    return piv


def _gf2_rank(rows: Sequence[int]) -> int:
    return len(_gf2_pivots(rows))


def _gf2_in_span(vec: int, rows: Sequence[int]) -> bool:
    piv = _gf2_pivots(rows)
    cur = int(vec)
    while cur:
        b = cur.bit_length() - 1
        if b in piv:
            cur ^= piv[b]
        else:
            return False
    return True


def _gf2_nullspace(rows: Sequence[int], n_cols: int) -> List[int]:
    piv = _gf2_pivots(rows)
    rref: Dict[int, int] = {}
    for p in sorted(piv.keys(), reverse=True):
        v = piv[p]
        for q, rv in list(rref.items()):
            if (rv >> p) & 1:
                rref[q] = rv ^ v
        rref[p] = v
    piv_set = set(rref.keys())
    basis: List[int] = []
    for fc in range(n_cols):
        if fc in piv_set:
            continue
        vec = 1 << fc
        for p, rv in rref.items():
            if (rv >> fc) & 1:
                vec |= 1 << p
        basis.append(vec)
    return basis


def _solve_gf2_linear(rows: Sequence[int], rhs: Sequence[int]) -> int:
    pivots: Dict[int, Tuple[int, int]] = {}
    for row_m, b in zip(rows, rhs):
        cm, cb = int(row_m), int(b) & 1
        while cm:
            col = (cm & -cm).bit_length() - 1
            if col in pivots:
                pm, pb = pivots[col]
                cm ^= pm
                cb ^= pb
            else:
                pivots[col] = (cm, cb)
                break
        if cm == 0 and cb != 0:
            raise ValueError("GF(2) linear system inconsistent")
    sol = 0
    for col in sorted(pivots.keys(), reverse=True):
        pm, pb = pivots[col]
        if pb ^ ((pm & sol).bit_count() & 1):
            sol |= 1 << col
    return sol


def _reduce_basis_greedy(vecs: List[int], reducers: Sequence[int], max_passes: int = 8) -> List[int]:
    cur = list(vecs)
    pool = list(reducers)
    for _ in range(max_passes):
        changed = False
        for i in range(len(cur)):
            v = cur[i]
            w = v.bit_count()
            for r in pool:
                nv = v ^ r
                nw = nv.bit_count()
                if 0 < nw < w:
                    v, w, changed = nv, nw, True
            for j in range(len(cur)):
                if i == j:
                    continue
                nv = v ^ cur[j]
                nw = nv.bit_count()
                if 0 < nw < w:
                    v, w, changed = nv, nw, True
            cur[i] = v
        if not changed:
            break
    return cur


def _sample_low_weight_kernel(
    h_rows: Sequence[int],
    n_cols: int,
    avoid_span: Sequence[int],
    *,
    w_max: int,
    n_trials: int,
    rng: random.Random,
) -> List[int]:
    cols = list(range(n_cols))
    found: Dict[int, int] = {}
    for _ in range(n_trials):
        rng.shuffle(cols)
        inv_perm = [0] * n_cols
        for nc, oc in enumerate(cols):
            inv_perm[oc] = nc
        h_perm: List[int] = []
        for r in h_rows:
            pm = 0
            for oc in _supp(r):
                pm |= 1 << inv_perm[oc]
            if pm:
                h_perm.append(pm)
        for pv in _gf2_nullspace(h_perm, n_cols):
            wt = pv.bit_count()
            if 0 < wt <= w_max:
                orig_v = 0
                for nc in _supp(pv):
                    orig_v |= 1 << cols[nc]
                if not _gf2_in_span(orig_v, avoid_span):
                    found[orig_v] = wt
    return [v for v, _w in sorted(found.items(), key=lambda t: (t[1], t[0]))]


def _build_x_surgery_zheng_v3(
    n_base: int,
    hx_base: Sequence[int],
    hz_base: Sequence[int],
    op_mask: int,
    *,
    deg_cap: int = 10,
    m_thick: int = 2,
    max_anc_qubits: int = 500,
    n_alg2_trials: int = 128,
    seed: int = 0,
) -> Dict[str, Any]:
    rng = random.Random(seed)
    ports = _supp(op_mask)
    w_ports = len(ports)
    if w_ports == 0:
        raise ValueError("op_mask must be non-zero")
    for r in hz_base:
        if (r & op_mask).bit_count() % 2 != 0:
            raise ValueError("op_mask anticommutes with hz_base")
    port_to_idx = {q: i for i, q in enumerate(ports)}
    touch_z = [c for c, rz in enumerate(hz_base) if (rz & op_mask) != 0]
    n_z_touch = len(touch_z)
    n_anc = n_z_touch

    hx_anc_base: List[int] = [1 << q for q in ports]
    hx_anc_a: List[int] = [0] * w_ports
    for ai, c in enumerate(touch_z):
        for q in _supp(hz_base[c] & op_mask):
            hx_anc_a[port_to_idx[q]] |= 1 << ai
    hz_base_a: List[int] = [0] * len(hz_base)
    for ai, c in enumerate(touch_z):
        hz_base_a[c] = 1 << ai

    # Eliminate unwanted measured base operators in ker((hx_anc_a)^T)
    d1a_rows = [0] * n_anc
    for j in range(w_ports):
        for a in _supp(hx_anc_a[j]):
            d1a_rows[a] |= 1 << j
    full_span = list(hx_base) + [op_mask]
    unwanted_u: List[int] = []
    for u in _gf2_nullspace(d1a_rows, w_ports):
        b_op = 0
        for j in _supp(u):
            b_op ^= 1 << ports[j]
        if not _gf2_in_span(b_op, full_span):
            unwanted_u.append(u)
            full_span.append(b_op)
    all1 = (1 << w_ports) - 1
    for u_vec in unwanted_u:
        best_u = (u_vec ^ all1) if (u_vec ^ all1).bit_count() < u_vec.bit_count() else u_vec
        a_new = n_anc
        n_anc += 1
        for j in _supp(best_u):
            hx_anc_a[j] |= 1 << a_new
        if best_u.bit_count() % 2 == 1 and w_ports % 2 == 0:
            for j in range(w_ports):
                hx_anc_a[j] ^= 1 << a_new

    hz_anc_a: List[int] = []
    layer_x0 = [0]
    layer_a0 = [0]
    if m_thick >= 2 and n_anc + (m_thick - 1) * (w_ports + n_z_touch) <= max_anc_qubits:
        for _ell in range(1, m_thick):
            prev_x0, prev_a0 = layer_x0[-1], layer_a0[-1]
            new_x0, new_a0 = len(hx_anc_a), n_anc
            bridge_b0 = n_anc + n_z_touch
            n_anc += n_z_touch + w_ports
            for _j in range(w_ports):
                hx_anc_base.append(0)
                hx_anc_a.append(0)
            for j in range(w_ports):
                bj = bridge_b0 + j
                hx_anc_a[prev_x0 + j] |= 1 << bj
                hx_anc_a[new_x0 + j] |= 1 << bj
            for ai, c in enumerate(touch_z):
                z_chk = (1 << (prev_a0 + ai)) | (1 << (new_a0 + ai))
                for q in _supp(hz_base[c] & op_mask):
                    j = port_to_idx[q]
                    hx_anc_a[new_x0 + j] |= 1 << (new_a0 + ai)
                    z_chk |= 1 << (bridge_b0 + j)
                hz_anc_a.append(z_chk)
            layer_x0.append(new_x0)
            layer_a0.append(new_a0)

    def build_full() -> Tuple[int, List[int], List[int]]:
        hx_m = [int(r) for r in hx_base] + [hb | (ha << n_base) for hb, ha in zip(hx_anc_base, hx_anc_a)]
        hz_m = [int(hz_base[i]) | (hz_base_a[i] << n_base) for i in range(len(hz_base))] + [m << n_base for m in hz_anc_a]
        return n_base + n_anc, hx_m, hz_m

    k_base = n_base - _gf2_rank(hx_base) - _gf2_rank(hz_base)
    n_m, hx_m, hz_m = build_full()
    cur_k = n_m - _gf2_rank(hx_m) - _gf2_rank(hz_m)

    if cur_k > k_base - 1:
        for zv in _sample_low_weight_kernel(hx_anc_a, n_anc, hz_anc_a, w_max=deg_cap, n_trials=n_alg2_trials, rng=rng):
            if cur_k <= k_base - 1:
                break
            zf = zv << n_base
            if not _gf2_in_span(zf, hz_m):
                hz_anc_a.append(zv)
                hz_m.append(zf)
                cur_k -= 1

    if cur_k > k_base - 1:
        ns_z = _gf2_nullspace(hx_anc_a, n_anc)
        comp: List[int] = []
        tmp_hz = list(hz_m)
        for zv in sorted(ns_z, key=lambda x: (x.bit_count(), x)):
            if len(comp) >= cur_k - (k_base - 1):
                break
            zf = zv << n_base
            if not _gf2_in_span(zf, tmp_hz):
                comp.append(zv)
                tmp_hz.append(zf)
        ns_extra = _sample_low_weight_kernel(hx_anc_a, n_anc, [], w_max=deg_cap + 6, n_trials=64, rng=rng)
        comp = _reduce_basis_greedy(comp, list(hz_anc_a) + ns_extra, max_passes=12)
        for cand_pool in (comp, ns_z):
            for zv in sorted(cand_pool, key=lambda x: (x.bit_count(), x)):
                if cur_k <= k_base - 1:
                    break
                zf = zv << n_base
                if not _gf2_in_span(zf, hz_m):
                    hz_anc_a.append(zv)
                    hz_m.append(zf)
                    cur_k -= 1

    hz_anc_a = _reduce_basis_greedy(hz_anc_a, [], max_passes=8)
    n_m, hx_m, hz_m = build_full()
    for i, rx in enumerate(hx_m):
        for j, rz in enumerate(hz_m):
            if (rx & rz).bit_count() % 2 != 0:
                raise AssertionError(f"CSS anticommutation ({i}, {j})")
    k_m = n_m - _gf2_rank(hx_m) - _gf2_rank(hz_m)
    if k_m != k_base - 1:
        raise AssertionError(f"Merged logical count k_m={k_m} != {k_base - 1}")
    if not _gf2_in_span(op_mask, hx_m):
        raise AssertionError("Target operator not in merged stabilizer span")
    return {
        "n_merged": n_m,
        "n_anc_data": n_anc,
        "hx_merged": hx_m,
        "hz_merged": hz_m,
        "k_base": k_base,
        "k_merged": k_m,
        "m_thick": len(layer_x0),
        "n_unwanted_eliminated": len(unwanted_u),
        "n_pure_anc_z_checks": len(hz_anc_a),
        "max_x_wt": max(r.bit_count() for r in hx_m),
        "max_z_wt": max(r.bit_count() for r in hz_m),
    }


def synthesize_zheng_v3(
    n_base: int,
    hx_base: Sequence[int],
    hz_base: Sequence[int],
    axis: str,
    op_mask: int,
    **kwargs: Any,
) -> Dict[str, Any]:
    """Synthesize a degree-capped single-product CSS surgery ancilla (`axis` in `{'X', 'Z'}`)."""
    ax = axis.upper()
    if ax == "X":
        return _build_x_surgery_zheng_v3(n_base, hx_base, hz_base, op_mask, **kwargs)
    if ax != "Z":
        raise ValueError(f"axis must be 'X' or 'Z', got {axis!r}")
    res = _build_x_surgery_zheng_v3(n_base, hz_base, hx_base, op_mask, **kwargs)
    res["hx_merged"], res["hz_merged"] = res["hz_merged"], res["hx_merged"]
    res["max_x_wt"], res["max_z_wt"] = res["max_z_wt"], res["max_x_wt"]
    return res


def synthesize_chord_single_product(
    n_base: int,
    hx_base: Sequence[int],
    hz_base: Sequence[int],
    axis: str,
    op_mask: int,
    *,
    m_layers: int = 4,
    c_links: int = 1,
) -> Dict[str, Any]:
    """Thin single-product wrapper over `ftqc_cards.uhr.hybrid_bridge.build_tanner_chord_ladder_bridge`."""
    from ftqc_cards.uhr.hybrid_bridge import build_tanner_chord_ladder_bridge

    return build_tanner_chord_ladder_bridge(
        n_a=n_base,
        hx_a=hx_base,
        hz_a=hz_base,
        op_a=op_mask,
        n_b=0,
        hx_b=[],
        hz_b=[],
        op_b=0,
        axis=axis.upper(),
        m_layers=m_layers,
        c_links=c_links,
    )


def verify_single_round_schedule(
    hx: Sequence[int],
    hz: Sequence[int],
    n_data: int,
    layers: Sequence[Sequence[Tuple[str, int, int]]],
) -> Dict[str, Any]:
    """Verify disjointness, edge coverage, and Heisenberg CSS commutation of a round schedule."""
    tx: Dict[Tuple[int, int], int] = {}
    tz: Dict[Tuple[int, int], int] = {}
    for t_idx, layer in enumerate(layers):
        used_d: set[int] = set()
        used_x: set[int] = set()
        used_z: set[int] = set()
        for kind, r, q in layer:
            if not (0 <= q < n_data) or q in used_d:
                raise ValueError(f"data qubit {q} invalid or colliding at tick {t_idx}")
            used_d.add(q)
            if kind == "X":
                if not (0 <= r < len(hx)) or r in used_x or (r, q) in tx:
                    raise ValueError(f"X edge ({r}, {q}) invalid or colliding at tick {t_idx}")
                used_x.add(r)
                tx[(r, q)] = t_idx
            elif kind == "Z":
                if not (0 <= r < len(hz)) or r in used_z or (r, q) in tz:
                    raise ValueError(f"Z edge ({r}, {q}) invalid or colliding at tick {t_idx}")
                used_z.add(r)
                tz[(r, q)] = t_idx
            else:
                raise ValueError(f"bad kind {kind!r}")
    exp_x = {(r, q) for r, row in enumerate(hx) for q in _supp(row)}
    exp_z = {(c, q) for c, row in enumerate(hz) for q in _supp(row)}
    if set(tx.keys()) != exp_x or set(tz.keys()) != exp_z:
        raise ValueError("edge coverage mismatch")
    z_by_q: List[List[int]] = [[] for _ in range(n_data)]
    for c, row in enumerate(hz):
        for q in _supp(row):
            z_by_q[q].append(c)
    for r, row in enumerate(hx):
        overlaps: Dict[int, List[int]] = {}
        for q in _supp(row):
            for c in z_by_q[q]:
                overlaps.setdefault(c, []).append(q)
        for c, sq in overlaps.items():
            if len(sq) % 2 != 0:
                raise ValueError(f"CSS anticommutation hx[{r}] vs hz[{c}]")
            if sum(1 for q in sq if tx[(r, q)] < tz[(c, q)]) % 2 != 0:
                raise ValueError(f"Heisenberg pullback violation hx[{r}] vs hz[{c}]")
    return {"n_cnot_ticks": len(layers), "n_x_edges": len(tx), "n_z_edges": len(tz), "verified": True}


def solve_interleaved_css_schedule(
    hx: Sequence[int],
    hz: Sequence[int],
    n_data: int,
    *,
    fixed_layers: Optional[Sequence[Sequence[Tuple[str, int, int]]]] = None,
    max_extra_ticks: int = 8,
    timeout_per_t_s: int = 15,
    try_pure_fallback: bool = True,
) -> Tuple[List[List[Tuple[str, int, int]]], str]:
    """Find a minimum-depth Heisenberg-commuting interleaved CSS schedule (PySAT + Konig fallback)."""
    from pysat.solvers import Cadical153
    from ftqc_cards.uhr.schedules import bipartite_edge_color

    mx, mz = len(hx), len(hz)
    all_x = [(r, q) for r, row in enumerate(hx) for q in _supp(row)]
    all_z = [(c, q) for c, row in enumerate(hz) for q in _supp(row)]
    deg_d, deg_x, deg_z = [0] * n_data, [0] * mx, [0] * mz
    for r, q in all_x:
        deg_x[r] += 1
        deg_d[q] += 1
    for c, q in all_z:
        deg_z[c] += 1
        deg_d[q] += 1
    lb_t = max(max(deg_d, default=0), max(deg_x, default=0), max(deg_z, default=0))
    fixed_tx: Dict[Tuple[int, int], int] = {}
    fixed_tz: Dict[Tuple[int, int], int] = {}
    if fixed_layers:
        lb_t = max(lb_t, len(fixed_layers))
        for t_idx, layer in enumerate(fixed_layers):
            for kind, r, q in layer:
                (fixed_tx if kind == "X" else fixed_tz)[(r, q)] = t_idx
    res_edges = [("X", r, q) for r, q in all_x if (r, q) not in fixed_tx] + [
        ("Z", c, q) for c, q in all_z if (c, q) not in fixed_tz
    ]
    if not res_edges:
        layers = [list(l) for l in (fixed_layers or [])]
        verify_single_round_schedule(hx, hz, n_data, layers)
        return layers, "fixed_exact"
    busy_d: List[set[int]] = [set() for _ in range(n_data)]
    busy_x: List[set[int]] = [set() for _ in range(mx)]
    busy_z: List[set[int]] = [set() for _ in range(mz)]
    for (r, q), ti in fixed_tx.items():
        busy_x[r].add(ti)
        busy_d[q].add(ti)
    for (c, q), ti in fixed_tz.items():
        busy_z[c].add(ti)
        busy_d[q].add(ti)
    z_by_q: List[List[int]] = [[] for _ in range(n_data)]
    for c, row in enumerate(hz):
        for q in _supp(row):
            z_by_q[q].append(c)
    res_set = set(res_edges)
    parity_constraints: List[Tuple[int, List[Tuple[int, int, int]]]] = []
    for r, row in enumerate(hx):
        overlaps: Dict[int, List[int]] = {}
        for q in _supp(row):
            for c in z_by_q[q]:
                overlaps.setdefault(c, []).append(q)
        for c, sq in overlaps.items():
            bp = 0
            fq: List[Tuple[int, int, int]] = []
            for q in sq:
                fx = ("X", r, q) not in res_set
                fz = ("Z", c, q) not in res_set
                if fx and fz:
                    if fixed_tx[(r, q)] < fixed_tz[(c, q)]:
                        bp ^= 1
                else:
                    fq.append((r, c, q))
            if fq:
                parity_constraints.append((bp, fq))
            elif bp != 0:
                raise ValueError(f"Fixed layers violate Heisenberg parity on ({r}, {c})")
    res_idx = {e: i for i, e in enumerate(res_edges)}

    def _try_sat(t_cap: int) -> Optional[List[List[Tuple[str, int, int]]]]:
        nxt = 1
        clauses: List[List[int]] = []

        def nv() -> int:
            nonlocal nxt
            v = nxt
            nxt += 1
            return v

        def add_amo(lits: List[int]) -> None:
            if len(lits) <= 6:
                for i in range(len(lits)):
                    for j in range(i + 1, len(lits)):
                        clauses.append([-lits[i], -lits[j]])
            else:
                sv = [nv() for _ in range(len(lits) - 1)]
                clauses.append([-lits[0], sv[0]])
                for i in range(1, len(lits) - 1):
                    clauses.extend([[-lits[i], sv[i]], [-sv[i - 1], sv[i]], [-lits[i], -sv[i - 1]]])
                clauses.append([-lits[-1], -sv[-1]])

        def add_xor(lits: List[int], rhs: int) -> None:
            if not lits:
                if rhs:
                    clauses.append([])
                return
            if len(lits) == 1:
                clauses.append([lits[0] if rhs else -lits[0]])
                return
            cur = lits[0]
            for b in lits[1:-1]:
                z = nv()
                clauses.extend([[-cur, -b, -z], [-cur, b, z], [cur, -b, z], [cur, b, -z]])
                cur = z
            a, b = cur, lits[-1]
            clauses.extend([[a, b], [-a, -b]] if rhs else [[-a, b], [a, -b]])

        evars: List[Dict[int, int]] = []
        v_d: Dict[Tuple[int, int], List[int]] = {}
        v_x: Dict[Tuple[int, int], List[int]] = {}
        v_z: Dict[Tuple[int, int], List[int]] = {}
        for kind, r, q in res_edges:
            blocked = busy_d[q] | (busy_x[r] if kind == "X" else busy_z[r])
            allowed = [t for t in range(t_cap) if t not in blocked]
            if not allowed:
                return None
            mp: Dict[int, int] = {}
            lits: List[int] = []
            for t in allowed:
                v = nv()
                mp[t] = v
                lits.append(v)
                v_d.setdefault((q, t), []).append(v)
                (v_x if kind == "X" else v_z).setdefault((r, t), []).append(v)
            evars.append(mp)
            clauses.append(lits)
            add_amo(lits)
        for tbl in (v_d, v_x, v_z):
            for lits in tbl.values():
                if len(lits) > 1:
                    add_amo(lits)
        pcache: Dict[Tuple[int, int], int] = {}

        def get_lt(ei: int, tb: int) -> int:
            key = (ei, tb)
            if key in pcache:
                return pcache[key]
            mp = evars[ei]
            low = [mp[t] for t in sorted(mp) if t < tb]
            if not low:
                return 0
            if len(low) == len(mp):
                return -1
            if len(low) == 1:
                pcache[key] = low[0]
                return low[0]
            z = nv()
            for v in low:
                clauses.append([-v, z])
            clauses.append([-z] + low)
            pcache[key] = z
            return z

        for bp, fq in parity_constraints:
            rhs = bp
            bl: List[int] = []
            for r, c, q in fq:
                fx, fz = ("X", r, q) not in res_set, ("Z", c, q) not in res_set
                if fx and not fz:
                    lv = get_lt(res_idx[("Z", c, q)], fixed_tx[(r, q)] + 1)
                    if lv == 0:
                        rhs ^= 1
                    elif lv > 0:
                        bl.append(-lv)
                elif fz and not fx:
                    lv = get_lt(res_idx[("X", r, q)], fixed_tz[(c, q)])
                    if lv == -1:
                        rhs ^= 1
                    elif lv > 0:
                        bl.append(lv)
                else:
                    ex_i, ez_i = res_idx[("X", r, q)], res_idx[("Z", c, q)]
                    b = nv()
                    for txk, vx in evars[ex_i].items():
                        lv = get_lt(ez_i, txk + 1)
                        if lv == 0:
                            clauses.append([-vx, b])
                        elif lv == -1:
                            clauses.append([-vx, -b])
                        else:
                            clauses.extend([[-vx, -lv, -b], [-vx, lv, b]])
                    bl.append(b)
            add_xor(bl, rhs)

        with Cadical153(bootstrap_with=clauses) as solver:
            timed_out = [False]
            timer = threading.Timer(timeout_per_t_s, lambda: (timed_out.__setitem__(0, True), solver.interrupt()))
            timer.daemon = True
            timer.start()
            try:
                ok = solver.solve_limited(expect_interrupt=True)
            finally:
                timer.cancel()
            if not ok or timed_out[0]:
                return None
            pos = {lit for lit in solver.get_model() if lit > 0}
        layers: List[List[Tuple[str, int, int]]] = [[] for _ in range(t_cap)]
        for (r, q), ti in fixed_tx.items():
            layers[ti].append(("X", r, q))
        for (c, q), ti in fixed_tz.items():
            layers[ti].append(("Z", c, q))
        for ei, (kind, r, q) in enumerate(res_edges):
            for tk, v in evars[ei].items():
                if v in pos:
                    layers[tk].append((kind, r, q))
                    break
        while layers and not layers[-1]:
            layers.pop()
        verify_single_round_schedule(hx, hz, n_data, layers)
        return layers

    for t_cap in range(lb_t, lb_t + max_extra_ticks + 1):
        res = _try_sat(t_cap)
        if res is not None:
            tag = "sat_interleaved_warm" if fixed_layers else "sat_interleaved_fresh"
            return res, f"{tag}_T{len(res)}"
    if not try_pure_fallback:
        raise RuntimeError(f"SAT schedule failed for T={lb_t}..{lb_t + max_extra_ticks}")
    fb = [[("Z", r, q) for r, q in l] for l in bipartite_edge_color(hz, n_data)] + [
        [("X", r, q) for r, q in l] for l in bipartite_edge_color(hx, n_data)
    ]
    verify_single_round_schedule(hx, hz, n_data, fb)
    return fb, f"konig_fallback_T{len(fb)}"


def build_interleaved_surgery_stim(
    *,
    n_base: int,
    hx_base: Sequence[int],
    hz_base: Sequence[int],
    n_merged: int,
    hx_merged: Sequence[int],
    hz_merged: Sequence[int],
    measured_axis: str,
    measured_op: int = 0,
    measured_ops: Optional[Sequence[int]] = None,
    surv_log_same: Sequence[int],
    surv_flips_other: Sequence[int],
    meas_basis: str,
    base_layers: Sequence[Sequence[Tuple[str, int, int]]],
    merged_layers: Sequence[Sequence[Tuple[str, int, int]]],
    r_in: int = 2,
    r_merge: int = 10,
    r_out: int = 2,
    p_str: str = "0.001",
    p_idle_str: str = "0.001",
) -> Tuple[str, Dict[str, Any]]:
    """Emit deterministic interleaved base -> merged -> base Stim circuit (Control P17/T7 compliant)."""
    ax, bs = measured_axis.upper(), meas_basis.upper()
    if ax not in ("X", "Z") or bs not in ("X", "Z"):
        raise ValueError("axis and meas_basis must be 'X' or 'Z'")
    n_anc = n_merged - n_base
    if n_anc < 0:
        raise ValueError("n_merged < n_base")
    mx_b, mz_b = len(hx_base), len(hz_base)
    mx_m, mz_m = len(hx_merged), len(hz_merged)
    base_mask = (1 << n_base) - 1
    for r in range(mx_b):
        if (hx_merged[r] & base_mask) != hx_base[r]:
            raise ValueError(f"hx_merged[{r}] base prefix mismatch")
    for r in range(mz_b):
        if (hz_merged[r] & base_mask) != hz_base[r]:
            raise ValueError(f"hz_merged[{r}] base prefix mismatch")
    x0, z0, total_q = n_merged, n_merged + mx_m, n_merged + mx_m + mz_m
    base_data, anc_data, all_q = list(range(n_base)), list(range(n_base, n_merged)), list(range(total_q))
    bx_a, bz_a = list(range(x0, x0 + mx_b)), list(range(z0, z0 + mz_b))
    mx_a, mz_a = list(range(x0, x0 + mx_m)), list(range(z0, z0 + mz_m))
    base_pool = base_data + bx_a + bz_a
    lines: List[str] = []
    n_meas, n_idle, n_ticks = 0, 0, 0

    def emit_idle(touched: set[int], pool: Sequence[int]) -> None:
        nonlocal n_idle
        idle = [q for q in pool if q not in touched]
        if idle:
            n_idle += len(idle)
            if p_idle_str != "0":
                lines.append(f"DEPOLARIZE1({p_idle_str}) " + " ".join(str(q) for q in idle))

    def run_round(
        layers: Sequence[Sequence[Tuple[str, int, int]]],
        xa: Sequence[int],
        za: Sequence[int],
        pool: Sequence[int],
        px: Optional[List[int]],
        pz: Optional[List[int]],
        first: bool,
        det_xn: bool,
        det_zn: bool,
    ) -> Tuple[List[int], List[int]]:
        nonlocal n_meas, n_ticks
        for layer in layers:
            touched: set[int] = set()
            pairs: List[int] = []
            for sk, ri, q in layer:
                a = (x0 + ri) if sk == "X" else (z0 + ri)
                pairs.extend([a, q] if sk == "X" else [q, a])
                touched.update((a, q))
            if pairs:
                lines.append("CX " + " ".join(str(x) for x in pairs))
                lines.append(f"DEPOLARIZE2({p_str}) " + " ".join(str(x) for x in pairs))
            emit_idle(touched, pool)
            lines.append("TICK")
            n_ticks += 1
        lines.extend([
            f"Z_ERROR({p_str}) " + " ".join(str(q) for q in xa),
            f"X_ERROR({p_str}) " + " ".join(str(q) for q in za),
            "MX " + " ".join(str(q) for q in xa),
        ])
        cx = list(range(n_meas, n_meas + len(xa)))
        n_meas += len(xa)
        lines.append("M " + " ".join(str(q) for q in za))
        cz = list(range(n_meas, n_meas + len(za)))
        n_meas += len(za)
        emit_idle(set(xa) | set(za), pool)
        lines.append("TICK")
        n_ticks += 1
        if first:
            for ri in range(len(xa) if bs == "X" else len(za)):
                lines.append(f"DETECTOR rec[{(cx if bs == 'X' else cz)[ri] - n_meas}]")
        else:
            for c_l, p_l, dn in ((cx, px, det_xn), (cz, pz, det_zn)):
                for ri in range(len(c_l)):
                    if p_l is not None and ri < len(p_l):
                        lines.append(f"DETECTOR rec[{c_l[ri] - n_meas}] rec[{p_l[ri] - n_meas}]")
                    elif dn:
                        lines.append(f"DETECTOR rec[{c_l[ri] - n_meas}]")
        lines.extend([
            "RX " + " ".join(str(q) for q in xa),
            "R " + " ".join(str(q) for q in za),
            f"Z_ERROR({p_str}) " + " ".join(str(q) for q in xa),
            f"X_ERROR({p_str}) " + " ".join(str(q) for q in za),
        ])
        emit_idle(set(xa) | set(za), pool)
        lines.append("TICK")
        n_ticks += 1
        return cx, cz

    lines.extend([
        ("RX " if bs == "X" else "R ") + " ".join(str(q) for q in base_data),
        "RX " + " ".join(str(q) for q in bx_a),
        "R " + " ".join(str(q) for q in bz_a),
        "TICK",
    ])
    px: Optional[List[int]] = None
    pz: Optional[List[int]] = None
    for r in range(r_in):
        px, pz = run_round(base_layers, bx_a, bz_a, base_pool, px, pz, r == 0, False, False)
    if anc_data:
        lines.append(("RX " if ax == "Z" else "R ") + " ".join(str(q) for q in anc_data))
        lines.append((f"Z_ERROR({p_str}) " if ax == "Z" else f"X_ERROR({p_str}) ") + " ".join(str(q) for q in anc_data))
        if mx_m > mx_b:
            lines.append("RX " + " ".join(str(q) for q in range(x0 + mx_b, x0 + mx_m)))
            lines.append(f"Z_ERROR({p_str}) " + " ".join(str(q) for q in range(x0 + mx_b, x0 + mx_m)))
        if mz_m > mz_b:
            lines.append("R " + " ".join(str(q) for q in range(z0 + mz_b, z0 + mz_m)))
            lines.append(f"X_ERROR({p_str}) " + " ".join(str(q) for q in range(z0 + mz_b, z0 + mz_m)))
        lines.append("TICK")
        n_ticks += 1
    mr0_x: Optional[List[int]] = None
    mr0_z: Optional[List[int]] = None
    for mr in range(r_merge):
        px, pz = run_round(merged_layers, mx_a, mz_a, all_q, px, pz, False, mr == 0 and ax == "Z", mr == 0 and ax == "X")
        if mr == 0:
            mr0_x, mr0_z = list(px), list(pz)
    anc_meas: List[int] = []
    if anc_data:
        lines.append((f"Z_ERROR({p_str}) " if ax == "Z" else f"X_ERROR({p_str}) ") + " ".join(str(q) for q in anc_data))
        lines.append(("MX " if ax == "Z" else "M ") + " ".join(str(q) for q in anc_data))
        anc_meas = list(range(n_meas, n_meas + n_anc))
        n_meas += n_anc
        emit_idle(set(anc_data), all_q)
        lines.append("TICK")
        n_ticks += 1
        same_m = hx_merged if ax == "Z" else hz_merged
        b_len = mx_b if ax == "Z" else mz_b
        last_ma = px if ax == "Z" else pz
        assert last_ma is not None
        for ri in range(b_len, len(same_m)):
            if (same_m[ri] & base_mask) == 0:
                recs = [f"rec[{anc_meas[q - n_base] - n_meas}]" for q in _supp(same_m[ri])] + [f"rec[{last_ma[ri] - n_meas}]"]
                lines.append("DETECTOR " + " ".join(recs))
    assert px is not None and pz is not None
    px, pz = px[:mx_b], pz[:mz_b]
    for rout_i in range(r_out):
        px, pz = run_round(base_layers, bx_a, bz_a, base_pool, px, pz, False, False, False)
        if rout_i == 0 and anc_data:
            rep = hx_merged[:mx_b] if ax == "Z" else hz_merged[:mz_b]
            td = [k for k, ln in enumerate(lines) if ln.startswith("DETECTOR")][-(mx_b + mz_b):]
            tidx = td[:mx_b] if ax == "Z" else td[mx_b:]
            for ri in range(mx_b if ax == "Z" else mz_b):
                ap = rep[ri] >> n_base
                if ap:
                    lines[tidx[ri]] += " " + " ".join(f"rec[{anc_meas[q] - n_meas}]" for q in _supp(ap))
    lines.append(("MX " if bs == "X" else "M ") + " ".join(str(q) for q in base_data))
    dm = list(range(n_meas, n_meas + n_base))
    n_meas += n_base
    fin_rows = hx_base if bs == "X" else hz_base
    last_s = px if bs == "X" else pz
    for ri, rm in enumerate(fin_rows):
        lines.append("DETECTOR " + " ".join([f"rec[{dm[q] - n_meas}]" for q in _supp(rm)] + [f"rec[{last_s[ri] - n_meas}]"]))
    m_ops = list(measured_ops) if measured_ops is not None else ([measured_op] if measured_op else [])
    oid = 0
    if bs == ax and m_ops:
        assert mr0_x is not None and mr0_z is not None
        sc = hz_merged if ax == "Z" else hx_merged
        m0s = mr0_z if ax == "Z" else mr0_x
        col_rows = [0] * n_merged
        for ri, rm in enumerate(sc):
            for q in _supp(rm):
                col_rows[q] |= 1 << ri
        for mop in m_ops:
            u = _solve_gf2_linear(col_rows, [((mop >> q) & 1) if q < n_base else 0 for q in range(n_merged)])
            lines.append(f"OBSERVABLE_INCLUDE({oid}) " + " ".join(f"rec[{m0s[ri] - n_meas}]" for ri in _supp(u)))
            oid += 1
    opp = hz_merged if ax == "Z" else hx_merged
    obl = mz_b if ax == "Z" else mx_b
    lhs = [r >> n_base for r in opp[obl:]]
    for ov in surv_log_same:
        recs = [f"rec[{dm[q] - n_meas}]" for q in _supp(ov)]
        if bs != ax and anc_data:
            u = _solve_gf2_linear(lhs, [((r & base_mask) & ov).bit_count() & 1 for r in opp[obl:]])
            recs.extend(f"rec[{anc_meas[q] - n_meas}]" for q in _supp(u))
        lines.append(f"OBSERVABLE_INCLUDE({oid}) " + " ".join(recs))
        oid += 1
    text = "\n".join(lines) + "\n"
    return text, {
        "n_base": n_base,
        "n_merged": n_merged,
        "total_qubits": total_q,
        "duration_ticks": n_ticks,
        "n_idle_locs": n_idle,
        "n_final_detectors": len(fin_rows),
        "n_measured_anc_obs": (len(m_ops) if bs == ax else 0),
        "n_observables": oid,
        "measured_axis": ax,
        "meas_basis": bs,
        "stim_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
        "flips_supp": [_supp(fv) for fv in surv_flips_other],
    }
