"""Claim-C2 Tanner-Induced Chord-Split Ladder (G_0, F_0) □ P_m bridge for
Hybrid Surface-UHR (`PPM_X_HYBRID`) and UHR-UHR (`PPM_X`) two-block surgery.

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from collections import deque
from typing import Any, Sequence

from ftqc_codes import gf2

from .circuit_ir import CircuitSpecError, TickCircuit
from .schedules import schedule_css_round, surface_layout
from .surgery_compiler import compile_three_stage_surgery


def _bits(mask: int) -> list[int]:
    out: list[int] = []
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def _indices_to_mask(indices: Sequence[int]) -> int:
    acc = 0
    for idx in indices:
        acc |= 1 << int(idx)
    return acc


def make_rotated_surface_css(d: int) -> dict[str, Any]:
    """Return rotated surface code dict `(n, hx, hz, x_log, z_log, round_layers, ...)`."""
    info = surface_layout(d)
    return info


def _pair_overlap_vertices(
    verts: list[int],
    existing_edges: set[tuple[int, int]],
    degrees: list[int],
) -> list[tuple[int, int]]:
    m = len(verts)
    if m % 2 != 0:
        raise CircuitSpecError("ODD-CHECK-OVERLAP", f"Check overlap with port has odd size {m}")
    if m == 0:
        return []
    if m == 2:
        u, v = verts[0], verts[1]
        return [(min(u, v), max(u, v))]

    if m <= 10:
        best_cost: tuple[int, int] | None = None
        best_pairs: list[tuple[int, int]] | None = None

        def search(rem: list[int], cur_pairs: list[tuple[int, int]], new_e: int, deg_pen: int) -> None:
            nonlocal best_cost, best_pairs
            if best_cost is not None and (new_e, deg_pen) >= best_cost:
                return
            if not rem:
                best_cost = (new_e, deg_pen)
                best_pairs = list(cur_pairs)
                return
            u = rem[0]
            partners = sorted(
                rem[1:],
                key=lambda v: (
                    0 if (min(u, v), max(u, v)) in existing_edges else 1,
                    degrees[v],
                ),
            )
            for v in partners:
                e = (min(u, v), max(u, v))
                is_new = 0 if e in existing_edges else 1
                next_pen = deg_pen + (
                    (degrees[u] + 1) * (degrees[u] + 1) + (degrees[v] + 1) * (degrees[v] + 1)
                    if is_new
                    else 0
                )
                nxt = [x for x in rem[1:] if x != v]
                cur_pairs.append(e)
                search(nxt, cur_pairs, new_e + is_new, next_pen)
                cur_pairs.pop()

        search(verts, [], 0, 0)
        assert best_pairs is not None
        return best_pairs

    rem = list(verts)
    out: list[tuple[int, int]] = []
    while rem:
        u = rem.pop(0)
        partner = min(
            rem,
            key=lambda v: (
                0 if (min(u, v), max(u, v)) in existing_edges else 1,
                degrees[v],
            ),
        )
        rem.remove(partner)
        out.append((min(u, partner), max(u, partner)))
    return out


def _horton_mcb_component(
    comp_verts: list[int], edges: Sequence[tuple[int, int]], comp_edge_indices: Sequence[int]
) -> list[int]:
    v_set = set(comp_verts)
    adj: dict[int, list[tuple[int, int]]] = {u: [] for u in comp_verts}
    for e_idx in comp_edge_indices:
        u, v = edges[e_idx]
        if u in v_set and v in v_set:
            adj[u].append((v, e_idx))
            adj[v].append((u, e_idx))

    candidates: set[int] = set()
    for root in comp_verts:
        path_mask = {u: 0 for u in comp_verts}
        visited = {root}
        q = deque([root])
        tree_edges: set[int] = set()
        while q:
            u = q.popleft()
            for v, e_idx in adj[u]:
                if v not in visited:
                    visited.add(v)
                    path_mask[v] = path_mask[u] | (1 << e_idx)
                    tree_edges.add(e_idx)
                    q.append(v)
        for e_idx in comp_edge_indices:
            if e_idx in tree_edges:
                continue
            u, v = edges[e_idx]
            cyc = path_mask[u] ^ path_mask[v] ^ (1 << e_idx)
            if cyc:
                candidates.add(cyc)

    ordered = sorted(candidates, key=lambda m: (m.bit_count(), m))
    ec = gf2.Echelon([])
    mcb: list[int] = []
    beta1 = len(comp_edge_indices) - len(comp_verts) + 1
    for cyc in ordered:
        if ec.add(cyc):
            mcb.append(cyc)
            if len(mcb) == beta1:
                break
    if len(mcb) != beta1:
        raise CircuitSpecError("HORTON-MCB-FAIL", f"Expected {beta1} cycles, got {len(mcb)}")
    return mcb


def _horton_mcb(n_v: int, edges: Sequence[tuple[int, int]]) -> list[int]:
    adj: list[list[tuple[int, int]]] = [[] for _ in range(n_v)]
    for e_idx, (u, v) in enumerate(edges):
        adj[u].append((v, e_idx))
        adj[v].append((u, e_idx))
    seen = [False] * n_v
    all_cycles: list[int] = []
    for s in range(n_v):
        if seen[s]:
            continue
        comp_verts: list[int] = []
        comp_edges: set[int] = set()
        q = deque([s])
        seen[s] = True
        while q:
            u = q.popleft()
            comp_verts.append(u)
            for v, e_idx in adj[u]:
                comp_edges.add(e_idx)
                if not seen[v]:
                    seen[v] = True
                    q.append(v)
        all_cycles.extend(_horton_mcb_component(comp_verts, edges, sorted(comp_edges)))
    return all_cycles


def _order_simple_cycle(cyc_mask: int, edges: Sequence[tuple[int, int]]) -> tuple[list[int], list[int]]:
    c_edges = _bits(cyc_mask)
    nbrs: dict[int, list[tuple[int, int]]] = {}
    for e_idx in c_edges:
        u, v = edges[e_idx]
        nbrs.setdefault(u, []).append((v, e_idx))
        nbrs.setdefault(v, []).append((u, e_idx))
    start = min(nbrs)
    v_ring = [start]
    e_ring: list[int] = []
    cur = start
    prev_e = -1
    while True:
        nxt_v, nxt_e = next(item for item in nbrs[cur] if item[1] != prev_e)
        e_ring.append(nxt_e)
        if nxt_v == start:
            break
        v_ring.append(nxt_v)
        cur = nxt_v
        prev_e = nxt_e
    return v_ring, e_ring


def build_tanner_chord_ladder_bridge(
    *,
    n_a: int,
    hx_a: Sequence[int],
    hz_a: Sequence[int],
    op_a: int,
    n_b: int,
    hx_b: Sequence[int],
    hz_b: Sequence[int],
    op_b: int,
    axis: str = "Z",
    m_layers: int = 3,
    c_links: int = 1,
    l_max: int = 8,
    delta_cap: int = 5,
) -> dict[str, Any]:
    """Build Claim-C2 Tanner-Induced Chord-Split Ladder (G_0, F_0) □ P_m bridge.

    Measures logical product `op_a (x) op_b` along `axis` ('Z' or 'X') across two CSS
    blocks `(A, B)`, returning merged CSS complex `(n_merged, hx_merged, hz_merged)` and stats.
    """
    if axis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-AXIS", f"Expected 'Z' or 'X', got {axis!r}")
    if m_layers < 1:
        raise CircuitSpecError("INVALID-LADDER-DEPTH", f"m_layers must be >= 1, got {m_layers}")
    if c_links < 1:
        raise CircuitSpecError("INVALID-BRIDGE-LINKS", f"c_links must be >= 1, got {c_links}")

    n_0 = n_a + n_b
    hx_0 = [int(r) for r in hx_a] + [int(r) << n_a for r in hx_b]
    hz_0 = [int(r) for r in hz_a] + [int(r) << n_a for r in hz_b]
    v_target = int(op_a) | (int(op_b) << n_a)

    same_checks, diff_checks = (hx_0, hz_0) if axis == "Z" else (hz_0, hx_0)
    port_qubits = _bits(v_target)
    n_v0 = len(port_qubits)
    if n_v0 == 0:
        raise CircuitSpecError("EMPTY-BRIDGE-TARGET", "Target operator has zero weight")
    q_to_u = {q: u for u, q in enumerate(port_qubits)}

    edges_0: list[tuple[int, int]] = []
    edge_to_idx: dict[tuple[int, int], int] = {}
    degrees = [0] * n_v0

    def add_edge_0(u: int, v: int) -> int:
        e = (min(u, v), max(u, v))
        if e in edge_to_idx:
            return edge_to_idx[e]
        idx = len(edges_0)
        edges_0.append(e)
        edge_to_idx[e] = idx
        degrees[u] += 1
        degrees[v] += 1
        return idx

    # (a) Tanner pairing within each same-sector check overlap
    check_lifts_0: list[set[int]] = []
    pair_edge_indices: set[int] = set()
    for chk in same_checks:
        s_x = [q_to_u[q] for q in _bits(chk) if q in q_to_u]
        pairs = _pair_overlap_vertices(s_x, set(edge_to_idx.keys()), degrees)
        lift: set[int] = set()
        for u, v in pairs:
            e_idx = add_edge_0(u, v)
            pair_edge_indices.add(e_idx)
            lift.add(e_idx)
        check_lifts_0.append(lift)

    # (b) Link disconnected components using distinct lowest-degree vertices per component
    adj_tmp: list[list[int]] = [[] for _ in range(n_v0)]
    for u, v in edges_0:
        adj_tmp[u].append(v)
        adj_tmp[v].append(u)
    seen = [False] * n_v0
    comps: list[list[int]] = []
    for s in range(n_v0):
        if not seen[s]:
            comp: list[int] = []
            q = deque([s])
            seen[s] = True
            while q:
                u = q.popleft()
                comp.append(u)
                for w in adj_tmp[u]:
                    if not seen[w]:
                        seen[w] = True
                        q.append(w)
            comps.append(comp)

    link_uses = [0] * n_v0

    def _add_comp_links(ca: list[int], cb: list[int], target_cnt: int) -> int:
        added = 0
        while added < target_cnt:
            best_pair: tuple[int, int] | None = None
            best_key: tuple[int, int, int, int, int, int] | None = None
            for u in ca:
                for v in cb:
                    e = (min(u, v), max(u, v))
                    if e in edge_to_idx:
                        continue
                    key = (
                        link_uses[u] + link_uses[v],
                        max(link_uses[u], link_uses[v]),
                        degrees[u] + degrees[v],
                        max(degrees[u], degrees[v]),
                        e[0],
                        e[1],
                    )
                    if best_key is None or key < best_key:
                        best_key = key
                        best_pair = e
            if best_pair is None:
                break
            add_edge_0(best_pair[0], best_pair[1])
            link_uses[best_pair[0]] += 1
            link_uses[best_pair[1]] += 1
            added += 1
        return added

    n_comps = len(comps)
    if n_comps == 2:
        _add_comp_links(comps[0], comps[1], int(c_links))
    elif n_comps > 2:
        if int(c_links) == 1:
            comp_ports: list[tuple[int, int]] = []
            for comp in comps:
                ranked = sorted(comp, key=lambda u: (degrees[u], u))
                if len(ranked) >= 2:
                    comp_ports.append((ranked[0], ranked[1]))
                else:
                    comp_ports.append((ranked[0], ranked[0]))
            for r in range(len(comp_ports) - 1):
                add_edge_0(comp_ports[r][1], comp_ports[r + 1][0])
        else:
            # Ring across all components guarantees >= 2 * ceil(c_links / 2) >= c_links cut edges
            ring_k = (int(c_links) + 1) // 2
            for r in range(n_comps):
                _add_comp_links(comps[r], comps[(r + 1) % n_comps], ring_k)
            a_pool = [u for c in comps for u in c if port_qubits[u] < n_a]
            b_pool = [u for c in comps for u in c if port_qubits[u] >= n_a]
            if a_pool and b_pool:
                a_set = set(a_pool)
                b_set = set(b_pool)
                cur_ab = sum(
                    1
                    for u, v in edges_0
                    if (u in a_set and v in b_set) or (v in a_set and u in b_set)
                )
                if cur_ab < int(c_links):
                    _add_comp_links(a_pool, b_pool, int(c_links) - cur_ab)

    # (c) Horton minimum cycle basis + chord splitting to cycle length <= l_max
    f_0 = _horton_mcb(n_v0, edges_0)
    pair_subdivided = 0

    def subdivide_edge(e_idx: int) -> int:
        nonlocal n_v0, pair_subdivided
        if e_idx in pair_edge_indices:
            pair_subdivided += 1
        u, v = edges_0[e_idx]
        del edge_to_idx[(min(u, v), max(u, v))]
        w = n_v0
        n_v0 += 1
        degrees.append(2)
        e1 = (min(u, w), max(u, w))
        edges_0[e_idx] = e1
        edge_to_idx[e1] = e_idx
        e2_idx = len(edges_0)
        e2 = (min(w, v), max(w, v))
        edges_0.append(e2)
        edge_to_idx[e2] = e2_idx
        if e_idx in pair_edge_indices:
            pair_edge_indices.add(e2_idx)
        for lift in check_lifts_0:
            if e_idx in lift:
                lift.add(e2_idx)
        for k_i in range(len(f_0)):
            if (f_0[k_i] >> e_idx) & 1:
                f_0[k_i] |= 1 << e2_idx
        return w

    while True:
        long_idx = next((idx for idx, fm in enumerate(f_0) if fm.bit_count() > l_max), None)
        if long_idx is None:
            break
        v_ring, e_ring = _order_simple_cycle(f_0[long_idx], edges_0)
        cyc_len = len(v_ring)
        best_chord: tuple[int, int] | None = None
        best_score: tuple[int, int, int] | None = None
        for a in range(cyc_len):
            for step in range(2, cyc_len - 1):
                b = (a + step) % cyc_len
                if a >= b:
                    continue
                len1 = b - a + 1
                len2 = cyc_len - (b - a) + 1
                if len1 >= cyc_len or len2 >= cyc_len:
                    continue
                va, vb = v_ring[a], v_ring[b]
                if degrees[va] >= delta_cap or degrees[vb] >= delta_cap:
                    continue
                if (min(va, vb), max(va, vb)) in edge_to_idx:
                    continue
                score = (max(len1, len2), max(degrees[va], degrees[vb]), degrees[va] + degrees[vb])
                if best_score is None or score < best_score:
                    best_score = score
                    best_chord = (a, b)

        if best_chord is not None:
            a, b = best_chord
            va, vb = v_ring[a], v_ring[b]
            e_new = add_edge_0(va, vb)
            f_0[long_idx] = _indices_to_mask(e_ring[a:b]) | (1 << e_new)
            f_0.append(_indices_to_mask(e_ring[b:] + e_ring[:a]) | (1 << e_new))
        else:
            best_pair = min(
                ((i, (i + cyc_len // 2) % cyc_len) for i in range(cyc_len // 2)),
                key=lambda ij: (
                    (1 if e_ring[ij[0]] in pair_edge_indices else 0)
                    + (1 if e_ring[ij[1]] in pair_edge_indices else 0)
                ),
            )
            i1, i2 = sorted(best_pair)
            w1 = subdivide_edge(e_ring[i1])
            w2 = subdivide_edge(e_ring[i2])
            v_ring2, e_ring2 = _order_simple_cycle(f_0[long_idx], edges_0)
            a = v_ring2.index(w1)
            b = v_ring2.index(w2)
            if a > b:
                a, b = b, a
            e_new = add_edge_0(w1, w2)
            f_0[long_idx] = _indices_to_mask(e_ring2[a:b]) | (1 << e_new)
            f_0.append(_indices_to_mask(e_ring2[b:] + e_ring2[:a]) | (1 << e_new))

    # (d) Thickened Cartesian product G = G_0 □ P_m
    v_ext = m_layers * n_v0
    edges_m: list[tuple[int, int]] = []
    horiz_idx: dict[tuple[int, int], int] = {}
    for layer in range(m_layers):
        for e0_i, (u, v) in enumerate(edges_0):
            idx = len(edges_m)
            edges_m.append((layer * n_v0 + u, layer * n_v0 + v))
            horiz_idx[(layer, e0_i)] = idx
    vert_idx: dict[tuple[int, int], int] = {}
    for layer in range(m_layers - 1):
        for u in range(n_v0):
            idx = len(edges_m)
            edges_m.append((layer * n_v0 + u, (layer + 1) * n_v0 + u))
            vert_idx[(layer, u)] = idx
    n_em = len(edges_m)

    partial_T = [0] * v_ext
    for e_i, (u, v) in enumerate(edges_m):
        partial_T[u] |= 1 << e_i
        partial_T[v] |= 1 << e_i

    faces_m: list[int] = []
    for j, fm in enumerate(f_0):
        tgt_layer = (1 + (j % (m_layers - 1))) if m_layers >= 2 else 0
        f_shifted = 0
        for e0_i in _bits(fm):
            f_shifted |= 1 << horiz_idx[(tgt_layer, e0_i)]
        faces_m.append(f_shifted)
    for layer in range(m_layers - 1):
        for e0_i, (u, v) in enumerate(edges_0):
            sq = (
                (1 << horiz_idx[(layer, e0_i)])
                | (1 << horiz_idx[(layer + 1, e0_i)])
                | (1 << vert_idx[(layer, u)])
                | (1 << vert_idx[(layer, v)])
            )
            faces_m.append(sq)

    n_merged = n_0 + n_em
    lifts_m = [_indices_to_mask([horiz_idx[(0, e0_i)] for e0_i in lift]) for lift in check_lifts_0]
    same_m = [chk | (l_mask << n_0) for chk, l_mask in zip(same_checks, lifts_m)] + [
        fm << n_0 for fm in faces_m
    ]
    pi_rows = [0] * v_ext
    for u, q in enumerate(port_qubits):
        pi_rows[u] = 1 << q
    diff_m = list(diff_checks) + [pi_rows[v] | (partial_T[v] << n_0) for v in range(v_ext)]

    hx_m, hz_m = (same_m, diff_m) if axis == "Z" else (diff_m, same_m)
    max_wx = max((r.bit_count() for r in hx_m), default=0)
    max_wz = max((r.bit_count() for r in hz_m), default=0)
    return {
        "axis": axis,
        "m_layers": m_layers,
        "c_links": c_links,
        "n_a": n_a,
        "n_b": n_b,
        "n_base": n_0,
        "n_bridge_ancillas": n_em,
        "n_merged": n_merged,
        "hx_base": hx_0,
        "hz_base": hz_0,
        "hx_merged": hx_m,
        "hz_merged": hz_m,
        "v_target": v_target,
        "max_wx": max_wx,
        "max_wz": max_wz,
        "pair_subdivided": pair_subdivided,
    }


def compile_hybrid_surface_uhr_ppm(
    *,
    d_surface: int,
    uhr_n: int,
    uhr_hx: Sequence[int],
    uhr_hz: Sequence[int],
    uhr_x_bars: Sequence[int],
    uhr_z_bars: Sequence[int],
    slot_idx: int = 0,
    axis: str = "Z",
    m_layers: int | None = None,
    c_links: int = 1,
    r_in: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    readout_basis: str = "Z",
    interleave_uhr_mem: bool = True,
    interleave_merge: bool = True,
    preserve_merge_hooks: bool = True,
    uhr_round_layers_unit: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile a full 3-stage PPM_X_HYBRID circuit bridging a rotated surface patch to a UHR slot."""
    surf = make_rotated_surface_css(d_surface)
    n_s = int(surf["n"])
    op_s = surf["z_log"] if axis == "Z" else surf["x_log"]
    op_u = int(uhr_z_bars[slot_idx]) if axis == "Z" else int(uhr_x_bars[slot_idx])
    ladder_m = d_surface if m_layers is None else int(m_layers)

    bridge = build_tanner_chord_ladder_bridge(
        n_a=n_s,
        hx_a=surf["hx"],
        hz_a=surf["hz"],
        op_a=op_s,
        n_b=uhr_n,
        hx_b=uhr_hx,
        hz_b=uhr_hz,
        op_b=op_u,
        axis=axis,
        m_layers=ladder_m,
        c_links=c_links,
    )

    k_u = len(uhr_x_bars)
    x_bars_full = [int(surf["x_log"])] + [int(v) << n_s for v in uhr_x_bars]
    z_bars_full = [int(surf["z_log"])] + [int(v) << n_s for v in uhr_z_bars]

    # Map surface 6-tick N/Z layers and UHR layers onto unified MEM block_partitions indices
    xa0_m = bridge["n_merged"]
    za0_m = bridge["n_merged"] + len(bridge["hx_merged"])
    surf_xa_off = xa0_m
    surf_za_off = za0_m
    uhr_xa_off = xa0_m + len(surf["hx"])
    uhr_za_off = za0_m + len(surf["hz"])

    surf_layers_shifted: list[list[tuple[str, int, int]]] = []
    for lay in surf["round_layers"]:
        new_lay: list[tuple[str, int, int]] = []
        for _op, c, t in lay:
            if c < n_s:
                # Z-check CNOT: data c -> z_anc t
                z_idx = t - n_s - len(surf["hx"])
                new_lay.append(("CX", c, surf_za_off + z_idx))
            else:
                x_idx = c - n_s
                new_lay.append(("CX", surf_xa_off + x_idx, t))
        surf_layers_shifted.append(new_lay)

    if uhr_round_layers_unit is not None:
        uhr_lay_raw = uhr_round_layers_unit
    else:
        uhr_lay_raw = schedule_css_round(
            uhr_n, uhr_hx, uhr_hz, x_anc0=uhr_n, z_anc0=uhr_n + len(uhr_hx), interleave=interleave_uhr_mem
        )["round_layers"]
    uhr_layers_shifted: list[list[tuple[str, int, int]]] = []
    for lay in uhr_lay_raw:
        new_lay = []
        for _op, c, t in lay:
            if c < uhr_n:
                z_idx = t - uhr_n - len(uhr_hx)
                new_lay.append(("CX", n_s + c, uhr_za_off + z_idx))
            else:
                x_idx = c - uhr_n
                new_lay.append(("CX", uhr_xa_off + x_idx, n_s + t))
        uhr_layers_shifted.append(new_lay)

    tc = compile_three_stage_surgery(
        n_base=bridge["n_base"],
        hx_base=bridge["hx_base"],
        hz_base=bridge["hz_base"],
        x_bars=x_bars_full,
        z_bars=z_bars_full,
        n_merged=bridge["n_merged"],
        hx_merged=bridge["hx_merged"],
        hz_merged=bridge["hz_merged"],
        target_ops=[bridge["v_target"]],
        surgery_axis=axis,
        r_in=r_in,
        r_merge=r_merge,
        r_out=r_out,
        readout_basis=readout_basis,
        interleave_mem=interleave_uhr_mem,
        interleave_merge=interleave_merge,
        preserve_merge_hooks=preserve_merge_hooks,
        block_partitions=[
            (n_s, 0, surf["hx"], surf["hz"]),
            (uhr_n, n_s, uhr_hx, uhr_hz),
        ],
        block_round_layers_override=[surf_layers_shifted, uhr_layers_shifted],
        primitive_name="PPM_X_HYBRID",
    )
    tc.meta["bridge"] = {
        "d_surface": d_surface,
        "slot_idx": slot_idx,
        "m_layers": ladder_m,
        "c_links": c_links,
        "n_bridge_ancillas": bridge["n_bridge_ancillas"],
        "max_wx": bridge["max_wx"],
        "max_wz": bridge["max_wz"],
        "pair_subdivided": bridge["pair_subdivided"],
        "k_uhr": k_u,
    }
    return tc
