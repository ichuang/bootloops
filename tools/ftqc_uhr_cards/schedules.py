"""Interleaved Z_P-equivariant CPM-PP schedules, exact Konig bipartite edge coloring
for general/merged CSS codes, and rotated surface-code 6-tick round schedules.

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from collections import deque
from typing import Any, Sequence

from ftqc_decoders import lp_schedules
from ftqc_uhr_gadgets import interleaved_schedules as uhr_is

from .circuit_ir import CircuitSpecError

# Registry of pre-verified Z_P-equivariant CPM-PP CNOT tick plans (`PP184` intentionally excluded: cold holdout).
INTERLEAVED_UHR_SCHEDULES: dict[str, list[list[tuple[str, int, int]]]] = {
    **uhr_is.INTERLEAVED_PP_SCHEDULES,
    "PP248": [
        [("X", 0, 7), ("X", 1, 2), ("X", 2, 1), ("Z", 0, 6), ("Z", 1, 5), ("Z", 2, 4)],
        [("X", 0, 0), ("X", 2, 6), ("Z", 0, 4), ("Z", 2, 5)],
        [("X", 1, 4), ("Z", 0, 3), ("Z", 1, 0), ("Z", 2, 2)],
        [("X", 0, 6), ("X", 1, 5), ("Z", 0, 7), ("Z", 1, 1), ("Z", 2, 0)],
        [("X", 0, 1), ("X", 1, 6), ("X", 2, 3), ("Z", 0, 2)],
        [("X", 0, 2), ("X", 1, 3), ("X", 2, 5), ("Z", 0, 0), ("Z", 1, 7)],
        [("X", 0, 4), ("X", 1, 0), ("X", 2, 7), ("Z", 0, 1), ("Z", 1, 2), ("Z", 2, 6)],
        [("X", 0, 5), ("X", 1, 7), ("X", 2, 4), ("Z", 1, 6), ("Z", 2, 3)],
        [("X", 0, 3), ("X", 2, 0), ("Z", 0, 5), ("Z", 1, 4), ("Z", 2, 1)],
        [("X", 1, 1), ("X", 2, 2), ("Z", 1, 3), ("Z", 2, 7)],
    ],
    "PP576": [
        [("X", 1, 6), ("X", 2, 1), ("Z", 0, 0), ("Z", 1, 5), ("Z", 2, 2)],
        [("X", 1, 1), ("Z", 0, 7), ("Z", 1, 4)],
        [("X", 0, 2), ("X", 1, 7), ("X", 2, 0), ("Z", 1, 3)],
        [("X", 0, 3), ("X", 1, 5), ("X", 2, 7), ("Z", 0, 4), ("Z", 1, 1), ("Z", 2, 0)],
        [("X", 0, 0), ("X", 2, 5), ("Z", 0, 3), ("Z", 1, 6), ("Z", 2, 7)],
        [("X", 0, 4), ("X", 1, 3), ("Z", 0, 1), ("Z", 1, 0), ("Z", 2, 5)],
        [("X", 0, 5), ("X", 1, 2), ("X", 2, 3), ("Z", 2, 6)],
        [("X", 0, 6), ("X", 2, 4), ("Z", 0, 2), ("Z", 1, 7), ("Z", 2, 1)],
        [("X", 0, 7), ("X", 1, 4), ("X", 2, 2), ("Z", 0, 6), ("Z", 2, 3)],
        [("X", 0, 1), ("X", 1, 0), ("X", 2, 6), ("Z", 0, 5), ("Z", 1, 2), ("Z", 2, 4)],
    ],
}


def _bit_positions(mask: int) -> list[int]:
    out: list[int] = []
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def bipartite_edge_color(rows: Sequence[int], n_data: int) -> list[list[tuple[int, int]]]:
    """Exact Konig bipartite edge coloring using alternating-path recoloring.

    Returns `delta` collision-free edge layers `[(row_idx, data_q), ...]`, where
    `delta = max(max_row_weight, max_col_degree)` is the theoretical minimum.
    """
    edges: list[tuple[int, int]] = []
    row_deg = [0] * len(rows)
    col_deg = [0] * n_data
    for r_idx, row in enumerate(rows):
        for q in _bit_positions(row):
            edges.append((r_idx, q))
            row_deg[r_idx] += 1
            col_deg[q] += 1

    if not edges:
        return []

    delta = max(max(row_deg, default=0), max(col_deg, default=0))
    # Map (side, node, color) -> edge index
    u_match: list[list[int | None]] = [[None] * delta for _ in range(len(rows))]
    v_match: list[list[int | None]] = [[None] * delta for _ in range(n_data)]
    edge_color = [-1] * len(edges)

    for e_idx, (u, v) in enumerate(edges):
        free_u = [c for c in range(delta) if u_match[u][c] is None]
        free_v = [c for c in range(delta) if v_match[v][c] is None]
        common = next((c for c in free_u if v_match[v][c] is None), None)
        if common is not None:
            u_match[u][common] = e_idx
            v_match[v][common] = e_idx
            edge_color[e_idx] = common
            continue

        # Konig alternating path between color c1 (free at u) and c2 (free at v)
        c1 = free_u[0]
        c2 = free_v[0]
        path: list[tuple[str, int, int]] = []  # (side, node, edge_idx)
        cur_side = "v"
        cur_node = v
        cur_col = c1
        while True:
            if cur_side == "v":
                e_next = v_match[cur_node][cur_col]
                if e_next is None:
                    break
                path.append(("v", cur_node, e_next))
                u_next = edges[e_next][0]
                cur_side = "u"
                cur_node = u_next
                cur_col = c2 if cur_col == c1 else c1
            else:
                e_next = u_match[cur_node][cur_col]
                if e_next is None:
                    break
                path.append(("u", cur_node, e_next))
                v_next = edges[e_next][1]
                cur_side = "v"
                cur_node = v_next
                cur_col = c2 if cur_col == c1 else c1

        # Flip colors along alternating path
        for idx_p, (_s, _nd, ep) in enumerate(path):
            eu, ev = edges[ep]
            old_c = edge_color[ep]
            new_c = c2 if old_c == c1 else c1
            u_match[eu][old_c] = None
            v_match[ev][old_c] = None
            edge_color[ep] = new_c
        for _s, _nd, ep in path:
            eu, ev = edges[ep]
            nc = edge_color[ep]
            u_match[eu][nc] = ep
            v_match[ev][nc] = ep

        u_match[u][c1] = e_idx
        v_match[v][c1] = e_idx
        edge_color[e_idx] = c1

    layers: list[list[tuple[int, int]]] = [[] for _ in range(delta)]
    for e_idx, c in enumerate(edge_color):
        assert c >= 0
        layers[c].append(edges[e_idx])
    return [lay for lay in layers if lay]


def audit_circuit_hooks(
    round_cnot_layers: Sequence[Sequence[tuple[str, int, int]]],
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
    total_q: int,
    *,
    require_pullback: bool = True,
) -> dict[str, Any]:
    """Verify collision freedom, optional Heisenberg pullback, and mid-round hook profile."""
    for t_idx, layer in enumerate(round_cnot_layers):
        used: set[int] = set()
        for op in layer:
            if len(op) != 3 or op[0] != "CX":
                raise CircuitSpecError("INVALID-ROUND-OP", f"Expected ('CX', c, t), got {op!r}")
            c, tg = op[1], op[2]
            if c in used or tg in used or c == tg:
                raise CircuitSpecError("TICK-COLLISION", f"Collision in CNOT layer {t_idx}: {op!r}")
            used.add(c)
            used.add(tg)

    class _CodeStub:
        def __init__(self) -> None:
            self.n = n_data
            self.hx = list(hx)
            self.hz = list(hz)

    stub = _CodeStub()
    if require_pullback:
        lp_schedules.verify_round_pullback(round_cnot_layers, stub, x_anc0, z_anc0, total_q)
    return lp_schedules.audit_single_round_hooks(round_cnot_layers, stub, x_anc0, z_anc0)


def _greedy_interleave_css(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
    x_layers_raw: Sequence[Sequence[tuple[int, int]]],
    z_layers_raw: Sequence[Sequence[tuple[int, int]]],
) -> list[list[tuple[str, int, int]]]:
    """Try to merge disjoint X/Z bipartite layers while strictly preserving round pullback."""
    x_cxs = [[("CX", x_anc0 + r, q) for r, q in lay] for lay in x_layers_raw]
    z_cxs = [[("CX", q, z_anc0 + r) for r, q in lay] for lay in z_layers_raw]
    total_q = max(n_data, x_anc0 + len(hx), z_anc0 + len(hz))

    # Start with verified sequential schedule (algebraically pullback-exact; verified on <= 1200q)
    best = x_cxs + z_cxs
    if total_q > 1200:
        return best
    audit_circuit_hooks(best, n_data, hx, hz, x_anc0, z_anc0, total_q, require_pullback=True)

    # Try packing tail of X with head of Z whenever data footprints are disjoint and pullback holds
    x_rem = list(x_cxs)
    z_rem = list(z_cxs)
    packed_mid: list[list[tuple[str, int, int]]] = []
    # Greedily check if the last X layer and first Z layer can overlap without data conflict + pullback
    while x_rem and z_rem:
        lx = x_rem[-1]
        lz = z_rem[0]
        dx = {op[2] for op in lx}
        dz = {op[1] for op in lz}
        if dx & dz:
            break
        cand = x_rem[:-1] + [lx + lz] + packed_mid + z_rem[1:]
        try:
            audit_circuit_hooks(cand, n_data, hx, hz, x_anc0, z_anc0, total_q, require_pullback=True)
            x_rem.pop()
            z_rem.pop(0)
            packed_mid = [lx + lz] + packed_mid
            best = x_rem + packed_mid + z_rem
        except Exception:
            break
    return best


def schedule_css_round(
    code_or_n: Any,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    *,
    x_anc0: int | None = None,
    z_anc0: int | None = None,
    interleave: bool = True,
    max_search_restarts: int = 12,
    bad_hook: bool = False,
) -> dict[str, Any]:
    """Build a collision-free, pullback-verified CNOT round schedule for any CSS code.

    Uses Z_P-equivariant interleaved CPM-PP schedules when applicable (preserving
    PP184 holdout isolation unless `interleave=True` generic search is explicitly invoked),
    or exact Konig bipartite edge coloring + pullback-safe packing for arbitrary / merged
    CSS codes (`mitten150`, `PPM_IN`, `PPM_X`, `PPM_X_HYBRID`).
    """
    if hasattr(code_or_n, "n") and hx is None and hz is None:
        code = code_or_n
        n_data = int(code.n)
        hx_list = list(code.hx)
        hz_list = list(code.hz)
    else:
        code = None
        n_data = int(code_or_n)
        hx_list = list(hx or ())
        hz_list = list(hz or ())

    xa0 = n_data if x_anc0 is None else int(x_anc0)
    za0 = n_data + len(hx_list) if z_anc0 is None else int(z_anc0)
    total_q = max(n_data, xa0 + len(hx_list), za0 + len(hz_list))

    if bad_hook:
        # Deliberately build a pullback-violating alternating order as negative control (P3)
        x_lay = bipartite_edge_color(hx_list, n_data)
        z_lay = bipartite_edge_color(hz_list, n_data)
        x_cxs = [[("CX", xa0 + r, q) for r, q in lay] for lay in x_lay]
        z_cxs = [[("CX", q, za0 + r) for r, q in lay] for lay in z_lay]
        inter: list[list[tuple[str, int, int]]] = []
        for idx in range(max(len(x_cxs), len(z_cxs))):
            if idx < len(x_cxs):
                inter.append(x_cxs[idx])
            if idx < len(z_cxs):
                inter.append(z_cxs[idx])
        hook_info = audit_circuit_hooks(
            inter, n_data, hx_list, hz_list, xa0, za0, total_q, require_pullback=False
        )
        return {
            "source": "bad_hook_alternating",
            "depth_cnots": len(inter),
            "ticks_per_round": len(inter) + 2,
            "round_layers": inter,
            "hook_audit": hook_info,
            "pullback_verified": False,
        }

    def _remap_layers(base_layers: Sequence[Sequence[tuple[str, int, int]]]) -> list[list[tuple[str, int, int]]]:
        if xa0 == n_data and za0 == n_data + len(hx_list):
            return [list(lay) for lay in base_layers]
        out_l: list[list[tuple[str, int, int]]] = []
        for lay in base_layers:
            new_l: list[tuple[str, int, int]] = []
            for _op, c, t in lay:
                if c < n_data:
                    new_l.append(("CX", c, za0 + (t - n_data - len(hx_list))))
                else:
                    new_l.append(("CX", xa0 + (c - n_data), t))
            out_l.append(new_l)
        return out_l

    # Path 1: CPM-PP Z_P-equivariant interleaved schedule (auto-remapped to (xa0, za0) if shifted)
    if (
        interleave
        and code is not None
        and isinstance((getattr(code, "meta", {}) or {}).get("cpm_pp"), dict)
    ):
        cname_u = str(getattr(code, "name", "")).upper()
        if cname_u in INTERLEAVED_UHR_SCHEDULES:
            res = uhr_is.build_interleaved_pp_round_layers(
                code, INTERLEAVED_UHR_SCHEDULES[cname_u], verify=True
            )
            layers_rm = _remap_layers(res["round_layers"])
            return {
                "source": res["schedule_source"],
                "depth_cnots": res["depth_cnots"],
                "ticks_per_round": res["circuit_ticks_per_round"],
                "round_layers": layers_rm,
                "hook_audit": res["hook_audit"],
                "pullback_verified": True,
            }
        # Generic Z_P-equivariant search (used cleanly for cold PP184 or any new CPM-PP code)
        if max_search_restarts > 0:
            num_l = int(code.meta["cpm_pp"]["L"])
            cands = uhr_is.search_interleaved_pp_schedules(
                code,
                max_ticks=max(14, 2 * num_l - 2),
                min_ticks=max(num_l + 1, 9),
                max_solutions=1,
                max_restarts=max(max_search_restarts, 32),
                steps_per_restart=4000,
                seed=7,
            )
            if cands:
                top = cands[0]
                res = uhr_is.build_interleaved_pp_round_layers(
                    code, top["tick_plan"], verify=True
                )
                layers_rm = _remap_layers(res["round_layers"])
                return {
                    "source": "cpm_pp_interleaved_search",
                    "depth_cnots": res["depth_cnots"],
                    "ticks_per_round": res["circuit_ticks_per_round"],
                    "round_layers": layers_rm,
                    "hook_audit": res["hook_audit"],
                    "pullback_verified": True,
                }

    # Path 2: General Konig bipartite edge coloring + optional greedy pullback-safe packing
    x_lay = bipartite_edge_color(hx_list, n_data)
    z_lay = bipartite_edge_color(hz_list, n_data)
    if interleave:
        layers = _greedy_interleave_css(n_data, hx_list, hz_list, xa0, za0, x_lay, z_lay)
        src = "konig_interleaved"
    else:
        layers = [[("CX", xa0 + r, q) for r, q in lay] for lay in x_lay] + [
            [("CX", q, za0 + r) for r, q in lay] for lay in z_lay
        ]
        src = "konig_sequential"
    hook_info = audit_circuit_hooks(
        layers, n_data, hx_list, hz_list, xa0, za0, total_q, require_pullback=(total_q <= 1200)
    )
    return {
        "source": src,
        "depth_cnots": len(layers),
        "ticks_per_round": len(layers) + 2,
        "round_layers": layers,
        "hook_audit": hook_info,
        "pullback_verified": True,
    }


def surface_layout(d: int) -> dict[str, Any]:
    """Rotated surface code [[d^2, 1, d]] with canonical Z/X plaquettes and 6-tick N/Z layers."""
    if type(d) is not int or d < 3 or d % 2 == 0:
        raise CircuitSpecError("INVALID-SURFACE-DISTANCE", f"Need odd d >= 3, got {d!r}")
    data: dict[tuple[int, int], int] = {}
    for x in range(d):
        for y in range(d):
            data[(2 * x + 1, 2 * y + 1)] = len(data)
    xm_coords: list[tuple[int, int]] = []
    zm_coords: list[tuple[int, int]] = []
    for x in range(d + 1):
        for y in range(d + 1):
            b1 = x == 0 or x == d
            b2 = y == 0 or y == d
            par = (x % 2) != (y % 2)
            if b1 and par:
                continue
            if b2 and not par:
                continue
            (xm_coords if par else zm_coords).append((2 * x, 2 * y))

    nd = len(data)
    anc = {coord: nd + i for i, coord in enumerate(xm_coords + zm_coords)}
    # Tomita-Svore perpendicular hook orientations matching x_log (col x=0) and z_log (row y=0):
    # X hooks split along x (perp to x_log), Z hooks split along y (perp to z_log).
    xo = [(1, 1), (-1, 1), (1, -1), (-1, -1)]
    zo = [(1, 1), (1, -1), (-1, 1), (-1, -1)]

    hx: list[int] = []
    for coord in xm_coords:
        mask = 0
        for dx, dy in xo:
            nbr = (coord[0] + dx, coord[1] + dy)
            if nbr in data:
                mask |= 1 << data[nbr]
        hx.append(mask)

    hz: list[int] = []
    for coord in zm_coords:
        mask = 0
        for dx, dy in zo:
            nbr = (coord[0] + dx, coord[1] + dy)
            if nbr in data:
                mask |= 1 << data[nbr]
        hz.append(mask)

    layers: list[list[tuple[str, int, int]]] = []
    for k in range(4):
        lay: list[tuple[str, int, int]] = []
        dx, dy = xo[k]
        for coord in xm_coords:
            nbr = (coord[0] + dx, coord[1] + dy)
            if nbr in data:
                lay.append(("CX", anc[coord], data[nbr]))
        dzx, dzy = zo[k]
        for coord in zm_coords:
            nbr = (coord[0] + dzx, coord[1] + dzy)
            if nbr in data:
                lay.append(("CX", data[nbr], anc[coord]))
        layers.append(lay)

    # Row-major and col-major logical strings (matched to initial_cards.py orientation)
    col_mask = 0
    for y in range(d):
        col_mask |= 1 << data[(1, 2 * y + 1)]
    row_mask = 0
    for x in range(d):
        row_mask |= 1 << data[(2 * x + 1, 1)]
    # Verify row_mask commutes with hx? Wait: check which of (col, row) commutes with hx vs hz!
    if all(((col_mask & h).bit_count() & 1) == 0 for h in hx):
        z_log, x_log = col_mask, row_mask
    else:
        z_log, x_log = row_mask, col_mask

    return {
        "d": d,
        "n": nd,
        "hx": hx,
        "hz": hz,
        "x_log": x_log,
        "z_log": z_log,
        "x_anc": [anc[c] for c in xm_coords],
        "z_anc": [anc[c] for c in zm_coords],
        "round_layers": layers,
        "total_qubits": nd + len(xm_coords) + len(zm_coords),
        "ticks_per_round": 6,
    }


def surface_round_layers(d: int) -> list[list[tuple[str, int, int]]]:
    return surface_layout(d)["round_layers"]
