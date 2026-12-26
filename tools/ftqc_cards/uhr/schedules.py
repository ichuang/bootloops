"""Interleaved Z_P-equivariant CPM-PP schedules, exact Konig bipartite edge coloring
for general/merged CSS codes, and rotated surface-code 6-tick round schedules.

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from collections import deque
from typing import Any, Sequence

from ftqc_decoders import lp_schedules
from ftqc_decoders import interleaved_schedules as uhr_is

from .circuit_ir import CircuitSpecError

# Registry of pre-verified Z_P-equivariant CPM-PP CNOT tick plans (`PP184` and `PP232` excluded: cold/holdout).
INTERLEAVED_UHR_SCHEDULES: dict[str, list[list[tuple[str, int, int]]]] = {
    **{k: v for k, v in uhr_is.INTERLEAVED_PP_SCHEDULES.items() if k not in {"PP184", "PP232"}},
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


NAMED_UHR_SCHEDULES: dict[str, dict[str, dict[str, Any]]] = {
    "PP576": {
        "l10_k00": {
            "depth_cnots": 10,
            "ticks_per_round": 12,
            "d_window": 18,
            "source": 'PP1_gd11_s1_k00',
            "tick_plan": [
                [('X', 1, 6), ('X', 2, 1), ('Z', 0, 0), ('Z', 1, 5), ('Z', 2, 2)],
                [('X', 1, 1), ('Z', 0, 7), ('Z', 1, 4)],
                [('X', 0, 2), ('X', 1, 7), ('X', 2, 0), ('Z', 1, 3)],
                [('X', 0, 3), ('X', 1, 5), ('X', 2, 7), ('Z', 0, 4), ('Z', 1, 1), ('Z', 2, 0)],
                [('X', 0, 0), ('X', 2, 5), ('Z', 0, 3), ('Z', 1, 6), ('Z', 2, 7)],
                [('X', 0, 4), ('X', 1, 3), ('Z', 0, 1), ('Z', 1, 0), ('Z', 2, 5)],
                [('X', 0, 5), ('X', 1, 2), ('X', 2, 3), ('Z', 2, 6)],
                [('X', 0, 6), ('X', 2, 4), ('Z', 0, 2), ('Z', 1, 7), ('Z', 2, 1)],
                [('X', 0, 7), ('X', 1, 4), ('X', 2, 2), ('Z', 0, 6), ('Z', 2, 3)],
                [('X', 0, 1), ('X', 1, 0), ('X', 2, 6), ('Z', 0, 5), ('Z', 1, 2), ('Z', 2, 4)],
            ],
        },
        "l8_s09": {
            "depth_cnots": 8,
            "ticks_per_round": 10,
            "d_window": 22,
            "source": 'b0_cadical_T8_sol9',
            "tick_plan": [
                [('X', 0, 5), ('X', 1, 1), ('X', 2, 3), ('Z', 0, 6), ('Z', 1, 2), ('Z', 2, 4)],
                [('X', 0, 6), ('X', 1, 4), ('X', 2, 2), ('Z', 0, 1), ('Z', 1, 5), ('Z', 2, 7)],
                [('X', 0, 1), ('X', 1, 0), ('X', 2, 7), ('Z', 0, 4), ('Z', 1, 6), ('Z', 2, 3)],
                [('X', 0, 3), ('X', 1, 2), ('X', 2, 6), ('Z', 0, 5), ('Z', 1, 1), ('Z', 2, 0)],
                [('X', 0, 4), ('X', 1, 7), ('X', 2, 0), ('Z', 0, 2), ('Z', 1, 3), ('Z', 2, 6)],
                [('X', 0, 2), ('X', 1, 5), ('X', 2, 4), ('Z', 0, 7), ('Z', 1, 0), ('Z', 2, 1)],
                [('X', 0, 7), ('X', 1, 3), ('X', 2, 5), ('Z', 0, 0), ('Z', 1, 4), ('Z', 2, 2)],
                [('X', 0, 0), ('X', 1, 6), ('X', 2, 1), ('Z', 0, 3), ('Z', 1, 7), ('Z', 2, 5)],
            ],
        },
        "l8_s02": {
            "depth_cnots": 8,
            "ticks_per_round": 10,
            "d_window": 22,
            "source": 'b0_cadical_T8_sol2',
            "tick_plan": [
                [('X', 0, 2), ('X', 1, 1), ('X', 2, 7), ('Z', 0, 0), ('Z', 1, 6), ('Z', 2, 4)],
                [('X', 0, 6), ('X', 1, 4), ('X', 2, 3), ('Z', 0, 1), ('Z', 1, 5), ('Z', 2, 7)],
                [('X', 0, 5), ('X', 1, 0), ('X', 2, 4), ('Z', 0, 7), ('Z', 1, 2), ('Z', 2, 6)],
                [('X', 0, 7), ('X', 1, 2), ('X', 2, 6), ('Z', 0, 5), ('Z', 1, 1), ('Z', 2, 3)],
                [('X', 0, 3), ('X', 1, 7), ('X', 2, 5), ('Z', 0, 2), ('Z', 1, 4), ('Z', 2, 0)],
                [('X', 0, 1), ('X', 1, 5), ('X', 2, 0), ('Z', 0, 6), ('Z', 1, 3), ('Z', 2, 2)],
                [('X', 0, 0), ('X', 1, 3), ('X', 2, 1), ('Z', 0, 4), ('Z', 1, 7), ('Z', 2, 5)],
                [('X', 0, 4), ('X', 1, 6), ('X', 2, 2), ('Z', 0, 3), ('Z', 1, 0), ('Z', 2, 1)],
            ],
        },
    },
}


def list_named_uhr_schedules(code_name: str) -> list[str]:
    """Return sorted named schedule identifiers registered for `code_name`."""
    key = str(code_name).upper()
    if key not in NAMED_UHR_SCHEDULES:
        return []
    return sorted(NAMED_UHR_SCHEDULES[key].keys())


def get_named_uhr_schedule(code_name: str, schedule_name: str) -> dict[str, Any]:
    """Return a deep copy of a registered named UHR schedule (`code_name`, `schedule_name`)."""
    code_key = str(code_name).upper()
    if code_key not in NAMED_UHR_SCHEDULES:
        raise KeyError(f"No named schedules registered for code {code_name!r}")
    table = NAMED_UHR_SCHEDULES[code_key]
    if schedule_name not in table:
        raise KeyError(
            f"Unknown schedule {schedule_name!r} for {code_key}; available={sorted(table.keys())}"
        )
    entry = table[schedule_name]
    return {
        "code_name": code_key,
        "schedule_name": str(schedule_name),
        "depth_cnots": int(entry["depth_cnots"]),
        "ticks_per_round": int(entry["ticks_per_round"]),
        "d_window": int(entry["d_window"]),
        "source": str(entry["source"]),
        "tick_plan": [[tuple(op) for op in tk] for tk in entry["tick_plan"]],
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


def _compress_z_with_local_commutators(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
    x_layers: Sequence[Sequence[tuple[str, int, int]]],
    z_layers: Sequence[Sequence[tuple[str, int, int]]],
    z_seqs: Sequence[Sequence[int]],
) -> list[list[tuple[str, int, int]]]:
    """Compress separated X and Z CNOT layers via O(edges) local [X_i, Z_j] parity checks."""
    x_tick_of: dict[tuple[int, int], int] = {}
    for t_idx, lay in enumerate(x_layers):
        for _op, anc, q in lay:
            x_tick_of[(anc - x_anc0, q)] = t_idx

    q_to_x: list[list[int]] = [[] for _ in range(n_data)]
    for i, row in enumerate(hx):
        for q in _bit_positions(row):
            if q < n_data:
                q_to_x[q].append(i)

    overlap_pairs: dict[tuple[int, int], list[int]] = {}
    z_to_overlaps: list[list[int]] = [[] for _ in range(len(hz))]
    for j, row in enumerate(hz):
        seen_i: dict[int, list[int]] = {}
        for q in _bit_positions(row):
            if q < n_data:
                for i in q_to_x[q]:
                    seen_i.setdefault(i, []).append(q)
        for i, qs in seen_i.items():
            overlap_pairs[(i, j)] = qs
            z_to_overlaps[j].append(i)

    z_t0 = len(x_layers)
    z_tick_of: list[dict[int, int]] = [{} for _ in range(len(hz))]
    tick_used: dict[int, set[int]] = {}
    for t_idx, lay in enumerate(x_layers):
        s = tick_used.setdefault(t_idx, set())
        for _op, c, tg in lay:
            s.add(c)
            s.add(tg)
    for t_idx, lay in enumerate(z_layers):
        s = tick_used.setdefault(z_t0 + t_idx, set())
        for _op, q, anc in lay:
            z_tick_of[anc - z_anc0][q] = z_t0 + t_idx
            s.add(q)
            s.add(anc)

    def _pair_ok(i: int, j: int) -> bool:
        cnt = 0
        zm = z_tick_of[j]
        for q in overlap_pairs[(i, j)]:
            if x_tick_of[(i, q)] < zm[q]:
                cnt ^= 1
        return cnt == 0

    for j, seq in enumerate(z_seqs):
        if not seq:
            continue
        anc = z_anc0 + j
        for _pass in range(2):
            prev_t = -1
            for q in seq:
                cur_t = z_tick_of[j][q]
                for cand_t in range(prev_t + 1, cur_t):
                    used_t = tick_used.get(cand_t, set())
                    if q in used_t or anc in used_t:
                        continue
                    z_tick_of[j][q] = cand_t
                    if all(_pair_ok(i_x, j) for i_x in z_to_overlaps[j]):
                        tick_used[cur_t].remove(q)
                        tick_used[cur_t].remove(anc)
                        tick_used.setdefault(cand_t, set()).update((q, anc))
                        cur_t = cand_t
                        break
                    z_tick_of[j][q] = cur_t
                prev_t = z_tick_of[j][q]

    max_x_t = len(x_layers) - 1
    max_z_t = max((max(m.values()) for m in z_tick_of if m), default=-1)
    tot_t = max(max_x_t, max_z_t) + 1
    out: list[list[tuple[str, int, int]]] = [[] for _ in range(tot_t)]
    for t_idx, lay in enumerate(x_layers):
        out[t_idx].extend(lay)
    for j, m_dict in enumerate(z_tick_of):
        for q, t_idx in m_dict.items():
            out[t_idx].append(("CX", q, z_anc0 + j))
    return [lay for lay in out if lay]


def _greedy_interleave_css(
    n_data: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_anc0: int,
    z_anc0: int,
    x_layers_raw: Sequence[Sequence[tuple[int, int]]],
    z_layers_raw: Sequence[Sequence[tuple[int, int]]],
) -> list[list[tuple[str, int, int]]]:
    """Compress disjoint X/Z bipartite layers via O(edges) local [X_i, Z_j] parity checks."""
    x_cxs = [[("CX", x_anc0 + r, q) for r, q in lay] for lay in x_layers_raw]
    z_cxs = [[("CX", q, z_anc0 + r) for r, q in lay] for lay in z_layers_raw]
    total_q = max(n_data, x_anc0 + len(hx), z_anc0 + len(hz))

    z_seqs: list[list[int]] = [[] for _ in range(len(hz))]
    for lay in z_layers_raw:
        for r, q in lay:
            z_seqs[r].append(q)

    best = _compress_z_with_local_commutators(
        n_data, hx, hz, x_anc0, z_anc0, x_cxs, z_cxs, z_seqs
    )
    audit_circuit_hooks(best, n_data, hx, hz, x_anc0, z_anc0, total_q, require_pullback=True)
    return best


def import_tropidist_bb6_slots(tx: Sequence[int], tz: Sequence[int]) -> dict[str, tuple[int, ...]]:
    """Translate tropidist papers/bb6_depth7.py depth-seven slots to BB term groups.

    The sequences index X-left, X-right and Z-left, Z-right terms respectively.
    Invalid collisions and check commutation orderings are rejected.
    """
    if any(len(t) != 6 or any(type(v) is not int or not 0 <= v < 7 for v in t)
           or len(set(t)) != 6 for t in (tx, tz)):
        raise CircuitSpecError("BAD-SLOTS", "Expected six distinct slots in 0..6 per basis")
    if set(tx[:3]) & set(tz[:3]) or set(tx[3:]) & set(tz[3:]):
        raise CircuitSpecError("BAD-SLOTS", "X and Z overlap on a data side")
    if any((tx[i] < tz[j]) != (tx[3 + j] < tz[3 + i])
           for i in range(3) for j in range(3)):
        raise CircuitSpecError("BAD-SLOTS", "Check commutation ordering failed")
    return {"A": tuple(tx[:3]), "B": tuple(tx[3:]),
            "BT": tuple(tz[:3]), "AT": tuple(tz[3:])}


def schedule_bb_9tick(
    code_or_l: Any,
    m: int | None = None,
    A: Sequence[str] | None = None,
    B: Sequence[str] | None = None,
    *,
    x_anc0: int | None = None,
    z_anc0: int | None = None,
    slot_table: dict[str, Sequence[int]] | None = None,
) -> dict[str, Any]:
    """Exact 7-CNOT (9-tick) pullback-verified Bivariate Bicycle round schedule.

    Default slot ordering (pullback checks do not certify circuit distance):
    xl=(0,1,5) A[0,1,2], xr=(2,3,4) B[0,1,2], zl=(2,3,4) BT[0,1,2], zr=(1,5,6) AT[2,0,1].
    """
    if hasattr(code_or_l, "meta") and m is None:
        code = code_or_l
        meta = getattr(code, "meta", {}) or {}
        l_dim = int(meta["l"])
        m_dim = int(meta["m"])
        a_terms = [str(t) for t in meta["A"]]
        b_terms = [str(t) for t in meta["B"]]
        hx_list = list(code.hx)
        hz_list = list(code.hz)
    else:
        l_dim = int(code_or_l)
        m_dim = int(m)  # type: ignore[arg-type]
        a_terms = [str(t) for t in (A or ())]
        b_terms = [str(t) for t in (B or ())]
        hx_list = []
        hz_list = []

    if len(a_terms) != 3 or len(b_terms) != 3:
        raise CircuitSpecError(f"schedule_bb_9tick requires 3+3 terms; got A={a_terms}, B={b_terms}")

    n_half = l_dim * m_dim
    n_data = 2 * n_half
    xa0 = n_data if x_anc0 is None else int(x_anc0)
    za0 = n_data + n_half if z_anc0 is None else int(z_anc0)
    total_q = max(n_data, xa0 + n_half, za0 + n_half)

    def _mshift(term: str) -> list[int]:
        ax, sh = term[0], int(term[1:])
        return [
            ((x + sh) % l_dim if ax == "x" else x) * m_dim + ((y + sh) % m_dim if ax == "y" else y)
            for x in range(l_dim)
            for y in range(m_dim)
        ]

    def _inv(perm: Sequence[int]) -> list[int]:
        out = [0] * len(perm)
        for i, v in enumerate(perm):
            out[v] = i
        return out

    a_p = [_mshift(t) for t in a_terms]
    b_p = [_mshift(t) for t in b_terms]
    at_p = [_inv(p) for p in a_p]
    bt_p = [_inv(p) for p in b_p]

    if not hx_list:
        for r in range(n_half):
            mx = 0
            mz = 0
            for idx in range(3):
                mx |= (1 << a_p[idx][r]) | (1 << (n_half + b_p[idx][r]))
                mz |= (1 << bt_p[idx][r]) | (1 << (n_half + at_p[idx][r]))
            hx_list.append(mx)
            hz_list.append(mz)

    # Indexed slots map each polynomial term to its CNOT layer.
    # The default preserves the original Bravyi ordering exactly.
    table = slot_table if slot_table is not None else {
        "A": (0, 1, 5), "B": (2, 3, 4),
        "BT": (2, 3, 4), "AT": (5, 6, 1),
    }
    if set(table) != {"A", "B", "BT", "AT"}:
        raise CircuitSpecError("BAD-SLOTS", "Expected A, B, BT, AT slot groups")
    for name, slots in table.items():
        if len(slots) != 3 or any(type(t) is not int or not 0 <= t < 7 for t in slots):
            raise CircuitSpecError("BAD-SLOTS", f"Invalid {name} slots: {slots!r}")
    layers: list[list[tuple[str, int, int]]] = [[] for _ in range(7)]
    # Retain original AT append order for byte-for-byte default circuit output.
    for name, perms, order in (("A", a_p, (0, 1, 2)), ("B", b_p, (0, 1, 2)),
                               ("BT", bt_p, (0, 1, 2)), ("AT", at_p, (2, 0, 1))):
        for idx in order:
            for r in range(n_half):
                q = perms[idx][r] + (n_half if name in ("B", "AT") else 0)
                op = ("CX", xa0 + r, q) if name in ("A", "B") else ("CX", q, za0 + r)
                layers[table[name][idx]].append(op)

    hook_info = audit_circuit_hooks(layers, n_data, hx_list, hz_list, xa0, za0, total_q, require_pullback=True)
    return {
        "source": "bb_9tick",
        "depth_cnots": 7,
        "ticks_per_round": 9,
        "round_layers": layers,
        "hook_audit": hook_info,
        "pullback_verified": True,
    }


def schedule_merged_css_round(
    n_merged: int,
    hx_merged: Sequence[int],
    hz_merged: Sequence[int],
    *,
    block_shifted_layers: Sequence[Sequence[Sequence[tuple[str, int, int]]]],
    x_anc0: int | None = None,
    z_anc0: int | None = None,
    interleave: bool = True,
    bad_hook: bool = False,
) -> dict[str, Any]:
    """Build a hook-preserving CNOT round schedule for any merged CSS surgery graph (Claim C4.3).

    `block_shifted_layers` holds per-block constituent round CNOT layers already mapped
    into the merged qubit indexing (`data in [0, n_merged)`, `x_anc in [xa0, ...)`, `z_anc in [za0, ...)`).
    """
    n_m = int(n_merged)
    hx_m = [int(r) for r in hx_merged]
    hz_m = [int(r) for r in hz_merged]
    xa0 = n_m if x_anc0 is None else int(x_anc0)
    za0 = n_m + len(hx_m) if z_anc0 is None else int(z_anc0)
    total_q = max(n_m, xa0 + len(hx_m), za0 + len(hz_m))

    if bad_hook:
        return schedule_css_round(n_m, hx_m, hz_m, x_anc0=xa0, z_anc0=za0, interleave=False, bad_hook=True)

    per_anc_seq: dict[int, list[int]] = {}
    for blk_layers in block_shifted_layers:
        for lay in blk_layers:
            for _op, c, t in lay:
                if c < n_m:
                    # Z check CX: (data q, z_anc)
                    per_anc_seq.setdefault(t, []).append(c)
                else:
                    # X check CX: (x_anc, data q)
                    per_anc_seq.setdefault(c, []).append(t)

    def _alt_bridge_order(qs: list[int]) -> list[int]:
        if len(qs) <= 2:
            return qs
        out: list[int] = []
        l_i, r_i = 0, len(qs) - 1
        tog = True
        while l_i <= r_i:
            out.append(qs[l_i] if tog else qs[r_i])
            if tog:
                l_i += 1
            else:
                r_i -= 1
            tog = not tog
        return out

    x_seqs: list[list[int]] = []
    for i, row in enumerate(hx_m):
        anc_m = xa0 + i
        seq_raw = [q for q in per_anc_seq.get(anc_m, []) if (row >> q) & 1]
        in_set = set(seq_raw)
        rem = _alt_bridge_order([q for q in _bit_positions(row) if q not in in_set])
        x_seqs.append(seq_raw + rem)

    z_seqs: list[list[int]] = []
    for j, row in enumerate(hz_m):
        anc_m = za0 + j
        seq_raw = [q for q in per_anc_seq.get(anc_m, []) if (row >> q) & 1]
        in_set = set(seq_raw)
        rem = _alt_bridge_order([q for q in _bit_positions(row) if q not in in_set])
        z_seqs.append(seq_raw + rem)

    def _pack_sep(seqs: list[list[int]], anc0: int, is_x: bool) -> list[list[tuple[str, int, int]]]:
        layers: list[list[tuple[str, int, int]]] = []
        pos = [0] * len(seqs)
        rem_cnt = sum(len(s) for s in seqs)
        while rem_cnt > 0:
            used: set[int] = set()
            tick: list[tuple[str, int, int]] = []
            for idx, s in enumerate(seqs):
                if pos[idx] < len(s):
                    anc = anc0 + idx
                    q = s[pos[idx]]
                    if anc not in used and q not in used:
                        used.add(anc)
                        used.add(q)
                        tick.append(("CX", anc, q) if is_x else ("CX", q, anc))
                        pos[idx] += 1
                        rem_cnt -= 1
            layers.append(tick)
        return layers

    x_layers = _pack_sep(x_seqs, xa0, True)
    z_layers = _pack_sep(z_seqs, za0, False)
    if interleave:
        best_layers = _compress_z_with_local_commutators(
            n_m, hx_m, hz_m, xa0, za0, x_layers, z_layers, z_seqs
        )
        src = "hook_preserved_interleaved"

        # Candidate B: base-anchored schedule keeping optimal interleaved block_shifted_layers intact
        cand_b = _try_base_anchored_merged_schedule(
            n_m, hx_m, hz_m, xa0, za0, block_shifted_layers, best_layers
        )
        if cand_b is not None and len(cand_b) < len(best_layers):
            best_layers = cand_b
            src = "base_anchored_interleaved"
    else:
        best_layers = x_layers + z_layers
        src = "hook_preserved_sep"

    hook_info = audit_circuit_hooks(best_layers, n_m, hx_m, hz_m, xa0, za0, total_q, require_pullback=True)
    return {
        "source": src,
        "sep_depth": len(x_layers) + len(z_layers),
        "depth_cnots": len(best_layers),
        "ticks_per_round": len(best_layers) + 2,
        "round_layers": best_layers,
        "hook_audit": hook_info,
        "pullback_verified": True,
    }


def _try_base_anchored_merged_schedule(
    n_m: int,
    hx_m: Sequence[int],
    hz_m: Sequence[int],
    xa0: int,
    za0: int,
    block_shifted_layers: Sequence[Sequence[Sequence[tuple[str, int, int]]]],
    cur_best: Sequence[Sequence[tuple[str, int, int]]],
) -> list[list[tuple[str, int, int]]] | None:
    """Keep interleaved base CNOT layers intact and append Konig-colored + compressed bridge edges."""
    total_q = max(n_m, xa0 + len(hx_m), za0 + len(hz_m))
    req_x: set[tuple[int, int]] = {(i, q) for i, r in enumerate(hx_m) for q in _bit_positions(r)}
    req_z: set[tuple[int, int]] = {(j, q) for j, r in enumerate(hz_m) for q in _bit_positions(r)}

    d_base = max((len(bl) for bl in block_shifted_layers), default=0)
    base_layers: list[list[tuple[str, int, int]]] = [[] for _ in range(d_base)]
    tick_used: dict[int, set[int]] = {t: set() for t in range(d_base)}
    placed_x: set[tuple[int, int]] = set()
    placed_z: set[tuple[int, int]] = set()
    base_last_t_x: dict[int, int] = {}
    base_last_t_z: dict[int, int] = {}

    for bl in block_shifted_layers:
        for t, lay in enumerate(bl):
            tu = tick_used[t]
            for _op, c, tg in lay:
                if c in tu or tg in tu or c == tg:
                    continue
                if c >= xa0 and c < xa0 + len(hx_m) and tg < n_m:
                    edge = (c - xa0, tg)
                    if edge in req_x and edge not in placed_x:
                        base_layers[t].append(("CX", c, tg))
                        tu.add(c)
                        tu.add(tg)
                        placed_x.add(edge)
                        if t > base_last_t_x.get(edge[0], -1):
                            base_last_t_x[edge[0]] = t
                elif tg >= za0 and tg < za0 + len(hz_m) and c < n_m:
                    edge = (tg - za0, c)
                    if edge in req_z and edge not in placed_z:
                        base_layers[t].append(("CX", c, tg))
                        tu.add(c)
                        tu.add(tg)
                        placed_z.add(edge)
                        if t > base_last_t_z.get(edge[0], -1):
                            base_last_t_z[edge[0]] = t

    rem_x = sorted(req_x - placed_x)
    rem_z = sorted(req_z - placed_z)

    def _color_subset(edges_list: list[tuple[int, int]], n_rows: int) -> list[list[tuple[int, int]]]:
        if not edges_list:
            return []
        rows = [0] * n_rows
        for r_i, q in edges_list:
            rows[r_i] |= 1 << q
        return bipartite_edge_color(rows, n_m)

    ex_layers = _color_subset(rem_x, len(hx_m))
    ez_layers = _color_subset(rem_z, len(hz_m))

    def _build_and_compress(first_x: bool) -> list[list[tuple[str, int, int]]] | None:
        layers_all: list[list[tuple[str, int, int]]] = [list(lay) for lay in base_layers if lay]
        x_tick: dict[tuple[int, int], int] = {}
        z_tick: dict[tuple[int, int], int] = {}
        t_used: dict[int, set[int]] = {}
        for t_i, lay in enumerate(layers_all):
            s = t_used.setdefault(t_i, set())
            for _op, c, tg in lay:
                s.add(c); s.add(tg)
                if c >= xa0:
                    x_tick[(c - xa0, tg)] = t_i
                else:
                    z_tick[(tg - za0, c)] = t_i

        cur_t = len(layers_all)
        ex_ops: list[tuple[int, int, int]] = []
        ez_ops: list[tuple[int, int, int]] = []
        def _append_x() -> None:
            nonlocal cur_t
            for lay in ex_layers:
                s = t_used.setdefault(cur_t, set())
                for i, q in lay:
                    c, tg = xa0 + i, q
                    s.add(c); s.add(tg)
                    x_tick[(i, q)] = cur_t
                    ex_ops.append((i, q, cur_t))
                cur_t += 1
        def _append_z() -> None:
            nonlocal cur_t
            for lay in ez_layers:
                s = t_used.setdefault(cur_t, set())
                for j, q in lay:
                    c, tg = q, za0 + j
                    s.add(c); s.add(tg)
                    z_tick[(j, q)] = cur_t
                    ez_ops.append((j, q, cur_t))
                cur_t += 1
        if first_x:
            _append_x(); _append_z()
        else:
            _append_z(); _append_x()

        q_to_x: list[list[int]] = [[] for _ in range(n_m)]
        for i, row in enumerate(hx_m):
            for q in _bit_positions(row):
                q_to_x[q].append(i)
        overlap_pairs: dict[tuple[int, int], list[int]] = {}
        x_to_overlaps: list[list[int]] = [[] for _ in range(len(hx_m))]
        z_to_overlaps: list[list[int]] = [[] for _ in range(len(hz_m))]
        for j, row in enumerate(hz_m):
            seen_i: dict[int, list[int]] = {}
            for q in _bit_positions(row):
                for i in q_to_x[q]:
                    seen_i.setdefault(i, []).append(q)
            for i, qs in seen_i.items():
                overlap_pairs[(i, j)] = qs
                x_to_overlaps[i].append(j)
                z_to_overlaps[j].append(i)

        def _pair_ok(i: int, j: int) -> bool:
            cnt = 0
            for q in overlap_pairs[(i, j)]:
                if x_tick[(i, q)] < z_tick[(j, q)]:
                    cnt ^= 1
            return cnt == 0

        if all(_pair_ok(i, j) for i, j in overlap_pairs):
            for _pass in range(2):
                for idx_op, (i, q, ct) in enumerate(ex_ops):
                    anc = xa0 + i
                    min_t = base_last_t_x.get(i, -1) + 1
                    for cand_t in range(min_t, ct):
                        tu = t_used.setdefault(cand_t, set())
                        if anc in tu or q in tu:
                            continue
                        x_tick[(i, q)] = cand_t
                        if all(_pair_ok(i, j) for j in x_to_overlaps[i]):
                            t_used[ct].remove(anc); t_used[ct].remove(q)
                            tu.add(anc); tu.add(q)
                            ex_ops[idx_op] = (i, q, cand_t)
                            ct = cand_t
                            break
                        x_tick[(i, q)] = ct
                for idx_op, (j, q, ct) in enumerate(ez_ops):
                    anc = za0 + j
                    min_t = base_last_t_z.get(j, -1) + 1
                    for cand_t in range(min_t, ct):
                        tu = t_used.setdefault(cand_t, set())
                        if anc in tu or q in tu:
                            continue
                        z_tick[(j, q)] = cand_t
                        if all(_pair_ok(i, j) for i in z_to_overlaps[j]):
                            t_used[ct].remove(anc); t_used[ct].remove(q)
                            tu.add(anc); tu.add(q)
                            ez_ops[idx_op] = (j, q, cand_t)
                            ct = cand_t
                            break
                        z_tick[(j, q)] = ct
        # Also try greedy left-compression swapping order (no pair_ok gate at init -> skip if invalid)
        max_t = max(max(x_tick.values(), default=0), max(z_tick.values(), default=0))
        cand_layers: list[list[tuple[str, int, int]]] = [[] for _ in range(max_t + 1)]
        for (i, q), t_v in sorted(x_tick.items()):
            cand_layers[t_v].append(("CX", xa0 + i, q))
        for (j, q), t_v in sorted(z_tick.items()):
            cand_layers[t_v].append(("CX", q, za0 + j))
        cand_layers = [lay for lay in cand_layers if lay]
        if len(cand_layers) >= len(cur_best):
            return None
        try:
            audit_circuit_hooks(cand_layers, n_m, hx_m, hz_m, xa0, za0, total_q, require_pullback=True)
            return cand_layers
        except Exception:
            return None

    def _repair_into_depth(init_layers: list[list[tuple[str, int, int]]], t_lim: int) -> list[list[tuple[str, int, int]]] | None:
        import random
        xt: dict[tuple[int, int], int] = {}
        zt: dict[tuple[int, int], int] = {}
        used: list[set[int]] = [set() for _ in range(t_lim)]
        overflow: list[tuple[str, int, int]] = []
        for t_i, lay in enumerate(init_layers):
            for _op, c, tg in lay:
                if t_i < t_lim:
                    used[t_i].add(c); used[t_i].add(tg)
                    if c >= xa0:
                        xt[(c - xa0, tg)] = t_i
                    else:
                        zt[(tg - za0, c)] = t_i
                else:
                    if c >= xa0:
                        overflow.append(("X", c - xa0, tg))
                    else:
                        overflow.append(("Z", tg - za0, c))
        for kind, idx, q in overflow:
            anc = (xa0 + idx) if kind == "X" else (za0 + idx)
            placed = False
            for t2 in range(t_lim):
                if anc not in used[t2] and q not in used[t2]:
                    used[t2].add(anc); used[t2].add(q)
                    (xt if kind == "X" else zt)[(idx, q)] = t2
                    placed = True
                    break
            if not placed:
                return None

        q_to_x: list[list[int]] = [[] for _ in range(n_m)]
        for i, row in enumerate(hx_m):
            for q in _bit_positions(row):
                q_to_x[q].append(i)
        ov: dict[tuple[int, int], list[int]] = {}
        x2ov: list[list[int]] = [[] for _ in range(len(hx_m))]
        z2ov: list[list[int]] = [[] for _ in range(len(hz_m))]
        for j, row in enumerate(hz_m):
            si: dict[int, list[int]] = {}
            for q in _bit_positions(row):
                for i in q_to_x[q]:
                    si.setdefault(i, []).append(q)
            for i, qs in si.items():
                ov[(i, j)] = qs
                x2ov[i].append(j)
                z2ov[j].append(i)

        pair_par = {pp: (sum(1 for q in qs if xt[(pp[0], q)] < zt[(pp[1], q)]) & 1) for pp, qs in ov.items()}
        bad_set = {pp for pp, v in pair_par.items() if v}
        rng = random.Random(100 + t_lim)
        for _step in range(20000):
            if not bad_set:
                break
            i0, j0 = rng.choice(tuple(bad_set))
            cands = [("X", i0, q) for q in _bit_positions(hx_m[i0])] + [("Z", j0, q) for q in _bit_positions(hz_m[j0])]
            rng.shuffle(cands)
            best_mv = None
            best_d = 999
            for kind, idx, q in cands[:8]:
                d_map = xt if kind == "X" else zt
                anc = (xa0 + idx) if kind == "X" else (za0 + idx)
                ct = d_map[(idx, q)]
                for t2 in range(t_lim):
                    if t2 == ct or anc in used[t2] or q in used[t2]:
                        continue
                    delta = 0
                    if kind == "X":
                        for jj in x2ov[idx]:
                            if q in ov[(idx, jj)]:
                                if (1 if ct < zt[(jj, q)] else 0) != (1 if t2 < zt[(jj, q)] else 0):
                                    delta += (-1 if pair_par[(idx, jj)] else 1)
                    else:
                        for ii in z2ov[idx]:
                            if q in ov[(ii, idx)]:
                                if (1 if xt[(ii, q)] < ct else 0) != (1 if xt[(ii, q)] < t2 else 0):
                                    delta += (-1 if pair_par[(ii, idx)] else 1)
                    if delta < best_d:
                        best_d = delta
                        best_mv = (kind, idx, q, ct, t2)
            if best_mv is None:
                continue
            if best_d <= 0 or rng.randrange(20) == 0:
                kind, idx, q, ct, t2 = best_mv
                d_map = xt if kind == "X" else zt
                anc = (xa0 + idx) if kind == "X" else (za0 + idx)
                used[ct].remove(anc); used[ct].remove(q)
                used[t2].add(anc); used[t2].add(q)
                d_map[(idx, q)] = t2
                if kind == "X":
                    for jj in x2ov[idx]:
                        if q in ov[(idx, jj)]:
                            if (1 if ct < zt[(jj, q)] else 0) != (1 if t2 < zt[(jj, q)] else 0):
                                pair_par[(idx, jj)] ^= 1
                                if pair_par[(idx, jj)]: bad_set.add((idx, jj))
                                else: bad_set.discard((idx, jj))
                else:
                    for ii in z2ov[idx]:
                        if q in ov[(ii, idx)]:
                            if (1 if xt[(ii, q)] < ct else 0) != (1 if xt[(ii, q)] < t2 else 0):
                                pair_par[(ii, idx)] ^= 1
                                if pair_par[(ii, idx)]: bad_set.add((ii, idx))
                                else: bad_set.discard((ii, idx))
        if bad_set:
            return None
        cand_layers: list[list[tuple[str, int, int]]] = [[] for _ in range(t_lim)]
        for (i, q), t_v in sorted(xt.items()):
            cand_layers[t_v].append(("CX", xa0 + i, q))
        for (j, q), t_v in sorted(zt.items()):
            cand_layers[t_v].append(("CX", q, za0 + j))
        cand_layers = [lay for lay in cand_layers if lay]
        try:
            audit_circuit_hooks(cand_layers, n_m, hx_m, hz_m, xa0, za0, total_q, require_pullback=True)
            return cand_layers
        except Exception:
            return None

    best_cand = None
    for fx in (True, False):
        c = _build_and_compress(fx)
        if c is not None and (best_cand is None or len(c) < len(best_cand)):
            best_cand = c
    if best_cand is not None and len(best_cand) > d_base + 2:
        for t_lim in range(max(d_base, 1), len(best_cand)):
            if t_lim < max((row.bit_count() for row in hx_m), default=0):
                continue
            if t_lim < max((row.bit_count() for row in hz_m), default=0):
                continue
            rep_c = _repair_into_depth(best_cand, t_lim)
            if rep_c is not None:
                best_cand = rep_c
                break
    return best_cand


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
        # Generic Z_P-equivariant search (used cleanly for cold PP184 / holdout PP232 or any new CPM-PP code)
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

    # Path 1b: Closed-form 7-CX (9-tick) Bivariate Bicycle schedule
    if (
        interleave
        and code is not None
        and str((getattr(code, "meta", {}) or {}).get("family", "")) == "bb"
        and len((getattr(code, "meta", {}) or {}).get("A", ())) == 3
        and len((getattr(code, "meta", {}) or {}).get("B", ())) == 3
    ):
        return schedule_bb_9tick(code, x_anc0=xa0, z_anc0=za0)

    # Path 1c: Group Lifted Product (Mitten etc.) hook-safe schedule
    if (
        code is not None
        and str((getattr(code, "meta", {}) or {}).get("family", "")) == "group_lifted_product"
    ):
        layers_glp = lp_schedules._round_layers_group_lp(code, xa0, za0, bad_hook=(not interleave))
        hook_info_glp = audit_circuit_hooks(
            layers_glp, n_data, hx_list, hz_list, xa0, za0, total_q, require_pullback=True
        )
        return {
            "source": "group_lp_hook_safe" if interleave else "group_lp_seq",
            "depth_cnots": len(layers_glp),
            "ticks_per_round": len(layers_glp) + 2,
            "round_layers": layers_glp,
            "hook_audit": hook_info_glp,
            "pullback_verified": True,
        }

    # Path 2: General Konig bipartite edge coloring + optional local commutator-exact interleaving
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
        layers, n_data, hx_list, hz_list, xa0, za0, total_q, require_pullback=True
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
