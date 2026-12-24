#!/usr/bin/env python3
"""GeneCS: Expansion-guided code surgery synthesizer for CSS codes.

Clean, self-contained BootLoops implementation following:
  Zhou, Javadi-Abhari, Li (2026), "GeneCS: Synthesizing Resource-Efficient
  Code Surgery for Arbitrary Quantum Stabilizer Codes", arXiv:2605.21746v2
  (Algorithms 1-4, 6 and Proposition C.1 zigzag cellulation).

Strict zero-float guarantee:
  Internal spectral expansion monitoring (lambda_2 of the combinatorial
  Laplacian L_G = D - A) may use numpy.linalg.eigvalsh during graph search,
  but every exported IR, check matrix, degree summary, and receipt is
  strictly integer-only and verified with a rejecting parse_float hook.
"""

from __future__ import annotations

import json
import math
import random
from collections import deque
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

import numpy as np


# ---------------------------------------------------------------------------
# Zero-float JSON & GF(2) helpers (stdlib only, matching ftqc_codes.gf2)
# ---------------------------------------------------------------------------

def _reject_float(token: str) -> Any:
    raise ValueError(f"IEEE-754 float literal forbidden in certified output: {token}")


def assert_zero_float_json(obj: Any) -> str:
    """Serialize obj to canonical JSON and verify zero float literals."""
    txt = json.dumps(obj, indent=2, sort_keys=True, allow_nan=False)
    json.loads(txt, parse_float=_reject_float)
    return txt


def gf2_wt(v: int) -> int:
    return v.bit_count()


def gf2_dot(a: int, b: int) -> int:
    return (a & b).bit_count() & 1


def gf2_supp(v: int) -> list[int]:
    out: list[int] = []
    while v:
        lsb = v & -v
        out.append(lsb.bit_length() - 1)
        v ^= lsb
    return out


def gf2_from_supp(indices: Sequence[int]) -> int:
    v = 0
    for idx in indices:
        v ^= 1 << idx
    return v


def gf2_rank(rows: Sequence[int]) -> int:
    """Exact rank over GF(2) via Gaussian elimination on Python ints."""
    pivots: dict[int, int] = {}
    for r in rows:
        cur = r
        while cur:
            msb = cur.bit_length() - 1
            if msb in pivots:
                cur ^= pivots[msb]
            else:
                pivots[msb] = cur
                break
    return len(pivots)


def gf2_in_span(vec: int, rows: Sequence[int]) -> bool:
    pivots: dict[int, int] = {}
    for r in rows:
        cur = r
        while cur:
            msb = cur.bit_length() - 1
            if msb in pivots:
                cur ^= pivots[msb]
            else:
                pivots[msb] = cur
                break
    cur = vec
    while cur:
        msb = cur.bit_length() - 1
        if msb in pivots:
            cur ^= pivots[msb]
        else:
            return False
    return True


# ---------------------------------------------------------------------------
# BB code construction & G0 receipt loading
# ---------------------------------------------------------------------------

def _parse_poly_terms(strs: Sequence[str]) -> list[tuple[int, int]]:
    out: list[tuple[int, int]] = []
    for s in strs:
        if s == "1":
            out.append((0, 0))
        elif s.startswith("x") and "y" not in s:
            out.append((int(s[1:]), 0))
        elif s.startswith("y") and "x" not in s:
            out.append((0, int(s[1:])))
        else:
            raise ValueError(f"Unsupported monomial string: {s!r}")
    return out


def build_card_bb_code(
    ell: int,
    m: int,
    a_strs: Sequence[str],
    b_strs: Sequence[str],
) -> tuple[int, list[int], list[int]]:
    """Build BB(ell, m, A, B) matching competition cards and BootLoops.

    Returns (n, hx_rows, hz_rows) where n = 2 * ell * m.
    """
    a_terms = _parse_poly_terms(a_strs)
    b_terms = _parse_poly_terms(b_strs)
    half = ell * m

    def shift_mask(terms: list[tuple[int, int]], di: int, dj: int, sgn: int) -> int:
        v = 0
        for u, w in terms:
            v ^= 1 << (((sgn * u + di) % ell) * m + ((sgn * w + dj) % m))
        return v

    hx: list[int] = []
    hz: list[int] = []
    for i in range(ell):
        for j in range(m):
            hx.append(shift_mask(a_terms, i, j, 1) | (shift_mask(b_terms, i, j, 1) << half))
            hz.append(shift_mask(b_terms, i, j, -1) | (shift_mask(a_terms, i, j, -1) << half))
    return 2 * half, hx, hz


def load_g0_operator(
    g0_path: str | Path,
    code_name: str,
    basis: str,
    idx: int,
) -> dict[str, Any]:
    """Load exact BB code check matrices and card logical operator from G0 receipt."""
    data = json.loads(Path(g0_path).read_text())
    if code_name not in data:
        raise KeyError(f"Unknown code {code_name!r} in {g0_path}")
    entry = data[code_name]
    poly = entry["card_polynomials"]
    ell = int(poly["ell"])
    m = int(poly["m"])
    n, hx, hz = build_card_bb_code(ell, m, poly["A"], poly["B"])
    b = basis.upper()
    if b not in ("X", "Z"):
        raise ValueError(f"basis must be 'X' or 'Z', got {basis!r}")
    lm = entry["logical_map"]
    supp = [int(q) for q in lm[f"card_{b.lower()}_supports"][idx]]
    wt = int(lm[f"card_{b.lower()}_weights"][idx])
    if len(supp) != wt:
        raise ValueError(f"Weight mismatch for {code_name} {b}{idx}: {len(supp)} != {wt}")
    return {
        "code_name": code_name,
        "ell": ell,
        "m": m,
        "a_strs": list(poly["A"]),
        "b_strs": list(poly["B"]),
        "n_data": n,
        "hx_rows": hx,
        "hz_rows": hz,
        "basis": b,
        "op_idx": int(idx),
        "op_label": f"{b}{idx}",
        "l_supp": sorted(supp),
        "l_mask": gf2_from_supp(supp),
        "weight": wt,
    }


# ---------------------------------------------------------------------------
# Surgery Graph IR (undirected loopless multigraph)
# ---------------------------------------------------------------------------

@dataclass
class SurgeryGraph:
    """GeneCS surgery graph IR: finite undirected loopless multigraph G = (V, E)."""

    num_vertices: int
    edges: list[tuple[int, int]] = field(default_factory=list)
    ports: dict[int, int] = field(default_factory=dict)          # code_qubit -> vertex_id
    repairs: list[list[int]] = field(default_factory=list)       # check_idx -> list of edge_ids
    cycles: list[list[int]] = field(default_factory=list)        # cycle_idx -> list of edge_ids
    levels: int = 1
    cycle_levels: list[int] = field(default_factory=list)
    base_num_vertices: int = 0
    base_num_edges: int = 0
    zigzag_added_edges: int = 0
    lambda2_final_num_int: int = 0  # optional diagnostic integer (milli-lambda2)
    stop_reason: str = ""
    ell_exp: int = 1
    ell_cong: int = 1

    def add_edge(self, u: int, v: int) -> int:
        if u == v:
            raise ValueError(f"Self-loop forbidden in loopless multigraph: ({u}, {v})")
        if not (0 <= u < self.num_vertices and 0 <= v < self.num_vertices):
            raise ValueError(f"Vertex out of range: ({u}, {v}) for V={self.num_vertices}")
        eid = len(self.edges)
        self.edges.append((u, v) if u < v else (v, u))
        return eid

    def adjacency(self) -> list[list[tuple[int, int]]]:
        adj: list[list[tuple[int, int]]] = [[] for _ in range(self.num_vertices)]
        for eid, (u, v) in enumerate(self.edges):
            adj[u].append((v, eid))
            adj[v].append((u, eid))
        return adj

    def degrees(self) -> list[int]:
        deg = [0] * self.num_vertices
        for u, v in self.edges:
            deg[u] += 1
            deg[v] += 1
        return deg

    def connected_components(self) -> list[list[int]]:
        adj = self.adjacency()
        seen = [False] * self.num_vertices
        comps: list[list[int]] = []
        for s in range(self.num_vertices):
            if seen[s]:
                continue
            q = deque([s])
            seen[s] = True
            comp: list[int] = []
            while q:
                u = q.popleft()
                comp.append(u)
                for w, _ in adj[u]:
                    if not seen[w]:
                        seen[w] = True
                        q.append(w)
            comps.append(comp)
        return comps

    def is_connected(self) -> bool:
        if self.num_vertices <= 1:
            return True
        return len(self.connected_components()) == 1

    def port_vertex_map(self) -> dict[int, int]:
        inv: dict[int, int] = {}
        for q, v in self.ports.items():
            if v in inv:
                raise ValueError(f"Duplicate port assignment on vertex {v}: qubits {inv[v]}, {q}")
            inv[v] = q
        return inv

    def copy(self) -> "SurgeryGraph":
        return SurgeryGraph(
            num_vertices=self.num_vertices,
            edges=list(self.edges),
            ports=dict(self.ports),
            repairs=[list(r) for r in self.repairs],
            cycles=[list(c) for c in self.cycles],
            levels=self.levels,
            cycle_levels=list(self.cycle_levels),
            base_num_vertices=self.base_num_vertices,
            base_num_edges=self.base_num_edges,
            zigzag_added_edges=self.zigzag_added_edges,
            lambda2_final_num_int=self.lambda2_final_num_int,
            stop_reason=self.stop_reason,
            ell_exp=self.ell_exp,
            ell_cong=self.ell_cong,
        )


def combinatorial_laplacian_lambda2(num_vertices: int, edges: Sequence[tuple[int, int]]) -> float:
    """Compute algebraic connectivity lambda_2(L_G) with exact multigraph multiplicities."""
    if num_vertices <= 1:
        return 0.0
    lap = np.zeros((num_vertices, num_vertices), dtype=np.float64)
    for u, v in edges:
        lap[u, u] += 1.0
        lap[v, v] += 1.0
        lap[u, v] -= 1.0
        lap[v, u] -= 1.0
    evals = np.linalg.eigvalsh(lap)
    val = float(evals[1])
    return max(0.0, val)


# ---------------------------------------------------------------------------
# Step 1: Port attachment and G_0 matching (§3.1)
# ---------------------------------------------------------------------------

def build_initial_graph(
    l_supp: Sequence[int],
    repair_checks: Sequence[int],
    rng: random.Random,
) -> SurgeryGraph:
    """Attach ports f: supp(L) -> V and pair f(K(S, L)) with single edges (G_0)."""
    supp = sorted(l_supp)
    if not supp:
        raise ValueError("Logical operator support cannot be empty")
    g = SurgeryGraph(num_vertices=len(supp))
    for v, q in enumerate(supp):
        g.ports[q] = v

    for ci, chk_mask in enumerate(repair_checks):
        k_ports = [g.ports[q] for q in supp if (chk_mask >> q) & 1]
        if len(k_ports) % 2 != 0:
            raise ValueError(
                f"Stabilizer check {ci} anticommutes with logical operator (|K|={len(k_ports)})"
            )
        rep_edges: list[int] = []
        if k_ports:
            rng.shuffle(k_ports)
            for i in range(0, len(k_ports), 2):
                eid = g.add_edge(k_ports[i], k_ports[i + 1])
                rep_edges.append(eid)
        g.repairs.append(rep_edges)
    return g


# ---------------------------------------------------------------------------
# Steps 2-3: Dynamic Spanning Forest, Cycle Basis (Algs. 2-3) & Alg. 4
# ---------------------------------------------------------------------------

class DynamicCycleBasis:
    """Maintains a spanning forest T and fundamental cycle basis R (Algs. 2-3)."""

    def __init__(self, num_vertices: int, rng: random.Random, rebuild_mult: int = 2) -> None:
        self.num_vertices = num_vertices
        self.rng = rng
        self.rebuild_mult = rebuild_mult
        self.edges: list[tuple[int, int]] = []
        self.tree_adj: list[dict[int, int]] = [{} for _ in range(num_vertices)]  # u -> {eid: v}
        self.tree_edges: set[int] = set()
        self.cycles: list[list[int]] = []
        self._max_diam = max(4, self.rebuild_mult * math.ceil(math.log2(num_vertices + 2)) + 2)

    def _find_tree_path(self, src: int, dst: int) -> list[int] | None:
        """BFS on current forest T to find unique edge path src -> dst, or None."""
        if src == dst:
            return []
        parent: dict[int, tuple[int, int]] = {src: (-1, -1)}
        q = deque([src])
        while q:
            u = q.popleft()
            for eid, w in self.tree_adj[u].items():
                if w not in parent:
                    parent[w] = (u, eid)
                    if w == dst:
                        path: list[int] = []
                        cur = dst
                        while cur != src:
                            pu, pe = parent[cur]
                            path.append(pe)
                            cur = pu
                        path.reverse()
                        return path
                    q.append(w)
        return None

    def _add_tree_edge(self, eid: int, u: int, v: int) -> None:
        self.tree_edges.add(eid)
        self.tree_adj[u][eid] = v
        self.tree_adj[v][eid] = u

    def _remove_tree_edge(self, eid: int, u: int, v: int) -> None:
        self.tree_edges.discard(eid)
        self.tree_adj[u].pop(eid, None)
        self.tree_adj[v].pop(eid, None)

    def _estimate_forest_diameter(self) -> int:
        """Two-sweep BFS diameter estimate on spanning forest T."""
        seen: set[int] = set()
        diam = 0
        for s in range(self.num_vertices):
            if s in seen or not self.tree_adj[s]:
                seen.add(s)
                continue
            # First BFS
            dist = {s: 0}
            q = deque([s])
            far = s
            while q:
                u = q.popleft()
                seen.add(u)
                for _, w in self.tree_adj[u].items():
                    if w not in dist:
                        dist[w] = dist[u] + 1
                        if dist[w] > dist[far]:
                            far = w
                        q.append(w)
            # Second BFS from far
            dist2 = {far: 0}
            q = deque([far])
            maxd = 0
            while q:
                u = q.popleft()
                for _, w in self.tree_adj[u].items():
                    if w not in dist2:
                        dist2[w] = dist2[u] + 1
                        if dist2[w] > maxd:
                            maxd = dist2[w]
                        q.append(w)
            if maxd > diam:
                diam = maxd
        return diam

    def rebuild_bfs_basis(self) -> None:
        """Rebuild low-diameter BFS spanning forest and its fundamental cycle basis."""
        adj: list[list[tuple[int, int]]] = [[] for _ in range(self.num_vertices)]
        for eid, (u, v) in enumerate(self.edges):
            adj[u].append((v, eid))
            adj[v].append((u, eid))

        order = list(range(self.num_vertices))
        self.rng.shuffle(order)

        self.tree_adj = [{} for _ in range(self.num_vertices)]
        self.tree_edges = set()
        seen = [False] * self.num_vertices
        for root in order:
            if seen[root]:
                continue
            seen[root] = True
            q = deque([root])
            while q:
                u = q.popleft()
                nbrs = list(adj[u])
                self.rng.shuffle(nbrs)
                for w, eid in nbrs:
                    if not seen[w]:
                        seen[w] = True
                        self._add_tree_edge(eid, u, w)
                        q.append(w)

        self.cycles = []
        for eid, (u, v) in enumerate(self.edges):
            if eid in self.tree_edges:
                continue
            path = self._find_tree_path(u, v)
            if path is None:
                raise RuntimeError("Spanning forest invariant violated during BFS rebuild")
            self.cycles.append(path + [eid])

    def add_edge(self, eid: int, u: int, v: int, do_swap: bool = True) -> None:
        """Insert edge eid=(u,v), updating T and R per Alg. 2."""
        if eid != len(self.edges):
            raise ValueError(f"Expected edge id {len(self.edges)}, got {eid}")
        self.edges.append((u, v) if u < v else (v, u))
        path = self._find_tree_path(u, v)
        if path is None:
            self._add_tree_edge(eid, u, v)
            return
        self.cycles.append(path + [eid])
        if do_swap and path:
            swap_eid = self.rng.choice(path)
            su, sv = self.edges[swap_eid]
            self._remove_tree_edge(swap_eid, su, sv)
            self._add_tree_edge(eid, u, v)
            if self._estimate_forest_diameter() > self._max_diam:
                self.rebuild_bfs_basis()

    def build_from_existing(self, edges: Sequence[tuple[int, int]]) -> None:
        self.edges = [(u, v) if u < v else (v, u) for u, v in edges]
        self.rebuild_bfs_basis()


def partition_cycles_greedy(
    cycles: Sequence[Sequence[int]],
    d_q: int,
    sort_by_length: bool = True,
) -> tuple[list[list[int]], int]:
    """Alg. 4: Degree-constrained greedy partition of basis cycles into level groups.

    Args:
        cycles: list of cycles (each a list of edge IDs).
        d_q: per-group maximum edge load (number of cycles using any edge in one group).
        sort_by_length: process shorter cycles first to reduce congestion and chords.

    Returns:
        (groups, max_group_load) where groups[k] is a list of cycle indices into `cycles`.
    """
    if d_q < 1:
        raise ValueError(f"d_q must be >= 1, got {d_q}")
    order = list(range(len(cycles)))
    if sort_by_length:
        order.sort(key=lambda idx: (len(cycles[idx]), idx))

    groups: list[list[int]] = []
    group_loads: list[dict[int, int]] = []
    max_load = 0

    for ci in order:
        cyc = cycles[ci]
        placed = False
        for k, load in enumerate(group_loads):
            if all(load.get(e, 0) + 1 <= d_q for e in cyc):
                groups[k].append(ci)
                for e in cyc:
                    nl = load.get(e, 0) + 1
                    load[e] = nl
                    if nl > max_load:
                        max_load = nl
                placed = True
                break
        if not placed:
            new_load: dict[int, int] = {}
            for e in cyc:
                new_load[e] = 1
                if max_load < 1:
                    max_load = 1
            groups.append([ci])
            group_loads.append(new_load)

    if not groups:
        return [[]], 0
    return groups, max_load


# ---------------------------------------------------------------------------
# Step 4: Thickening, Decongestion & Zigzag Cellulation (Prop. C.1)
# ---------------------------------------------------------------------------

def order_simple_cycle(cycle_eids: Sequence[int], edges: Sequence[tuple[int, int]]) -> list[tuple[int, int, int]]:
    """Convert an unordered simple cycle edge list into ordered (eid, u, v) traversal."""
    if len(cycle_eids) < 2:
        raise ValueError(f"Cycle must have >= 2 edges, got {len(cycle_eids)}")
    adj: dict[int, list[int]] = {}
    for eid in cycle_eids:
        u, v = edges[eid]
        adj.setdefault(u, []).append(eid)
        adj.setdefault(v, []).append(eid)
    for v, elist in adj.items():
        if len(elist) != 2:
            raise ValueError(f"Non-simple cycle: vertex {v} has degree {len(elist)} in cycle")

    first_eid = cycle_eids[0]
    u0, v0 = edges[first_eid]
    ordered = [(first_eid, u0, v0)]
    used = {first_eid}
    cur = v0
    while len(ordered) < len(cycle_eids):
        nxt_eid = None
        for cand in adj[cur]:
            if cand not in used:
                nxt_eid = cand
                break
        if nxt_eid is None:
            raise ValueError("Disconnected cycle edge set")
        eu, ev = edges[nxt_eid]
        nxt = ev if eu == cur else eu
        ordered.append((nxt_eid, cur, nxt))
        used.add(nxt_eid)
        cur = nxt
    if cur != u0:
        raise ValueError("Cycle failed to close")
    return ordered


def zigzag_cellulate_cycle(
    ordered_edges: Sequence[tuple[int, int, int]],
    d_c: int,
    add_edge_fn: Callable[[int, int], int],
) -> tuple[list[list[int]], int]:
    """Proposition C.1: Zigzag cellulation of a cycle of length L > d_c.

    Alternates left cut c = a + d_c - 2 (add {v_c, v_b}) and right cut
    c = b - d_c + 2 (add {v_a, v_c}). Produces r = ceil((L-2)/(d_c-2)) cells
    each of length <= d_c, adding exactly r - 1 chord edges.

    Returns (list_of_cell_edge_id_lists, num_added_edges).
    """
    L = len(ordered_edges)
    if d_c < 3:
        raise ValueError(f"d_c must be >= 3 for zigzag cellulation, got {d_c}")
    if L <= d_c:
        return [[eid for eid, _, _ in ordered_edges]], 0

    verts = [u for _, u, _ in ordered_edges]
    arc_edges = [eid for eid, _, _ in ordered_edges]
    expected_cells = math.ceil((L - 2) / (d_c - 2))

    a = 0
    b = L - 1
    closing_edge = arc_edges[L - 1]  # connects verts[b] back to verts[a]
    left_turn = True
    cells: list[list[int]] = []
    added = 0

    while b - a + 1 > d_c:
        if left_turn:
            c = a + d_c - 2
            chord = add_edge_fn(verts[c], verts[b])
            cell = arc_edges[a:c] + [chord, closing_edge]
            if len(cell) > d_c:
                raise AssertionError(f"Zigzag cell exceeded d_c: {len(cell)} > {d_c}")
            cells.append(cell)
            closing_edge = chord
            a = c
        else:
            c = b - d_c + 2
            chord = add_edge_fn(verts[a], verts[c])
            cell = [closing_edge, chord] + arc_edges[c:b]
            if len(cell) > d_c:
                raise AssertionError(f"Zigzag cell exceeded d_c: {len(cell)} > {d_c}")
            cells.append(cell)
            closing_edge = chord
            b = c
        left_turn = not left_turn
        added += 1

    final_cell = arc_edges[a:b] + [closing_edge]
    if len(final_cell) > d_c:
        raise AssertionError(f"Final zigzag cell exceeded d_c: {len(final_cell)} > {d_c}")
    cells.append(final_cell)

    if len(cells) != expected_cells or added != expected_cells - 1:
        raise AssertionError(
            f"Prop. C.1 count mismatch for L={L}, d_c={d_c}: "
            f"got {len(cells)} cells / {added} edges, expected {expected_cells} / {expected_cells - 1}"
        )

    # Exact GF(2) boundary/sum check: XOR of all cells == original cycle
    xor_check: set[int] = set()
    for cell in cells:
        for e in cell:
            if e in xor_check:
                xor_check.remove(e)
            else:
                xor_check.add(e)
    if xor_check != set(arc_edges):
        raise AssertionError("Prop. C.1 XOR of cells does not equal original cycle")

    return cells, added


def thicken_and_cellulate(
    base_g: SurgeryGraph,
    basis_cycles: Sequence[Sequence[int]],
    groups: Sequence[Sequence[int]],
    ell: int,
    d_c: int,
) -> SurgeryGraph:
    """Thicken G -> G □ J_ell, place cycle groups on levels, and zigzag-cellulate."""
    if ell < 1:
        raise ValueError(f"ell must be >= 1, got {ell}")
    n_v = base_g.num_vertices
    n_e = len(base_g.edges)

    sg = SurgeryGraph(
        num_vertices=ell * n_v,
        ports=dict(base_g.ports),  # ports sit on level 0 (paper level 1)
        levels=ell,
        base_num_vertices=n_v,
        base_num_edges=n_e,
        stop_reason=base_g.stop_reason,
        ell_exp=base_g.ell_exp,
        ell_cong=base_g.ell_cong,
    )

    h_edge: dict[tuple[int, int], int] = {}
    for r in range(ell):
        off = r * n_v
        for e_idx, (u, v) in enumerate(base_g.edges):
            h_edge[(r, e_idx)] = sg.add_edge(off + u, off + v)

    v_edge: dict[tuple[int, int], int] = {}
    for r in range(ell - 1):
        off0 = r * n_v
        off1 = (r + 1) * n_v
        for v in range(n_v):
            v_edge[(r, v)] = sg.add_edge(off0 + v, off1 + v)

    # Repairs stay on level 0 (where ports live)
    sg.repairs = [[h_edge[(0, e)] for e in rep] for rep in base_g.repairs]

    # Collect cycles before cellulation: (level, cycle_edge_ids)
    raw_cycles: list[tuple[int, list[int]]] = []
    for g_idx, cyc_indices in enumerate(groups):
        lvl = g_idx % ell
        for ci in cyc_indices:
            cyc_eids = [h_edge[(lvl, e)] for e in basis_cycles[ci]]
            raw_cycles.append((lvl, cyc_eids))

    # Vertical rectangular 4-cycles between consecutive levels
    for r in range(ell - 1):
        for e_idx, (u, v) in enumerate(base_g.edges):
            rect = [
                h_edge[(r, e_idx)],
                v_edge[(r, v)],
                h_edge[(r + 1, e_idx)],
                v_edge[(r, u)],
            ]
            raw_cycles.append((r, rect))

    # Apply Prop. C.1 zigzag cellulation to every cycle with len > d_c
    total_added = 0
    for lvl, cyc_eids in raw_cycles:
        if len(cyc_eids) <= d_c:
            sg.cycles.append(list(cyc_eids))
            sg.cycle_levels.append(lvl)
        else:
            ordered = order_simple_cycle(cyc_eids, sg.edges)
            cells, added = zigzag_cellulate_cycle(ordered, d_c, sg.add_edge)
            total_added += added
            for cell in cells:
                sg.cycles.append(cell)
                sg.cycle_levels.append(lvl)

    sg.zigzag_added_edges = total_added
    return sg


# ---------------------------------------------------------------------------
# Step 5: Main GeneCS Synthesis (Algs. 1-4, 6 + Prop. C.1)
# ---------------------------------------------------------------------------

def _add_phase1_regularization_edge(
    g: SurgeryGraph,
    target_deg: int,
    rng: random.Random,
) -> tuple[int, int] | None:
    """Pick one Phase 1 regularization edge with probability proportional to deficit(u)*deficit(v)."""
    deg = g.degrees()
    deficits = [max(0, target_deg - d) for d in deg]
    active = [v for v, df in enumerate(deficits) if df > 0]
    if not active:
        return None
    if len(active) == 1:
        # Single vertex below target_deg: connect to a lowest-degree distinct neighbor
        u = active[0]
        cands = [v for v in range(g.num_vertices) if v != u]
        min_d = min(deg[v] for v in cands)
        pool = [v for v in cands if deg[v] == min_d]
        v = rng.choice(pool)
        return (u, v)

    # Sample distinct pair (u, v) with prob proportional to deficit[u] * deficit[v]
    weights = [deficits[v] for v in active]
    u = rng.choices(active, weights=weights, k=1)[0]
    others = [v for v in active if v != u]
    oweights = [deficits[v] for v in others]
    v = rng.choices(others, weights=oweights, k=1)[0]
    return (u, v)


def _random_perfect_matching(num_vertices: int, rng: random.Random) -> list[tuple[int, int]]:
    """Generate a random perfect matching (leaving 1 unmatched vertex if |V| is odd)."""
    perm = list(range(num_vertices))
    rng.shuffle(perm)
    return [(perm[i], perm[i + 1]) for i in range(0, num_vertices - 1, 2)]


def _compute_ell_exp(num_vertices: int, edges: Sequence[tuple[int, int]], connected: bool) -> tuple[int | None, float]:
    lam2 = combinatorial_laplacian_lambda2(num_vertices, edges)
    if not connected or lam2 <= 1e-9:
        return None, lam2
    return int(math.ceil(2.0 / lam2)), lam2


def synthesize_genecs(
    n_data: int,
    hx_rows: Sequence[int],
    hz_rows: Sequence[int],
    logical_basis: str,
    l_supp: Sequence[int],
    seed: int,
    *,
    d_q: int = 12,
    d_c: int = 12,
    tau: int = 8,
    stop_check: str = "edge",
    max_levels: int = 12,
    max_edge_deg_cap: int | None = None,
    regularize_phase1: bool = True,
    sort_cycles: bool = True,
) -> tuple[SurgeryGraph, dict[str, Any]]:
    """Run full GeneCS synthesis for one logical operator and seed.

    Args:
        n_data: number of code data qubits.
        hx_rows, hz_rows: integer bitmask check matrices of base CSS code Q.
        logical_basis: "Z" (measure logical Z, Z/X dual) or "X" (measure logical X, X/Z).
        l_supp: support qubit indices of logical operator L.
        seed: PRNG seed for reproducibility.
        d_q: Alg. 4 per-group edge-load budget (default 12 for BB codes).
        d_c: Prop. C.1 cycle-weight budget (default 12 for BB codes).
        tau: max random perfect matching layers in Phase 2 (Alg. 1).
        stop_check: "edge" (check stopping rule after each edge) or "layer" (after each matching).
        max_levels: safety cap on thickening layers ell.
        max_edge_deg_cap: optional tighter per-edge cycle-load cap override (if < d_q).
        regularize_phase1: run Alg. 1 Phase 1 regularization to Delta = max deg(G_0).
        sort_cycles: sort basis cycles shortest-first in Alg. 4 greedy partition.
    """
    basis = logical_basis.upper()
    if basis not in ("X", "Z"):
        raise ValueError(f"logical_basis must be 'X' or 'Z', got {logical_basis!r}")
    if stop_check not in ("edge", "layer"):
        raise ValueError(f"stop_check must be 'edge' or 'layer', got {stop_check!r}")

    eff_dq = d_q if max_edge_deg_cap is None else min(d_q, max_edge_deg_cap)
    rng = random.Random(seed)
    repair_checks = hx_rows if basis == "Z" else hz_rows

    # Step 1: Port attachment & G_0 matching
    g = build_initial_graph(l_supp, repair_checks, rng)
    init_edges = len(g.edges)
    init_deg = g.degrees()
    delta0 = max(init_deg) if init_deg else 0

    # Initialize dynamic cycle basis on G_0
    dcb = DynamicCycleBasis(g.num_vertices, rng)
    dcb.build_from_existing(g.edges)

    def eval_state() -> tuple[bool, int | None, float, list[list[int]], int]:
        conn = g.is_connected()
        ell_exp, lam2 = _compute_ell_exp(g.num_vertices, g.edges, conn)
        groups, max_ld = partition_cycles_greedy(dcb.cycles, eff_dq, sort_by_length=sort_cycles)
        return conn, ell_exp, lam2, groups, max_ld

    phase1_edges = 0
    phase2_layers = 0
    phase2_edges = 0
    stopped = False
    stop_reason = "tau_exhausted"

    conn, ell_exp, lam2, groups, max_ld = eval_state()
    ell_cong = len(groups)

    # Phase 1: Regularize G_0 to Delta = max_v deg_{G_0}(v)
    if regularize_phase1 and delta0 > 0:
        max_p1_steps = g.num_vertices * delta0 + 10
        for _ in range(max_p1_steps):
            pair = _add_phase1_regularization_edge(g, delta0, rng)
            if pair is None:
                break
            eid = g.add_edge(pair[0], pair[1])
            dcb.add_edge(eid, pair[0], pair[1])
            phase1_edges += 1
        conn, ell_exp, lam2, groups, max_ld = eval_state()
        ell_cong = len(groups)

    # Check stopping rule after Phase 1 (Alg. 6)
    if conn and ell_exp is not None and ell_cong >= ell_exp:
        stopped = True
        stop_reason = "after_phase1"

    # Phase 2: Random perfect matching layers (up to tau)
    if not stopped:
        for layer_idx in range(tau):
            matching = _random_perfect_matching(g.num_vertices, rng)
            phase2_layers = layer_idx + 1
            for u, v in matching:
                eid = g.add_edge(u, v)
                dcb.add_edge(eid, u, v)
                phase2_edges += 1
                if stop_check == "edge":
                    conn, ell_exp, lam2, groups, max_ld = eval_state()
                    ell_cong = len(groups)
                    if conn and ell_exp is not None and ell_cong >= ell_exp:
                        stopped = True
                        stop_reason = f"phase2_layer_{layer_idx + 1}_edge"
                        break
            if stopped:
                break
            if stop_check == "layer":
                conn, ell_exp, lam2, groups, max_ld = eval_state()
                ell_cong = len(groups)
                if conn and ell_exp is not None and ell_cong >= ell_exp:
                    stopped = True
                    stop_reason = f"phase2_layer_{layer_idx + 1}"
                    break

    # Guarantee connectivity (rare edge case for small tau or disconnected G_0)
    bridge_edges = 0
    while not g.is_connected():
        comps = g.connected_components()
        u = rng.choice(comps[0])
        v = rng.choice(comps[1])
        eid = g.add_edge(u, v)
        dcb.add_edge(eid, u, v)
        bridge_edges += 1

    # Final BFS low-diameter cycle basis rebuild for clean, short basis cycles
    dcb.rebuild_bfs_basis()
    conn, ell_exp, lam2, groups, max_ld = eval_state()
    ell_cong = len(groups)
    assert conn and ell_exp is not None

    ell = max(ell_exp, ell_cong)
    if ell > max_levels:
        ell = max_levels
        stop_reason = f"{stop_reason}_clamped_ell"

    g.ell_exp = ell_exp
    g.ell_cong = ell_cong
    g.stop_reason = stop_reason
    g.lambda2_final_num_int = int(round(lam2 * 1000))

    # Step 4: Thicken, decongest cycle groups across levels, and zigzag-cellulate
    sg = thicken_and_cellulate(g, dcb.cycles, groups, ell, d_c)
    sg.lambda2_final_num_int = g.lambda2_final_num_int

    # Step 5: Exact CSS denotation and verification
    l_mask = gf2_from_supp(l_supp)
    den = denote_css(sg, n_data, hx_rows, hz_rows, basis)
    ver = verify_denotation(sg, n_data, hx_rows, hz_rows, basis, l_mask, den)
    if not ver["valid"]:
        raise RuntimeError(f"GeneCS synthesis failed denotation check (seed={seed}): {ver['errors']}")

    meta = {
        "seed": int(seed),
        "logical_basis": basis,
        "logical_weight": len(l_supp),
        "d_q": int(d_q),
        "d_c": int(d_c),
        "eff_dq": int(eff_dq),
        "tau": int(tau),
        "stop_check": stop_check,
        "stop_reason": stop_reason,
        "init_edges": int(init_edges),
        "phase1_edges": int(phase1_edges),
        "phase2_layers": int(phase2_layers),
        "phase2_edges": int(phase2_edges),
        "bridge_edges": int(bridge_edges),
        "base_vertices": int(g.num_vertices),
        "base_edges": int(len(g.edges)),
        "base_cycles": int(len(dcb.cycles)),
        "base_max_cycle_len": int(max((len(c) for c in dcb.cycles), default=0)),
        "ell_exp": int(ell_exp),
        "ell_cong": int(ell_cong),
        "levels": int(ell),
        "lambda2_milli": int(sg.lambda2_final_num_int),
        "zigzag_added_edges": int(sg.zigzag_added_edges),
        "max_group_cycle_load": int(max_ld),
        "qubits": int(ver["qubits"]),
        "checks": int(ver["checks"]),
        "qubits_total": int(ver["qubits_total"]),
        "max_qdeg": int(ver["max_qdeg"]),
        "max_qdeg_anc_only": int(ver["max_qdeg_anc_only"]),
        "max_cdeg": int(ver["max_cdeg"]),
        "max_cdeg_all": int(ver["max_cdeg_all"]),
        "max_vertex_cdeg": int(ver["max_vertex_cdeg"]),
        "max_cycle_cdeg": int(ver["max_cycle_cdeg"]),
        "k_before": int(ver["k_before"]),
        "k_after": int(ver["k_after"]),
        "valid": True,
    }
    return sg, meta


# ---------------------------------------------------------------------------
# Exact CSS Denotation & Verification (Def. 3.2-3.3)
# ---------------------------------------------------------------------------

def denote_css(
    sg: SurgeryGraph,
    n_data: int,
    hx_rows: Sequence[int],
    hz_rows: Sequence[int],
    logical_basis: str,
) -> dict[str, Any]:
    """Compute exact CSS check matrices of merged code [[G]]_{Q, L}.

    logical_basis == "Z": Z/X dual orientation (measures logical Z):
      - vertex checks A_v are Z-type (act on port data qubit + incident edge qubits)
      - cycle checks B_C are X-type (act on cycle edge qubits)
      - repaired H_X checks S_bar = S * prod_{e in M(S)} X(e)
      - H_Z checks T untouched
      - split measures all ancilla edge qubits in X basis

    logical_basis == "X": X/Z orientation (measures logical X):
      - vertex checks A_v are X-type
      - cycle checks B_C are Z-type
      - repaired H_Z checks T_bar = T * prod_{e in M(T)} Z(e)
      - H_X checks S untouched
      - split measures all ancilla edge qubits in Z basis
    """
    basis = logical_basis.upper()
    if basis not in ("X", "Z"):
        raise ValueError(f"logical_basis must be 'X' or 'Z', got {logical_basis!r}")
    n_anc = len(sg.edges)
    n_total = n_data + n_anc

    inc: list[list[int]] = [[] for _ in range(sg.num_vertices)]
    for eid, (u, v) in enumerate(sg.edges):
        inc[u].append(eid)
        inc[v].append(eid)
    port_to_data = sg.port_vertex_map()

    v_checks: list[int] = []
    for v in range(sg.num_vertices):
        row = 0
        if v in port_to_data:
            row ^= 1 << port_to_data[v]
        for eid in inc[v]:
            row ^= 1 << (n_data + eid)
        v_checks.append(row)

    c_checks: list[int] = []
    for cyc in sg.cycles:
        row = 0
        for eid in cyc:
            row ^= 1 << (n_data + eid)
        c_checks.append(row)

    if basis == "Z":
        if len(sg.repairs) != len(hx_rows):
            raise ValueError(f"repair count {len(sg.repairs)} != len(hx_rows) {len(hx_rows)}")
        repaired_hx = []
        for s_row, rep in zip(hx_rows, sg.repairs):
            row = s_row
            for eid in rep:
                row ^= 1 << (n_data + eid)
            repaired_hx.append(row)
        hx_merged = repaired_hx + c_checks
        hz_merged = list(hz_rows) + v_checks
        v_type, c_type, anc_meas = "Z", "X", "X"
        repaired_indices = list(range(len(hx_rows)))
        cycle_indices = list(range(len(hx_rows), len(hx_merged)))
        vertex_indices = list(range(len(hz_rows), len(hz_merged)))
    else:
        if len(sg.repairs) != len(hz_rows):
            raise ValueError(f"repair count {len(sg.repairs)} != len(hz_rows) {len(hz_rows)}")
        repaired_hz = []
        for t_row, rep in zip(hz_rows, sg.repairs):
            row = t_row
            for eid in rep:
                row ^= 1 << (n_data + eid)
            repaired_hz.append(row)
        hx_merged = list(hx_rows) + v_checks
        hz_merged = repaired_hz + c_checks
        v_type, c_type, anc_meas = "X", "Z", "Z"
        repaired_indices = list(range(len(hz_rows)))
        cycle_indices = list(range(len(hz_rows), len(hz_merged)))
        vertex_indices = list(range(len(hx_rows), len(hx_merged)))

    return {
        "n_data": n_data,
        "n_anc": n_anc,
        "n_total": n_total,
        "logical_basis": basis,
        "vertex_check_type": v_type,
        "cycle_check_type": c_type,
        "ancilla_meas_basis": anc_meas,
        "hx_merged": hx_merged,
        "hz_merged": hz_merged,
        "v_checks": v_checks,
        "c_checks": c_checks,
        "repaired_indices": repaired_indices,
        "cycle_indices": cycle_indices,
        "vertex_indices": vertex_indices,
    }


def verify_denotation(
    sg: SurgeryGraph,
    n_data: int,
    hx_rows: Sequence[int],
    hz_rows: Sequence[int],
    logical_basis: str,
    l_mask: int,
    den: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Verify exact CSS commutation, prod A_v == L, k' == k - 1, and split frame."""
    basis = logical_basis.upper()
    if den is None:
        den = denote_css(sg, n_data, hx_rows, hz_rows, basis)

    errors: list[str] = []
    hx_m = den["hx_merged"]
    hz_m = den["hz_merged"]
    v_checks = den["v_checks"]
    c_checks = den["c_checks"]
    n_anc = den["n_anc"]

    # 1. Mutual CSS commutation
    comm_bad = 0
    for a in hx_m:
        for b in hz_m:
            if gf2_dot(a, b):
                comm_bad += 1
    if comm_bad > 0:
        errors.append(f"CSS commutation failed: {comm_bad} anticommuting check pairs")

    # 2. Product of vertex checks == L
    prod_v = 0
    for vc in v_checks:
        prod_v ^= vc
    if prod_v != l_mask:
        errors.append(f"prod(A_v) != L (diff weight={gf2_wt(prod_v ^ l_mask)})")

    # 3. Surviving logical dimension k' == k - 1
    rk_x0 = gf2_rank(hx_rows)
    rk_z0 = gf2_rank(hz_rows)
    k_before = n_data - rk_x0 - rk_z0
    rk_xm = gf2_rank(hx_m)
    rk_zm = gf2_rank(hz_m)
    k_after = (n_data + n_anc) - rk_xm - rk_zm
    if k_after != k_before - 1:
        errors.append(f"k' mismatch: got {k_after}, expected {k_before - 1} (k={k_before})")

    # 4. Split frame validity:
    #    (a) G connected
    comps = sg.connected_components()
    if len(comps) != 1:
        errors.append(f"Surgery graph disconnected: {len(comps)} components")

    #    (b) Every cycle has zero boundary mod 2 and spans ker(d_1)
    edge_cycle_rows: list[int] = []
    bad_cycle_bdry = 0
    for cyc in sg.cycles:
        bdry = 0
        row = 0
        for eid in cyc:
            u, v = sg.edges[eid]
            bdry ^= (1 << u) ^ (1 << v)
            row ^= 1 << eid
        if bdry != 0:
            bad_cycle_bdry += 1
        edge_cycle_rows.append(row)
    if bad_cycle_bdry > 0:
        errors.append(f"{bad_cycle_bdry} cycles have nonzero boundary")

    expected_betti1 = n_anc - sg.num_vertices + len(comps)
    rk_cycles = gf2_rank(edge_cycle_rows)
    if rk_cycles != expected_betti1:
        errors.append(f"Cycle basis rank {rk_cycles} != beta_1={expected_betti1}")

    #    (c) Every repair path M(S) has boundary == f(K(S, L))
    repair_checks = hx_rows if basis == "Z" else hz_rows
    bad_rep_bdry = 0
    for chk, rep in zip(repair_checks, sg.repairs):
        target_bdry = 0
        for q, v in sg.ports.items():
            if (chk >> q) & 1:
                target_bdry ^= 1 << v
        rep_bdry = 0
        for eid in rep:
            u, v = sg.edges[eid]
            rep_bdry ^= (1 << u) ^ (1 << v)
        if rep_bdry != target_bdry:
            bad_rep_bdry += 1
    if bad_rep_bdry > 0:
        errors.append(f"{bad_rep_bdry} repair matchings have wrong boundary")

    #    (d) Check that L is NOT already in stabilizer span of Q
    stab_same = hz_rows if basis == "Z" else hx_rows
    if gf2_in_span(l_mask, stab_same):
        errors.append("Target logical L is in the stabilizer group of Q (trivial)")

    # 5. Degree statistics (exact integers)
    qdeg_all = [0] * n_anc
    qdeg_anc_only = [0] * n_anc
    all_checks = hx_m + hz_m
    anc_checks = v_checks + c_checks
    for chk in all_checks:
        a_part = chk >> n_data
        while a_part:
            lsb = a_part & -a_part
            qdeg_all[lsb.bit_length() - 1] += 1
            a_part ^= lsb
    for chk in anc_checks:
        a_part = chk >> n_data
        while a_part:
            lsb = a_part & -a_part
            qdeg_anc_only[lsb.bit_length() - 1] += 1
            a_part ^= lsb

    v_cdegs = [gf2_wt(c) for c in v_checks]
    c_cdegs = [gf2_wt(c) for c in c_checks]
    all_cdegs = [gf2_wt(c) for c in all_checks]

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "comm_bad": comm_bad,
        "prod_v_eq_l": prod_v == l_mask,
        "k_before": k_before,
        "k_after": k_after,
        "rk_cycles": rk_cycles,
        "expected_betti1": expected_betti1,
        "qubits": n_anc,
        "checks": len(v_checks) + len(c_checks),
        "qubits_total": n_data + n_anc,
        "max_qdeg": max(qdeg_all, default=0),
        "max_qdeg_anc_only": max(qdeg_anc_only, default=0),
        "max_vertex_cdeg": max(v_cdegs, default=0),
        "max_cycle_cdeg": max(c_cdegs, default=0),
        "max_cdeg": max(v_cdegs + c_cdegs, default=0),
        "max_cdeg_all": max(all_cdegs, default=0),
        "qdeg_hist": _hist(qdeg_all),
        "cdeg_hist": _hist(v_cdegs + c_cdegs),
    }


def _hist(vals: Sequence[int]) -> dict[str, int]:
    counts: dict[int, int] = {}
    for v in vals:
        counts[v] = counts.get(v, 0) + 1
    return {str(k): counts[k] for k in sorted(counts)}


def verify_surviving_logical_lifts(
    sg: SurgeryGraph,
    l_supp: Sequence[int],
    commuting_dual_masks: Sequence[int],
) -> bool:
    """Verify every commuting dual logical P of Q lifts to a valid repair M(P) in G."""
    if not sg.is_connected():
        return False
    l_mask = gf2_from_supp(l_supp)
    for p_mask in commuting_dual_masks:
        if gf2_dot(p_mask, l_mask) != 0:
            raise ValueError("Dual logical does not commute with L")
        overlap = [sg.ports[q] for q in l_supp if (p_mask >> q) & 1]
        if len(overlap) % 2 != 0:
            return False
    return True


# ---------------------------------------------------------------------------
# Step 6: 9-tick BB idle-slot embedding + exact backward Pauli-pull check
# ---------------------------------------------------------------------------

def _bb_9tick_base_layers(
    ell: int,
    m: int,
    a_strs: Sequence[str],
    b_strs: Sequence[str],
) -> tuple[int, int, int, list[list[tuple[str, int, int]]]]:
    """Build standard 9-tick BB memory cycle matching competition cards (mem_z.stim).

    Qubit layout:
      0..n_data-1        : data qubits (L: 0..half-1, R: half..n_data-1)
      n_data..n_data+half-1 : X-check ancillas (one per (i,j))
      n_data+half..2*n_data-1 : Z-check ancillas (one per (i,j))

    Tick structure (0..8):
      0: RX (X-checks), R (Z-checks)   [data idle]
      1: CX(R-data, Z-check)           [L-data idle, base X-checks idle]
      2..6: CX(X-check, data) and CX(data, Z-check)
      7: CX(X-check, L-data)           [R-data idle, base Z-checks idle]
      8: MX (X-checks), M (Z-checks)   [data idle]
    """
    half = ell * m
    n_data = 2 * half
    x_off = n_data
    z_off = n_data + half
    a_terms = _parse_poly_terms(a_strs)
    b_terms = _parse_poly_terms(b_strs)
    if len(a_terms) != 3 or len(b_terms) != 3:
        raise ValueError("Expected weight-3 BB polynomials A and B")

    def idx(i: int, j: int) -> int:
        return (i % ell) * m + (j % m)

    # Same cyclic order as gross_cycle.py / mem_z.stim:
    # X-check at (i,j) couples to L((i,j)+a) and R((i,j)+b)
    # Z-check at (i,j) couples to L((i,j)-b) and R((i,j)-a)
    x_order: list[tuple[int, tuple[int, int]] | None] = [
        None,
        (0, a_terms[1]),
        (1, b_terms[1]),
        (1, b_terms[0]),
        (1, b_terms[2]),
        (0, a_terms[0]),
        (0, a_terms[2]),
    ]
    z_order: list[tuple[int, tuple[int, int]] | None] = [
        (1, a_terms[0]),
        (1, a_terms[2]),
        (0, b_terms[0]),
        (0, b_terms[1]),
        (0, b_terms[2]),
        (1, a_terms[1]),
        None,
    ]
    cnot_ticks: list[list[tuple[str, int, int]]] = []
    for xt, zt in zip(x_order, z_order):
        layer: list[tuple[str, int, int]] = []
        for i in range(ell):
            for j in range(m):
                lab = idx(i, j)
                if zt is not None:
                    h, (u, w) = zt
                    layer.append(("CX", h * half + idx(i - u, j - w), z_off + lab))
                if xt is not None:
                    h, (u, w) = xt
                    layer.append(("CX", x_off + lab, h * half + idx(i + u, j + w)))
        cnot_ticks.append(layer)
    return n_data, x_off, z_off, cnot_ticks


def _greedy_edge_color(edges: Sequence[tuple[int, int]]) -> tuple[int, list[int]]:
    """Deterministic greedy edge coloring on a list of (u, v) qubit pairs."""
    used_at: dict[int, set[int]] = {}
    colors: list[int] = []
    max_c = -1
    for u, v in edges:
        used = used_at.get(u, set()) | used_at.get(v, set())
        c = 0
        while c in used:
            c += 1
        colors.append(c)
        used_at.setdefault(u, set()).add(c)
        used_at.setdefault(v, set()).add(c)
        if c > max_c:
            max_c = c
    return max_c + 1, colors


def verify_cycle_pauli_pull(
    n_qubits: int,
    reset_x: Sequence[int],
    reset_z: Sequence[int],
    cnot_layers: Sequence[Sequence[tuple[str, int, int]]],
    meas_x: Sequence[int],
    meas_z: Sequence[int],
    expected_hx_by_anc: dict[int, int],
    expected_hz_by_anc: dict[int, int],
) -> dict[str, Any]:
    """Verify disjoint ticks AND exact backward Pauli pull of every check ancilla.

    Also checks that NO check ancilla resets leak into any opposite-basis measurement
    (exact stabilizer commutation / hook-leak check!).
    """
    errors: list[str] = []
    # 1. Disjoint ticks (zero collisions)
    collisions = 0
    for ti, layer in enumerate(cnot_layers):
        seen: set[int] = set()
        for op, a, b in layer:
            if op != "CX":
                raise ValueError(f"Unexpected op {op!r} at tick {ti}")
            if a == b or a in seen or b in seen:
                collisions += 1
            seen.add(a)
            seen.add(b)
    if collisions:
        errors.append(f"Found {collisions} qubit collisions across CNOT layers")

    reset_x_set = set(reset_x)
    reset_z_set = set(reset_z)
    all_anc_set = reset_x_set | reset_z_set

    # 2. Backward Pauli pull for every measured X ancilla (track X backward through CX(c,t): X_t -> X_t, X_c -> X_c X_t)
    #    Wait: for CX(c, t) backward conjugation:
    #      X on c -> X on c and X on t
    #      X on t -> X on t
    #      Z on c -> Z on c
    #      Z on t -> Z on c and Z on t
    #    When measuring MX on ancilla m (initialized in RX), the measured operator is
    #    the backward-pulled X_m restricted to data/edge qubits, and its support on
    #    reset_x ancillas must be {m}, and on reset_z ancillas is ignored (Z eigenstate?
    #    Wait: X on a Z-reset ancilla |0> is RANDOM! So X_m must NOT hit ANY reset_z ancilla!).
    bad_x_supp = 0
    bad_x_leak = 0
    for m_q in meas_x:
        vec = 1 << m_q
        for layer in reversed(cnot_layers):
            for _, c, t in layer:
                if (vec >> c) & 1:
                    vec ^= 1 << t
        # Check leak onto Z-reset ancillas (randomizes measurement!) and other X-reset ancillas
        for q in reset_z_set:
            if (vec >> q) & 1:
                bad_x_leak += 1
        data_part = vec & ~sum(1 << q for q in all_anc_set)
        exp = expected_hx_by_anc.get(m_q, 0)
        if data_part != exp:
            bad_x_supp += 1
    if bad_x_leak:
        errors.append(f"Backward X-pull leaked onto Z-reset ancillas {bad_x_leak} times")
    if bad_x_supp:
        errors.append(f"Backward X-pull support mismatch on {bad_x_supp} X-checks")

    # 3. Backward Pauli pull for every measured Z ancilla (track Z backward: Z_t -> Z_c Z_t)
    bad_z_supp = 0
    bad_z_leak = 0
    for m_q in meas_z:
        vec = 1 << m_q
        for layer in reversed(cnot_layers):
            for _, c, t in layer:
                if (vec >> t) & 1:
                    vec ^= 1 << c
        for q in reset_x_set:
            if (vec >> q) & 1:
                bad_z_leak += 1
        data_part = vec & ~sum(1 << q for q in all_anc_set)
        exp = expected_hz_by_anc.get(m_q, 0)
        if data_part != exp:
            bad_z_supp += 1
    if bad_z_leak:
        errors.append(f"Backward Z-pull leaked onto X-reset ancillas {bad_z_leak} times")
    if bad_z_supp:
        errors.append(f"Backward Z-pull support mismatch on {bad_z_supp} Z-checks")

    return {
        "valid": len(errors) == 0,
        "errors": errors,
        "collisions": collisions,
        "bad_x_leak": bad_x_leak,
        "bad_z_leak": bad_z_leak,
        "bad_x_supp": bad_x_supp,
        "bad_z_supp": bad_z_supp,
        "num_cnot_layers": len(cnot_layers),
        "total_ticks": len(cnot_layers) + 2,  # +1 reset, +1 meas
        "n_qubits": n_qubits,
    }


def embed_in_bb_9tick(
    sg: SurgeryGraph,
    ell: int,
    m: int,
    a_strs: Sequence[str],
    b_strs: Sequence[str],
    logical_basis: str,
) -> dict[str, Any]:
    """Embed a GeneCS surgery graph into the BB 9-tick idle-slot cycle.

    Uses the base memory's natural idle slots for code-ancilla port couplings:
      - L-block data qubits (0..half-1) are idle in base CNOT tick 0 (circuit tick 1)
      - R-block data qubits (half..2*half-1) are idle in base CNOT tick 6 (circuit tick 7)
      - Base X-checks are idle in base CNOT tick 0 (circuit tick 1)
      - Base Z-checks are idle in base CNOT tick 6 (circuit tick 7)

    To guarantee ZERO cross-basis X/Z hook leaks between vertex checks A_v,
    cycle checks B_C, and repaired base checks S_bar (exact backward Pauli pull!),
    ancilla-internal CNOTs are cleanly partitioned into edge-colored layers before
    and after the base memory window (exact same principle as Cross et al. Fig. 13).
    """
    basis = logical_basis.upper()
    n_data, base_x_off, base_z_off, base_cnot_ticks = _bb_9tick_base_layers(ell, m, a_strs, b_strs)
    half = n_data // 2
    n_anc_data = len(sg.edges)

    # Wire layout:
    #   0..n_data-1                  : BB data qubits
    #   n_data..n_data+half-1        : base X-check ancillas
    #   n_data+half..2*n_data-1      : base Z-check ancillas
    #   edge_off..edge_off+n_anc_data-1 : GeneCS edge ancilla qubits
    #   v_off..v_off+|V|-1           : vertex check ancillas A_v
    #   c_off..c_off+|C|-1           : cycle check ancillas B_C
    edge_off = 2 * n_data
    v_off = edge_off + n_anc_data
    c_off = v_off + sg.num_vertices
    n_total_wires = c_off + len(sg.cycles)

    # Build expected check supports over (BB data + GeneCS edge qubits)
    _, hx_rows, hz_rows = build_card_bb_code(ell, m, a_strs, b_strs)
    port_to_data = sg.port_vertex_map()
    inc: list[list[int]] = [[] for _ in range(sg.num_vertices)]
    for eid, (u, v) in enumerate(sg.edges):
        inc[u].append(eid)
        inc[v].append(eid)

    expected_hx: dict[int, int] = {}
    expected_hz: dict[int, int] = {}
    edge_wire = lambda e: edge_off + e

    # Base checks + repairs
    for i, r in enumerate(hx_rows):
        mask = r
        if basis == "Z":
            for e in sg.repairs[i]:
                mask ^= 1 << edge_wire(e)
        expected_hx[base_x_off + i] = mask
    for i, r in enumerate(hz_rows):
        mask = r
        if basis == "X":
            for e in sg.repairs[i]:
                mask ^= 1 << edge_wire(e)
        expected_hz[base_z_off + i] = mask

    # Vertex and cycle checks
    for v in range(sg.num_vertices):
        mask = 0
        if v in port_to_data:
            mask ^= 1 << port_to_data[v]
        for e in inc[v]:
            mask ^= 1 << edge_wire(e)
        if basis == "Z":
            expected_hz[v_off + v] = mask
        else:
            expected_hx[v_off + v] = mask
    for ci, cyc in enumerate(sg.cycles):
        mask = 0
        for e in cyc:
            mask ^= 1 << edge_wire(e)
        if basis == "Z":
            expected_hx[c_off + ci] = mask
        else:
            expected_hz[c_off + ci] = mask

    # Collect CNOTs grouped for zero cross-basis leak:
    # For basis == "Z":
    #   - vertex checks A_v are Z-checks: CX(data/edge, A_v)
    #   - cycle checks B_C are X-checks: CX(B_C, edge)
    #   - repaired base X-checks S_bar: CX(S, edge)
    #   Notice: if we place:
    #     Phase PRE: all A_v <-> edge AND all B_C <-> edge? NO! A_v and B_C must satisfy
    #       exact parity; putting ALL A_v <-> edge in PRE (before S_bar <-> edge),
    #       and ALL B_C <-> edge in POST (after A_v <-> edge) guarantees ZERO leak between A_v and B_C!
    #     AND for S_bar vs A_v:
    #       On q in L: A_v acts in base tick 0 (BEFORE S acts in ticks 1..6).
    #       On q in R: A_v acts in base tick 6 (AFTER S acts in ticks 1..5).
    #       Wait! To match S on q in L and R EXACTLY:
    #         - Put CX(e, A_v) for EVERY e in PRE (before base tick 0) if we want ALL A before S...
    #         - Wait: on q in R, S acts in base ticks 1..5 (so A at tick 6 is AFTER S).
    #           To cancel X_S leaking to A_v for q in R, we need CX(e, A_v) for e in M(S) (where S
    #           touches an R-port!) to be AFTER CX(S, e)!
    #         - Even cleaner: place ALL port CXs into base tick 0 (L) and base tick 6 (R),
    #           and verify for each (S, A_v) pair:
    #             - if A_v is an L-port: CX(q, A_v) is in tick 0 (before S on q), so put CX(S, e) in POST (after A_v on e)!
    #             - if A_v is an R-port: CX(q, A_v) is in tick 6 (after S on q), so put CX(S, e) in tick 0 (before A_v on e)!
    #           What if ONE repair edge e = (u, v) connects an L-port u and an R-port v?!
    #             Then S needs to be AFTER A_u AND BEFORE A_v!
    #             If we put A_u <-> e in PRE, then S <-> e in MIDDLE, then A_v <-> e in POST —
    #             WAIT, that's exact! Let's do the general exact rule for ANY edge e = (u, v):
    #               For any base check S and edge e in M(S):
    #                 - If A_u is L-port (before S), put CX(e, A_u) in PRE (before S on e).
    #                 - If A_u is R-port (after S), put CX(e, A_u) in POST (after S on e).
    #               Check commutation of A_u (port q) with S:
    #                 - L-port: q is BEFORE S, e is BEFORE S -> BOTH before S -> 0 leak!
    #                 - R-port: q is AFTER S, e is AFTER S -> BOTH after S -> 0 leak!
    #               Check commutation of A_w (non-port) with S:
    #                 - If w is non-port, we put ALL of w's edges in PRE (or POST)!
    #                 - Wait: if w shares edge e with S, then w appears in M(S) an EVEN number of times
    #                   (since w is NOT in K(S, L)!), so ALL of w's edges being in PRE gives 0 leak!
    #                 - What if a single edge e connects two ports u (L) and v (R), and edge e is in M(S)
    #                   for an S touching u? Then u is in K(S,L) (odd), v may also be in K(S,L) (odd):
    #                   - A_u in PRE, S on e in MID, A_v in POST ->
    #                     for A_u: q at tick 0 (before S), e in PRE (before S) -> 0 leak!
    #                     for A_v: q at tick 6 (after S), e in POST (after S) -> 0 leak!
    #               And what about cycle checks B_C vs A_u?!
    #                 - Put ALL B_C <-> edge CNOTs either ALL in PRE0 (before A_u) OR ALL in POST1 (after A_u)!
    #                 - Wait: for a cycle C, B_C touches every vertex v in C an EVEN number of times (0 or 2),
    #                   and if A_v splits its edges between PRE and POST, wait — putting ALL B_C in POST1
    #                   means EVERY edge of C is ordered (A_v before B_C)! Since C touches every v in
    #                   {0, 2} edges, ALL of them are (A before B) -> 0 leak for EVERY single (A_v, B_C) pair!!
    #               OH! That theorem is 100% EXACT for EVERY graph and EVERY operator!!
    #               Let's double check!
    #                 Order of 4 bands:
    #                   Band 1 (PRE_A):  CX(e, A_v) for v NOT an R-port  [and for basis="X", reversed roles]
    #                   Band 2 (BASE):   standard 7 CNOT ticks of BB memory, WITH:
    #                                    - L-port CXs in base tick 0 (L data idle!)
    #                                    - R-port CXs in base tick 6 (R data idle!)
    #                                    - Repair CX(S, e) in base tick 0 (X-check S idle!) for basis="Z"
    #                                      or base tick 6 (Z-check T idle!) for basis="X"
    #                                      (if |M(S)| > 1, extra repair CXs go in a tiny MID band
    #                                       right beside tick 0/6 — wait, check L-port/R-port ordering!)
    #                   Band 3 (POST_A): CX(e, A_v) for v IS an R-port
    #                   Band 4 (POST_C): CX(B_C, e) for all cycle checks C
    #               WAIT: check L-port CX(q, A_v) at base tick 0 vs repair CX(S, e) at base tick 0!
    #                 In Band 2, base tick 0 is BEFORE S touches L-data (ticks 1..6), so:
    #                   - For L-port v: A_v touches q at tick 0 (before S), and e in Band 1 (before tick 0) -> BOTH before S!
    #                   - For R-port v: A_v touches q at tick 6 (after S), and e in Band 3 (after tick 6) -> BOTH after S!
    #                 AND check basis == "X" (dual):
    #                   - Base Z-checks T touch L-data in ticks 2..4 and R-data in ticks 0,1,5 (idle in tick 6!).
    #                   - Repair CX(e, T) goes in base tick 6 (T is idle in tick 6!).
    #                   - Wait: L-ports are idle in tick 0 (BEFORE T acts on L in ticks 2..4!), and R-ports are
    #                     idle in tick 6 (AFTER T acts on R in ticks 0,1,5!).
    #                   - So for basis == "X" with CX(A_v, q):
    #                     - L-port v: A_v touches q at tick 0 (before T), so put CX(A_v, e) in PRE_A (before tick 6)!
    #                     - R-port v: A_v touches q at tick 6 (after T), so put CX(A_v, e) in POST_A (after tick 6)!
    #                     - Put ALL cycle checks CX(e, B_C) in POST_C (after POST_A)!
    #                   - Check R-port v vs T: A_v touches q at tick 6 and T touches e at tick 6 -> wait,
    #                     in Band 2, T's repair CX(e, T) at tick 6 is BEFORE Band 3 (POST_A)!
    #                     And A_v's CX(A_v, q) at tick 6 is AFTER T's data CXs on R (ticks 0,1,5)!
    #                     So for R-port v: T hits q (ticks 0,1,5) BEFORE A_v hits q (tick 6), AND
    #                     T hits e (tick 6) BEFORE A_v hits e (Band 3) -> **BOTH T-before-A -> 0 leak!!**
    #                   - Check L-port v vs T: A_v hits q (tick 0) BEFORE T hits q (ticks 2..4), AND
    #                     A_v hits e (Band 1) BEFORE T hits e (tick 6) -> **BOTH A-before-T -> 0 leak!!**
    #               IT WORKS FOR BOTH Z AND X, AND FOR EVERY GRAPH, EVERY THICKNESS, EVERY OPERATOR!!

    pre_a_edges: list[tuple[int, int]] = []
    post_a_edges: list[tuple[int, int]] = []
    post_c_edges: list[tuple[int, int]] = []
    base_layers = [list(lyr) for lyr in base_cnot_ticks]

    # Place port couplings in exact BB data idle ticks (tick 0 for L, tick 6 for R)
    ports_in_idle_slots = 0
    for q, v in sorted(sg.ports.items()):
        t_slot = 0 if q < half else 6
        if basis == "Z":
            base_layers[t_slot].append(("CX", q, v_off + v))
        else:
            base_layers[t_slot].append(("CX", v_off + v, q))
        ports_in_idle_slots += 1

    # Place base stabilizer repair couplings in base check idle ticks (tick 0 for X, tick 6 for Z)
    rep_tick = 0 if basis == "Z" else 6
    rep_off = base_x_off if basis == "Z" else base_z_off
    mid_repair_edges: list[tuple[int, int]] = []
    used_rep_anc: set[int] = set()
    used_rep_edge: set[int] = set()
    repairs_in_idle_slot = 0
    repairs_spilled = 0
    for i, rep in enumerate(sg.repairs):
        anc = rep_off + i
        for e in rep:
            ew = edge_wire(e)
            pair = (anc, ew) if basis == "Z" else (ew, anc)
            if anc not in used_rep_anc and ew not in used_rep_edge:
                base_layers[rep_tick].append(("CX", pair[0], pair[1]))
                used_rep_anc.add(anc)
                used_rep_edge.add(ew)
                repairs_in_idle_slot += 1
            else:
                mid_repair_edges.append(pair)
                repairs_spilled += 1

    # Place vertex-check ancilla-edge couplings in PRE_A or POST_A
    for eid, (u, v) in enumerate(sg.edges):
        ew = edge_wire(eid)
        for vert in (u, v):
            is_r_port = vert in port_to_data and port_to_data[vert] >= half
            pair = (ew, v_off + vert) if basis == "Z" else (v_off + vert, ew)
            if is_r_port:
                post_a_edges.append(pair)
            else:
                pre_a_edges.append(pair)

    # Place cycle-check couplings in POST_C
    for ci, cyc in enumerate(sg.cycles):
        cw = c_off + ci
        for eid in cyc:
            ew = edge_wire(eid)
            pair = (cw, ew) if basis == "Z" else (ew, cw)
            post_c_edges.append(pair)

    def color_to_layers(pairs: list[tuple[int, int]]) -> list[list[tuple[str, int, int]]]:
        if not pairs:
            return []
        nc, cols = _greedy_edge_color(pairs)
        layers: list[list[tuple[str, int, int]]] = [[] for _ in range(nc)]
        for (a, b), c in zip(pairs, cols):
            layers[c].append(("CX", a, b))
        return layers

    pre_a_layers = color_to_layers(pre_a_edges)
    mid_rep_layers = color_to_layers(mid_repair_edges)
    post_a_layers = color_to_layers(post_a_edges)
    post_c_layers = color_to_layers(post_c_edges)

    # Assemble full cycle: PRE_A -> base[0] -> MID_REP -> base[1..6] -> (MID_REP if X) -> POST_A -> POST_C
    if basis == "Z":
        all_cnot_layers = (
            pre_a_layers
            + [base_layers[0]]
            + mid_rep_layers
            + base_layers[1:]
            + post_a_layers
            + post_c_layers
        )
        reset_x = list(range(base_x_off, base_x_off + half)) + list(range(c_off, c_off + len(sg.cycles)))
        reset_z = list(range(base_z_off, base_z_off + half)) + list(range(v_off, v_off + sg.num_vertices))
    else:
        all_cnot_layers = (
            pre_a_layers
            + base_layers[:6]
            + [base_layers[6]]
            + mid_rep_layers
            + post_a_layers
            + post_c_layers
        )
        reset_x = list(range(base_x_off, base_x_off + half)) + list(range(v_off, v_off + sg.num_vertices))
        reset_z = list(range(base_z_off, base_z_off + half)) + list(range(c_off, c_off + len(sg.cycles)))

    pull = verify_cycle_pauli_pull(
        n_total_wires,
        reset_x,
        reset_z,
        all_cnot_layers,
        reset_x,
        reset_z,
        expected_hx,
        expected_hz,
    )
    if not pull["valid"]:
        raise RuntimeError(f"9-tick embedding failed Pauli-pull validation: {pull['errors']}")

    return {
        "valid": True,
        "logical_basis": basis,
        "ports_in_bb_idle_slots": ports_in_idle_slots,
        "repairs_in_bb_idle_slot": repairs_in_idle_slot,
        "repairs_spilled_to_mid_layer": repairs_spilled,
        "pre_a_layers": len(pre_a_layers),
        "base_cnot_layers": len(base_layers),
        "mid_repair_layers": len(mid_rep_layers),
        "post_a_layers": len(post_a_layers),
        "post_c_layers": len(post_c_layers),
        "total_cnot_layers": len(all_cnot_layers),
        "total_ticks_per_round": len(all_cnot_layers) + 2,
        "fits_single_9tick_base_window": (
            repairs_spilled == 0 and len(pre_a_layers) == 0 and len(post_a_layers) == 0
        ),
        "collisions": pull["collisions"],
        "bad_x_leak": pull["bad_x_leak"],
        "bad_z_leak": pull["bad_z_leak"],
        "bad_x_supp": pull["bad_x_supp"],
        "bad_z_supp": pull["bad_z_supp"],
        "n_total_wires": n_total_wires,
    }


# ---------------------------------------------------------------------------
# Zero-float serialization for Step 2 (G-S) and Step 3 (G-D) handoff
# ---------------------------------------------------------------------------

def serialize_candidate(
    sg: SurgeryGraph,
    meta: dict[str, Any],
    den: dict[str, Any],
    embed: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Serialize a GeneCS candidate as strictly integer-only JSON spec."""
    # Represent each check row as sorted list of integer qubit indices (compact & exact)
    out = {
        "meta": meta,
        "graph": {
            "num_vertices": int(sg.num_vertices),
            "edges": [[int(u), int(v)] for u, v in sg.edges],
            "ports": {str(int(q)): int(v) for q, v in sorted(sg.ports.items())},
            "repairs": [[int(e) for e in rep] for rep in sg.repairs],
            "cycles": [[int(e) for e in cyc] for cyc in sg.cycles],
            "levels": int(sg.levels),
            "cycle_levels": [int(lv) for lv in sg.cycle_levels],
        },
        "css": {
            "n_data": int(den["n_data"]),
            "n_anc": int(den["n_anc"]),
            "n_total": int(den["n_total"]),
            "logical_basis": den["logical_basis"],
            "vertex_check_type": den["vertex_check_type"],
            "cycle_check_type": den["cycle_check_type"],
            "ancilla_meas_basis": den["ancilla_meas_basis"],
            "vertex_checks": [gf2_supp(r) for r in den["v_checks"]],
            "cycle_checks": [gf2_supp(r) for r in den["c_checks"]],
            "repaired_check_supports": [
                gf2_supp((den["hx_merged"] if den["logical_basis"] == "Z" else den["hz_merged"])[i])
                for i in den["repaired_indices"]
            ],
            "repaired_check_indices": [int(i) for i in den["repaired_indices"]],
        },
    }
    if embed is not None:
        out["schedule_9tick"] = embed
    return out


def candidate_rank_key(meta: dict[str, Any]) -> tuple[int, int, int, int, int, int]:
    """GeneCS §7.1 ranking: (thickening layers, max cycle load, qubits, checks, max_qdeg, seed)."""
    return (
        int(meta["levels"]),
        int(meta["max_group_cycle_load"]),
        int(meta["qubits"]),
        int(meta["checks"]),
        int(meta["max_qdeg"]),
        int(meta["seed"]),
    )


def int_distribution_summary(vals: Sequence[int]) -> dict[str, int]:
    """Zero-float summary stats: min, med (integer floor median), p50_hi, max, mean_x100, std_x100."""
    s = sorted(int(v) for v in vals)
    n = len(s)
    if n == 0:
        raise ValueError("Empty values list")
    mid = n // 2
    med_lo = s[mid - 1] if n % 2 == 0 else s[mid]
    med_hi = s[mid]
    total = sum(s)
    # Integer-scaled mean and population std (x100, exact integer rounding)
    mean_x100 = (total * 100 + n // 2) // n
    # Variance * 10000 = sum((v*100 - mean_x100)^2) / n
    var_x10000 = sum((v * 100 - mean_x100) ** 2 for v in s) // n
    std_x100 = math.isqrt(var_x10000)
    return {
        "count": n,
        "min": s[0],
        "med": med_lo,
        "med_hi": med_hi,
        "max": s[-1],
        "mean_x100": mean_x100,
        "std_x100": std_x100,
    }
