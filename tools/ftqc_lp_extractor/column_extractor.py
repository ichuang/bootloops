"""ZZJX Definition IV.9 / Definition D.8 LP column-canonical extractor builder."""
from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

_BEST_D0_R_CACHE: Optional[Dict[str, dict]] = None

def _load_best_d0_R() -> Dict[str, dict]:
    global _BEST_D0_R_CACHE
    if _BEST_D0_R_CACHE is None:
        p = Path(__file__).resolve().parent / "data" / "best_d0_R.json"
        _BEST_D0_R_CACHE = json.loads(p.read_text(encoding="utf-8")) if p.exists() else {}
    return _BEST_D0_R_CACHE

from ftqc_codes import gf2
from .canonical_lp import CanonicalLPCode
from .ring import binarize_matrix, binarize_transpose, chain_mul, poly_exps, poly_from_exps, poly_mul, poly_shift


@dataclass
class ColumnExtractor:
    code: CanonicalLPCode
    # d1 over R_l: shape (n_e_base x nA)
    d1_R: List[List[int]]
    # Row ranges E_a for each row a of A (0-indexed base-edge indices)
    row_edge_orbits: List[List[int]]
    # Ordered monomial list [(col, exp), ...] for each row a of A (for path-matching Lemma C.23/C.37)
    row_monomials: List[List[Tuple[int, int]]]
    # Base boost edge indices (unconnected in S_0)
    boost_edge_orbits: List[int]
    # d0 over R_l: shape (n_c_base x n_e_base), satisfying d0 * d1 = 0 and im(B(d0)^T) = ker(B(d1)^T)
    d0_R: List[List[int]]
    # Binary forms
    B_d1: List[int]
    B_d0: List[int]
    n_V: int
    n_E: int
    n_C: int
    cycle_rank: int
    expected_cycle_rank: int
    exactness_ok: bool
    graph_max_deg: int
    # Also store bridged edge orbits (for Theorem 20 on T3/T4)
    bridged_d1_R: List[List[int]]
    bridged_pairs: List[Tuple[int, int]]


def build_cyclic_pair_d1(
    A_poly: Sequence[Sequence[int]],
    l: int,
    boost_rows_R: Sequence[Sequence[int]] = (),
) -> Tuple[List[List[int]], List[List[int]], List[List[Tuple[int, int]]], List[int]]:
    """Build exact ZZJX Eq. (49) / Eq. (D22) / Eq. (D26) cyclic-pair incidence matrix d1 over R_l.

    Preserves row-major column order and ascending exponent order inside each entry (matches
    Example IV.10 Eq. (50) and Example D.9 Eq. (D26) entry-for-entry!).
    """
    nA = len(A_poly[0])
    d1: List[List[int]] = []
    row_edge_orbits: List[List[int]] = []
    row_monomials: List[List[Tuple[int, int]]] = []
    for row in A_poly:
        mons: List[Tuple[int, int]] = []
        for c, poly in enumerate(row):
            for e in poly_exps(poly, l):
                mons.append((c, e))
        row_monomials.append(mons)
        r_orbits: List[int] = []
        rm = len(mons)
        if rm >= 2:
            for t in range(rm):
                c0, e0 = mons[t]
                c1, e1 = mons[(t + 1) % rm]
                erow = [0] * nA
                erow[c0] ^= 1 << e0
                erow[c1] ^= 1 << e1
                r_orbits.append(len(d1))
                d1.append(erow)
        row_edge_orbits.append(r_orbits)
    boost_orbits: List[int] = []
    for brow in boost_rows_R:
        assert len(brow) == nA
        boost_orbits.append(len(d1))
        d1.append(list(brow))
    return d1, row_edge_orbits, row_monomials, boost_orbits


def build_bridged_edges_d1(code: CanonicalLPCode, add_bridged: bool) -> Tuple[List[List[int]], List[Tuple[int, int]]]:
    """ZZJX Eq. (D42): complete graph K_{r_A} on info vertices within each fibre position m (voltage 1)."""
    if not add_bridged or code.rA <= 1:
        return [], []
    rows: List[List[int]] = []
    pairs: List[Tuple[int, int]] = []
    for idx_i in range(code.rA):
        for idx_j in range(idx_i + 1, code.rA):
            ci = code.info_cols[idx_i]
            cj = code.info_cols[idx_j]
            erow = [0] * code.nA
            erow[ci] = 1
            erow[cj] = 1
            rows.append(erow)
            pairs.append((ci, cj))
    return rows, pairs


def _orbit_from_binary_vec(vec: int, n_e: int, l: int) -> List[int]:
    row = [0] * n_e
    for e_idx in range(n_e):
        row[e_idx] = (vec >> (e_idx * l)) & ((1 << l) - 1)
    return row


def _binary_vec_from_R_row(row: Sequence[int], l: int) -> int:
    v = 0
    for e_idx, poly in enumerate(row):
        if poly:
            v |= poly << (e_idx * l)
    return v


def _shift_binary_vec(vec: int, s: int, n_e: int, l: int) -> int:
    s %= l
    if s == 0:
        return vec
    mask = (1 << l) - 1
    out = 0
    x = vec
    e_idx = 0
    while x and e_idx < n_e:
        blk = x & mask
        if blk:
            out |= (((blk << s) | (blk >> (l - s))) & mask) << (e_idx * l)
        x >>= l
        e_idx += 1
    return out


def _find_shortest_edge_cycles_R(
    d1_R: Sequence[Sequence[int]],
    l: int,
    n_e: int,
    n_v: int,
    *,
    max_len: int = 8,
    max_orbits: int = 400,
) -> List[List[int]]:
    """Generate short R-orbit cycles in ker(B(d1)^T) by BFS on the lifted graph (seeded at fibre m=0).

    Every simple cycle starting from a lifted edge (e0, m=0) defines an R-orbit in ker(B(d1)^T)
    whose binary row weight equals the cycle length! Using BFS on the edge adjacency graph guarantees
    very low-weight cycle checks (targeting Table III / VIII degrees).
    """
    # Build lifted adjacency: vertex -> list of (edge_gid, other_vertex)
    n_V = n_v * l
    adj: List[List[Tuple[int, int]]] = [[] for _ in range(n_V)]
    edge_ends: List[Tuple[int, int]] = []
    for e_idx, row in enumerate(d1_R):
        for m in range(l):
            ends: List[int] = []
            for v_idx, poly in enumerate(row):
                if not poly:
                    continue
                for e_exp in poly_exps(poly, l):
                    ends.append(v_idx * l + ((m + e_exp) % l))
            assert len(ends) == 2, f"Non-graph edge at orbit {e_idx} m={m}: {ends}"
            u, w = ends[0], ends[1]
            egid = e_idx * l + m
            edge_ends.append((u, w))
            adj[u].append((egid, w))
            adj[w].append((egid, u))

    # For each edge orbit e_idx (at m=0), BFS from u to w without using egid to find shortest cycles!
    # Also find cycles of length <= max_len using bounded BFS storing multiple short paths if needed.
    found_vecs: Dict[int, List[int]] = {}
    seen_canon = set()

    def register_cycle(egids: Sequence[int]) -> None:
        vec = 0
        for g in egids:
            vec ^= 1 << g
        if not vec:
            return
        # Canonicalize across all l cyclic shifts
        best = vec
        for s in range(1, l):
            sv = _shift_binary_vec(vec, s, n_e, l)
            if sv < best:
                best = sv
        if best not in seen_canon:
            seen_canon.add(best)
            found_vecs[best] = _orbit_from_binary_vec(best, n_e, l)

    for e_idx in range(n_e):
        egid0 = e_idx * l  # m = 0
        u, w = edge_ends[egid0]
        if u == w:
            register_cycle([egid0])
            continue
        # BFS from u excluding egid0, collecting up to 3 shortest paths to w (depth <= max_len - 1)
        parent: Dict[int, Tuple[int, int, int]] = {u: (-1, -1, 0)}  # node -> (prev_node, via_egid, dist)
        queue: List[int] = [u]
        qi = 0
        while qi < len(queue):
            cur = queue[qi]
            qi += 1
            _, _, dist = parent[cur]
            if dist >= max_len - 1:
                continue
            for eg, nxt in adj[cur]:
                if eg == egid0:
                    continue
                if nxt == w and dist + 1 <= max_len - 1:
                    # Reconstruct path
                    path = [egid0, eg]
                    x = cur
                    while x != u:
                        px, peg, _ = parent[x]
                        path.append(peg)
                        x = px
                    register_cycle(path)
                if nxt not in parent:
                    parent[nxt] = (cur, eg, dist + 1)
                    queue.append(nxt)
            if len(found_vecs) >= max_orbits * 4:
                break

    out = list(found_vecs.values())
    out.sort(key=lambda row: (sum(p.bit_count() for p in row), row))
    return out[:max_orbits]


def solve_r_linear_cycle_basis(
    d1_R: Sequence[Sequence[int]],
    row_edge_orbits: Sequence[Sequence[int]],
    l: int,
    *,
    preferred_orbits_R: Sequence[Sequence[int]] = (),
    target_n_c_orbits: Optional[int] = None,
    minimal_binary_basis: bool = False,
) -> List[List[int]]:
    """Construct an R_l-linear cycle matrix d0_R with d0_R * d1_R = 0 and rk(B(d0)) = |E| - |V| + c.

    Strategy:
      1. Always include the graphification cycle orbits 1_{E_a} (Eq. D27) first (unless minimal_binary_basis).
      2. Add any caller-supplied preferred orbits (e.g. Eq. (51) or bridged cycles).
      3. Add shortest BFS R-orbit cycles (weight-sorted, keeping edge degree balanced!).
      4. If exact rank is still short of dim(ker(B(d1)^T)), extract remaining basis vectors from
         gf2.nullspace(B(d1)^T) and lift their full R-orbits (greedy lowest weight first).
    """
    n_e = len(d1_R)
    n_v = len(d1_R[0])
    bd1 = binarize_matrix(d1_R, l)
    bd1_T = binarize_transpose(d1_R, l)
    rk_bd1 = gf2.rank(bd1)
    dim_ker = n_e * l - rk_bd1

    def check_orbit_in_ker(r_row: Sequence[int]) -> bool:
        for c in range(n_v):
            acc = 0
            for k in range(n_e):
                if r_row[k] and d1_R[k][c]:
                    acc ^= poly_mul(r_row[k], d1_R[k][c], l)
            if acc != 0:
                return False
        return True

    def add_orbit_to_ech(ech: gf2.Echelon, r_row: Sequence[int]) -> int:
        base_v = _binary_vec_from_R_row(r_row, l)
        added = 0
        for s in range(l):
            if ech.add(_shift_binary_vec(base_v, s, n_e, l)):
                added += 1
        return added

    ech = gf2.Echelon()
    selected: List[List[int]] = []
    edge_deg = [0] * n_e

    def record_orbit(r_row: Sequence[int]) -> int:
        assert check_orbit_in_ker(r_row), "Cycle orbit does not satisfy d0 * d1 = 0 over R_l"
        added = add_orbit_to_ech(ech, r_row)
        if added > 0:
            selected.append(list(r_row))
            for e_i, p in enumerate(r_row):
                edge_deg[e_i] += p.bit_count()
        return added

    if minimal_binary_basis:
        # Pure minimal GF(2) cycle basis (no R-linearity requirement) — stored separately by caller!
        return selected

    # 1. Include graphification cycles 1_{E_a} first (Eq. D27)
    for r_orbits in row_edge_orbits:
        if len(r_orbits) >= 2:
            crow = [0] * n_e
            for e_i in r_orbits:
                crow[e_i] = 1
            record_orbit(crow)

    # 2. Preferred orbits
    for prow in preferred_orbits_R:
        record_orbit(prow)

    # 3. Short BFS cycles (balanced by edge degree!)
    if ech.rank < dim_ker:
        cands = _find_shortest_edge_cycles_R(d1_R, l, n_e, n_v, max_len=10, max_orbits=600)
        # Greedy selection minimizing (weight, max_edge_deg_after) among candidates increasing rank
        pool = list(cands)
        while ech.rank < dim_ker and pool:
            best_idx = -1
            best_score = None
            next_pool: List[List[int]] = []
            for crow in pool:
                bv = _binary_vec_from_R_row(crow, l)
                if bv in ech:
                    continue
                next_pool.append(crow)
                w = sum(p.bit_count() for p in crow)
                md = max(edge_deg[e_i] + crow[e_i].bit_count() for e_i in range(n_e) if crow[e_i])
                sc = (w, md)
                if best_score is None or sc < best_score:
                    best_score = sc
                    best_idx = len(next_pool) - 1
            if best_idx < 0:
                break
            chosen = next_pool.pop(best_idx)
            record_orbit(chosen)
            pool = next_pool

    # 4. Complete with nullspace vectors if still short (e.g. long non-local voltage cycles)
    if ech.rank < dim_ker:
        ns = gf2.nullspace(bd1_T, n_e * l)
        ns.sort(key=lambda v: v.bit_count())
        for vec in ns:
            if vec in ech:
                continue
            crow = _orbit_from_binary_vec(vec, n_e, l)
            record_orbit(crow)
            if ech.rank == dim_ker:
                break

    assert ech.rank == dim_ker, f"Failed to span ker(B(d1)^T): {ech.rank} != {dim_ker}"
    return selected


def build_minimal_binary_cycle_basis(d1_R: Sequence[Sequence[int]], row_edge_orbits: Sequence[Sequence[int]], l: int) -> List[int]:
    """Return a minimal GF(2) cycle basis (exact size dim ker B(d1)^T, e.g. 253 on T1)."""
    n_e = len(d1_R)
    n_v = len(d1_R[0])
    bd1 = binarize_matrix(d1_R, l)
    bd1_T = binarize_transpose(d1_R, l)
    dim_ker = n_e * l - gf2.rank(bd1)
    ech = gf2.Echelon()
    out: List[int] = []

    # Seed with lifted graphification cycles and shortest BFS orbits for low weight
    for r_orbits in row_edge_orbits:
        if len(r_orbits) >= 2:
            crow = [0] * n_e
            for e_i in r_orbits:
                crow[e_i] = 1
            bv = _binary_vec_from_R_row(crow, l)
            for s in range(l):
                sv = _shift_binary_vec(bv, s, n_e, l)
                if ech.add(sv):
                    out.append(sv)
    if len(out) < dim_ker:
        for crow in _find_shortest_edge_cycles_R(d1_R, l, n_e, n_v, max_len=10, max_orbits=400):
            bv = _binary_vec_from_R_row(crow, l)
            for s in range(l):
                sv = _shift_binary_vec(bv, s, n_e, l)
                if ech.add(sv):
                    out.append(sv)
                if len(out) == dim_ker:
                    break
            if len(out) == dim_ker:
                break
    if len(out) < dim_ker:
        for vec in gf2.nullspace(bd1_T, n_e * l):
            if ech.add(vec):
                out.append(vec)
            if len(out) == dim_ker:
                break
    assert len(out) == dim_ker
    return out


def compute_graph_max_deg(d1_R: Sequence[Sequence[int]], l: int) -> int:
    n_v = len(d1_R[0])
    deg = [0] * (n_v * l)
    for row in d1_R:
        for m in range(l):
            for v_idx, poly in enumerate(row):
                if not poly:
                    continue
                for e_exp in poly_exps(poly, l):
                    deg[v_idx * l + ((m + e_exp) % l)] += 1
    return max(deg) if deg else 0


def build_column_extractor(
    code: CanonicalLPCode,
    *,
    boost_rows_R: Sequence[Sequence[int]] = (),
    explicit_d0_R: Optional[Sequence[Sequence[int]]] = None,
    add_bridged: bool = False,
    use_best_d0_R: bool = True,
) -> ColumnExtractor:
    """Build ZZJX column-canonical extractor (optionally appending bridged edges E_b)."""
    d1_base, row_edge_orbits, row_monomials, boost_orbits = build_cyclic_pair_d1(
        code.A_poly, code.l, boost_rows_R=boost_rows_R
    )
    bridged_d1_R, bridged_pairs = build_bridged_edges_d1(code, add_bridged=add_bridged)
    d1_full = [list(r) for r in d1_base] + [list(r) for r in bridged_d1_R]
    n_e = len(d1_full)
    n_v = code.nA

    if explicit_d0_R is not None:
        d0_R = [list(r) for r in explicit_d0_R]
    else:
        d0_R = None
        if use_best_d0_R and not boost_rows_R:
            entry = _load_best_d0_R().get(code.name)
            cand = entry.get("d0_R") if isinstance(entry, dict) else None
            if cand and len(cand[0]) == n_e:
                c_prod = chain_mul(cand, d1_full, code.l)
                if all(x == 0 for r in c_prod for x in r):
                    expected_cr_chk = n_e * code.l - gf2.rank(binarize_matrix(d1_full, code.l))
                    if gf2.rank(binarize_matrix(cand, code.l)) == expected_cr_chk:
                        d0_R = [list(r) for r in cand]
        if d0_R is None:
            d0_R = solve_r_linear_cycle_basis(d1_full, row_edge_orbits, code.l)

    prod = chain_mul(d0_R, d1_full, code.l)
    prod_zero = all(x == 0 for r in prod for x in r)
    bd1 = binarize_matrix(d1_full, code.l)
    bd0 = binarize_matrix(d0_R, code.l)
    rk1 = gf2.rank(bd1)
    rk0 = gf2.rank(bd0)
    expected_cr = n_e * code.l - rk1
    exact_ok = prod_zero and (rk0 == expected_cr)
    return ColumnExtractor(
        code=code,
        d1_R=d1_full,
        row_edge_orbits=row_edge_orbits,
        row_monomials=row_monomials,
        boost_edge_orbits=boost_orbits,
        d0_R=d0_R,
        B_d1=bd1,
        B_d0=bd0,
        n_V=n_v * code.l,
        n_E=n_e * code.l,
        n_C=len(d0_R) * code.l,
        cycle_rank=rk0,
        expected_cycle_rank=expected_cr,
        exactness_ok=exact_ok,
        graph_max_deg=compute_graph_max_deg(d1_full, code.l),
        bridged_d1_R=bridged_d1_R,
        bridged_pairs=bridged_pairs,
    )
