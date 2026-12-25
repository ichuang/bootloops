"""ZZJX Theorem 4 / Table II seed gadgets, transforming maps, bridging (Prop. IV.6), and parallel disjoint union (Prop. V.1)."""
from __future__ import annotations

import heapq
from collections import deque
from dataclasses import dataclass, field
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

from ftqc_codes import gf2
from .canonical_lp import CanonicalLPCode
from .full_extractor import MergedGadget
from .soundness import _exact_min_cut_for_size, _lifted_graph_adj, lemma_d7_mstar


def _bits(mask: int) -> List[int]:
    out: List[int] = []
    x = int(mask)
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out


def _compute_graph_mu2(n_v: int, edges: Sequence[Tuple[int, int]]) -> float:
    import numpy as np
    if n_v <= 1:
        return 0.0
    lap = np.zeros((n_v, n_v), dtype=np.float64)
    for u, w in edges:
        if u == w:
            continue
        lap[u, u] += 1.0
        lap[w, w] += 1.0
        lap[u, w] -= 1.0
        lap[w, u] -= 1.0
    eigs = np.linalg.eigvalsh(lap)
    return float(eigs[1])


def _is_connected(n_v: int, edges: Sequence[Tuple[int, int]]) -> List[List[int]]:
    adj: List[List[int]] = [[] for _ in range(n_v)]
    for u, w in edges:
        adj[u].append(w)
        adj[w].append(u)
    seen = [False] * n_v
    comps: List[List[int]] = []
    for s in range(n_v):
        if seen[s]:
            continue
        comp = []
        q = deque([s])
        seen[s] = True
        while q:
            u = q.popleft()
            comp.append(u)
            for nb in adj[u]:
                if not seen[nb]:
                    seen[nb] = True
                    q.append(nb)
        comps.append(comp)
    return comps


def _minimal_cycle_basis_multigraph(n_v: int, edges: Sequence[Tuple[int, int]]) -> List[int]:
    """Build exact minimal cycle basis (binary bitmasks) balancing edge participation counts.

    Uses weighted shortest-path BFS (`1 + 4 * use[e]`) per non-tree edge (falling back to the
    BFS spanning-tree fundamental cycle whenever rank would stall), guaranteeing exact rank
    `|E| - |V| + n_comp` while keeping `omega_row(C)` and `omega_col(C)` small.
    """
    n_e = len(edges)
    adj_all: List[List[Tuple[int, int]]] = [[] for _ in range(n_v)]
    for ei, (u, w) in enumerate(edges):
        adj_all[u].append((w, ei))
        adj_all[w].append((u, ei))

    use = [0] * n_e
    seen = [False] * n_v
    tree_edges = set()
    parent: List[Optional[Tuple[int, int]]] = [None] * n_v
    depth = [0] * n_v
    n_comp = 0
    for s in range(n_v):
        if seen[s]:
            continue
        n_comp += 1
        seen[s] = True
        q = deque([s])
        while q:
            u = q.popleft()
            for nb, ei in adj_all[u]:
                if not seen[nb]:
                    seen[nb] = True
                    parent[nb] = (u, ei)
                    depth[nb] = depth[u] + 1
                    tree_edges.add(ei)
                    q.append(nb)

    def fundamental_cycle(ei: int) -> int:
        u, w = edges[ei]
        mask = 1 << ei
        uu, ww = u, w
        while depth[uu] > depth[ww]:
            p, pe = parent[uu]  # type: ignore[misc]
            mask ^= 1 << pe
            uu = p
        while depth[ww] > depth[uu]:
            p, pe = parent[ww]  # type: ignore[misc]
            mask ^= 1 << pe
            ww = p
        while uu != ww:
            pu, peu = parent[uu]  # type: ignore[misc]
            pw, pew = parent[ww]  # type: ignore[misc]
            mask ^= (1 << peu) ^ (1 << pew)
            uu, ww = pu, pw
        return mask

    def balanced_cycle_through(ei: int) -> int:
        u, w = edges[ei]
        if u == w:
            return 1 << ei
        dist: Dict[int, int] = {u: 0}
        prev: Dict[int, Optional[Tuple[int, int]]] = {u: None}
        pq: List[Tuple[int, int]] = [(0, u)]
        while pq:
            d, cur = heapq.heappop(pq)
            if d != dist[cur]:
                continue
            if cur == w:
                break
            for nb, ej in adj_all[cur]:
                if ej == ei:
                    continue
                nd = d + 1 + 4 * use[ej]
                if nb not in dist or nd < dist[nb]:
                    dist[nb] = nd
                    prev[nb] = (cur, ej)
                    heapq.heappush(pq, (nd, nb))
        if w not in prev:
            return fundamental_cycle(ei)
        mask = 1 << ei
        cur = w
        while prev[cur] is not None:
            p, ej = prev[cur]  # type: ignore[misc]
            mask ^= 1 << ej
            cur = p
        return mask

    cycles: List[int] = []
    ec = gf2.Echelon([])
    non_tree = [ei for ei in range(n_e) if ei not in tree_edges]
    expected_rk = n_e - n_v + n_comp
    for ei in non_tree:
        cm = balanced_cycle_through(ei)
        if cm in ec:
            cm = fundamental_cycle(ei)
        if cm not in ec:
            ec.add(cm)
            cycles.append(cm)
            x = cm
            while x:
                lsb = x & -x
                use[lsb.bit_length() - 1] += 1
                x ^= lsb
    for ei in non_tree:
        if ec.rank == expected_rk:
            break
        fc = fundamental_cycle(ei)
        if fc not in ec:
            ec.add(fc)
            cycles.append(fc)
            x = fc
            while x:
                lsb = x & -x
                use[lsb.bit_length() - 1] += 1
                x ^= lsb
    assert ec.rank == expected_rk, f"Cycle basis rank {ec.rank} != {expected_rk}"
    return cycles

def _certify_seed_soundness(
    n_v: int,
    edges: Sequence[Tuple[int, int]],
    t: int,
) -> Tuple[Optional[Fraction], float, int, bool, Optional[List[int]]]:
    """Certify (t, rho_t)-soundness of a plain graph (l=1) with min-cut search.

    Returns (rho_exact_or_None, mu2, mstar, certified_ge_1, witness_subset_if_lt_1).
    """
    n_e = len(edges)
    if n_v <= 1:
        return None, 0.0, 0, True, None
    comps = _is_connected(n_v, edges)
    if len(comps) > 1:
        small = min(comps, key=len)
        return Fraction(0, 1), 0.0, n_v // 2, False, small

    mu2 = _compute_graph_mu2(n_v, edges)
    # Use slight conservative lower bound mu2 * (1 - 1e-6) for mstar
    mu_lo = max(0.0, mu2 * (1.0 - 1e-6))
    mstar = lemma_d7_mstar(mu_lo, n_v, t)
    if mstar == 0:
        return Fraction(t, 1), mu2, 0, True, None

    # Quick check via Lemma D.7 bound alone first!
    d7_lb = mu_lo * (n_v - mstar) / n_v
    if d7_lb >= 1.0:
        return Fraction(int(d7_lb * 1000), 1000), mu2, mstar, True, None

    # Exact min cut over small connected sets 1 <= m <= mstar using Z_1 (no shift symmetry)
    adj: List[Dict[int, int]] = [{} for _ in range(n_v)]
    deg = [0] * n_v
    for u, w in edges:
        if u == w:
            deg[u] += 2
        else:
            adj[u][w] = adj[u].get(w, 0) + 1
            adj[w][u] = adj[w].get(u, 0) + 1
            deg[u] += 1
            deg[w] += 1

    # Notice: for a plain graph of ~20-120 vertices, check m=1..min(mstar, 10) exactly first;
    # for larger m, if d7_lb for that m is >= 1.0 we are ALREADY certified!
    best_rho: Optional[Fraction] = None
    for m in range(1, mstar + 1):
        # Courant-Fischer lower bound on |dS|/m for THIS m:
        if mu_lo * (n_v - m) / n_v >= 1.0:
            continue
        if m == 1:
            mc = min(sum(adj[u].values()) for u in range(n_v))
            rf = Fraction(mc, 1)
            if best_rho is None or rf < best_rho:
                best_rho = rf
            if mc < 1:
                bad_v = min(range(n_v), key=lambda u: sum(adj[u].values()))
                return rf, mu2, mstar, False, [bad_v]
        elif m <= 6:
            mc, _nodes, ok = _exact_min_cut_for_size(adj, deg, n_v, 1, m, max_nodes=2_000_000)
            if ok and mc is not None:
                rf = Fraction(mc, m)
                if best_rho is None or rf < best_rho:
                    best_rho = rf
                if mc < m:
                    return rf, mu2, mstar, False, None
        else:
            # Cannot exhaustively verify; fall back to spectral bound!
            rf = Fraction(int(mu_lo * (n_v - m) * 1000 // n_v), 1000)
            if best_rho is None or rf < best_rho:
                best_rho = rf
            return rf, mu2, mstar, False, None

    if best_rho is None:
        best_rho = Fraction(int(d7_lb * 1000), 1000)
    return best_rho, mu2, mstar, (best_rho >= Fraction(1, 1)), None


def _compute_degrees_and_stats(
    code: CanonicalLPCode,
    n_tot: int,
    x_checks_q0: Sequence[Tuple[int, int]],
    z_checks_q2: Sequence[Tuple[int, int]],
    vertex_checks_v: Sequence[Tuple[int, int]],
    cycle_checks_c: Sequence[Tuple[int, int]],
) -> Tuple[int, int, int, int, int, int, int]:
    all_stabs = list(x_checks_q0) + list(z_checks_q2) + list(vertex_checks_v) + list(cycle_checks_c)
    max_wt = max((x | z).bit_count() for x, z in all_stabs)
    x_deg = [0] * n_tot
    z_deg = [0] * n_tot
    for x, z in all_stabs:
        rx = x
        while rx:
            lsb = rx & -rx
            x_deg[lsb.bit_length() - 1] += 1
            rx ^= lsb
        rz = z
        while rz:
            lsb = rz & -rz
            z_deg[lsb.bit_length() - 1] += 1
            rz ^= lsb
    max_xd = max(x_deg)
    max_zd = max(z_deg)
    base_max_wt = max(max(r.bit_count() for r in code.hx), max(r.bit_count() for r in code.hz))
    bx = [0] * code.n
    bz = [0] * code.n
    for r in code.hx:
        t = r
        while t:
            lsb = t & -t
            bx[lsb.bit_length() - 1] += 1
            t ^= lsb
    for r in code.hz:
        t = r
        while t:
            lsb = t & -t
            bz[lsb.bit_length() - 1] += 1
            t ^= lsb
    bxd, bzd = max(bx), max(bz)
    added_deg = max(max_wt - base_max_wt, max_xd - bxd, max_zd - bzd)
    return max_wt, max_xd, max_zd, added_deg, base_max_wt, bxd, bzd


def _check_eq40_and_commutation(
    code: CanonicalLPCode,
    n_v: int,
    edges: Sequence[Tuple[int, int]],
    phi1_x_v: Sequence[int],
    phi1_z_v: Sequence[int],
    phi0_z_x: Sequence[int],
    phi0_x_z: Sequence[int],
) -> bool:
    d1_rows = [(1 << u) ^ (1 << w) for u, w in edges]
    # Symmetry: (Phi1^(X))^T Phi1^(Z) symmetric
    for v1 in range(n_v):
        for v2 in range(v1 + 1, n_v):
            a = (phi1_x_v[v1] & phi1_z_v[v2]).bit_count() & 1
            b = (phi1_z_v[v1] & phi1_x_v[v2]).bit_count() & 1
            if a != b:
                return False
    # H_X Phi1^(Z) + Phi0^(Z) d1 = 0
    for idx, hrow in enumerate(code.hx):
        rhs = 0
        xe = phi0_z_x[idx]
        while xe:
            lsb = xe & -xe
            rhs ^= d1_rows[lsb.bit_length() - 1]
            xe ^= lsb
        lhs = 0
        for v in range(n_v):
            if phi1_z_v[v] and ((hrow & phi1_z_v[v]).bit_count() & 1):
                lhs ^= 1 << v
        if lhs != rhs:
            return False
    # H_Z Phi1^(X) + Phi0^(X) d1 = 0
    for idx, hrow in enumerate(code.hz):
        rhs = 0
        xe = phi0_x_z[idx]
        while xe:
            lsb = xe & -xe
            rhs ^= d1_rows[lsb.bit_length() - 1]
            xe ^= lsb
        lhs = 0
        for v in range(n_v):
            if phi1_x_v[v] and ((hrow & phi1_x_v[v]).bit_count() & 1):
                lhs ^= 1 << v
        if lhs != rhs:
            return False
    return True


def _assemble_merged_gadget(
    code: CanonicalLPCode,
    label: str,
    pauli_terms: List[Tuple[int, int, int, str]],
    target_x: int,
    target_z: int,
    n_v: int,
    edges: List[Tuple[int, int]],
    cycles: List[int],
    phi1_x_v: List[int],
    phi1_z_v: List[int],
    phi0_z_x: List[int],
    phi0_x_z: List[int],
    *,
    expected_k_drop: int = 1,
    component_vertices: Optional[List[List[int]]] = None,
) -> MergedGadget:
    n = code.n
    n_e = len(edges)
    n_tot = n + n_e

    d1T_v = [0] * n_v
    for ei, (u, w) in enumerate(edges):
        d1T_v[u] ^= 1 << ei
        d1T_v[w] ^= 1 << ei

    eq40_ok = _check_eq40_and_commutation(code, n_v, edges, phi1_x_v, phi1_z_v, phi0_z_x, phi0_x_z)

    x_checks_q0 = [(code.hx[i] | (phi0_z_x[i] << n), 0) for i in range(len(code.hx))]
    z_checks_q2 = [(phi0_x_z[i] << n, code.hz[i]) for i in range(len(code.hz))]
    vertex_checks_v = [(phi1_x_v[v], phi1_z_v[v] | (d1T_v[v] << n)) for v in range(n_v)]
    cycle_checks_c = [(cm << n, 0) for cm in cycles]

    # Verify d0 * d1 == 0
    d0_d1_ok = True
    d1_rows = [(1 << u) ^ (1 << w) for u, w in edges]
    for cm in cycles:
        acc = 0
        x = cm
        while x:
            lsb = x & -x
            acc ^= d1_rows[lsb.bit_length() - 1]
            x ^= lsb
        if acc != 0:
            d0_d1_ok = False
            break

    all_stabs = x_checks_q0 + z_checks_q2 + vertex_checks_v + cycle_checks_c
    symp_rows = [(x << n_tot) | z for x, z in all_stabs]
    stab_rk = gf2.rank(symp_rows)
    k_merged = n_tot - stab_rk
    expected_k = code.k - expected_k_drop

    all_vx = 0
    all_vz = 0
    for v in range(n_v):
        all_vx ^= phi1_x_v[v]
        all_vz ^= phi1_z_v[v]
    if component_vertices is None:
        phi1_ok = (all_vx == target_x) and (all_vz == target_z)
    else:
        phi1_ok = (all_vx == target_x) and (all_vz == target_z)

    max_wt, max_xd, max_zd, added_deg, bwt, bxd, bzd = _compute_degrees_and_stats(
        code, n_tot, x_checks_q0, z_checks_q2, vertex_checks_v, cycle_checks_c
    )
    is_css = (all(x == 0 for x in phi1_x_v) and all(x == 0 for x in phi0_x_z)) or (
        all(z == 0 for z in phi1_z_v) and all(z == 0 for z in phi0_z_x)
    )
    mg = MergedGadget(
        extractor=None,  # type: ignore[arg-type]
        op_label=label,
        pauli_terms=list(pauli_terms),
        is_css=is_css,
        uses_rewiring=False,
        n_qubits=n_tot,
        n_data=n,
        n_edge=n_e,
        x_checks_q0=x_checks_q0,
        z_checks_q2=z_checks_q2,
        vertex_checks_v=vertex_checks_v,
        cycle_checks_c=cycle_checks_c,
        eq40_commutation_ok=eq40_ok,
        all_stabs_commute=(eq40_ok and d0_d1_ok),
        k_merged=k_merged,
        expected_k_merged=expected_k,
        phi1_ker_matches_L=phi1_ok,
        max_stab_wt=max_wt,
        max_x_deg=max_xd,
        max_z_deg=max_zd,
        added_deg=added_deg,
        base_max_wt=bwt,
        base_max_x_deg=bxd,
        base_max_z_deg=bzd,
    )
    # Attach optional metadata used by circuit_compiler.py (for both single and parallel disjoint gadgets)
    mg.component_vertices = component_vertices if component_vertices is not None else [list(range(n_v))]  # type: ignore[attr-defined]
    mg.edges = list(edges)  # type: ignore[attr-defined]
    mg.cycles = list(cycles)  # type: ignore[attr-defined]
    return mg


@dataclass
class SeedGadget:
    """ZZJX Theorem 4 single-slot seed surgery gadget."""
    code: CanonicalLPCode
    label: str
    basis: str  # "Z" or "X"
    target_slot: Tuple[int, int, int]  # (p_idx, q_idx, m)
    verts: List[int]  # data qubit index for each vertex 0..|V|-1
    edges: List[Tuple[int, int]]  # local vertex indices (u, w)
    cycles: List[int]  # bitmasks over edges
    phi0_map: Dict[int, int]  # check_idx (in hx for Z, hz for X) -> edge bitmask
    mu2: float
    mstar: int
    rho_d_exact: Optional[Fraction]
    soundness_ge_1: bool
    omega_row_c: int
    omega_col_c: int
    boost_edges_added: int
    merged: MergedGadget

    @property
    def n_V(self) -> int:
        return len(self.verts)

    @property
    def n_E(self) -> int:
        return len(self.edges)

    @property
    def n_C(self) -> int:
        return len(self.cycles)

    def to_merged_gadget(self) -> MergedGadget:
        return self.merged


def build_seed_gadget(
    code: CanonicalLPCode,
    row_idx: int,
    *,
    basis: str = "Z",
    target_slot: Optional[Tuple[int, int, int]] = None,
    ensure_soundness: bool = True,
    max_boost_edges: int = 48,
) -> SeedGadget:
    """Build a minimal cycle-graphified seed gadget for canonical Z_{row_idx,0,0} (or transformed slot/basis)."""
    assert 0 <= row_idx < code.rA
    base_seed = _build_z_seed_raw(code, row_idx, ensure_soundness=ensure_soundness, max_boost_edges=max_boost_edges)
    if target_slot is None and basis.upper() == "Z":
        return base_seed
    slot = target_slot if target_slot is not None else (row_idx, 0, 0)
    return transform_seed_gadget(base_seed, slot, basis=basis.upper())


def _build_z_seed_raw(
    code: CanonicalLPCode,
    row_idx: int,
    *,
    ensure_soundness: bool = True,
    max_boost_edges: int = 48,
) -> SeedGadget:
    z_op = code.z_log[(row_idx, 0, 0)]
    verts = _bits(z_op)
    v_to_local = {q: idx for idx, q in enumerate(verts)}
    n_v = len(verts)

    edges: List[Tuple[int, int]] = []
    phi0_map: Dict[int, int] = {}
    for c_idx, hrow in enumerate(code.hx):
        inter = hrow & z_op
        if not inter:
            continue
        loc = [v_to_local[q] for q in _bits(inter)]
        assert len(loc) % 2 == 0, f"Odd overlap {len(loc)} in H_X[{c_idx}]"
        if len(loc) == 2:
            ei = len(edges)
            edges.append((loc[0], loc[1]))
            phi0_map[c_idx] = 1 << ei
        else:
            # Cycle-graphify (Def. C.22 Eq. C37); mask picks alternating half (<= r/2 edges!)
            rm = len(loc)
            em = 0
            for t in range(rm):
                ei = len(edges)
                edges.append((loc[t], loc[(t + 1) % rm]))
                if t % 2 == 0:
                    em |= 1 << ei
            phi0_map[c_idx] = em

    boost_added = 0
    if ensure_soundness:
        for _ in range(max_boost_edges):
            comps = _is_connected(n_v, edges)
            if len(comps) > 1:
                # Connect smallest component to largest component
                comps.sort(key=len)
                edges.append((comps[0][0], comps[-1][0]))
                boost_added += 1
                continue
            rho_d, mu2, mstar, ok, wit = _certify_seed_soundness(n_v, edges, code.d_target)
            if ok:
                break
            # Fiedler-vector chord boost (Ghosh-Boyd algebraic connectivity heuristic) with degree cap
            deg = [0] * n_v
            adj_set = set()
            for a, b in edges:
                deg[a] += 1
                deg[b] += 1
                adj_set.add((min(a, b), max(a, b)))
            if wit:
                wset = set(wit)
                u = min(wit, key=lambda x: deg[x])
                outside = [x for x in range(n_v) if x not in wset]
                w = min(outside, key=lambda x: deg[x])
            else:
                import numpy as np
                lap = np.zeros((n_v, n_v), dtype=np.float64)
                for a, b in edges:
                    if a == b:
                        continue
                    lap[a, a] += 1.0
                    lap[b, b] += 1.0
                    lap[a, b] -= 1.0
                    lap[b, a] -= 1.0
                _ev, evec = np.linalg.eigh(lap)
                v2 = evec[:, 1]
                best = None
                for md in (4, 5, 6, 99):
                    cands = [x for x in range(n_v) if deg[x] <= md]
                    if len(cands) < 2:
                        continue
                    cands.sort(key=lambda x: v2[x])
                    top_lo = cands[:min(10, len(cands))]
                    top_hi = cands[max(0, len(cands) - 10):]
                    for a in top_lo:
                        for b in reversed(top_hi):
                            if a == b or (min(a, b), max(a, b)) in adj_set:
                                continue
                            sc = float((v2[a] - v2[b]) ** 2)
                            if best is None or sc > best[0]:
                                best = (sc, a, b)
                    if best is not None:
                        break
                if best is None:
                    break
                _, u, w = best
            edges.append((u, w))
            boost_added += 1

    cycles = _minimal_cycle_basis_multigraph(n_v, edges)
    rho_d, mu2, mstar, ok, _wit = _certify_seed_soundness(n_v, edges, code.d_target)

    omega_row_c = max((cm.bit_count() for cm in cycles), default=0)
    ecols = [0] * len(edges)
    for cm in cycles:
        x = cm
        while x:
            lsb = x & -x
            ecols[lsb.bit_length() - 1] += 1
            x ^= lsb
    omega_col_c = max(ecols, default=0)

    phi1_x_v = [0] * n_v
    phi1_z_v = [1 << q for q in verts]
    phi0_z_x = [phi0_map.get(i, 0) for i in range(len(code.hx))]
    phi0_x_z = [0] * len(code.hz)
    label = f"seed_Z_{row_idx}_0_0"
    merged = _assemble_merged_gadget(
        code, label, [(row_idx, 0, 0, "Z")], 0, z_op, n_v, edges, cycles,
        phi1_x_v, phi1_z_v, phi0_z_x, phi0_x_z, expected_k_drop=1,
    )
    return SeedGadget(
        code=code, label=label, basis="Z", target_slot=(row_idx, 0, 0),
        verts=verts, edges=edges, cycles=cycles, phi0_map=phi0_map,
        mu2=mu2, mstar=mstar, rho_d_exact=rho_d, soundness_ge_1=ok,
        omega_row_c=omega_row_c, omega_col_c=omega_col_c,
        boost_edges_added=boost_added, merged=merged,
    )


def _shift_left_qubit(code: CanonicalLPCode, q: int, target_col_j: int, m_shift: int) -> int:
    assert 0 <= q < code.nL, f"Expected left-block qubit, got {q}"
    fibre, m0 = divmod(q, code.l)
    col_i, _col_j0 = divmod(fibre, code.nA)
    return code.qL(col_i, target_col_j, (m0 + m_shift) % code.l)


def _shift_xcheck_idx(code: CanonicalLPCode, c_idx: int, target_col_j: int, m_shift: int) -> int:
    fibre, m0 = divmod(c_idx, code.l)
    row_a, _col_b0 = divmod(fibre, code.nA)
    return code.xcheck_idx(row_a, target_col_j, (m0 + m_shift) % code.l)


def transform_seed_gadget(
    seed: SeedGadget,
    target_slot: Tuple[int, int, int],
    *,
    basis: str = "Z",
) -> SeedGadget:
    """Transform seed Z_{p,0,0} via fibre shift, info-column map, and optional ZX-duality fold tau."""
    code = seed.code
    p_s, q_s, m_s = seed.target_slot
    assert seed.basis == "Z" and q_s == 0 and m_s == 0, "transform expects a base Z_{p,0,0} seed"
    p_t, q_t, m_t = target_slot
    b = basis.upper()
    assert b in ("Z", "X")

    if b == "Z":
        assert p_t == p_s, f"Z seed p={p_s} cannot map to p={p_t} without rebuilding"
        col_j = code.info_cols[q_t]
        new_verts = [_shift_left_qubit(code, q, col_j, m_t) for q in seed.verts]
        new_phi0 = {_shift_xcheck_idx(code, ci, col_j, m_t): em for ci, em in seed.phi0_map.items()}
        target_z = code.z_log[(p_t, q_t, m_t % code.l)]
        target_x = 0
        got_z = 0
        for q in new_verts:
            got_z ^= 1 << q
        assert got_z == target_z, f"Transformed Z seed mismatch for {(p_t, q_t, m_t)}"
        phi1_x_v = [0] * len(new_verts)
        phi1_z_v = [1 << q for q in new_verts]
        phi0_z_x = [new_phi0.get(i, 0) for i in range(len(code.hx))]
        phi0_x_z = [0] * len(code.hz)
    else:
        # Fold tau maps q_L(col_i, col_j, m) -> q_L(col_j, col_i, m), sending Z_{p,q,m} -> X_{q,p,m}!
        # So to target X_{p_t, q_t, m_t}, shift Z_{p_s, 0, 0} (with p_s == q_t!) to col_j = info_cols[p_t], then apply tau!
        assert q_t == p_s, f"X target {(p_t, q_t, m_t)} requires base Z seed row_idx={q_t}, got {p_s}"
        col_j = code.info_cols[p_t]
        shifted_verts = [_shift_left_qubit(code, q, col_j, m_t) for q in seed.verts]
        new_verts = [code.tau_qubit(q) for q in shifted_verts]
        # Map xcheck_idx(row_a, col_b, m) -> zcheck_idx(col_b, row_a, m) under tau!
        new_phi0 = {}
        for ci, em in seed.phi0_map.items():
            ci_s = _shift_xcheck_idx(code, ci, col_j, m_t)
            fibre, mc = divmod(ci_s, code.l)
            row_a, col_b = divmod(fibre, code.nA)
            zi = code.zcheck_idx(col_b, row_a, mc)
            new_phi0[zi] = em
        target_x = code.x_log[(p_t, q_t, m_t % code.l)]
        target_z = 0
        got_x = 0
        for q in new_verts:
            got_x ^= 1 << q
        assert got_x == target_x, f"Transformed X seed mismatch for {(p_t, q_t, m_t)}"
        phi1_x_v = [1 << q for q in new_verts]
        phi1_z_v = [0] * len(new_verts)
        phi0_z_x = [0] * len(code.hx)
        phi0_x_z = [new_phi0.get(i, 0) for i in range(len(code.hz))]

    label = f"seed_{b}_{p_t}_{q_t}_{m_t}"
    merged = _assemble_merged_gadget(
        code, label, [(p_t, q_t, m_t % code.l, b)], target_x, target_z,
        len(new_verts), list(seed.edges), list(seed.cycles),
        phi1_x_v, phi1_z_v, phi0_z_x, phi0_x_z, expected_k_drop=1,
    )
    return SeedGadget(
        code=code, label=label, basis=b, target_slot=(p_t, q_t, m_t % code.l),
        verts=new_verts, edges=list(seed.edges), cycles=list(seed.cycles), phi0_map=new_phi0,
        mu2=seed.mu2, mstar=seed.mstar, rho_d_exact=seed.rho_d_exact,
        soundness_ge_1=seed.soundness_ge_1, omega_row_c=seed.omega_row_c,
        omega_col_c=seed.omega_col_c, boost_edges_added=seed.boost_edges_added,
        merged=merged,
    )


def _combine_seed_gadgets(
    gadgets: Sequence[SeedGadget],
    *,
    bridge: bool,
    label: str,
) -> MergedGadget:
    assert len(gadgets) >= 1
    code = gadgets[0].code
    assert all(g.code is code for g in gadgets)

    v_off = 0
    e_off = 0
    edges: List[Tuple[int, int]] = []
    cycles: List[int] = []
    phi1_x_v: List[int] = []
    phi1_z_v: List[int] = []
    phi0_z_x = [0] * len(code.hx)
    phi0_x_z = [0] * len(code.hz)
    comp_verts: List[List[int]] = []
    all_terms: List[Tuple[int, int, int, str]] = []
    target_x = 0
    target_z = 0
    v_anchors: List[int] = []

    for g in gadgets:
        v_anchors.append(v_off)
        comp_verts.append(list(range(v_off, v_off + g.n_V)))
        for u, w in g.edges:
            edges.append((u + v_off, w + v_off))
        for cm in g.cycles:
            cycles.append(cm << e_off)
        for q in g.verts:
            if g.basis == "Z":
                phi1_x_v.append(0)
                phi1_z_v.append(1 << q)
            else:
                phi1_x_v.append(1 << q)
                phi1_z_v.append(0)
        for ci, em in g.phi0_map.items():
            if g.basis == "Z":
                phi0_z_x[ci] ^= em << e_off
            else:
                phi0_x_z[ci] ^= em << e_off
        p, q, m = g.target_slot
        all_terms.append((p, q, m, g.basis))
        if g.basis == "Z":
            target_z ^= code.z_log[(p, q, m)]
        else:
            target_x ^= code.x_log[(p, q, m)]
        v_off += g.n_V
        e_off += g.n_E

    if bridge and len(gadgets) > 1:
        for i in range(len(gadgets) - 1):
            edges.append((v_anchors[i], v_anchors[i + 1]))
        comp_out = [list(range(v_off))]
        exp_drop = 1
    else:
        comp_out = comp_verts
        exp_drop = len(gadgets)

    return _assemble_merged_gadget(
        code, label, all_terms, target_x, target_z, v_off, edges, cycles,
        phi1_x_v, phi1_z_v, phi0_z_x, phi0_x_z,
        expected_k_drop=exp_drop, component_vertices=comp_out,
    )


def bridge_seed_gadgets(gadgets: Sequence[SeedGadget], label: str = "bridged_seeds") -> MergedGadget:
    """ZZJX Prop. IV.6: tree-bridge `b` seed gadgets into a single connected product measurement."""
    return _combine_seed_gadgets(gadgets, bridge=True, label=label)


def parallel_disjoint_seed_gadgets(gadgets: Sequence[SeedGadget], label: str = "parallel_seeds") -> MergedGadget:
    """ZZJX Prop. V.1: disjoint union of `b` seed gadgets measured simultaneously (`b` target outcomes)."""
    return _combine_seed_gadgets(gadgets, bridge=False, label=label)
