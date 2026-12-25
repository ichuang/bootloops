"""ZZJX Proposition D.6 spectral Laplacian & Lemma D.7 exact small-set soundness certifier."""
from __future__ import annotations

import cmath
import math
from fractions import Fraction
from typing import Dict, List, Optional, Sequence, Tuple

import numpy as np

from .ring import poly_exps


def _lifted_graph_adj(d1_R: Sequence[Sequence[int]], l: int) -> Tuple[int, List[Dict[int, int]], List[int]]:
    """Return (n_V, adj_multiset, deg) for the lifted multigraph B(d1_R)."""
    n_v = len(d1_R[0])
    n_V = n_v * l
    adj: List[Dict[int, int]] = [{} for _ in range(n_V)]
    deg = [0] * n_V
    for row in d1_R:
        for m in range(l):
            ends: List[int] = []
            for v_idx, poly in enumerate(row):
                if not poly:
                    continue
                for e_exp in poly_exps(poly, l):
                    ends.append(v_idx * l + ((m + e_exp) % l))
            assert len(ends) == 2
            u, w = ends
            if u == w:
                # Self-loop contributes 2 to degree, 0 to any cut boundary |∂S|
                deg[u] += 2
            else:
                adj[u][w] = adj[u].get(w, 0) + 1
                adj[w][u] = adj[w].get(u, 0) + 1
                deg[u] += 1
                deg[w] += 1
    return n_V, adj, deg


def compute_spectral_mu2(d1_R: Sequence[Sequence[int]], l: int) -> float:
    """Compute second smallest eigenvalue mu_2 of unnormalized graph Laplacian L = (d1^G)^* d1^G.

    Decomposes over Z_l characters x -> exp(2*pi*i*k/l) into l Hermitian |V|x|V| blocks (Prop. D.6).
    """
    n_v = len(d1_R[0])
    # Collect nonzero (r, [(v0, e0), (v1, e1)])
    edges: List[Tuple[Tuple[int, int], Tuple[int, int]]] = []
    for row in d1_R:
        terms: List[Tuple[int, int]] = []
        for v_idx, poly in enumerate(row):
            for e_exp in poly_exps(poly, l):
                terms.append((v_idx, e_exp))
        assert len(terms) == 2
        edges.append((terms[0], terms[1]))

    all_eigs: List[float] = []
    for k in range(l):
        theta = 2.0 * math.pi * k / l
        mat = np.zeros((n_v, n_v), dtype=np.complex128)
        for (v0, e0), (v1, e1) in edges:
            # In B(d1), edge (r, m) joins (v0, m+e0) and (v1, m+e1).
            # Row vector entry at character chi_k(x) = exp(i*theta): exp(i*theta*e0) at v0, -exp(i*theta*e1) at v1.
            c0 = cmath.exp(1j * theta * e0)
            c1 = -cmath.exp(1j * theta * e1)
            mat[v0, v0] += (c0.conjugate() * c0)
            mat[v1, v1] += (c1.conjugate() * c1)
            mat[v0, v1] += c0.conjugate() * c1
            mat[v1, v0] += c1.conjugate() * c0
        eigs = np.linalg.eigvalsh(mat)
        all_eigs.extend(float(x.real) for x in eigs)
    all_eigs.sort()
    return all_eigs[1] if len(all_eigs) >= 2 else 0.0


def lemma_d7_mstar(mu2: float, n_V: int, t: int) -> int:
    """Largest integer 1 <= m <= floor(n_V/2) with mu2 * m * (n_V - m) / n_V < t (0 if none)."""
    if mu2 <= 0.0:
        return n_V // 2
    mstar = 0
    for m in range(1, n_V // 2 + 1):
        if mu2 * m * (n_V - m) / n_V < t:
            mstar = m
        else:
            break
    return mstar


def _exact_min_cut_for_size(
    adj: List[Dict[int, int]],
    deg: List[int],
    n_v: int,
    l: int,
    target_m: int,
    *,
    max_nodes: int = 20_000_000,
) -> Tuple[Optional[int], int, bool]:
    """Exact minimum edge boundary min_{|S|=target_m} |∂S| over CONNECTED subsets S, using Z_l symmetry.

    Any minimizer of |∂S|/|S| (or min |∂S| at fixed m for connected sets) can be translated by Z_l
    so that its smallest vertex index lies in fibre position m_fib == 0 (i.e. vertex v_root = col*l).
    Returns (min_cut, nodes_visited, completed).
    """
    n_V = n_v * l
    cut_deg = [sum(adj[u].values()) for u in range(n_V)]
    if target_m == 1:
        return min(cut_deg[c * l] for c in range(n_v)), n_v, True

    # Upper bound from a greedy connected walk starting at each root
    best_cut = min(cut_deg[c * l] for c in range(n_v)) * target_m
    nodes = 0
    # Lower bound on marginal cut change per added vertex:
    # A vertex u added to S (currently size s) has at most sum of top-s multiedge weights into S.
    max_cut_deg = max(cut_deg)
    min_cut_deg = min(cut_deg)

    # Precompute for each vertex its sorted edge multiplicities (descending) to bound max gain when adding 1 vertex
    max_nbr_mult = max((max(d.values()) for d in adj if d), default=0)

    def max_possible_decrease_from_adding_r(cur_s: int, r: int) -> int:
        # Adding r vertices to a set of size cur_s can add up to (cur_s*r + r*(r-1)/2) internal pairs,
        # each canceling 2*mult boundary edges. Bound safely via max_nbr_mult and min_cut_deg.
        # Each added vertex u increases cut by cut_deg[u] - 2*e(u, S_prev).
        # Total decrease over remaining r steps <= 2*max_nbr_mult*(sum_{k=cur_s}^{cur_s+r-1} k) - r*min_cut_deg
        max_e = 0
        for k in range(cur_s, cur_s + r):
            # Also bounded by cut_deg[u] <= max_cut_deg so max decrease per vertex <= max_cut_deg
            max_e += min(max_cut_deg, 2 * max_nbr_mult * k - min_cut_deg)
        return max(0, max_e)

    # Even sharper: maintain exact frontier cut_delta!
    # We use canonical connected-subgraph enumeration (ESU / Wernicke style) rooted at v0 = c*l,
    # restricting all vertices in S to have index >= v0 (breaks Z_l translation symmetry!).
    # Wait: if v0 = col*l is the minimum vertex of S by key (m_fib, col), wait:
    # translating ANY nonempty S by -min_{u in S}(u % l) ensures at least one vertex has m_fib == 0!
    # Breaking symmetry strictly by (m_fib, col): require min_{u in S} key(u) == (0, col0)!
    # Key(u) = (u % l) * n_v + (u // l). Notice Z_l shift changes m_fib = u % l cleanly!
    def key(u: int) -> int:
        return (u % l) * n_v + (u // l)

    keys = [key(u) for u in range(n_V)]

    # Greedy warm start for tight best_cut upper bound
    for c0 in range(n_v):
        v0 = c0 * l
        in_s = {v0}
        c_val = cut_deg[v0]
        while len(in_s) < target_m:
            frontier = set()
            for x in in_s:
                for y in adj[x]:
                    if y not in in_s:
                        frontier.add(y)
            if not frontier:
                break
            nxt = min(frontier, key=lambda y: cut_deg[y] - 2 * sum(adj[y].get(x, 0) for x in in_s))
            c_val += cut_deg[nxt] - 2 * sum(adj[nxt].get(x, 0) for x in in_s)
            in_s.add(nxt)
        if len(in_s) == target_m and c_val < best_cut:
            best_cut = c_val

    # Sort remaining max possible drops for fast O(1) pruning
    rem_bound = [0] * (target_m + 1)
    for s in range(1, target_m):
        rem_bound[s] = max_possible_decrease_from_adding_r(s, target_m - s)

    # Also compute exact tight bound: each vertex in S can contribute at most cut_deg[v] and at least
    # max(0, cut_deg[v] - max_internal_to_m) — so cut >= sum_{v in S} min(cut_deg[v]) - 2*max_e_in_m
    completed = True
    # Track exact multiset counts of edges to S in array `conn`
    conn = [0] * n_V
    in_s_arr = bytearray(n_V)

    for c0 in range(n_v):
        v0 = c0 * l
        k0 = keys[v0]
        # Only vertices with key > k0 are eligible
        in_s_arr[v0] = 1
        init_cands = [y for y in adj[v0] if keys[y] > k0]
        for y in adj[v0]:
            conn[y] += adj[v0][y]
        # Sort candidates by smallest delta first for faster pruning
        init_cands.sort(key=lambda y: cut_deg[y] - 2 * conn[y])

        def dfs(s_size: int, cur_cut: int, cands: List[int]) -> None:
            nonlocal best_cut, nodes, completed
            nodes += 1
            if nodes > max_nodes:
                completed = False
                return
            if s_size == target_m:
                if cur_cut < best_cut:
                    best_cut = cur_cut
                return
            r = target_m - s_size
            if cur_cut - rem_bound[s_size] >= best_cut:
                return
            if len(cands) < r:
                # Could still discover more neighbors later; can't prune purely on len(cands)
                pass
            # Standard ESU branching: pick candidate u from cands, commit to including u,
            # exclude u from all subsequent sibling branches!
            for idx, u in enumerate(cands):
                if not completed:
                    return
                # Note: if r == 1, just scan remaining cands directly!
                new_cut = cur_cut + cut_deg[u] - 2 * conn[u]
                if r == 1:
                    nodes += 1
                    if new_cut < best_cut:
                        best_cut = new_cut
                    continue
                if new_cut - rem_bound[s_size + 1] >= best_cut:
                    # Wait: only skip u, not siblings, because another sibling may have smaller cut_deg or higher conn!
                    continue
                in_s_arr[u] = 1
                new_neighbors: List[int] = []
                for y, mult in adj[u].items():
                    conn[y] += mult
                    if not in_s_arr[y] and keys[y] > k0:
                        if conn[y] == mult:
                            # y was not adjacent to S before u! Wait: check if y already in cands[idx+1:]
                            # If y was excluded earlier (in cands[:idx]), conn[y] was > 0 before u? No, it was in cands[:idx] so conn[y] >= 1!
                            # So conn[y] == mult guarantees y was NEVER in any earlier cands list!
                            new_neighbors.append(y)
                next_cands = cands[idx + 1:] + new_neighbors
                dfs(s_size + 1, new_cut, next_cands)
                for y, mult in adj[u].items():
                    conn[y] -= mult
                in_s_arr[u] = 0

        dfs(1, cut_deg[v0], init_cands)
        for y in adj[v0]:
            conn[y] -= adj[v0][y]
        in_s_arr[v0] = 0
        if not completed:
            break

    return (best_cut if completed else None), nodes, completed


def certify_small_set_soundness(
    d1_R: Sequence[Sequence[int]],
    l: int,
    t: int,
    *,
    max_exact_m: int = 8,
    max_nodes_per_m: int = 20_000_000,
) -> Dict[str, object]:
    """Certify (t, rho_t)-soundness of d1_R via Lemma D.7 + exact small-set boundary minimization.

    Returns exact Fraction string `rho_t_exact` (numerator/denominator), `mu2`, `mstar`, and per-m table.
    NOTE: for any m where exact search cannot finish within `max_nodes_per_m`, falls back to the
    exact spectral lower bound `mu2 * (n_V - m) / n_V` and marks `exact=False` for that m!
    """
    n_V, adj, deg = _lifted_graph_adj(d1_R, l)
    n_v = len(d1_R[0])
    mu2 = compute_spectral_mu2(d1_R, l)
    mstar = lemma_d7_mstar(mu2, n_V, t)

    per_m: List[Dict[str, object]] = []
    best_rho: Optional[Fraction] = None
    best_rho_float = float("inf")
    all_exact = True

    for m in range(1, mstar + 1):
        spec_lb = mu2 * (n_V - m) / n_V
        if m <= max_exact_m:
            mc, nodes, ok = _exact_min_cut_for_size(adj, deg, n_v, l, m, max_nodes=max_nodes_per_m)
        else:
            mc, nodes, ok = None, 0, False
        if ok and mc is not None:
            ratio = Fraction(mc, m)
            per_m.append({
                "m": m, "min_cut": mc, "ratio": f"{ratio.numerator}/{ratio.denominator}",
                "exact": True, "nodes": nodes, "spectral_lb": f"{spec_lb:.6f}",
            })
            if float(ratio) < best_rho_float:
                best_rho_float = float(ratio)
                best_rho = ratio
        else:
            all_exact = False
            per_m.append({
                "m": m, "min_cut": None, "ratio": None,
                "exact": False, "nodes": nodes, "spectral_lb": f"{spec_lb:.6f}",
            })
            if spec_lb < best_rho_float:
                best_rho_float = spec_lb
                best_rho = None

    return {
        "n_V": n_V,
        "t": t,
        "mu2_str": f"{mu2:.6f}",
        "mstar": mstar,
        "rho_t_exact": f"{best_rho.numerator}/{best_rho.denominator}" if best_rho is not None else None,
        "rho_t_lower_str": f"{best_rho_float:.6f}" if best_rho_float < float("inf") else None,
        "all_m_exact": all_exact,
        "per_m": per_m,
    }
