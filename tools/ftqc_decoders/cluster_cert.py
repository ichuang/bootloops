"""Certified zero-float hypergraph cluster bounds for qLDPC decoders (`cluster_cert`).

Eliminates unverified `verified_component_radius` inputs by:
  1. Enforcing a provably local decoder (`localized(..., detector_range=r)` with
     `r >= 1` so disjoint components in `G^(r+1)` decode identically independently),
     explicitly refusing global decoders (`bp_osd`, `bp_lsd`, `relay_bp`, etc.).
  2. Verifying symmetry permutations (`verify_problem_orbits`) against check row
     space, joint check+observable row space, and mechanism priors for exact
     connected-animal counting (refusing forged permutations).
  3. Exhaustively certifying connected-cluster decoding through `t_cl` (and exact
     failing-cluster counts/weights through `max_cluster_size`) via root-sharded
     enumeration (`eval_cluster_shard` / `aggregate_cluster_shards`) compatible with
     parallel Slurm sweeps.
  4. Computing a non-singular finite-size truncated Peierls cluster-avoidance bound:
       LER <= min(1, sum_{s=t_cl+1}^{s_max} W_fail(s) + min(W_all(s_max+1), N*(e*D)^s_max * q_max^(s_max+1)))
     valid under both independent mechanism noise (`depolarizing`) and adversarial
     local-stochastic noise (`local-stochastic`), while honestly reporting the
     asymptotic convergence threshold `p_th_cert = 1 / (e_hi * D * max_mult)`.

Zero `float` or `complex` literals or calls appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb, lcm
from typing import Any

from .automorphisms import row_transform
from .decimal_bounds import RefusalError, fraction_to_outward_strs, parse_exact_probability
from .dem import DecodingProblem
from .linked_cluster import _mechanism_power_graph, decode_localized

_EULER_E_UPPER = Fraction(27183, 10_000)
_KP_SCALE = 10 ** 15


def _ceil_div(num: int, den: int) -> int:
    return (num + den - 1) // den


def verify_kp_tree_witness(
    adj: list[frozenset[int]],
    weights: list[Fraction],
    witness: dict[str, Any],
    *,
    t_scale: Fraction | None = None,
) -> tuple[bool, list[Fraction]]:
    """Verify an exact-rational heterogeneous BFS-tree / Kotecky-Preiss polymer witness.

    Supports both undirected vertex witnesses (`kind == 'vertex'`) and directed
    non-backtracking edge witnesses (`kind == 'directed_edge'`).
    Returns `(True, root_bounds)` where `root_bounds[u]` upper-bounds
    `sum_{C connected, min(C)=u} t^|C| prod_{m in C} weights[m]`.
    Raises `RefusalError('FORGED-KP-WITNESS', ...)` on any violation.
    """
    n = len(adj)
    if len(weights) != n:
        raise RefusalError("FORGED-KP-WITNESS", "weights length mismatch")
    if not isinstance(witness, dict):
        raise RefusalError("FORGED-KP-WITNESS", "witness must be a dict")

    t_val = Fraction(str(witness.get("t_scale", "1"))) if t_scale is None else Fraction(t_scale)
    if t_val < Fraction(1, 1):
        raise RefusalError("FORGED-KP-WITNESS", f"t_scale must be >= 1, got {t_val}")
    kind = witness.get("kind", "vertex")
    scale = int(witness.get("scale", _KP_SCALE))
    if scale < 10 ** 6:
        raise RefusalError("FORGED-KP-WITNESS", f"witness scale {scale} too small")

    if kind == "vertex":
        raw_y = witness.get("y")
        if not isinstance(raw_y, list) or len(raw_y) != n:
            raise RefusalError("FORGED-KP-WITNESS", f"vertex witness y must have length {n}")
        y_int = [int(x) for x in raw_y]
        if any(x <= 0 for x in y_int):
            raise RefusalError("FORGED-KP-WITNESS", "KP vertex witness entries must be strictly positive")

        root_bounds: list[Fraction] = [Fraction(0, 1)] * n
        is_complete = n > 200 and all(len(a) == n - 1 for a in adj)
        if is_complete:
            pref = [scale] * (n + 1)
            suff = [scale] * (n + 1)
            for i in range(n):
                pref[i + 1] = _ceil_div(pref[i] * (scale + y_int[i]), scale)
            for i in range(n - 1, -1, -1):
                suff[i] = _ceil_div((scale + y_int[i]) * suff[i + 1], scale)
            for u in range(n):
                prod_all = _ceil_div(pref[u] * suff[u + 1], scale)
                prod_gt = suff[u + 1]
                lhs = t_val * weights[u] * Fraction(prod_all, scale)
                rhs = Fraction(y_int[u], scale)
                if lhs > rhs:
                    raise RefusalError(
                        "FORGED-KP-WITNESS",
                        f"Vertex {u} violates KP tree inequality: {lhs} > {rhs}",
                    )
                root_bounds[u] = t_val * weights[u] * Fraction(prod_gt, scale)
            return True, root_bounds

        t_num, t_den = t_val.numerator, t_val.denominator
        scale_m1 = scale - 1
        for u in range(n):
            prod_all = scale
            prod_gt = scale
            for v in adj[u]:
                fac = scale + y_int[v]
                prod_all = (prod_all * fac + scale_m1) // scale
                if v > u:
                    prod_gt = (prod_gt * fac + scale_m1) // scale
            wu = weights[u]
            if t_num * wu.numerator * prod_all > t_den * wu.denominator * y_int[u]:
                lhs = t_val * wu * Fraction(prod_all, scale)
                rhs = Fraction(y_int[u], scale)
                raise RefusalError(
                    "FORGED-KP-WITNESS",
                    f"Vertex {u} violates KP tree inequality: {lhs} > {rhs}",
                )
            root_bounds[u] = t_val * wu * Fraction(prod_gt, scale)
        return True, root_bounds

    if kind == "directed_edge":
        edges = witness.get("edges")
        raw_y = witness.get("y_edge")
        if not isinstance(edges, list) or not isinstance(raw_y, list) or len(edges) != len(raw_y):
            raise RefusalError("FORGED-KP-WITNESS", "directed_edge witness requires matching edges and y_edge")
        edge_idx: dict[tuple[int, int], int] = {}
        for idx, pair in enumerate(edges):
            if not isinstance(pair, (list, tuple)) or len(pair) != 2:
                raise RefusalError("FORGED-KP-WITNESS", f"invalid edge pair at {idx}")
            edge_idx[(int(pair[0]), int(pair[1]))] = idx
        y_int = [int(x) for x in raw_y]
        if any(x <= 0 for x in y_int):
            raise RefusalError("FORGED-KP-WITNESS", "KP edge witness entries must be strictly positive")

        # Verify every directed edge (p, u) in G has an entry and satisfies the inequality
        for u in range(n):
            # Total product over all v in N(u) via prefix/suffix integer ceilings
            nbrs = sorted(adj[u])
            deg = len(nbrs)
            y_out = []
            for v in nbrs:
                e_id = edge_idx.get((u, v))
                if e_id is None:
                    raise RefusalError("FORGED-KP-WITNESS", f"Missing directed edge ({u}, {v})")
                y_out.append(y_int[e_id])
            pref = [scale] * (deg + 1)
            suff = [scale] * (deg + 1)
            for k in range(deg):
                pref[k + 1] = _ceil_div(pref[k] * (scale + y_out[k]), scale)
            for k in range(deg - 1, -1, -1):
                suff[k] = _ceil_div(suff[k + 1] * (scale + y_out[k]), scale)
            for k, p_nbr in enumerate(nbrs):
                e_pu = edge_idx.get((p_nbr, u))
                if e_pu is None:
                    raise RefusalError("FORGED-KP-WITNESS", f"Missing directed edge ({p_nbr}, {u})")
                prod_ex = _ceil_div(pref[k] * suff[k + 1], scale)
                lhs = t_val * weights[u] * Fraction(prod_ex, scale)
                rhs = Fraction(y_int[e_pu], scale)
                if lhs > rhs:
                    raise RefusalError(
                        "FORGED-KP-WITNESS",
                        f"Directed edge ({p_nbr}->{u}) violates KP tree inequality: {lhs} > {rhs}",
                    )

        root_bounds = [Fraction(0, 1)] * n
        for u in range(n):
            prod_gt = scale
            for v in adj[u]:
                if v > u:
                    prod_gt = _ceil_div(prod_gt * (scale + y_int[edge_idx[(u, v)]]), scale)
            root_bounds[u] = t_val * weights[u] * Fraction(prod_gt, scale)
        return True, root_bounds

    raise RefusalError("FORGED-KP-WITNESS", f"Unknown KP witness kind {kind!r}")


def _equitable_partition_for_kp(
    adj: list[frozenset[int]],
    w_fix: list[int],
    orbit_seed: list[int] | None = None,
) -> tuple[list[int], list[list[int]], list[list[tuple[int, int]]]]:
    """Compute 1-WL equitable partition of `(adj, w_fix)` for orbit-collapsed KP iteration."""
    n = len(adj)
    if n == 0:
        return [], [], []
    init_sig = [
        (orbit_seed[u] if orbit_seed is not None else 0, w_fix[u], len(adj[u]))
        for u in range(n)
    ]
    sig_map: dict[Any, int] = {}
    cls = [0] * n
    for u, s in enumerate(init_sig):
        cid = sig_map.get(s)
        if cid is None:
            cid = len(sig_map)
            sig_map[s] = cid
        cls[u] = cid
    k_cls = len(sig_map)
    nbr_lists = [sorted(a) for a in adj]
    for _ in range(12):
        if k_cls >= n:
            break
        sigs: list[tuple[Any, ...]] = [()] * n
        for u in range(n):
            counts: dict[int, int] = {}
            for v in nbr_lists[u]:
                cv = cls[v]
                counts[cv] = counts.get(cv, 0) + 1
            sigs[u] = (cls[u], tuple(sorted(counts.items())))
        nxt_map: dict[tuple[Any, ...], int] = {}
        nxt_cls = [0] * n
        for u, s in enumerate(sigs):
            cid = nxt_map.get(s)
            if cid is None:
                cid = len(nxt_map)
                nxt_map[s] = cid
            nxt_cls[u] = cid
        cls = nxt_cls
        if len(nxt_map) == k_cls:
            break
        k_cls = len(nxt_map)

    classes: list[list[int]] = [[] for _ in range(k_cls)]
    for u, cid in enumerate(cls):
        classes[cid].append(u)
    nbr_mults: list[list[tuple[int, int]]] = []
    for members in classes:
        rep = members[0]
        counts: dict[int, int] = {}
        for v in nbr_lists[rep]:
            cv = cls[v]
            counts[cv] = counts.get(cv, 0) + 1
        nbr_mults.append(sorted(counts.items()))
    return cls, classes, nbr_mults


def solve_kp_tree_witness_orbit(
    adj: list[frozenset[int]],
    weights: list[Fraction],
    orbits: list[Any] | None = None,
    *,
    t_scale: Fraction = Fraction(1, 1),
    directed: bool | None = None,
    max_iters: int = 80,
    _precomputed_partition: tuple[list[int], list[list[int]], list[list[tuple[int, int]]]] | None = None,
) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
    """Solve KP tree witness collapsed on equitable / orbit classes, expanding & strictly verifying."""
    n = len(adj)
    if n == 0:
        w0: dict[str, Any] = {"kind": "vertex", "scale": _KP_SCALE, "t_scale": f"{t_scale.numerator}/{t_scale.denominator}", "y": []}
        return True, w0, []
    if len(weights) != n:
        raise RefusalError("INVALID-KP-INPUT", "weights length mismatch")
    if t_scale < Fraction(1, 1):
        raise RefusalError("INVALID-KP-INPUT", "t_scale must be >= 1")

    scale = _KP_SCALE
    w_num = [t_scale * w for w in weights]
    w_fix = [max(1, _ceil_div(wn.numerator * scale, wn.denominator)) for wn in w_num]
    orbit_seed: list[int] | None = None
    if orbits:
        orbit_seed = [0] * n
        for idx, orb in enumerate(orbits):
            members = orb["members"] if isinstance(orb, dict) else orb
            for u in members:
                orbit_seed[int(u)] = idx

    if _precomputed_partition is not None:
        cls, classes, nbr_mults = _precomputed_partition
    else:
        cls, classes, nbr_mults = _equitable_partition_for_kp(adj, w_fix, orbit_seed)
    k_cls = len(classes)
    if k_cls >= n:
        return solve_kp_tree_witness(
            adj,
            weights,
            t_scale=t_scale,
            directed=directed,
            max_iters=max_iters,
            _use_orbit_collapse=False,
        )

    total_dir_edges = sum(len(a) for a in adj)
    use_directed = (total_dir_edges <= 4_000) if directed is None else directed
    w_fix_c = [w_fix[classes[c][0]] for c in range(k_cls)]
    tol_step = scale // 10 ** 9

    if not use_directed:
        y_c = [max(1, wf) for wf in w_fix_c]
        converged = False
        max_rel_diff = 0
        for _ in range(max_iters):
            nxt_c = [0] * k_cls
            max_rel_diff = 0
            cap_hit = False
            for c in range(k_cls):
                prod = scale
                for cn, mult in nbr_mults[c]:
                    fac = scale + y_c[cn]
                    for _m in range(mult):
                        prod = _ceil_div(prod * fac, scale)
                        if prod > 10 * scale:
                            cap_hit = True
                            break
                    if cap_hit:
                        break
                if cap_hit:
                    break
                val = _ceil_div(w_fix_c[c] * prod, scale)
                if val > 10 * scale:
                    cap_hit = True
                    break
                nxt_c[c] = max(1, val)
                diff = abs(nxt_c[c] - y_c[c])
                if diff > max_rel_diff:
                    max_rel_diff = diff
            if cap_hit:
                return False, None, None
            y_c = nxt_c
            if max_rel_diff <= tol_step:
                converged = True
                break
        if not converged or max_rel_diff > 0:
            y_c = [max(1, _ceil_div(val * 1001, 1000)) for val in y_c]
        wit = {
            "kind": "vertex",
            "scale": scale,
            "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
            "y": [y_c[cls[u]] for u in range(n)],
        }
        try:
            _, root_bounds = verify_kp_tree_witness(adj, weights, wit, t_scale=t_scale)
            return True, wit, root_bounds
        except RefusalError:
            y_c_bump = [max(1, _ceil_div(val * 1001, 1000)) for val in y_c]
            wit_b = {
                "kind": "vertex",
                "scale": scale,
                "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
                "y": [y_c_bump[cls[u]] for u in range(n)],
            }
            try:
                _, root_bounds = verify_kp_tree_witness(adj, weights, wit_b, t_scale=t_scale)
                return True, wit_b, root_bounds
            except RefusalError:
                return False, None, None

    # Directed-edge collapse on equitable class pairs `(c_u, c_v)`
    pair_idx: dict[tuple[int, int], int] = {}
    pairs: list[tuple[int, int]] = []
    for cu in range(k_cls):
        for cn, _mult in nbr_mults[cu]:
            if (cu, cn) not in pair_idx:
                pair_idx[(cu, cn)] = len(pairs)
                pairs.append((cu, cn))
    m_cls = len(pairs)
    if m_cls == 0:
        wit_empty: dict[str, Any] = {
            "kind": "vertex",
            "scale": scale,
            "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
            "y": [max(1, wf) for wf in w_fix],
        }
        _, root_bounds = verify_kp_tree_witness(adj, weights, wit_empty, t_scale=t_scale)
        return True, wit_empty, root_bounds

    y_ec = [w_fix_c[cv] for (_cu, cv) in pairs]
    out_cls_seq = [[cn for cn, mult in nbr_mults[cu] for _m in range(mult)] for cu in range(k_cls)]
    first_pos_of_cn = []
    for cu in range(k_cls):
        pos_map: dict[int, int] = {}
        for idx, cn in enumerate(out_cls_seq[cu]):
            if cn not in pos_map:
                pos_map[cn] = idx
        first_pos_of_cn.append(pos_map)

    converged = False
    max_diff = 0
    for _ in range(max_iters):
        nxt_ec = [0] * m_cls
        max_diff = 0
        cap_hit = False
        for cu in range(k_cls):
            seq = out_cls_seq[cu]
            deg = len(seq)
            pref = [scale] * (deg + 1)
            suff = [scale] * (deg + 1)
            for k in range(deg):
                pref[k + 1] = _ceil_div(pref[k] * (scale + y_ec[pair_idx[(cu, seq[k])]]), scale)
                if pref[k + 1] > 10 * scale:
                    cap_hit = True
                    break
            if cap_hit:
                break
            for k in range(deg - 1, -1, -1):
                suff[k] = _ceil_div(suff[k + 1] * (scale + y_ec[pair_idx[(cu, seq[k])]]), scale)
                if suff[k] > 10 * scale:
                    cap_hit = True
                    break
            if cap_hit:
                break
            wfu = w_fix_c[cu]
            for cp, k_pos in first_pos_of_cn[cu].items():
                prod_ex = _ceil_div(pref[k_pos] * suff[k_pos + 1], scale)
                val = max(1, _ceil_div(wfu * prod_ex, scale))
                if val > 10 * scale:
                    cap_hit = True
                    break
                eid = pair_idx[(cp, cu)]
                nxt_ec[eid] = val
                d = abs(val - y_ec[eid])
                if d > max_diff:
                    max_diff = d
            if cap_hit:
                break
        if cap_hit:
            return False, None, None
        y_ec = nxt_ec
        if max_diff <= tol_step:
            converged = True
            break
    if not converged or max_diff > 0:
        y_ec = [max(1, _ceil_div(val * 1001, 1000)) for val in y_ec]
    edges: list[tuple[int, int]] = []
    y_e: list[int] = []
    for u in range(n):
        cu = cls[u]
        for v in sorted(adj[u]):
            edges.append((u, v))
            y_e.append(y_ec[pair_idx[(cu, cls[v])]])
    wit_d = {
        "kind": "directed_edge",
        "scale": scale,
        "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
        "edges": [list(e) for e in edges],
        "y_edge": y_e,
    }
    try:
        _, root_bounds = verify_kp_tree_witness(adj, weights, wit_d, t_scale=t_scale)
        return True, wit_d, root_bounds
    except RefusalError:
        y_e_b = [max(1, _ceil_div(val * 1001, 1000)) for val in y_e]
        wit_db = {
            "kind": "directed_edge",
            "scale": scale,
            "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
            "edges": wit_d["edges"],
            "y_edge": y_e_b,
        }
        try:
            _, root_bounds = verify_kp_tree_witness(adj, weights, wit_db, t_scale=t_scale)
            return True, wit_db, root_bounds
        except RefusalError:
            return False, None, None


def solve_kp_tree_witness(
    adj: list[frozenset[int]],
    weights: list[Fraction],
    *,
    t_scale: Fraction = Fraction(1, 1),
    directed: bool | None = None,
    max_iters: int = 80,
    _use_orbit_collapse: bool = True,
) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
    """Solve for an exact-rational heterogeneous BFS-tree / KP witness at scale `t_scale`.

    Uses integer-scaled fixed-point iteration `(Phi_t)` with upward rounding and verifies
    the final witness strictly with `verify_kp_tree_witness`. Automatically collapses
    equitable vertex classes when symmetry exists.
    """
    n = len(adj)
    if n == 0:
        w0: dict[str, Any] = {"kind": "vertex", "scale": _KP_SCALE, "t_scale": f"{t_scale.numerator}/{t_scale.denominator}", "y": []}
        return True, w0, []
    if len(weights) != n:
        raise RefusalError("INVALID-KP-INPUT", "weights length mismatch")
    if t_scale < Fraction(1, 1):
        raise RefusalError("INVALID-KP-INPUT", "t_scale must be >= 1")

    total_dir_edges = sum(len(a) for a in adj)
    use_directed = (total_dir_edges <= 4_000) if directed is None else directed
    scale = _KP_SCALE
    w_num = [t_scale * w for w in weights]
    w_fix = [max(1, _ceil_div(wn.numerator * scale, wn.denominator)) for wn in w_num]

    if _use_orbit_collapse and n > 32:
        _cls, classes, _nm = _equitable_partition_for_kp(adj, w_fix)
        if len(classes) < n:
            return solve_kp_tree_witness_orbit(
                adj, weights, classes, t_scale=t_scale, directed=directed, max_iters=max_iters
            )

    if not use_directed:
        y = [max(1, wf) for wf in w_fix]
        is_complete = n > 200 and all(len(a) == n - 1 for a in adj)
        nbr_lists = [] if is_complete else [sorted(a) for a in adj]
        converged = False
        tol_step = scale // 10 ** 9
        for _ in range(max_iters):
            nxt = [0] * n
            max_rel_diff = 0
            cap_hit = False
            if is_complete:
                pref = [scale] * (n + 1)
                suff = [scale] * (n + 1)
                for i in range(n):
                    pref[i + 1] = _ceil_div(pref[i] * (scale + y[i]), scale)
                    if pref[i + 1] > 10 * scale:
                        cap_hit = True
                        break
                if cap_hit:
                    return False, None, None
                for i in range(n - 1, -1, -1):
                    suff[i] = _ceil_div((scale + y[i]) * suff[i + 1], scale)
                    if suff[i] > 10 * scale:
                        cap_hit = True
                        break
                if cap_hit:
                    return False, None, None
                for u in range(n):
                    prod = _ceil_div(pref[u] * suff[u + 1], scale)
                    val = _ceil_div(w_fix[u] * prod, scale)
                    if val > 10 * scale:
                        cap_hit = True
                        break
                    nxt[u] = max(1, val)
                    diff = abs(nxt[u] - y[u])
                    if diff > max_rel_diff:
                        max_rel_diff = diff
                if cap_hit:
                    return False, None, None
            else:
                for u in range(n):
                    prod = scale
                    for v in nbr_lists[u]:
                        prod = _ceil_div(prod * (scale + y[v]), scale)
                        if prod > 10 * scale:
                            cap_hit = True
                            break
                    if cap_hit:
                        break
                    val = _ceil_div(w_fix[u] * prod, scale)
                    if val > 10 * scale:
                        cap_hit = True
                        break
                    nxt[u] = max(1, val)
                    diff = abs(nxt[u] - y[u])
                    if diff > max_rel_diff:
                        max_rel_diff = diff
                if cap_hit:
                    return False, None, None
            y = nxt
            if max_rel_diff <= tol_step:
                converged = True
                break
        if not converged or max_rel_diff > 0:
            y = [max(1, _ceil_div(val * 1001, 1000)) for val in y]
        wit = {
            "kind": "vertex",
            "scale": scale,
            "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
            "y": y,
        }
        try:
            _, root_bounds = verify_kp_tree_witness(adj, weights, wit, t_scale=t_scale)
            return True, wit, root_bounds
        except RefusalError:
            return False, None, None

    # Directed non-backtracking edge iteration
    edges: list[tuple[int, int]] = []
    edge_idx: dict[tuple[int, int], int] = {}
    nbr_lists = [sorted(a) for a in adj]
    for u in range(n):
        for v in nbr_lists[u]:
            edge_idx[(u, v)] = len(edges)
            edges.append((u, v))
    m_dir = len(edges)
    if m_dir == 0:
        wit_empty: dict[str, Any] = {
            "kind": "vertex",
            "scale": scale,
            "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
            "y": [max(1, wf) for wf in w_fix],
        }
        _, root_bounds = verify_kp_tree_witness(adj, weights, wit_empty, t_scale=t_scale)
        return True, wit_empty, root_bounds

    out_e = [[edge_idx[(u, v)] for v in nbr_lists[u]] for u in range(n)]
    in_e = [[edge_idx[(v, u)] for v in nbr_lists[u]] for u in range(n)]
    y_e = [w_fix[v] for (_u, v) in edges]
    converged = False
    tol_step = scale // 10 ** 9
    for _ in range(max_iters):
        nxt_e = [0] * m_dir
        max_diff = 0
        cap_hit = False
        for u in range(n):
            oes = out_e[u]
            ies = in_e[u]
            deg = len(oes)
            pref = [scale] * (deg + 1)
            suff = [scale] * (deg + 1)
            for k in range(deg):
                pref[k + 1] = _ceil_div(pref[k] * (scale + y_e[oes[k]]), scale)
                if pref[k + 1] > 10 * scale:
                    cap_hit = True
                    break
            if cap_hit:
                break
            for k in range(deg - 1, -1, -1):
                suff[k] = _ceil_div(suff[k + 1] * (scale + y_e[oes[k]]), scale)
                if suff[k] > 10 * scale:
                    cap_hit = True
                    break
            if cap_hit:
                break
            wfu = w_fix[u]
            for k in range(deg):
                prod_ex = _ceil_div(pref[k] * suff[k + 1], scale)
                val = max(1, _ceil_div(wfu * prod_ex, scale))
                if val > 10 * scale:
                    cap_hit = True
                    break
                eid = ies[k]
                nxt_e[eid] = val
                d = abs(val - y_e[eid])
                if d > max_diff:
                    max_diff = d
            if cap_hit:
                break
        if cap_hit:
            return False, None, None
        y_e = nxt_e
        if max_diff <= tol_step:
            converged = True
            break
    if not converged or max_diff > 0:
        y_e = [max(1, _ceil_div(val * 1001, 1000)) for val in y_e]
    wit_d = {
        "kind": "directed_edge",
        "scale": scale,
        "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
        "edges": [list(e) for e in edges],
        "y_edge": y_e,
    }
    try:
        _, root_bounds = verify_kp_tree_witness(adj, weights, wit_d, t_scale=t_scale)
        return True, wit_d, root_bounds
    except RefusalError:
        return False, None, None


def _pow_ceil_scaled(base: int, exp: int, scale: int, cap: int) -> int | None:
    """Compute integer-scaled upper bound for `(base / scale)^exp * scale` via repeated squaring."""
    res = scale
    cur = base
    e = exp
    while e > 0:
        if e & 1:
            res = _ceil_div(res * cur, scale)
            if res > cap:
                return None
        e >>= 1
        if e > 0:
            cur = _ceil_div(cur * cur, scale)
            if cur > cap:
                return None
    return res


def solve_orbit_kp_tree_witness(
    adj: list[frozenset[int]],
    weights: list[Fraction],
    orbits: list[dict[str, Any]],
    *,
    t_scale: Fraction = Fraction(1, 1),
    max_iters: int = 80,
    verify_full: bool = True,
) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
    """Orbit-compressed KP fixed-point solver expanded & certified by `verify_kp_tree_witness`.

    Collapses the fixed-point iteration from `N` mechanisms to `len(orbits)` orbit
    representatives, then expands to a full `"vertex"` witness and checks every vertex
    strictly with `verify_kp_tree_witness` (falling back to dense `solve_kp_tree_witness`
    only if `adj` or `weights` break orbit invariance).
    """
    n = len(adj)
    if n == 0:
        return solve_kp_tree_witness(adj, weights, t_scale=t_scale, max_iters=max_iters)
    if len(weights) != n or not orbits:
        return solve_kp_tree_witness(adj, weights, t_scale=t_scale, max_iters=max_iters)

    mech_to_orbit = [-1] * n
    orb_roots: list[int] = []
    for orb_idx, orb in enumerate(orbits):
        members = orb.get("members") or []
        if not members:
            return solve_kp_tree_witness(adj, weights, t_scale=t_scale, max_iters=max_iters)
        r_a = int(orb.get("root", members[0]))
        w_r = weights[r_a]
        for u in members:
            u_i = int(u)
            if not (0 <= u_i < n) or mech_to_orbit[u_i] != -1 or weights[u_i] != w_r:
                return solve_kp_tree_witness(adj, weights, t_scale=t_scale, max_iters=max_iters)
            mech_to_orbit[u_i] = orb_idx
        orb_roots.append(r_a)
    if any(x < 0 for x in mech_to_orbit):
        return solve_kp_tree_witness(adj, weights, t_scale=t_scale, max_iters=max_iters)

    n_orb = len(orbits)
    orb_adj: list[list[tuple[int, int]]] = []
    for a, r_a in enumerate(orb_roots):
        cnts: dict[int, int] = {}
        for v in adj[r_a]:
            b = mech_to_orbit[v]
            cnts[b] = cnts.get(b, 0) + 1
        orb_adj.append(sorted(cnts.items()))

    scale = _KP_SCALE
    cap = 10 * scale
    tol_step = scale // 10 ** 9
    w_fix_orb = [
        max(1, _ceil_div((t_scale * weights[r_a]).numerator * scale, (t_scale * weights[r_a]).denominator))
        for r_a in orb_roots
    ]
    Y = [max(1, wf) for wf in w_fix_orb]
    converged = False
    max_rel_diff = 0
    for _ in range(max_iters):
        nxt = [0] * n_orb
        max_rel_diff = 0
        for a in range(n_orb):
            prod = scale
            for b, mult in orb_adj[a]:
                pw = _pow_ceil_scaled(scale + Y[b], mult, scale, cap)
                if pw is None:
                    return False, None, None
                prod = _ceil_div(prod * pw, scale)
                if prod > cap:
                    return False, None, None
            val = _ceil_div(w_fix_orb[a] * prod, scale)
            if val > cap:
                return False, None, None
            nxt[a] = max(1, val)
            diff = abs(nxt[a] - Y[a])
            if diff > max_rel_diff:
                max_rel_diff = diff
        Y = nxt
        if max_rel_diff <= tol_step:
            converged = True
            break

    if not converged or max_rel_diff > 0:
        Y = [max(1, _ceil_div(val * 1001, 1000)) for val in Y]
    # Verify exact orbit inequality for every orbit first (O(|O|^2))
    for a, r_a in enumerate(orb_roots):
        prod_a = scale
        for b, mult in orb_adj[a]:
            pw = _pow_ceil_scaled(scale + Y[b], mult, scale, 100 * scale)
            if pw is None:
                return False, None, None
            prod_a = _ceil_div(prod_a * pw, scale)
        lhs = t_scale * weights[r_a] * Fraction(prod_a, scale)
        rhs = Fraction(Y[a], scale)
        if lhs > rhs:
            return False, None, None
    y_full = [Y[mech_to_orbit[u]] for u in range(n)]
    wit = {
        "kind": "vertex",
        "scale": scale,
        "t_scale": f"{t_scale.numerator}/{t_scale.denominator}",
        "y": y_full,
    }
    if not verify_full:
        return True, wit, None
    try:
        _, root_bounds = verify_kp_tree_witness(adj, weights, wit, t_scale=t_scale)
        return True, wit, root_bounds
    except RefusalError:
        return solve_kp_tree_witness(adj, weights, t_scale=t_scale, max_iters=max_iters)


def compute_kp_threshold_and_tail(
    problem: DecodingProblem,
    adj: list[frozenset[int]],
    physical_p: Fraction,
    noise: str,
    *,
    s_rem: int,
    exact_checked_weights: dict[int, Fraction] | None = None,
    bisect_steps: int = 10,
    orbits: list[dict[str, Any]] | None = None,
    known_kp_threshold_p: Fraction | None = None,
    known_threshold_p: Fraction | None = None,
) -> dict[str, Any]:
    """Compute certified heterogeneous KP threshold `p_th_KP` and optimal-t tail bound at `s_rem`."""
    if physical_p <= 0:
        return {
            "kp_threshold_p": known_threshold_p if known_threshold_p is not None else Fraction(1, 1),
            "kp_threshold_p_exact": "1/1",
            "kp_threshold_witness": None,
            "kp_asymptotic_subthreshold_at_p": True,
            "kp_tail_ub": Fraction(0, 1),
            "kp_t_scale": Fraction(1, 1),
            "kp_witness_verified": True,
            "kp_witness_kind": "trivial_zero_p",
        }

    weights_at_p, _mm, _nn = _mechanism_weights(problem, physical_p, noise)
    # Unit-p multipliers `mult_u = weights_at_p[u] / physical_p`
    mults = [w / physical_p for w in weights_at_p]
    mult_sig_map: dict[Fraction, int] = {}
    mult_sig = [mult_sig_map.setdefault(m, len(mult_sig_map)) for m in mults]
    pre_part = _equitable_partition_for_kp(adj, mult_sig)
    use_pre_part = len(pre_part[1]) < len(adj)

    def _solve_kp_fast(w_vec: list[Fraction], ts: Fraction) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
        if use_pre_part:
            return solve_kp_tree_witness_orbit(
                adj, w_vec, None, t_scale=ts, _precomputed_partition=pre_part
            )
        return solve_kp_tree_witness(adj, w_vec, t_scale=ts)

    def _solve_kp(w_vec: list[Fraction], t_val: Fraction, *, verify_full: bool = True) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
        if orbits is not None:
            return solve_orbit_kp_tree_witness(adj, w_vec, orbits, t_scale=t_val, verify_full=verify_full)
        return solve_kp_tree_witness(adj, w_vec, t_scale=t_val)

    def feasible_at_fast(p_cand: Fraction) -> tuple[bool, dict[str, Any] | None]:
        w_cand = [min(Fraction(1, 1), m * p_cand) for m in mults]
        ok_f, w_f, _ = _solve_kp(w_cand, Fraction(1, 1), verify_full=False)
        return ok_f, w_f

    def feasible_at(p_cand: Fraction) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
        w_cand = [min(Fraction(1, 1), m * p_cand) for m in mults]
        if orbits is not None and not use_pre_part:
            return _solve_kp(w_cand, Fraction(1, 1))
        return _solve_kp_fast(w_cand, Fraction(1, 1))

    eff_known_p = known_threshold_p if known_threshold_p is not None else known_kp_threshold_p
    best_p_wit: dict[str, Any] | None = None
    if eff_known_p is not None:
        best_p = eff_known_p
        ok_cur = physical_p <= best_p
        wit_cur = None
        if ok_cur:
            ok_cur, wit_cur, _rb_cur = feasible_at(physical_p)
    else:
        # Find bracket [lo, hi] for p_th_KP
        ok_cur, wit_cur, _rb_cur = feasible_at(physical_p)
        if ok_cur:
            lo = physical_p
            best_p_wit = wit_cur
            hi = min(Fraction(1, 2), physical_p * 2)
            while hi < Fraction(1, 2):
                ok_hi, wit_hi, _ = feasible_at(hi)
                if not ok_hi:
                    break
                lo = hi
                best_p_wit = wit_hi
                hi = min(Fraction(1, 2), hi * 2)
            if hi == Fraction(1, 2):
                ok_half, wit_half, _ = feasible_at(hi)
                if ok_half:
                    lo = hi
                    best_p_wit = wit_half
        else:
            hi = physical_p
            lo = physical_p / 2
            for _ in range(20):
                ok_lo, wit_lo, _ = feasible_at(lo)
                if ok_lo:
                    best_p_wit = wit_lo
                    break
                hi = lo
                lo = lo / 2

        best_p = lo
        if hi > lo and bisect_steps > 0:
            a, b = lo, hi
            for _ in range(bisect_steps):
                mid = (a + b) / 2
                ok_mid, wit_mid, _ = feasible_at(mid)
                if ok_mid:
                    a = mid
                    best_p_wit = wit_mid
                else:
                    b = mid
            best_p = a
        if best_p_wit is None:
            ok_bp, best_p_wit_cand, _ = feasible_at(best_p)
            if ok_bp:
                best_p_wit = best_p_wit_cand

    if not ok_cur:
        return {
            "kp_threshold_p": best_p,
            "kp_threshold_p_exact": f"{best_p.numerator}/{best_p.denominator}",
            "kp_threshold_witness": best_p_wit,
            "kp_asymptotic_subthreshold_at_p": False,
            "kp_tail_ub": None,
            "kp_t_scale": None,
            "kp_witness_verified": False,
            "kp_witness_kind": None,
            "kp_threshold_witness": best_p_wit,
        }

    # Optimize rational scaling t >= 1 at `physical_p` to minimize t^(-s_rem) * (sum_u y_u^root(t) - sum_{k<s_rem} t^k W_k)
    best_tail: Fraction | None = None
    best_t = Fraction(1, 1)
    best_wit = wit_cur

    def eval_t(t_val: Fraction) -> tuple[bool, Fraction | None, dict[str, Any] | None]:
        if orbits is not None and not use_pre_part:
            ok_t, wit_t, rb_t = _solve_kp(weights_at_p, t_val)
        else:
            ok_t, wit_t, rb_t = _solve_kp_fast(weights_at_p, t_val)
        if not ok_t or rb_t is None:
            return False, None, None
        root_sum = sum(rb_t, Fraction(0, 1))
        if exact_checked_weights:
            sub_sum = sum(
                (t_val ** k) * exact_checked_weights.get(k, Fraction(0, 1))
                for k in range(1, s_rem)
            )
            net = max(Fraction(0, 1), root_sum - sub_sum)
        else:
            net = root_sum
        tail = net / (t_val ** s_rem)
        return True, tail, wit_t

    _, t1_tail, _ = eval_t(Fraction(1, 1))
    best_tail = t1_tail

    # Exponentially probe t = 2, 4, 8, ... and refine around the maximum feasible t_max
    t_lo = Fraction(1, 1)
    t_step = Fraction(2, 1)
    while t_step <= Fraction(1 << 20, 1):
        ok_t, tail_t, wit_t = eval_t(t_step)
        if ok_t and tail_t is not None:
            t_lo = t_step
            if best_tail is None or tail_t < best_tail:
                best_tail = tail_t
                best_t = t_step
                best_wit = wit_t
            t_step *= 2
        else:
            break

    # Refine between t_lo and t_step using 4 binary steps, testing 0.85*t_max, 0.95*t_max
    t_hi = t_step
    for _ in range(4):
        mid = (t_lo + t_hi) / 2
        ok_m, tail_m, wit_m = eval_t(mid)
        if ok_m and tail_m is not None:
            t_lo = mid
            if best_tail is None or tail_m < best_tail:
                best_tail = tail_m
                best_t = mid
                best_wit = wit_m
        else:
            t_hi = mid

    for frac in (Fraction(90, 100),):
        cand_t = max(Fraction(1, 1), t_lo * frac)
        ok_c, tail_c, wit_c = eval_t(cand_t)
        if ok_c and tail_c is not None and (best_tail is None or tail_c < best_tail):
            best_tail = tail_c
            best_t = cand_t
            best_wit = wit_c

    return {
        "kp_threshold_p": best_p,
        "kp_threshold_p_exact": f"{best_p.numerator}/{best_p.denominator}",
        "kp_threshold_witness": best_p_wit,
        "kp_asymptotic_subthreshold_at_p": True,
        "kp_tail_ub": best_tail,
        "kp_t_scale": best_t,
        "kp_witness_verified": True,
        "kp_witness_kind": best_wit["kind"] if best_wit else None,
        "kp_witness": best_wit,
        "kp_threshold_witness": best_p_wit,
    }


def require_local_decoder(decoder_spec: str | dict[str, Any]) -> tuple[str | dict[str, Any], int]:
    """Verify `decoder_spec` is provably local on `G^(r+1)` and return `(dispatch_spec, detector_range)`."""
    if isinstance(decoder_spec, str):
        alg = decoder_spec.strip()
        if alg == "localized":
            return "union_find", 1
        raise RefusalError(
            "NON-LOCAL-DECODER-REFUSED",
            f"Decoder {alg!r} is not provably cluster-local; wrap in localized/equivariant_localized or use cluster_grow",
        )
    if not isinstance(decoder_spec, dict):
        raise RefusalError("INVALID-DECODER-SPEC", "Decoder spec must be str or dict")

    alg = str(decoder_spec.get("algorithm", "")).strip()
    if alg in ("localized", "equivariant_localized"):
        default_r = 2 if alg == "equivariant_localized" else 1
        r = int(decoder_spec.get("detector_range", default_r))
        if r < 1:
            raise RefusalError(
                "INVALID-DETECTOR-RANGE",
                f"Hypergraph cluster certification requires detector_range >= 1, got {r}",
            )
        base = decoder_spec.get("base", {"algorithm": "bp_osd", "osd_order": 2})
        norm_eq = {**decoder_spec, "detector_range": r}
        return (norm_eq if alg == "equivariant_localized" else base), r

    if alg == "cluster_grow":
        h = int(decoder_spec.get("max_hops", 1))
        if h < 1:
            raise RefusalError("INVALID-DETECTOR-RANGE", f"cluster_grow requires max_hops >= 1, got {h}")
        return decoder_spec, 2 * h

    if alg == "local_bp_lsd":
        raise RefusalError(
            "NON-ADDITIVE-DECODER-REFUSED",
            "Top-level 'local_bp_lsd' is non-additive across G^(r+1)-components; wrap inside 'localized' or 'equivariant_localized'",
        )

    raise RefusalError(
        "NON-LOCAL-DECODER-REFUSED",
        f"Decoder algorithm {alg!r} is not provably cluster-local; require 'localized', 'equivariant_localized', or 'cluster_grow'",
    )


def verify_problem_orbits(
    problem: DecodingProblem,
    permutations: list[list[int]],
) -> list[dict[str, Any]]:
    """Verify mechanism permutations preserve checks, logical quotient, and priors; return orbits."""
    if not isinstance(permutations, list) or not permutations:
        raise RefusalError("FORGED-ORBIT-PERMUTATION", "permutations must be a non-empty list")
    n = problem.num_mechanisms
    joint_rows = tuple(problem.check_rows) + tuple(problem.observable_rows)
    gens: list[list[int]] = []
    inv_gens: list[list[int]] = []

    for idx, perm in enumerate(permutations):
        if not isinstance(perm, list) or len(perm) != n:
            raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Permutation {idx} length != {n}")
        seen = set(perm)
        if seen != set(range(n)):
            raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Permutation {idx} is not a bijection on 0..{n-1}")
        inv = [0] * n
        dep_m = (problem.source_meta or {}).get("dep_multiplicities")
        loc_m = (problem.source_meta or {}).get("location_multiplicities")
        for src, dst in enumerate(perm):
            if problem.priors[src] != problem.priors[dst]:
                raise RefusalError(
                    "FORGED-ORBIT-PERMUTATION",
                    f"Permutation {idx} alters prior at mechanism {src} -> {dst}",
                )
            if isinstance(dep_m, list) and len(dep_m) == n and str(dep_m[src]) != str(dep_m[dst]):
                raise RefusalError(
                    "FORGED-ORBIT-PERMUTATION",
                    f"Permutation {idx} alters dep_multiplicity at mechanism {src} -> {dst}",
                )
            if isinstance(loc_m, list) and len(loc_m) == n and int(loc_m[src]) != int(loc_m[dst]):
                raise RefusalError(
                    "FORGED-ORBIT-PERMUTATION",
                    f"Permutation {idx} alters location_multiplicity at mechanism {src} -> {dst}",
                )
            inv[dst] = src
        try:
            row_transform(problem.check_rows, tuple(inv))
            row_transform(joint_rows, tuple(inv))
        except RefusalError as exc:
            raise RefusalError("FORGED-ORBIT-PERMUTATION", str(exc)) from exc
        gens.append([int(x) for x in perm])
        inv_gens.append(inv)

    visited = [False] * n
    orbits: list[dict[str, Any]] = []
    for start in range(n):
        if visited[start]:
            continue
        comp = {start}
        q = [start]
        visited[start] = True
        while q:
            u = q.pop()
            for g in gens + inv_gens:
                v = g[u]
                if not visited[v]:
                    visited[v] = True
                    comp.add(v)
                    q.append(v)
        members = sorted(comp)
        orbits.append({"root": members[0], "size": len(members), "members": members})
    return orbits


def connected_sets_for_roots(
    adj: list[frozenset[int]],
    max_size: int,
    *,
    root_start: int = 0,
    root_end: int | None = None,
):
    """Yield every connected vertex subset `C` of size `1..max_size` with `min(C) in [root_start, root_end)`."""
    n = len(adj)
    hi = n if root_end is None else min(n, root_end)

    def extend(sub: tuple[int, ...], ext: set[int], closed: set[int], root: int):
        yield sub
        if len(sub) == max_size:
            return
        ext = set(ext)
        while ext:
            w = ext.pop()
            new = {u for u in adj[w] if u > root and u not in closed}
            yield from extend(sub + (w,), ext | new, closed | new, root)

    for v in range(max(0, root_start), hi):
        first = {u for u in adj[v] if u > v}
        yield from extend((v,), first, first | {v}, v)


def _mechanism_weights(
    problem: DecodingProblem,
    physical_p: str | int | Fraction | None,
    noise: str,
) -> tuple[list[Fraction], int, str]:
    noise_norm = noise.lower()
    if noise_norm not in ("depolarizing", "local-stochastic", "adversarial-pauli"):
        raise RefusalError("INVALID-NOISE-MODEL", f"Unsupported noise model {noise!r}")

    if physical_p is None:
        return [Fraction(x) for x in problem.priors], 1, noise_norm

    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    # If problem originates from RecordModel with custom priors, scale proportionally if needed;
    # for standard problems, use `p` directly (or `min(1, mult * p)` when location multiplicities supplied).
    loc_mults = problem.source_meta.get("location_multiplicities")
    if noise_norm in ("local-stochastic", "adversarial-pauli") and isinstance(loc_mults, list) and len(loc_mults) == problem.num_mechanisms:
        weights = [min(Fraction(1, 1), Fraction(int(m), 1) * p) for m in loc_mults]
        max_mult = max((int(m) for m in loc_mults), default=1)
        return weights, max_mult, noise_norm

    dep_mults = problem.source_meta.get("dep_multiplicities")
    if noise_norm == "depolarizing" and isinstance(dep_mults, list) and len(dep_mults) == problem.num_mechanisms:
        weights = [min(Fraction(1, 1), Fraction(str(m)) * p) for m in dep_mults]
        return weights, 1, noise_norm

    return [p] * problem.num_mechanisms, 1, noise_norm


def eval_cluster_shard(
    problem: DecodingProblem,
    decoder_spec: str | dict[str, Any],
    physical_p: str | int | Fraction | None = None,
    *,
    max_cluster_size: int = 2,
    noise: str = "depolarizing",
    root_start: int = 0,
    root_end: int | None = None,
    budget_cap: int = 500_000,
    decode_failures_only: bool = False,
) -> dict[str, Any]:
    """Decode connected clusters rooted in `[root_start, root_end)` on `G^(r+1)`."""
    base_dec, det_range = require_local_decoder(decoder_spec)
    if max_cluster_size < 1:
        raise RefusalError("INVALID-CLUSTER-SIZE", "max_cluster_size must be >= 1")

    radius = det_range + 1
    adj = _mechanism_power_graph(problem, radius)
    degree = max((len(a) for a in adj), default=0)
    weights, _max_mult, noise_norm = _mechanism_weights(problem, physical_p, noise)

    n = problem.num_mechanisms
    r_lo = max(0, root_start)
    r_hi = n if root_end is None else min(n, root_end)

    from .effective_distance import run_decoder

    checked_counts = {str(s): 0 for s in range(1, max_cluster_size + 1)}
    failing_counts = {str(s): 0 for s in range(1, max_cluster_size + 1)}
    checked_weights = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    failing_weights = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    first_failure: dict[str, Any] | None = None
    total = 0
    direct_dispatch = isinstance(base_dec, dict) and str(base_dec.get("algorithm", "")).strip() in (
        "equivariant_localized",
        "cluster_grow",
    )
    syn_cache: dict[int, tuple[bool, int]] = {}

    for cluster in connected_sets_for_roots(adj, max_cluster_size, root_start=r_lo, root_end=r_hi):
        total += 1
        if total > budget_cap:
            raise RefusalError(
                "CLUSTER-BUDGET-EXCEEDED",
                f"Shard [{r_lo}, {r_hi}) exceeded budget_cap={budget_cap}",
            )
        s = len(cluster)
        s_key = str(s)
        checked_counts[s_key] += 1
        w_prod = Fraction(1, 1)
        mask = 0
        for j in cluster:
            w_prod *= weights[j]
            mask |= 1 << j
        checked_weights[s_key] += w_prod

        if decode_failures_only and s == max_cluster_size:
            continue

        syn = problem.syndrome_of(mask)
        cached = syn_cache.get(syn)
        if cached is None:
            if direct_dispatch:
                res = run_decoder(problem, syn, base_dec)
            else:
                res = decode_localized(problem, syn, base=base_dec, detector_range=det_range)
            syn_ok = res.converged and (problem.syndrome_of(res.error_mask) == syn)
            cached = (syn_ok, res.error_mask)
            syn_cache[syn] = cached
        syn_ok, e_hat = cached
        failed = (not syn_ok) or (problem.observable_of(mask ^ e_hat) != 0)
        if failed:
            failing_counts[s_key] += 1
            failing_weights[s_key] += w_prod
            if first_failure is None or s < first_failure["size"]:
                first_failure = {
                    "size": s,
                    "mechanisms": list(cluster),
                    "residual_observable": problem.observable_of(mask ^ e_hat),
                    "converged": syn_ok,
                }

    p_parsed = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True) if physical_p is not None else None
    p_str = f"{p_parsed.numerator}/{p_parsed.denominator}" if p_parsed is not None else None
    return {
        "schema": "ftqc_decoders-cluster-shard-1",
        "problem_sha256": problem.canonical_sha256(),
        "physical_p": p_str,
        "root_start": r_lo,
        "root_end": r_hi,
        "detector_range": det_range,
        "mechanism_radius": radius,
        "interaction_degree": degree,
        "max_cluster_size": max_cluster_size,
        "decode_failures_only": decode_failures_only,
        "noise": noise_norm,
        "total_enumerated": total,
        "checked_counts": checked_counts,
        "failing_counts": failing_counts,
        "checked_weights": {k: f"{v.numerator}/{v.denominator}" for k, v in checked_weights.items()},
        "failing_weights": {k: f"{v.numerator}/{v.denominator}" for k, v in failing_weights.items()},
        "first_failure": first_failure,
    }


def _exact_elem_sym_poly(weights: list[Fraction], k: int) -> Fraction:
    """Exact k-th elementary symmetric polynomial e_k(weights) = sum_{|S|=k} prod_{i in S} weights[i]."""
    n = len(weights)
    if k <= 0:
        return Fraction(1, 1)
    if k > n:
        return Fraction(0, 1)
    den = 1
    for w in weights:
        if w != 0:
            den = lcm(den, w.denominator)
    if den.bit_length() <= 240:
        scale_w = [w.numerator * (den // w.denominator) for w in weights]
        dp = [0] * (k + 1)
        dp[0] = 1
        seen = 0
        for x in scale_w:
            if x == 0:
                continue
            seen = min(k, seen + 1)
            for j in range(seen, 0, -1):
                dp[j] += dp[j - 1] * x
        return Fraction(dp[k], den ** k)
    dp_f = [Fraction(0, 1)] * (k + 1)
    dp_f[0] = Fraction(1, 1)
    seen = 0
    for w in weights:
        if w == 0:
            continue
        seen = min(k, seen + 1)
        for j in range(seen, 0, -1):
            dp_f[j] += dp_f[j - 1] * w
    return dp_f[k]



def _compact_kp_witness_for_json(wit: dict[str, Any] | None) -> dict[str, Any] | None:
    if not isinstance(wit, dict):
        return None
    if wit.get("kind") == "directed_edge" and len(wit.get("edges", [])) > 25_000:
        return None
    return wit


def _compute_cluster_tail_summary(
    problem: DecodingProblem,
    adj_full: list[frozenset[int]],
    weights: list[Fraction],
    p: Fraction,
    noise_norm: str,
    *,
    degree: int,
    t_cl: int,
    decoded_max: int,
    max_s: int,
    rem_only_at_max: bool,
    failing_weights: dict[int, Fraction],
    checked_weights: dict[int, Fraction] | None,
    digits: int,
    kp_info: dict[str, Any] | None = None,
    orbits: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compute exact rational fail_sum, scalar/KP thresholds, candidate remainders, and total LER UB."""
    n = problem.num_mechanisms
    q_max = max(weights, default=p)
    if degree >= 1 and p > 0:
        mult_eff = q_max / p
        scalar_p_th = Fraction(1, 1) / (_EULER_E_UPPER * degree * mult_eff) if mult_eff > 0 else Fraction(1, 1)
    else:
        scalar_p_th = Fraction(1, 1)
    scalar_subthreshold = p < scalar_p_th

    s_rem = decoded_max + 1
    if kp_info is None:
        kp_info = compute_kp_threshold_and_tail(
            problem,
            adj_full,
            p,
            noise_norm,
            s_rem=s_rem,
            exact_checked_weights=checked_weights,
            orbits=orbits,
        )
    kp_p_th = kp_info["kp_threshold_p"]
    kp_subthreshold = bool(kp_info["kp_asymptotic_subthreshold_at_p"])
    p_th_cert = max(scalar_p_th, kp_p_th)
    asymptotic_subthreshold = scalar_subthreshold or kp_subthreshold

    fail_sum = sum((failing_weights[s] for s in range(t_cl + 1, decoded_max + 1)), Fraction(0, 1))
    animal_rem_ub = Fraction(n, 1) * ((_EULER_E_UPPER * max(1, degree)) ** (s_rem - 1)) * (q_max ** s_rem)
    binom_rem_ub = comb(n, s_rem) * (q_max ** s_rem) if s_rem <= n else Fraction(0, 1)
    het_binom_ub = _exact_elem_sym_poly(weights, s_rem)

    candidates: list[tuple[Fraction, str]] = [
        (animal_rem_ub, "animal"),
        (binom_rem_ub, "binom"),
        (het_binom_ub, "het_binom"),
    ]
    if rem_only_at_max and checked_weights is not None and s_rem in checked_weights:
        candidates.append((checked_weights[s_rem], "exact_connected_weight"))
    if kp_info["kp_tail_ub"] is not None:
        candidates.append((kp_info["kp_tail_ub"], "weighted_kp_tree"))

    rem_ub, best_tag = min(candidates, key=lambda item: item[0])
    rem_source = f"{best_tag}_min_cap"

    total_ub = min(Fraction(1, 1), fail_sum + rem_ub)
    naive_union = min(Fraction(1, 1), comb(n, t_cl + 1) * (q_max ** (t_cl + 1))) if (t_cl + 1) <= n else Fraction(0, 1)

    _, fail_str = fraction_to_outward_strs(fail_sum, digits=digits)
    _, hi_str = fraction_to_outward_strs(total_ub, digits=digits)
    _, rem_str = fraction_to_outward_strs(rem_ub, digits=digits)
    _, het_str = fraction_to_outward_strs(het_binom_ub, digits=digits)
    _, binom_str = fraction_to_outward_strs(binom_rem_ub, digits=digits)
    _, animal_str = fraction_to_outward_strs(animal_rem_ub, digits=digits)
    _, pth_str = fraction_to_outward_strs(p_th_cert, digits=digits)
    _, scalar_pth_str = fraction_to_outward_strs(scalar_p_th, digits=digits)
    _, kp_pth_str = fraction_to_outward_strs(kp_p_th, digits=digits)
    _, naive_str = fraction_to_outward_strs(naive_union, digits=digits)

    return {
        "s_rem": s_rem,
        "fail_sum": fail_sum,
        "fail_sum_hi": fail_str,
        "rem_ub": rem_ub,
        "rem_source": rem_source,
        "het_binom_ub_str": het_str,
        "binom_rem_ub_str": binom_str,
        "animal_rem_ub_str": animal_str,
        "total_ub": total_ub,
        "ler_hi": hi_str,
        "remainder_ub": rem_str,
        "certified_threshold_p": pth_str,
        "scalar_threshold_p": scalar_pth_str,
        "kp_threshold_p": kp_pth_str,
        "kp_info": kp_info,
        "asymptotic_subthreshold": asymptotic_subthreshold,
        "naive_global_union_hi": naive_str,
    }


def aggregate_cluster_shards(
    problem: DecodingProblem,
    shards: list[dict[str, Any]],
    *,
    physical_p: str | int | Fraction,
    noise: str = "depolarizing",
    orbits: list[dict[str, Any]] | None = None,
    digits: int = 30,
) -> dict[str, Any]:
    """Combine disjoint root-sharded cluster evaluations into a certified upper bound."""
    if not shards:
        raise RefusalError("EMPTY-SHARDS", "At least one shard is required")
    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    n = problem.num_mechanisms
    p_sha = problem.canonical_sha256()

    ordered = sorted(shards, key=lambda s: (int(s["root_start"]), int(s["root_end"])))
    cursor = 0
    det_range = int(ordered[0]["detector_range"])
    radius = int(ordered[0]["mechanism_radius"])
    degree = int(ordered[0]["interaction_degree"])
    max_s = int(ordered[0]["max_cluster_size"])
    rem_only_at_max = bool(ordered[0].get("decode_failures_only", False))

    checked_counts = {s: 0 for s in range(1, max_s + 1)}
    failing_counts = {s: 0 for s in range(1, max_s + 1)}
    checked_weights = {s: Fraction(0, 1) for s in range(1, max_s + 1)}
    failing_weights = {s: Fraction(0, 1) for s in range(1, max_s + 1)}
    first_failure: dict[str, Any] | None = None
    total_enum = 0

    weights_ref, _mm_ref, noise_norm = _mechanism_weights(problem, physical_p, noise)
    meta_s = problem.source_meta or {}
    has_mults = isinstance(meta_s.get("dep_multiplicities"), list) or isinstance(meta_s.get("location_multiplicities"), list)
    priors_match_weights = (
        all(Fraction(problem.priors[i]) == weights_ref[i] for i in range(n))
        if has_mults
        else (sum(Fraction(x) for x in problem.priors) == sum(weights_ref))
    )
    for sh in ordered:
        if sh.get("problem_sha256") != p_sha:
            raise RefusalError("SHARD-PROBLEM-MISMATCH", "Shard problem_sha256 does not match problem")
        if str(sh.get("noise", "")).lower() != noise_norm:
            raise RefusalError("SHARD-CONFIG-MISMATCH", f"Shard noise {sh.get('noise')!r} != {noise_norm!r}")
        if bool(sh.get("decode_failures_only", False)) != rem_only_at_max:
            raise RefusalError("SHARD-CONFIG-MISMATCH", "Shard decode_failures_only mismatch")
        sh_p = sh.get("physical_p")
        if sh_p is not None:
            if Fraction(str(sh_p)) != p:
                raise RefusalError("SHARD-PHYSICAL-P-MISMATCH", f"Shard physical_p={sh_p!r} != {p}")
        elif not priors_match_weights:
            raise RefusalError(
                "SHARD-PHYSICAL-P-MISMATCH",
                "Shard omitted physical_p and problem.priors does not match physical_p mechanism weights",
            )
        if int(sh["detector_range"]) != det_range or int(sh["max_cluster_size"]) != max_s:
            raise RefusalError("SHARD-CONFIG-MISMATCH", "Shard detector_range or max_cluster_size mismatch")
        rs, re = int(sh["root_start"]), int(sh["root_end"])
        if rs != cursor:
            raise RefusalError("SHARD-COVERAGE-GAP", f"Expected root_start={cursor}, got {rs}")
        cursor = re
        total_enum += int(sh["total_enumerated"])
        for s in range(1, max_s + 1):
            sk = str(s)
            checked_counts[s] += int(sh["checked_counts"][sk])
            failing_counts[s] += int(sh["failing_counts"][sk])
            checked_weights[s] += Fraction(sh["checked_weights"][sk])
            failing_weights[s] += Fraction(sh["failing_weights"][sk])
        ff = sh.get("first_failure")
        if ff is not None and (first_failure is None or int(ff["size"]) < int(first_failure["size"])):
            first_failure = ff

    if cursor != n:
        raise RefusalError("SHARD-COVERAGE-GAP", f"Shards ended at {cursor}, expected {n}")

    # Determine certified component radius `t_cl` and remainder start `s_rem`
    decoded_max = max_s - 1 if rem_only_at_max else max_s
    first_fail_size = next((s for s in range(1, decoded_max + 1) if failing_counts[s] > 0), None)
    t_cl = (first_fail_size - 1) if first_fail_size is not None else decoded_max

    weights, _max_mult, noise_norm = _mechanism_weights(problem, p, noise)
    adj_full = _mechanism_power_graph(problem, radius)
    tail = _compute_cluster_tail_summary(
        problem,
        adj_full,
        weights,
        p,
        noise_norm,
        degree=degree,
        t_cl=t_cl,
        decoded_max=decoded_max,
        max_s=max_s,
        rem_only_at_max=rem_only_at_max,
        failing_weights=failing_weights,
        checked_weights=checked_weights,
        digits=digits,
        orbits=orbits,
    )
    kp_info = tail["kp_info"]
    s_rem = tail["s_rem"]

    out: dict[str, Any] = {
        "mode": "cluster_cert",
        "status": "proved",
        "evidence_kind": "analytical_certified_cluster_bound",
        "problem_sha256": p_sha,
        "assumption": (
            f"localized decoder on G^{radius} (detector_range={det_range}); "
            f"noise={noise_norm}; truncated at connected cluster size {s_rem} (no infinite-tail singularity)"
        ),
        "physical_p": f"{p.numerator}/{p.denominator}",
        "noise": noise_norm,
        "detector_range": det_range,
        "mechanism_radius": radius,
        "interaction_degree": degree,
        "num_mechanisms": n,
        "total_clusters_enumerated": total_enum,
        "certified_component_radius": t_cl,
        "decoded_through_size": decoded_max,
        "remainder_size": s_rem,
        "remainder_source": tail["rem_source"],
        "checked_counts_by_size": {str(s): checked_counts[s] for s in range(1, max_s + 1)},
        "failing_counts_by_size": {str(s): failing_counts[s] for s in range(1, decoded_max + 1)},
        "checked_weights_by_size_exact": {
            str(s): f"{checked_weights[s].numerator}/{checked_weights[s].denominator}" for s in range(1, max_s + 1)
        },
        "failing_weights_by_size_exact": {
            str(s): f"{failing_weights[s].numerator}/{failing_weights[s].denominator}" for s in range(1, decoded_max + 1)
        },
        "first_failure": first_failure,
        "certified_threshold_p": tail["certified_threshold_p"],
        "scalar_threshold_p": tail["scalar_threshold_p"],
        "kp_threshold_p": tail["kp_threshold_p"],
        "kp_threshold_p_exact": f"{kp_info['kp_threshold_p'].numerator}/{kp_info['kp_threshold_p'].denominator}",
        "kp_witness_verified": bool(kp_info["kp_witness_verified"]),
        "kp_witness_kind": kp_info["kp_witness_kind"],
        "kp_witness": kp_info.get("kp_witness"),
        "kp_threshold_witness": kp_info.get("kp_threshold_witness"),
        "kp_t_scale": (
            f"{kp_info['kp_t_scale'].numerator}/{kp_info['kp_t_scale'].denominator}"
            if kp_info["kp_t_scale"] is not None
            else None
        ),
        "kp_tail_ub": (
            fraction_to_outward_strs(kp_info["kp_tail_ub"], digits=digits)[1]
            if kp_info["kp_tail_ub"] is not None
            else None
        ),
        "het_binom_rem_ub": tail["het_binom_ub_str"],
        "asymptotic_subthreshold_at_p": tail["asymptotic_subthreshold"],
        "fail_sum_hi": tail["fail_sum_hi"],
        "remainder_ub": tail["remainder_ub"],
        "ler_lo": "0",
        "ler_hi": tail["ler_hi"],
        "ler_hi_exact": f"{tail['total_ub'].numerator}/{tail['total_ub'].denominator}",
        "naive_global_union_hi": tail["naive_global_union_hi"],
    }
    if kp_info.get("kp_threshold_p_exact") is not None:
        out["kp_threshold_p_exact"] = kp_info["kp_threshold_p_exact"]
    th_wit = _compact_kp_witness_for_json(kp_info.get("kp_threshold_witness"))
    if th_wit is not None:
        out["kp_threshold_witness"] = th_wit
    kp_wit = _compact_kp_witness_for_json(kp_info.get("kp_witness"))
    if kp_wit is not None:
        out["kp_witness"] = kp_wit
    if orbits is not None:
        out["verified_orbits_count"] = len(orbits)
    return out


def eval_cluster_orbit_shard(
    problem: DecodingProblem,
    decoder_spec: dict[str, Any],
    permutations: list[list[int]],
    physical_p: str | int | Fraction | None = None,
    *,
    max_cluster_size: int = 2,
    noise: str = "depolarizing",
    orbit_start: int = 0,
    orbit_end: int | None = None,
    subshard_idx: int = 0,
    subshard_mod: int = 1,
    subshard_depth: int = 2,
    budget_cap: int = 500_000,
    decode_failures_only: bool = False,
    max_witnesses_per_size: int = 0,
    max_group_size: int = 512,
) -> dict[str, Any]:
    """Enumerate and decode orbit-compressed clusters using exact Burnside multiplicities.

    Requires `decoder_spec` to be `equivariant_localized` (refusing non-equivariant
    decoders with `NON-EQUIVARIANT-DECODER-REFUSED`) and verifies `permutations`
    as check-permuting automorphisms (`FORGED-ORBIT-PERMUTATION`).
    """
    from .effective_distance import run_decoder
    from .local_cluster_decoders import (
        _apply_perm_mask,
        decode_equivariant_localized,
        generate_check_automorphism_group,
    )

    if not isinstance(decoder_spec, dict) or str(decoder_spec.get("algorithm", "")).strip() != "equivariant_localized":
        raise RefusalError(
            "NON-EQUIVARIANT-DECODER-REFUSED",
            "Orbit-compressed cluster certification requires 'equivariant_localized' decoder",
        )
    det_range = int(decoder_spec.get("detector_range", 2))
    if det_range < 1:
        raise RefusalError("INVALID-DETECTOR-RANGE", f"detector_range must be >= 1, got {det_range}")
    base_dec = decoder_spec.get("base", "local_mwd")
    if max_cluster_size < 1:
        raise RefusalError("INVALID-CLUSTER-SIZE", "max_cluster_size must be >= 1")
    if subshard_mod < 1 or not (0 <= subshard_idx < subshard_mod):
        raise RefusalError("INVALID-SHARD-CONFIG", f"Invalid subshard {subshard_idx}/{subshard_mod}")
    if subshard_depth not in (2, 3, 4) or (subshard_depth >= 3 and max_cluster_size < subshard_depth):
        raise RefusalError(
            "INVALID-SUBSHARD-DEPTH",
            f"subshard_depth must be 2, 3, or 4 (with max_cluster_size >= subshard_depth for >= 3), got {subshard_depth} (w={max_cluster_size})",
        )
    if max_witnesses_per_size < 0:
        raise RefusalError("INVALID-WITNESS-CAP", f"max_witnesses_per_size must be >= 0, got {max_witnesses_per_size}")

    group = generate_check_automorphism_group(problem, permutations, max_group_size=max_group_size)
    orbits = group["orbits"]
    mech_to_orbit = group["mech_to_orbit"]
    n_orb = len(orbits)
    o_lo = max(0, orbit_start)
    o_hi = n_orb if orbit_end is None else min(n_orb, orbit_end)

    radius = det_range + 1
    adj = _mechanism_power_graph(problem, radius)
    degree = max((len(a) for a in adj), default=0)
    weights, _max_mult, noise_norm = _mechanism_weights(problem, physical_p, noise)

    # Precompute one group element mapping r_a -> v for each v in O_a (for rare stabilizer ambiguity fallback)
    orb_coset_reps: list[list[int]] = []
    for orb in orbits:
        r_a = orb["root"]
        seen_v: dict[int, int] = {}
        for g_idx, mp in enumerate(group["mech_perms"]):
            v = mp[r_a]
            if v not in seen_v:
                seen_v[v] = g_idx
        orb_coset_reps.append([seen_v[v] for v in orb["members"]])

    checked_counts = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    failing_counts = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    checked_weights = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    failing_weights = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    first_failure: dict[str, Any] | None = None
    witnesses_by_size: dict[int, list[dict[str, Any]]] = {s: [] for s in range(1, max_cluster_size + 1)}
    total_raw = 0

    def _record_witness(size_val: int, sorted_mechs: list[int], res_obs: int, conv: bool, ambig_flag: bool) -> None:
        if max_witnesses_per_size <= 0:
            return
        bucket = witnesses_by_size[size_val]
        if len(bucket) >= max_witnesses_per_size and sorted_mechs >= bucket[-1]["mechanisms"]:
            return
        for item in bucket:
            if item["mechanisms"] == sorted_mechs:
                return
        entry = {
            "mechanisms": sorted_mechs,
            "residual_observable": res_obs,
            "converged": conv,
            "ambiguous_coset": ambig_flag,
        }
        bucket.append(entry)
        bucket.sort(key=lambda d: d["mechanisms"])
        if len(bucket) > max_witnesses_per_size:
            bucket.pop()

    chk_perms = group["chk_perms"]
    mech_invs = group["mech_invs"]
    mech_perms = group["mech_perms"]
    star_cache: dict[int, tuple[bool, int]] = {}

    def decode_eq_cached(syn: int) -> tuple[bool, int, bool]:
        if syn == 0:
            return True, 0, False
        # Canonicalize whole `syn` when it has 1 group (or use decode_equivariant_localized for multi-group)
        res_eq = decode_equivariant_localized(
            problem,
            syn,
            base=base_dec,
            detector_range=det_range,
            group=group,
        )
        syn_ok = res_eq.converged and (problem.syndrome_of(res_eq.error_mask) == syn)
        return syn_ok, res_eq.error_mask, bool(res_eq.stats.get("stabilizer_ambiguous", False))

    # Faster canonicalized decoder caching by single-group canonical syndrome `best_s`
    from .linked_cluster import _detector_neighbors, syndrome_groups
    det_nbrs = _detector_neighbors(problem)

    def fast_eq_decode(syn: int) -> tuple[bool, int, bool]:
        if syn == 0:
            return True, 0, False
        grps = syndrome_groups(problem, syn, det_range, _nbrs=det_nbrs)
        total_e = 0
        conv_all = True
        ambig = False
        for g in grps:
            best_s = None
            best_h = 0
            stab_hs: list[int] = []
            for h_idx, c_perm in enumerate(chk_perms):
                cand = _apply_perm_mask(g, c_perm)
                if best_s is None or cand < best_s:
                    best_s = cand
                    best_h = h_idx
                    stab_hs = [h_idx]
                elif cand == best_s:
                    stab_hs.append(h_idx)
            assert best_s is not None
            cached = star_cache.get(best_s)
            if cached is None:
                r_star = run_decoder(problem, best_s, base_dec)
                ok_star = r_star.converged and (problem.syndrome_of(r_star.error_mask) == best_s)
                cached = (ok_star, r_star.error_mask)
                star_cache[best_s] = cached
            ok_star, e_star = cached
            if not ok_star:
                conv_all = False
                continue
            if len(stab_hs) > 1:
                h0_inv = mech_invs[best_h]
                base_obs = problem.observable_of(e_star)
                for s_idx in stab_hs[1:]:
                    conj = _apply_perm_mask(_apply_perm_mask(e_star, h0_inv), mech_perms[s_idx])
                    if problem.observable_of(conj) != base_obs:
                        ambig = True
                        break
            total_e ^= _apply_perm_mask(e_star, mech_invs[best_h])
        return conv_all and (problem.syndrome_of(total_e) == syn), total_e, ambig

    def iter_orbit_clusters(a: int, r_a: int):
        def extend(sub: tuple[int, ...], ext: set[int], closed: set[int]):
            yield sub
            if len(sub) == max_cluster_size:
                return
            ext_loc = set(ext)
            while ext_loc:
                w = ext_loc.pop()
                new = {u for u in adj[w] if u > r_a and mech_to_orbit[u] >= a and u not in closed}
                yield from extend(sub + (w,), ext_loc | new, closed | new)

        if subshard_idx == 0:
            yield (r_a,)
        if max_cluster_size >= 2:
            first_sorted = sorted(u for u in adj[r_a] if u > r_a and mech_to_orbit[u] >= a)
            ext_top = set(first_sorted)
            closed_top = ext_top | {r_a}
            if subshard_depth == 2:
                for branch_idx, w in enumerate(first_sorted):
                    ext_top.remove(w)
                    if branch_idx % subshard_mod == subshard_idx:
                        new = {u for u in adj[w] if u > r_a and mech_to_orbit[u] >= a and u not in closed_top}
                        yield from extend((r_a, w), ext_top | new, closed_top | new)
            elif subshard_depth == 3:
                pair_idx = 0
                for branch_idx, w in enumerate(first_sorted):
                    ext_top.remove(w)
                    new_w = {u for u in adj[w] if u > r_a and mech_to_orbit[u] >= a and u not in closed_top}
                    ext2 = ext_top | new_w
                    closed2 = closed_top | new_w
                    if branch_idx % subshard_mod == subshard_idx:
                        yield (r_a, w)
                    ext2_cur = set(ext2)
                    for v in sorted(ext2):
                        ext2_cur.remove(v)
                        if pair_idx % subshard_mod == subshard_idx:
                            new_v = {u for u in adj[v] if u > r_a and mech_to_orbit[u] >= a and u not in closed2}
                            yield from extend((r_a, w, v), ext2_cur | new_v, closed2 | new_v)
                        pair_idx += 1
            else:
                pair_idx = 0
                triple_idx = 0
                for branch_idx, w in enumerate(first_sorted):
                    ext_top.remove(w)
                    new_w = {u for u in adj[w] if u > r_a and mech_to_orbit[u] >= a and u not in closed_top}
                    ext2 = ext_top | new_w
                    closed2 = closed_top | new_w
                    if branch_idx % subshard_mod == subshard_idx:
                        yield (r_a, w)
                    ext2_cur = set(ext2)
                    for v in sorted(ext2):
                        ext2_cur.remove(v)
                        new_v = {u for u in adj[v] if u > r_a and mech_to_orbit[u] >= a and u not in closed2}
                        ext3 = ext2_cur | new_v
                        closed3 = closed2 | new_v
                        if pair_idx % subshard_mod == subshard_idx:
                            yield (r_a, w, v)
                        pair_idx += 1
                        ext3_cur = set(ext3)
                        for u in sorted(ext3):
                            ext3_cur.remove(u)
                            if triple_idx % subshard_mod == subshard_idx:
                                new_u = {z for z in adj[u] if z > r_a and mech_to_orbit[z] >= a and z not in closed3}
                                yield from extend((r_a, w, v, u), ext3_cur | new_u, closed3 | new_u)
                            triple_idx += 1

    for a in range(o_lo, o_hi):
        orb = orbits[a]
        r_a = orb["root"]
        orb_size = orb["size"]
        for cluster in iter_orbit_clusters(a, r_a):
            total_raw += 1
            if total_raw > budget_cap:
                raise RefusalError(
                    "CLUSTER-BUDGET-EXCEEDED",
                    f"Orbit shard [{o_lo}, {o_hi}) sub {subshard_idx}/{subshard_mod} exceeded budget_cap={budget_cap}",
                )
            s = len(cluster)
            s_key = str(s)
            cnt_in_a = sum(1 for v in cluster if mech_to_orbit[v] == a)
            mult = Fraction(orb_size, cnt_in_a)
            w_prod = Fraction(1, 1)
            mask = 0
            for j in cluster:
                w_prod *= weights[j]
                mask |= 1 << j
            checked_counts[s_key] += mult
            checked_weights[s_key] += mult * w_prod

            if decode_failures_only and s == max_cluster_size:
                continue

            syn = problem.syndrome_of(mask)
            syn_ok, e_hat, ambig = fast_eq_decode(syn)
            if not ambig:
                failed = (not syn_ok) or (problem.observable_of(mask ^ e_hat) != 0)
                if failed:
                    failing_counts[s_key] += mult
                    failing_weights[s_key] += mult * w_prod
                    robs = problem.observable_of(mask ^ e_hat)
                    if first_failure is None or s < first_failure["size"]:
                        first_failure = {
                            "size": s,
                            "mechanisms": list(cluster),
                            "residual_observable": robs,
                            "converged": syn_ok,
                        }
                    if max_witnesses_per_size > 0:
                        _record_witness(s, sorted(cluster), robs, syn_ok, False)
            else:
                unit_mult = Fraction(1, cnt_in_a)
                for g_idx in orb_coset_reps[a]:
                    g_mask = _apply_perm_mask(mask, mech_perms[g_idx])
                    g_syn = problem.syndrome_of(g_mask)
                    g_ok, g_e, _ = fast_eq_decode(g_syn)
                    g_obs = problem.observable_of(g_mask ^ g_e)
                    if (not g_ok) or (g_obs != 0):
                        failing_counts[s_key] += unit_mult
                        failing_weights[s_key] += unit_mult * w_prod
                        if first_failure is None or s < first_failure["size"] or max_witnesses_per_size > 0:
                            g_cl = sorted(_apply_perm_mask(1 << j, mech_perms[g_idx]).bit_length() - 1 for j in cluster)
                            if first_failure is None or s < first_failure["size"]:
                                first_failure = {
                                    "size": s,
                                    "mechanisms": g_cl,
                                    "residual_observable": g_obs,
                                    "converged": g_ok,
                                }
                            if max_witnesses_per_size > 0:
                                _record_witness(s, g_cl, g_obs, g_ok, True)

    p_parsed = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True) if physical_p is not None else None
    p_str = f"{p_parsed.numerator}/{p_parsed.denominator}" if p_parsed is not None else None
    out_dict: dict[str, Any] = {
        "schema": "ftqc_decoders-cluster-orbit-shard-1",
        "problem_sha256": problem.canonical_sha256(),
        "physical_p": p_str,
        "orbit_start": o_lo,
        "orbit_end": o_hi,
        "num_orbits": n_orb,
        "group_order": group["order"],
        "subshard_idx": subshard_idx,
        "subshard_mod": subshard_mod,
        "subshard_depth": subshard_depth,
        "detector_range": det_range,
        "mechanism_radius": radius,
        "interaction_degree": degree,
        "max_cluster_size": max_cluster_size,
        "decode_failures_only": decode_failures_only,
        "noise": noise_norm,
        "raw_clusters_enumerated": total_raw,
        "syndrome_cache_size": len(star_cache),
        "checked_counts": {k: f"{v.numerator}/{v.denominator}" for k, v in checked_counts.items()},
        "failing_counts": {k: f"{v.numerator}/{v.denominator}" for k, v in failing_counts.items()},
        "checked_weights": {k: f"{v.numerator}/{v.denominator}" for k, v in checked_weights.items()},
        "failing_weights": {k: f"{v.numerator}/{v.denominator}" for k, v in failing_weights.items()},
        "first_failure": first_failure,
    }
    if max_witnesses_per_size > 0:
        out_dict["failing_witnesses_by_size"] = {str(s): witnesses_by_size[s] for s in range(1, max_cluster_size + 1)}
    return out_dict


def aggregate_cluster_orbit_shards(
    problem: DecodingProblem,
    shards: list[dict[str, Any]],
    *,
    physical_p: str | int | Fraction,
    noise: str = "depolarizing",
    digits: int = 30,
    orbits: list[dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Combine Burnside orbit-compressed shards into a certified `cluster_cert` bound."""
    if not shards:
        raise RefusalError("EMPTY-SHARDS", "At least one shard is required")
    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    n = problem.num_mechanisms
    p_sha = problem.canonical_sha256()

    ordered = sorted(
        shards,
        key=lambda s: (int(s["orbit_start"]), int(s["orbit_end"]), int(s.get("subshard_idx", 0))),
    )
    det_range = int(ordered[0]["detector_range"])
    radius = int(ordered[0]["mechanism_radius"])
    degree = int(ordered[0]["interaction_degree"])
    max_s = int(ordered[0]["max_cluster_size"])
    n_orb = int(ordered[0]["num_orbits"])
    group_order = int(ordered[0]["group_order"])
    rem_only_at_max = bool(ordered[0].get("decode_failures_only", False))

    # Verify complete coverage of all orbits [0, n_orb) and all subshards [0, mod)
    by_range: dict[tuple[int, int], list[tuple[int, int, int]]] = {}
    seen_coords: set[tuple[int, int, int]] = set()
    checked_counts = {s: Fraction(0, 1) for s in range(1, max_s + 1)}
    failing_counts = {s: Fraction(0, 1) for s in range(1, max_s + 1)}
    checked_weights = {s: Fraction(0, 1) for s in range(1, max_s + 1)}
    failing_weights = {s: Fraction(0, 1) for s in range(1, max_s + 1)}
    first_failure: dict[str, Any] | None = None
    total_raw = 0

    weights_ref, _mm_ref, noise_norm = _mechanism_weights(problem, physical_p, noise)
    meta_s = problem.source_meta or {}
    has_mults = isinstance(meta_s.get("dep_multiplicities"), list) or isinstance(meta_s.get("location_multiplicities"), list)
    priors_match_weights = (
        all(Fraction(problem.priors[i]) == weights_ref[i] for i in range(n))
        if has_mults
        else (sum(Fraction(x) for x in problem.priors) == sum(weights_ref))
    )
    for sh in ordered:
        if sh.get("problem_sha256") != p_sha:
            raise RefusalError("SHARD-PROBLEM-MISMATCH", "Orbit shard problem_sha256 mismatch")
        if str(sh.get("noise", "")).lower() != noise_norm:
            raise RefusalError("SHARD-CONFIG-MISMATCH", f"Orbit shard noise {sh.get('noise')!r} != {noise_norm!r}")
        sh_p = sh.get("physical_p")
        if sh_p is not None:
            if Fraction(str(sh_p)) != p:
                raise RefusalError("SHARD-PHYSICAL-P-MISMATCH", f"Orbit shard physical_p={sh_p!r} != {p}")
        elif not priors_match_weights:
            raise RefusalError(
                "SHARD-PHYSICAL-P-MISMATCH",
                "Orbit shard omitted physical_p and problem.priors does not match physical_p mechanism weights",
            )
        if (
            int(sh["detector_range"]) != det_range
            or int(sh["max_cluster_size"]) != max_s
            or bool(sh.get("decode_failures_only", False)) != rem_only_at_max
        ):
            raise RefusalError(
                "SHARD-CONFIG-MISMATCH",
                "Orbit shard detector_range, max_cluster_size, or decode_failures_only mismatch",
            )
        os_, oe_ = int(sh["orbit_start"]), int(sh["orbit_end"])
        sub_i = int(sh.get("subshard_idx", 0))
        sub_m = int(sh.get("subshard_mod", 1))
        sub_d = int(sh.get("subshard_depth", 2))
        if (os_, oe_, sub_i) in seen_coords:
            raise RefusalError(
                "SHARD-DUPLICATE-COORDINATE",
                f"Duplicate orbit shard coordinate ({os_}, {oe_}, sub={sub_i})",
            )
        seen_coords.add((os_, oe_, sub_i))
        by_range.setdefault((os_, oe_), []).append((sub_i, sub_m, sub_d))
        total_raw += int(sh["raw_clusters_enumerated"])
        for s in range(1, max_s + 1):
            sk = str(s)
            checked_counts[s] += Fraction(sh["checked_counts"][sk])
            failing_counts[s] += Fraction(sh["failing_counts"][sk])
            checked_weights[s] += Fraction(sh["checked_weights"][sk])
            failing_weights[s] += Fraction(sh["failing_weights"][sk])
        ff = sh.get("first_failure")
        if ff is not None and (first_failure is None or int(ff["size"]) < int(first_failure["size"])):
            first_failure = ff

    cursor = 0
    for os_, oe_ in sorted(by_range.keys()):
        if os_ != cursor:
            raise RefusalError("SHARD-COVERAGE-GAP", f"Expected orbit_start={cursor}, got {os_}")
        subs = by_range[(os_, oe_)]
        mods = {m for _, m, _ in subs}
        if len(mods) != 1:
            raise RefusalError("SHARD-CONFIG-MISMATCH", f"Mixed subshard_mod in orbit range [{os_}, {oe_})")
        depths = {d for _, _, d in subs}
        if len(depths) != 1:
            raise RefusalError("SHARD-CONFIG-MISMATCH", f"Mixed subshard_depth in orbit range [{os_}, {oe_})")
        mod_val = next(iter(mods))
        if {i for i, _, _ in subs} != set(range(mod_val)):
            raise RefusalError("SHARD-COVERAGE-GAP", f"Missing subshards in orbit range [{os_}, {oe_})")
        cursor = oe_
    if cursor != n_orb:
        raise RefusalError("SHARD-COVERAGE-GAP", f"Orbit shards ended at {cursor}, expected {n_orb}")

    # Convert exact integer Fractions to ints for counts
    checked_ints: dict[int, int] = {}
    failing_ints: dict[int, int] = {}
    for s in range(1, max_s + 1):
        if checked_counts[s].denominator != 1 or failing_counts[s].denominator != 1:
            raise RefusalError("BURNSIDE-INTEGRALITY-ERROR", f"Non-integer Burnside count at size {s}")
        checked_ints[s] = checked_counts[s].numerator
        failing_ints[s] = failing_counts[s].numerator

    decoded_max = max_s - 1 if rem_only_at_max else max_s
    first_fail_size = next((s for s in range(1, decoded_max + 1) if failing_ints[s] > 0), None)
    t_cl = (first_fail_size - 1) if first_fail_size is not None else decoded_max

    weights, _max_mult, noise_norm = _mechanism_weights(problem, p, noise)
    adj_full = _mechanism_power_graph(problem, radius)
    tail = _compute_cluster_tail_summary(
        problem,
        adj_full,
        weights,
        p,
        noise_norm,
        degree=degree,
        t_cl=t_cl,
        decoded_max=decoded_max,
        max_s=max_s,
        rem_only_at_max=rem_only_at_max,
        failing_weights=failing_weights,
        checked_weights=checked_weights,
        digits=digits,
        orbits=orbits,
    )
    kp_info = tail["kp_info"]
    s_rem = tail["s_rem"]

    orb_out: dict[str, Any] = {
        "mode": "cluster_cert",
        "status": "proved",
        "evidence_kind": "analytical_certified_cluster_bound",
        "problem_sha256": p_sha,
        "orbit_compressed": True,
        "verified_orbits_count": n_orb,
        "group_order": group_order,
        "raw_clusters_enumerated": total_raw,
        "total_clusters_enumerated": sum(checked_ints.values()),
        "assumption": (
            f"G-equivariant localized decoder on G^{radius} (detector_range={det_range}, |G|={group_order}); "
            f"noise={noise_norm}; truncated at connected cluster size {s_rem}"
        ),
        "physical_p": f"{p.numerator}/{p.denominator}",
        "noise": noise_norm,
        "detector_range": det_range,
        "mechanism_radius": radius,
        "interaction_degree": degree,
        "num_mechanisms": n,
        "certified_component_radius": t_cl,
        "decoded_through_size": decoded_max,
        "remainder_size": s_rem,
        "remainder_source": tail["rem_source"],
        "checked_counts_by_size": {str(s): checked_ints[s] for s in range(1, max_s + 1)},
        "failing_counts_by_size": {str(s): failing_ints[s] for s in range(1, decoded_max + 1)},
        "checked_weights_by_size_exact": {
            str(s): f"{checked_weights[s].numerator}/{checked_weights[s].denominator}" for s in range(1, max_s + 1)
        },
        "failing_weights_by_size_exact": {
            str(s): f"{failing_weights[s].numerator}/{failing_weights[s].denominator}" for s in range(1, decoded_max + 1)
        },
        "first_failure": first_failure,
        "certified_threshold_p": tail["certified_threshold_p"],
        "scalar_threshold_p": tail["scalar_threshold_p"],
        "kp_threshold_p": tail["kp_threshold_p"],
        "kp_threshold_p_exact": f"{kp_info['kp_threshold_p'].numerator}/{kp_info['kp_threshold_p'].denominator}",
        "kp_witness_verified": bool(kp_info["kp_witness_verified"]),
        "kp_witness_kind": kp_info["kp_witness_kind"],
        "kp_witness": kp_info.get("kp_witness"),
        "kp_threshold_witness": kp_info.get("kp_threshold_witness"),
        "kp_t_scale": (
            f"{kp_info['kp_t_scale'].numerator}/{kp_info['kp_t_scale'].denominator}"
            if kp_info["kp_t_scale"] is not None
            else None
        ),
        "kp_tail_ub": (
            fraction_to_outward_strs(kp_info["kp_tail_ub"], digits=digits)[1]
            if kp_info["kp_tail_ub"] is not None
            else None
        ),
        "het_binom_rem_ub": tail["het_binom_ub_str"],
        "asymptotic_subthreshold_at_p": tail["asymptotic_subthreshold"],
        "fail_sum_hi": tail["fail_sum_hi"],
        "remainder_ub": tail["remainder_ub"],
        "ler_lo": "0",
        "ler_hi": tail["ler_hi"],
        "ler_hi_exact": f"{tail['total_ub'].numerator}/{tail['total_ub'].denominator}",
        "naive_global_union_hi": tail["naive_global_union_hi"],
    }
    if kp_info.get("kp_threshold_p_exact") is not None:
        orb_out["kp_threshold_p_exact"] = kp_info["kp_threshold_p_exact"]
    th_wit = _compact_kp_witness_for_json(kp_info.get("kp_threshold_witness"))
    if th_wit is not None:
        orb_out["kp_threshold_witness"] = th_wit
    kp_wit = _compact_kp_witness_for_json(kp_info.get("kp_witness"))
    if kp_wit is not None:
        orb_out["kp_witness"] = kp_wit
    return orb_out


def evaluate_cluster_polynomial(
    problem: DecodingProblem,
    cert: dict[str, Any],
    physical_p_list: list[str | int | Fraction],
    *,
    noise: str | None = None,
    digits: int = 30,
) -> list[dict[str, Any]]:
    """Evaluate exact LER upper bounds across a grid of `physical_p` from one enumeration receipt."""
    p_sha = problem.canonical_sha256()
    if cert.get("problem_sha256") and cert["problem_sha256"] != p_sha:
        raise RefusalError("SHARD-PROBLEM-MISMATCH", "Certificate problem_sha256 mismatch")
    p_ref = parse_exact_probability(cert["physical_p"], allow_zero=False, allow_one=False, max_half=True)
    noise_eff = str(noise if noise is not None else cert["noise"])
    radius = int(cert["mechanism_radius"])
    degree = int(cert["interaction_degree"])
    t_cl = int(cert["certified_component_radius"])
    decoded_max = int(cert["decoded_through_size"])
    s_rem = int(cert["remainder_size"])
    rem_only_at_max = s_rem > decoded_max
    max_s = s_rem if ("checked_weights_by_size_exact" in cert and str(s_rem) in cert["checked_weights_by_size_exact"]) else decoded_max

    fw_raw = cert.get("failing_weights_by_size_exact")
    if not isinstance(fw_raw, dict):
        raise RefusalError("MISSING-WEIGHT-POLYNOMIAL", "Certificate lacks failing_weights_by_size_exact")
    cw_raw = cert.get("checked_weights_by_size_exact")

    cert_weights, _, cert_noise_norm = _mechanism_weights(problem, p_ref, str(cert["noise"]))
    w_ref, _mm, noise_norm = _mechanism_weights(problem, p_ref, noise_eff)
    same_noise_as_cert = noise_norm == cert_noise_norm
    # A size-s cluster weight is a product of s mechanism weights. A uniform
    # model ratio rescales its coefficient exactly. Otherwise the largest
    # ratio gives an upper bound for every failure product. Such an upper
    # bound cannot be subtracted as checked mass in a KP tree remainder.
    model_ratio = Fraction(1)
    exact_weights = True
    if cert_weights != w_ref:
        if any(old == 0 and new > 0 for old, new in zip(cert_weights, w_ref)):
            raise RefusalError("UNSUPPORTED-NOISE-REWEIGHTING",
                               "Target model assigns mass to a zero-weight source mechanism")
        ratios = {new / old for old, new in zip(cert_weights, w_ref) if old}
        model_ratio = max(ratios, default=Fraction(1))
        exact_weights = len(ratios) <= 1
    adj_full = _mechanism_power_graph(problem, radius)
    stored_th_wit = cert.get("kp_threshold_witness")
    stored_pth_str = cert.get("kp_threshold_p_exact")
    stored_kp_wit = cert.get("kp_witness")
    stored_wit_by_p = (cert.get("kp_witness_by_p") if same_noise_as_cert and isinstance(cert.get("kp_witness_by_p"), dict) else {})

    kp_ref_wit_ok = False
    kp_ref_t_scale: Fraction | None = None
    rb_ref_cached: list[Fraction] | None = None
    if same_noise_as_cert and stored_kp_wit is not None:
        kp_ref_t_scale = Fraction(str(stored_kp_wit.get("t_scale") or cert.get("kp_t_scale") or "1"))
        _, rb_ref_cached = verify_kp_tree_witness(adj_full, w_ref, stored_kp_wit, t_scale=kp_ref_t_scale)
        kp_ref_wit_ok = True

    if same_noise_as_cert and stored_th_wit is not None and stored_pth_str is not None:
        kp_pth_ref = Fraction(str(stored_pth_str))
        if kp_pth_ref <= 0 or kp_pth_ref > Fraction(1, 2):
            raise RefusalError("FORGED-KP-WITNESS", f"kp_threshold_p_exact out of range: {kp_pth_ref}")
        w_pth = [min(Fraction(1, 1), (w * kp_pth_ref) / p_ref) for w in w_ref]
        verify_kp_tree_witness(adj_full, w_pth, stored_th_wit, t_scale=Fraction(1, 1))
        kp_ref = {
            "kp_threshold_p": kp_pth_ref,
            "kp_witness_verified": True,
            "kp_witness_kind": str(stored_th_wit.get("kind", "vertex")),
        }
    else:
        kp_ref = compute_kp_threshold_and_tail(problem, adj_full, p_ref, noise_norm, s_rem=s_rem, orbits=cert.get("orbits"))
        kp_pth_ref = kp_ref["kp_threshold_p"]

    results: list[dict[str, Any]] = []
    for p_in in physical_p_list:
        p_t = parse_exact_probability(p_in, allow_zero=True, allow_one=False, max_half=True)
        w_t, _, _ = _mechanism_weights(problem, p_t, noise_norm)
        for m_idx in range(problem.num_mechanisms):
            if w_t[m_idx] * p_ref != w_ref[m_idx] * p_t:
                raise RefusalError(
                    "NONLINEAR-PRIOR-SCALING",
                    f"Mechanism {m_idx} probability does not scale linearly from p={p_ref} to p={p_t}",
                )
        ratio = model_ratio * p_t / p_ref
        fw_scaled = {
            s: Fraction(fw_raw[str(s)]) * (ratio ** s)
            for s in range(1, decoded_max + 1)
        }
        cw_scaled = (
            {s: Fraction(cw_raw[str(s)]) * (ratio ** s) for s in range(1, max_s + 1)}
            if exact_weights and isinstance(cw_raw, dict)
            else None
        )
        # Verify rescaled KP witness directly when p_t <= p_ref, or compute fast orbit-collapsed KP tail
        if p_t <= 0:
            kp_t = {
                "kp_threshold_p": kp_pth_ref,
                "kp_asymptotic_subthreshold_at_p": True,
                "kp_tail_ub": Fraction(0, 1),
                "kp_t_scale": Fraction(1, 1),
                "kp_witness_verified": True,
                "kp_witness_kind": "trivial_zero_p",
            }
        elif p_t < kp_pth_ref and kp_ref_wit_ok and kp_ref_t_scale is not None and p_t <= p_ref:
            t_scaled = kp_ref_t_scale * (p_ref / p_t)
            if p_t == p_ref and rb_ref_cached is not None:
                rb_t = rb_ref_cached
            else:
                _, rb_t = verify_kp_tree_witness(adj_full, w_t, stored_kp_wit, t_scale=t_scaled)
            root_sum = sum(rb_t, Fraction(0, 1))
            if cw_scaled:
                sub_sum = sum(
                    (t_scaled ** k) * cw_scaled.get(k, Fraction(0, 1))
                    for k in range(1, s_rem)
                )
                net = max(Fraction(0, 1), root_sum - sub_sum)
            else:
                net = root_sum
            kp_t = {
                "kp_threshold_p": kp_pth_ref,
                "kp_asymptotic_subthreshold_at_p": True,
                "kp_tail_ub": net / (t_scaled ** s_rem),
                "kp_t_scale": t_scaled,
                "kp_witness_verified": True,
                "kp_witness_kind": str(stored_kp_wit.get("kind", "vertex")),
            }
        elif p_t < kp_pth_ref:
            p_key = f"{p_t.numerator}/{p_t.denominator}"
            wit_for_p = stored_wit_by_p.get(p_key)
            if wit_for_p is not None:
                t_val = Fraction(str(wit_for_p.get("t_scale", "1")))
                _, rb_t = verify_kp_tree_witness(adj_full, w_t, wit_for_p, t_scale=t_val)
                root_sum = sum(rb_t, Fraction(0, 1))
                if cw_scaled:
                    sub_sum = sum((t_val ** k) * cw_scaled.get(k, Fraction(0, 1)) for k in range(1, s_rem))
                    net = max(Fraction(0, 1), root_sum - sub_sum)
                else:
                    net = root_sum
                kp_t = {
                    "kp_threshold_p": kp_pth_ref,
                    "kp_asymptotic_subthreshold_at_p": True,
                    "kp_tail_ub": net / (t_val ** s_rem),
                    "kp_t_scale": t_val,
                    "kp_witness_verified": True,
                    "kp_witness_kind": wit_for_p.get("kind", "vertex"),
                }
            else:
                kp_t = compute_kp_threshold_and_tail(
                    problem,
                    adj_full,
                    p_t,
                    noise_norm,
                    s_rem=s_rem,
                    exact_checked_weights=cw_scaled,
                    bisect_steps=0,
                    known_threshold_p=kp_pth_ref,
                    orbits=cert.get("orbits"),
                )
                kp_t["kp_threshold_p"] = kp_pth_ref
                kp_t["kp_asymptotic_subthreshold_at_p"] = p_t < kp_pth_ref
        else:
            kp_t = {
                "kp_threshold_p": kp_pth_ref,
                "kp_asymptotic_subthreshold_at_p": False,
                "kp_tail_ub": cw_scaled[s_rem] if (rem_only_at_max and cw_scaled is not None and s_rem in cw_scaled) else None,
                "kp_t_scale": None,
                "kp_witness_verified": bool(kp_ref["kp_witness_verified"]),
                "kp_witness_kind": str(kp_ref["kp_witness_kind"]),
            }

        tail = _compute_cluster_tail_summary(
            problem,
            adj_full,
            w_t,
            p_t,
            noise_norm,
            degree=degree,
            t_cl=t_cl,
            decoded_max=decoded_max,
            max_s=max_s,
            rem_only_at_max=rem_only_at_max,
            failing_weights=fw_scaled,
            checked_weights=cw_scaled,
            digits=digits,
            kp_info=kp_t,
        )
        results.append(
            {
                "physical_p": f"{p_t.numerator}/{p_t.denominator}",
                "noise": noise_norm,
                "failure_weight_method": "exact" if exact_weights else "max_mechanism_ratio_upper",
                "fail_sum_hi": tail["fail_sum_hi"],
                "remainder_ub": tail["remainder_ub"],
                "remainder_source": tail["rem_source"],
                "het_binom_rem_ub": tail["het_binom_ub_str"],
                "ler_hi": tail["ler_hi"],
                "ler_hi_exact": f"{tail['total_ub'].numerator}/{tail['total_ub'].denominator}",
                "asymptotic_subthreshold_at_p": tail["asymptotic_subthreshold"],
                "kp_threshold_p": tail["kp_threshold_p"],
            }
        )
    return results


def certify_cluster_peierls(
    problem: DecodingProblem,
    decoder_spec: str | dict[str, Any],
    physical_p: str | int | Fraction,
    *,
    max_cluster_size: int = 2,
    noise: str = "depolarizing",
    budget_cap: int = 500_000,
    decode_failures_only: bool = False,
    permutations: list[list[int]] | None = None,
    use_orbits: bool = False,
    max_group_size: int = 512,
    digits: int = 30,
) -> dict[str, Any]:
    """Single-process certified connected-cluster bound on `problem`."""
    if use_orbits or (
        permutations is not None
        and isinstance(decoder_spec, dict)
        and str(decoder_spec.get("algorithm", "")).strip() == "equivariant_localized"
    ):
        if permutations is None:
            raise RefusalError("FORGED-ORBIT-PERMUTATION", "Orbit compression requires permutations")
        sh_orb = eval_cluster_orbit_shard(
            problem,
            decoder_spec,
            permutations,
            physical_p,
            max_cluster_size=max_cluster_size,
            noise=noise,
            budget_cap=budget_cap,
            decode_failures_only=decode_failures_only,
            max_group_size=max_group_size,
        )
        from .local_cluster_decoders import generate_check_automorphism_group
        _grp = generate_check_automorphism_group(problem, permutations, max_group_size=max_group_size)
        return aggregate_cluster_orbit_shards(
            problem,
            [sh_orb],
            physical_p=physical_p,
            noise=noise,
            digits=digits,
            orbits=_grp["orbits"],
        )
    orbits = verify_problem_orbits(problem, permutations) if permutations is not None else None
    shard = eval_cluster_shard(
        problem,
        decoder_spec,
        physical_p,
        max_cluster_size=max_cluster_size,
        noise=noise,
        root_start=0,
        root_end=problem.num_mechanisms,
        budget_cap=budget_cap,
        decode_failures_only=decode_failures_only,
    )
    return aggregate_cluster_shards(
        problem,
        [shard],
        physical_p=physical_p,
        noise=noise,
        orbits=orbits,
        digits=digits,
    )


def _bb_monomial_fn(l: int, m: int, term: str):
    t = term.strip().lower()
    if not t or t[0] not in ("x", "y") or not t[1:].isdigit():
        raise RefusalError("INVALID-BB-MONOMIAL", f"Expected x<k> or y<k>, got {term!r}")
    k = int(t[1:])
    if t[0] == "x":
        return lambda i_x, i_y: ((i_x + k) % l, i_y)
    return lambda i_x, i_y: (i_x, (i_y + k) % m)


def build_bb_parallel_memory_circuit(
    code_spec: Any,
    *,
    rounds: int = 2,
    basis: str = "Z",
    bad_hook: bool = False,
) -> Any:
    """Build a depth-optimal flag-free parallel CSS memory circuit for Abelian BB / GBB codes.

    Follows Bravyi et al. (Nature 627, 2024) 7-CNOT-tick cyclic scheduling for weight-6
    checks (`|A|=|B|=3`), generalized cleanly to arbitrary `(|A|, |B|)` (e.g. 10 ticks for
    weight-8 `gb54`). Every round extracts both X and Z stabilizers simultaneously on
    `4 * l * m` qubits with explicit `Idle` ops on every live wire and verified check commutation.
    """
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles
    from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

    code = load_uhr_css_code(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1, got basis={basis!r}, rounds={rounds}")

    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        return build_css_colored_memory_circuit(code, rounds=rounds, basis=b)

    l = int(meta["l"])
    m = int(meta["m"])
    A = list(meta["A"])
    B = list(meta["B"])
    half_n = l * m
    n = 2 * half_n
    x_anc0 = n
    z_anc0 = n + half_n
    total_q = 2 * n

    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    logs = lz if b == "Z" else lx

    # Construct interleaved X/Z CNOT schedule guaranteeing X/Z check commutation:
    # For |A|=3, |B|=3 (gross_cycle.py / Bravyi et al. 2024):
    #   x_order = [None, (0, A[1]), (1, B[1]), (1, B[0]), (1, B[2]), (0, A[0]), (0, A[2])]
    #   z_order = [(1, A[0]), (1, A[2]), (0, B[0]), (0, B[1]), (0, B[2]), (1, A[1]), None]
    # Generalized for arbitrary |A| >= 2, |B| >= 1:
    # Split A into A_early = [A[1]] (1 term) and A_late = [A[0]] + A[2:].
    # Tick structure:
    #   len(A_late) ticks: Z touches (1, A_late[t]), X touches (0, A_early) on last tick (others None)
    #   len(B) ticks:      X touches (1, B_ord[t]), Z touches (0, B[t])
    #   len(A_late) ticks: Z touches (1, A_early) on first tick (others None), X touches (0, A_late[t])
    if bad_hook:
        # Bad hook alignment: sequential un-interleaved X(A), X(B) then Z(B), Z(A) without intra-tick collision
        x_terms = [(0, t) for t in A] + [(1, t) for t in B]
        z_terms = [(0, t) for t in B] + [(1, t) for t in A]
        x_order = x_terms + [None] * len(z_terms)
        z_order = [None] * len(x_terms) + z_terms
    elif len(A) == 3 and len(B) == 3:
        x_order = [None, (0, A[1]), (1, B[1]), (1, B[0]), (1, B[2]), (0, A[0]), (0, A[2])]
        z_order = [(1, A[0]), (1, A[2]), (0, B[0]), (0, B[1]), (0, B[2]), (1, A[1]), None]
    else:
        a_early = [A[1]] if len(A) >= 2 else []
        a_late = ([A[0]] + A[2:]) if len(A) >= 2 else list(A)
        k_late = len(a_late)
        x_early = [None] * max(0, k_late - len(a_early)) + [(0, t) for t in a_early]
        z_early = [(1, t) for t in a_late]
        b_x = [(1, t) for t in (([B[1], B[0]] + B[2:]) if len(B) >= 2 else B)]
        b_z = [(0, t) for t in B]
        x_late = [(0, t) for t in a_late]
        z_late = [(1, t) for t in a_early] + [None] * max(0, k_late - len(a_early))
        x_order = x_early + b_x + x_late
        z_order = z_early + b_z + z_late

    # Precompute 1-round CNOT layers and verify exact stabilizer extraction & commutation
    round_cnot_layers: list[list[tuple[str, int, int]]] = []
    for xt, zt in zip(x_order, z_order):
        tick: list[tuple[str, int, int]] = []
        used_q: set[int] = set()
        if xt is not None:
            half, term = xt
            fn = _bb_monomial_fn(l, m, term)
            for idx in range(half_n):
                ix, iy = divmod(idx, m)
                jx, jy = fn(ix, iy)
                dq = half * half_n + jx * m + jy
                aq = x_anc0 + idx
                if dq in used_q or aq in used_q:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"BB X-tick collision on {term}")
                used_q.add(dq)
                used_q.add(aq)
                tick.append(("CX", aq, dq))
        if zt is not None:
            half, term = zt
            fn = _bb_monomial_fn(l, m, term)
            for idx in range(half_n):
                ix, iy = divmod(idx, m)
                jx, jy = fn(ix, iy)
                # Z check i has transpose of A/B: row j of B^T has column i iff B[i, j]=1 -> dq=idx?
                # Wait: codes.bb puts hz = [B^T | A^T], where (B^T)[r, c] = B[c, r].
                # If fn maps row c -> col r = c + shift, then for row r, c = r - shift!
                # Equivalently: iterating over c = idx gives (r = fn(c), c = idx), i.e., Z-ancilla is at r!
                rx, ry = jx, jy
                r_idx = rx * m + ry
                dq = half * half_n + idx
                aq = z_anc0 + r_idx
                if dq in used_q or aq in used_q:
                    raise RefusalError("PARALLEL-TICK-COLLISION", f"BB Z-tick collision on {term}")
                used_q.add(dq)
                used_q.add(aq)
                tick.append(("CX", dq, aq))
        round_cnot_layers.append(tick)

    # Exact stabilizer pullback check on 1 round (unless deliberately bad_hook)
    if not bad_hook:
        cnots_rev = [op for tick in reversed(round_cnot_layers) for op in tick]
        data_mask = (1 << n) - 1
        for is_x, rows, anc0, forbidden_lo, forbidden_hi in (
            (True, code.hx, x_anc0, z_anc0, total_q),
            (False, code.hz, z_anc0, x_anc0, z_anc0),
        ):
            for j, row in enumerate(rows):
                mask = 1 << (anc0 + j)
                for _op, c, t in cnots_rev:
                    src, dst = (c, t) if is_x else (t, c)
                    if (mask >> src) & 1:
                        mask ^= 1 << dst
                forb_mask = ((1 << forbidden_hi) - 1) ^ ((1 << forbidden_lo) - 1)
                if (mask & data_mask) != row or (mask & forb_mask) != 0:
                    raise RefusalError(
                        "BB-CYCLE-COMMUTATION-FAILED",
                        f"Parallel BB schedule failed check pullback at {'X' if is_x else 'Z'} check {j}",
                    )

    data_prep, data_meas = ("R", "M") if b == "Z" else ("RX", "MX")
    layers: list[list[tuple[Any, ...]]] = [[(data_prep, q) for q in range(n)]]
    det_records: list[list[int]] = []
    meas_count = 0
    prev_x_recs: list[int] | None = None
    prev_z_recs: list[int] | None = None

    for rnd in range(rounds):
        prep_anc = [("RX", x_anc0 + i) for i in range(half_n)] + [("R", z_anc0 + i) for i in range(half_n)]
        layers.append(prep_anc)
        for tick in round_cnot_layers:
            layers.append(list(tick))
        meas_anc = [("MX", x_anc0 + i) for i in range(half_n)] + [("M", z_anc0 + i) for i in range(half_n)]
        layers.append(meas_anc)
        x_recs = [meas_count + i for i in range(half_n)]
        z_recs = [meas_count + half_n + i for i in range(half_n)]
        meas_count += 2 * half_n

        if rnd == 0:
            if b == "Z":
                for r in z_recs:
                    det_records.append([r])
            else:
                for r in x_recs:
                    det_records.append([r])
        else:
            assert prev_x_recs is not None and prev_z_recs is not None
            for i in range(half_n):
                det_records.append([prev_x_recs[i], x_recs[i]])
                det_records.append([prev_z_recs[i], z_recs[i]])
        prev_x_recs = x_recs
        prev_z_recs = z_recs

    layers.append([(data_meas, q) for q in range(n)])
    final_recs = {q: meas_count + q for q in range(n)}
    assert prev_x_recs is not None and prev_z_recs is not None
    final_checks = code.hz if b == "Z" else code.hx
    prev_final_recs = prev_z_recs if b == "Z" else prev_x_recs
    for idx, chk in enumerate(final_checks):
        det_records.append([prev_final_recs[idx]] + [final_recs[q] for q in gf2.supp(chk)])
    obs_records = [[final_recs[q] for q in gf2.supp(l_mask)] for l_mask in logs]
    tag = f"{code.name}_r{rounds}_{b}_bb_parallel" + ("_bad_hook" if bad_hook else "")
    return Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)


def build_css_colored_memory_circuit(
    code_spec: Any,
    *,
    rounds: int = 2,
    basis: str = "Z",
) -> Any:
    """Build a depth-optimal bipartite edge-colored CSS memory circuit (X then Z per round, explicit idles)."""
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1, got basis={basis!r}, rounds={rounds}")

    n = code.n
    nx_c = len(code.hx)
    nz_c = len(code.hz)
    x_anc0 = n
    z_anc0 = n + nx_c
    total_q = n + nx_c + nz_c

    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    logs = lz if b == "Z" else lx

    def _edge_color_layers(rows: list[int], anc0: int, is_x: bool) -> list[list[tuple[str, int, int]]]:
        edges = [(anc0 + r_i, q) for r_i, row in enumerate(rows) for q in gf2.supp(row)]
        # Greedy minimal bipartite edge-coloring by vertex availability
        out_layers: list[list[tuple[str, int, int]]] = []
        used_in_layer: list[set[int]] = []
        for aq, dq in edges:
            placed = False
            for li, used in enumerate(used_in_layer):
                if aq not in used and dq not in used:
                    used.add(aq)
                    used.add(dq)
                    out_layers[li].append(("CX", aq, dq) if is_x else ("CX", dq, aq))
                    placed = True
                    break
            if not placed:
                used_in_layer.append({aq, dq})
                out_layers.append([("CX", aq, dq) if is_x else ("CX", dq, aq)])
        return out_layers

    x_layers = _edge_color_layers(code.hx, x_anc0, True)
    z_layers = _edge_color_layers(code.hz, z_anc0, False)

    data_prep, data_meas = ("R", "M") if b == "Z" else ("RX", "MX")
    layers: list[list[tuple[Any, ...]]] = [[(data_prep, q) for q in range(n)]]
    det_records: list[list[int]] = []
    meas_count = 0
    prev_x_recs: list[int] | None = None
    prev_z_recs: list[int] | None = None

    for rnd in range(rounds):
        layers.append([("RX", x_anc0 + i) for i in range(nx_c)] + [("R", z_anc0 + i) for i in range(nz_c)])
        layers.extend([list(tk) for tk in x_layers])
        layers.extend([list(tk) for tk in z_layers])
        layers.append([("MX", x_anc0 + i) for i in range(nx_c)] + [("M", z_anc0 + i) for i in range(nz_c)])
        x_recs = [meas_count + i for i in range(nx_c)]
        z_recs = [meas_count + nx_c + i for i in range(nz_c)]
        meas_count += nx_c + nz_c

        if rnd == 0:
            if b == "Z":
                for r in z_recs:
                    det_records.append([r])
            else:
                for r in x_recs:
                    det_records.append([r])
        else:
            assert prev_x_recs is not None and prev_z_recs is not None
            for i in range(nx_c):
                det_records.append([prev_x_recs[i], x_recs[i]])
            for i in range(nz_c):
                det_records.append([prev_z_recs[i], z_recs[i]])
        prev_x_recs = x_recs
        prev_z_recs = z_recs

    layers.append([(data_meas, q) for q in range(n)])
    final_recs = {q: meas_count + q for q in range(n)}
    assert prev_x_recs is not None and prev_z_recs is not None
    final_checks = code.hz if b == "Z" else code.hx
    prev_final_recs = prev_z_recs if b == "Z" else prev_x_recs
    for idx, chk in enumerate(final_checks):
        det_records.append([prev_final_recs[idx]] + [final_recs[q] for q in gf2.supp(chk)])
    obs_records = [[final_recs[q] for q in gf2.supp(l_mask)] for l_mask in logs]
    tag = f"{code.name}_r{rounds}_{b}_colored"
    return Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)




def _bb_round_cnot_layers(code: Any, data_off: int, x_off: int, z_off: int) -> list[list[tuple[str, int, int]]]:
    """Build 7-tick parallel BB syndrome extraction CNOT layers for one block."""
    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"Expected family=='bb', got {meta.get('family')!r}")
    l = int(meta["l"])
    m = int(meta["m"])
    A = list(meta["A"])
    B = list(meta["B"])
    half_n = l * m
    if len(A) == 3 and len(B) == 3:
        x_order = [None, (0, A[1]), (1, B[1]), (1, B[0]), (1, B[2]), (0, A[0]), (0, A[2])]
        z_order = [(1, A[0]), (1, A[2]), (0, B[0]), (0, B[1]), (0, B[2]), (1, A[1]), None]
    else:
        a_early = [A[1]] if len(A) >= 2 else []
        a_late = ([A[0]] + A[2:]) if len(A) >= 2 else list(A)
        k_late = len(a_late)
        x_early = [None] * max(0, k_late - len(a_early)) + [(0, t) for t in a_early]
        z_early = [(1, t) for t in a_late]
        b_x = [(1, t) for t in (([B[1], B[0]] + B[2:]) if len(B) >= 2 else B)]
        b_z = [(0, t) for t in B]
        x_late = [(0, t) for t in a_late]
        z_late = [(1, t) for t in a_early] + [None] * max(0, k_late - len(a_early))
        x_order = x_early + b_x + x_late
        z_order = z_early + b_z + z_late

    ticks: list[list[tuple[str, int, int]]] = []
    for xt, zt in zip(x_order, z_order):
        tick: list[tuple[str, int, int]] = []
        if xt is not None:
            half, term = xt
            fn = _bb_monomial_fn(l, m, term)
            for idx in range(half_n):
                ix, iy = divmod(idx, m)
                jx, jy = fn(ix, iy)
                tick.append(("CX", x_off + idx, data_off + half * half_n + jx * m + jy))
        if zt is not None:
            half, term = zt
            fn = _bb_monomial_fn(l, m, term)
            for idx in range(half_n):
                ix, iy = divmod(idx, m)
                jx, jy = fn(ix, iy)
                tick.append(("CX", data_off + half * half_n + idx, z_off + jx * m + jy))
        ticks.append(tick)
    return ticks


def build_bb_steane_memory_circuit(
    code_spec: Any,
    *,
    rounds: int = 2,
    basis: str = "X",
    cx_dir: str | None = None,
) -> Any:
    """Build a 2-block Steane EC BB memory circuit with a 1-tick transversal CNOT layer (RSBB-5).

    `basis == 'X'` constructs `bb_steane_x`: |+_L> ancilla block B coupled via 1-tick
    transversal CX(B[q], A[q]) + destructive MX(B[q]).
    `basis == 'Z'` constructs `bb_steane_z`: |0_L> ancilla block B coupled via 1-tick
    transversal CX(A[q], B[q]) + destructive M(B[q]).
    """
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 2:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=2 for Steane BB, got basis={basis!r}, rounds={rounds}")
    use_dir = ("B_to_A" if b == "X" else "A_to_B") if cx_dir is None else cx_dir
    expected_dir = "B_to_A" if b == "X" else "A_to_B"
    if use_dir != expected_dir:
        raise RefusalError(
            "STEANE-SECTOR-MISMATCH",
            f"Steane basis {b} requires cx_dir={expected_dir!r}, got {use_dir!r}",
        )

    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"bb_steane schedule requires BB code, got {getattr(code, 'name', code_spec)!r}")

    l = int(meta["l"])
    m = int(meta["m"])
    half_n = l * m
    n = code.n
    total_q = 4 * n

    cnots_A = _bb_round_cnot_layers(code, 0, n, n + half_n)
    cnots_B = _bb_round_cnot_layers(code, 2 * n, 3 * n, 3 * n + half_n)

    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)

    prep_op, meas_op = ("RX", "MX") if b == "X" else ("R", "M")
    layers: list[list[tuple[Any, ...]]] = [[(prep_op, q) for q in range(n)] + [(prep_op, 2 * n + q) for q in range(n)]]
    det_records: list[list[int]] = []
    mc = 0
    prev_ax = prev_az = prev_bx = prev_bz = None
    rounds_pre = rounds
    rounds_post = rounds

    for rnd in range(rounds_pre):
        layers.append(
            [("RX", n + i) for i in range(half_n)]
            + [("R", n + half_n + i) for i in range(half_n)]
            + [("RX", 3 * n + i) for i in range(half_n)]
            + [("R", 3 * n + half_n + i) for i in range(half_n)]
        )
        for tA, tB in zip(cnots_A, cnots_B):
            layers.append(list(tA) + list(tB))
        layers.append(
            [("MX", n + i) for i in range(half_n)]
            + [("M", n + half_n + i) for i in range(half_n)]
            + [("MX", 3 * n + i) for i in range(half_n)]
            + [("M", 3 * n + half_n + i) for i in range(half_n)]
        )
        ax = [mc + i for i in range(half_n)]
        az = [mc + half_n + i for i in range(half_n)]
        bx = [mc + 2 * half_n + i for i in range(half_n)]
        bz = [mc + 3 * half_n + i for i in range(half_n)]
        mc += 4 * half_n
        if rnd == 0:
            det_records.extend([[r] for r in (ax if b == "X" else az)])
            det_records.extend([[r] for r in (bx if b == "X" else bz)])
        else:
            assert prev_ax is not None and prev_az is not None and prev_bx is not None and prev_bz is not None
            for i in range(half_n):
                det_records.extend([[prev_ax[i], ax[i]], [prev_az[i], az[i]], [prev_bx[i], bx[i]], [prev_bz[i], bz[i]]])
        prev_ax, prev_az, prev_bx, prev_bz = ax, az, bx, bz

    assert prev_ax is not None and prev_az is not None and prev_bx is not None and prev_bz is not None
    if use_dir == "B_to_A":
        layers.append([("CX", 2 * n + q, q) for q in range(n)])
    else:
        layers.append([("CX", q, 2 * n + q) for q in range(n)])
    layers.append([(meas_op, 2 * n + q) for q in range(n)])
    b_meas = [mc + q for q in range(n)]
    mc += n
    if b == "X":
        for idx, chk in enumerate(code.hx):
            det_records.append([prev_bx[idx], prev_ax[idx]] + [b_meas[q] for q in gf2.supp(chk)])
    else:
        for idx, chk in enumerate(code.hz):
            det_records.append([prev_bz[idx], prev_az[idx]] + [b_meas[q] for q in gf2.supp(chk)])

    for rnd in range(rounds_post):
        layers.append([("RX", n + i) for i in range(half_n)] + [("R", n + half_n + i) for i in range(half_n)])
        for tA in cnots_A:
            layers.append(list(tA))
        layers.append([("MX", n + i) for i in range(half_n)] + [("M", n + half_n + i) for i in range(half_n)])
        ax = [mc + i for i in range(half_n)]
        az = [mc + half_n + i for i in range(half_n)]
        mc += 2 * half_n
        if rnd == 0:
            for i in range(half_n):
                if use_dir == "B_to_A":
                    det_records.extend([[prev_ax[i], ax[i]], [prev_az[i], prev_bz[i], az[i]]])
                else:
                    det_records.extend([[prev_ax[i], prev_bx[i], ax[i]], [prev_az[i], az[i]]])
        else:
            for i in range(half_n):
                det_records.extend([[prev_ax[i], ax[i]], [prev_az[i], az[i]]])
        prev_ax, prev_az = ax, az

    layers.append([(meas_op, q) for q in range(n)])
    final_a = [mc + q for q in range(n)]
    if b == "X":
        for idx, chk in enumerate(code.hx):
            det_records.append([prev_ax[idx]] + [final_a[q] for q in gf2.supp(chk)])
        obs_records = [[final_a[q] for q in gf2.supp(l_mask)] for l_mask in lx]
    else:
        for idx, chk in enumerate(code.hz):
            det_records.append([prev_az[idx]] + [final_a[q] for q in gf2.supp(chk)])
        obs_records = [[final_a[q] for q in gf2.supp(l_mask)] for l_mask in lz]
    tag = f"{code.name}_r{rounds}_{b}_bb_steane_{b.lower()}"
    return Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)


def bb_steane_automorphism_perms(
    circuit: Any,
    problem: DecodingProblem,
    code_spec: Any,
    sector: str,
) -> list[list[int]]:
    """Return diagonal BB translational automorphism mechanism permutations (dx=1, dy=1)."""
    from ftqc_codes import codes as fc_codes

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"Expected BB code, got {getattr(code, 'name', code_spec)!r}")
    l = int(meta["l"])
    m = int(meta["m"])
    half_n = l * m
    n = code.n
    sec = sector.upper()
    sel_dets = [i for i, det in enumerate(circuit.detectors) if det and all(circuit.meas[j][3] == sec for j in det)]
    meas_by_tq = {(t, q): idx for idx, (t, _op, q, _basis) in enumerate(circuit.meas)}

    def shift_q(q: int, dx: int, dy: int) -> int:
        blk_off = (q // (2 * n)) * (2 * n)
        loc = q % (2 * n)
        s_idx = loc // half_n
        idx = loc % half_n
        ix, iy = divmod(idx, m)
        return blk_off + s_idx * half_n + ((ix + dx) % l) * m + ((iy + dy) % m)

    det_only: dict[int, list[int]] = {}
    for u in range(problem.num_mechanisms):
        det_only.setdefault(problem.mech_detectors[u], []).append(u)

    perms: list[list[int]] = []
    for dx, dy in ((1, 0), (0, 1)):
        dmap = {frozenset(circuit.detectors[d]): i for i, d in enumerate(sel_dets)}
        sp = [
            dmap[frozenset(meas_by_tq[(circuit.meas[mm][0], shift_q(circuit.meas[mm][2], dx, dy))] for mm in circuit.detectors[od])]
            for od in sel_dets
        ]
        perm: list[int] = []
        for u in range(problem.num_mechanisms):
            ndm = 0
            cur = problem.mech_detectors[u]
            while cur:
                lsb = cur & -cur
                ndm |= 1 << sp[lsb.bit_length() - 1]
                cur ^= lsb
            matches = det_only.get(ndm, [])
            if len(matches) != 1:
                raise RefusalError("AUTOMORPHISM-SYM-BROKEN", f"Non-unique shift image at dx={dx}, dy={dy}")
            perm.append(matches[0])
        perms.append(perm)
    return perms


def build_bb_transversal_cx_circuit(
    code_spec: Any,
    *,
    rounds: int = 1,
    basis: str = "X",
    wrong_cx_pullback: bool = False,
) -> Any:
    """Build a 2-block live-data transversal CX(A[q], B[q]) BB circuit (`tcx_r1` / `tcx_r2`).

    Both blocks A and B carry encoded logical qubits (preserved and measured at the end),
    bracketed by `rounds >= 1` pre- and post-CX `bb_parallel` stabilizer extraction rounds.
    """
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1 for bb_tcx, got basis={basis!r}, rounds={rounds}")

    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"bb_tcx schedule requires BB code, got {getattr(code, 'name', code_spec)!r}")

    l = int(meta["l"])
    m = int(meta["m"])
    half_n = l * m
    n = code.n
    total_q = 4 * n

    cnots_A = _bb_round_cnot_layers(code, 0, n, n + half_n)
    cnots_B = _bb_round_cnot_layers(code, 2 * n, 3 * n, 3 * n + half_n)

    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)

    prep_op, meas_op = ("RX", "MX") if b == "X" else ("R", "M")
    layers: list[list[tuple[Any, ...]]] = [
        [(prep_op, q) for q in range(n)] + [(prep_op, 2 * n + q) for q in range(n)]
    ]
    det_records: list[list[int]] = []
    mc = 0
    prev_ax = prev_az = prev_bx = prev_bz = None

    def _emit_rounds(num_r: int, is_post: bool) -> None:
        nonlocal mc, prev_ax, prev_az, prev_bx, prev_bz
        for rnd in range(num_r):
            layers.append(
                [("RX", n + i) for i in range(half_n)]
                + [("R", n + half_n + i) for i in range(half_n)]
                + [("RX", 3 * n + i) for i in range(half_n)]
                + [("R", 3 * n + half_n + i) for i in range(half_n)]
            )
            for tA, tB in zip(cnots_A, cnots_B):
                layers.append(list(tA) + list(tB))
            layers.append(
                [("MX", n + i) for i in range(half_n)]
                + [("M", n + half_n + i) for i in range(half_n)]
                + [("MX", 3 * n + i) for i in range(half_n)]
                + [("M", 3 * n + half_n + i) for i in range(half_n)]
            )
            ax = [mc + i for i in range(half_n)]
            az = [mc + half_n + i for i in range(half_n)]
            bx = [mc + 2 * half_n + i for i in range(half_n)]
            bz = [mc + 3 * half_n + i for i in range(half_n)]
            mc += 4 * half_n
            if not is_post and rnd == 0:
                det_records.extend([[r] for r in (ax if b == "X" else az)])
                det_records.extend([[r] for r in (bx if b == "X" else bz)])
            elif is_post and rnd == 0:
                assert prev_ax is not None and prev_az is not None and prev_bx is not None and prev_bz is not None
                for i in range(half_n):
                    if not wrong_cx_pullback:
                        det_records.extend([
                            [prev_ax[i], prev_bx[i], ax[i]],
                            [prev_bx[i], bx[i]],
                            [prev_az[i], az[i]],
                            [prev_az[i], prev_bz[i], bz[i]],
                        ])
                    else:
                        det_records.extend([
                            [prev_ax[i], ax[i]],
                            [prev_ax[i], prev_bx[i], bx[i]],
                            [prev_az[i], prev_bz[i], az[i]],
                            [prev_bz[i], bz[i]],
                        ])
            else:
                assert prev_ax is not None and prev_az is not None and prev_bx is not None and prev_bz is not None
                for i in range(half_n):
                    det_records.extend([
                        [prev_ax[i], ax[i]],
                        [prev_bx[i], bx[i]],
                        [prev_az[i], az[i]],
                        [prev_bz[i], bz[i]],
                    ])
            prev_ax, prev_az, prev_bx, prev_bz = ax, az, bx, bz

    _emit_rounds(rounds, is_post=False)
    layers.append([("CX", q, 2 * n + q) for q in range(n)])
    _emit_rounds(rounds, is_post=True)

    layers.append([(meas_op, q) for q in range(n)] + [(meas_op, 2 * n + q) for q in range(n)])
    final_a = [mc + q for q in range(n)]
    final_b = [mc + n + q for q in range(n)]
    assert prev_ax is not None and prev_az is not None and prev_bx is not None and prev_bz is not None
    if b == "X":
        for idx, chk in enumerate(code.hx):
            det_records.append([prev_ax[idx]] + [final_a[q] for q in gf2.supp(chk)])
            det_records.append([prev_bx[idx]] + [final_b[q] for q in gf2.supp(chk)])
        obs_records = (
            [[final_a[q] for q in gf2.supp(lm)] for lm in lx]
            + [[final_b[q] for q in gf2.supp(lm)] for lm in lx]
        )
    else:
        for idx, chk in enumerate(code.hz):
            det_records.append([prev_az[idx]] + [final_a[q] for q in gf2.supp(chk)])
            det_records.append([prev_bz[idx]] + [final_b[q] for q in gf2.supp(chk)])
        obs_records = (
            [[final_a[q] for q in gf2.supp(lm)] for lm in lz]
            + [[final_b[q] for q in gf2.supp(lm)] for lm in lz]
        )
    tag = f"{code.name}_r{rounds}_{b}_bb_tcx_r{rounds}"
    return Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)


def bb_tcx_automorphism_perms(
    circuit: Any,
    problem: DecodingProblem,
    code_spec: Any,
    sector: str,
) -> list[list[int]]:
    """Diagonal translational automorphisms on 2-block live-data transversal CX circuits."""
    return bb_steane_automorphism_perms(circuit, problem, code_spec, sector)


def build_bb_fold_h_circuit(
    code_spec: Any,
    *,
    rounds: int = 1,
    basis: str = "Z",
) -> Any:
    """Build 1-tick transversal H + tau relabeling fold-H BB circuit bracketed by `rounds` bb_parallel rounds."""
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1 for fold_H, got basis={basis!r}, rounds={rounds}")

    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"bb_fold_h schedule requires BB code, got {getattr(code, 'name', code_spec)!r}")

    l = int(meta["l"])
    m = int(meta["m"])
    half_n = l * m
    n = code.n
    total_q = 2 * n

    def tau_q(q: int) -> int:
        h, idx = divmod(q, half_n)
        ix, iy = divmod(idx, m)
        return (1 - h) * half_n + ((-ix) % l) * m + ((-iy) % m)

    def sig_idx(idx: int) -> int:
        ix, iy = divmod(idx, m)
        return ((-ix) % l) * m + ((-iy) % m)

    cnots_pre = _bb_round_cnot_layers(code, 0, n, n + half_n)
    cnots_post = [
        [(op, tau_q(c) if c < n else c, tau_q(t) if t < n else t) for op, c, t in lay]
        for lay in cnots_pre
    ]

    ex, ez = gf2.Echelon(code.hx), gf2.Echelon(code.hz)
    lx, lz = fc_basis.pair_css_representatives(
        code,
        [v for v in gf2.nullspace(code.hz, n) if ex.add(v)],
        [v for v in gf2.nullspace(code.hx, n) if ez.add(v)],
    )

    prep_op = "R" if b == "Z" else "RX"
    meas_op = "MX" if b == "Z" else "M"
    layers: list[list[tuple[Any, ...]]] = [[(prep_op, q) for q in range(n)]]
    det_records: list[list[int]] = []
    mc = 0
    px = pz = None

    for rnd in range(rounds):
        layers.append([("RX", n + i) for i in range(half_n)] + [("R", n + half_n + i) for i in range(half_n)])
        layers.extend([list(lay) for lay in cnots_pre])
        layers.append([("MX", n + i) for i in range(half_n)] + [("M", n + half_n + i) for i in range(half_n)])
        ax = [mc + i for i in range(half_n)]
        az = [mc + half_n + i for i in range(half_n)]
        mc += 2 * half_n
        if rnd == 0:
            det_records.extend([[r] for r in (az if b == "Z" else ax)])
        else:
            assert px is not None and pz is not None
            for i in range(half_n):
                det_records.extend([[px[i], ax[i]], [pz[i], az[i]]])
        px, pz = ax, az

    layers.append([("H", q) for q in range(n)])

    for rnd in range(rounds):
        layers.append([("RX", n + i) for i in range(half_n)] + [("R", n + half_n + i) for i in range(half_n)])
        layers.extend([list(lay) for lay in cnots_post])
        layers.append([("MX", n + i) for i in range(half_n)] + [("M", n + half_n + i) for i in range(half_n)])
        ax = [mc + i for i in range(half_n)]
        az = [mc + half_n + i for i in range(half_n)]
        mc += 2 * half_n
        assert px is not None and pz is not None
        if rnd == 0:
            for j in range(half_n):
                k = sig_idx(j)
                det_records.extend([[pz[j], ax[k]], [px[j], az[k]]])
        else:
            for i in range(half_n):
                det_records.extend([[px[i], ax[i]], [pz[i], az[i]]])
        px, pz = ax, az

    layers.append([(meas_op, q) for q in range(n)])
    fd = [mc + q for q in range(n)]
    assert px is not None and pz is not None
    if b == "Z":
        for k, chk in enumerate(code.hx):
            det_records.append([px[k]] + [fd[tau_q(q)] for q in gf2.supp(chk)])
        obs_records = [[fd[q] for q in gf2.supp(lm)] for lm in lz]
    else:
        for k, chk in enumerate(code.hz):
            det_records.append([pz[k]] + [fd[tau_q(q)] for q in gf2.supp(chk)])
        obs_records = [[fd[q] for q in gf2.supp(lm)] for lm in lx]

    return Circuit(with_idles(layers, total_q), total_q, detectors=det_records, observables=obs_records, outputs=[], name=f"{code.name}_r{rounds}_{b}_fold_h")


def bb_fold_h_sector_detectors(circuit: Any, sector: str) -> list[int]:
    """Return sorted detector indices belonging to tracked initial basis `sector` ('X' or 'Z') across H_fold."""
    sec = sector.upper()
    if sec not in ("X", "Z"):
        raise RefusalError("INVALID-SECTOR", f"sector must be X or Z, got {sector!r}")
    h_ticks = [ti for ti, tk in enumerate(circuit.ticks) if any(op.name == "H" for op in tk)]
    if len(h_ticks) != 1:
        raise RefusalError("INVALID-FOLD-H-CIRCUIT", "Expected exactly 1 H tick in bb_fold_h circuit")
    h_tick = h_ticks[0]
    post_sec = "Z" if sec == "X" else "X"
    return [
        di
        for di, det in enumerate(circuit.detectors)
        if det and all((circuit.meas[m][3] == sec if circuit.meas[m][0] < h_tick else circuit.meas[m][3] == post_sec) for m in det)
    ]


def problem_from_audit_model_for_cluster(
    circuit: Any,
    *,
    prior: str | int | Fraction = "1/10000",
    name: str | None = None,
    sector: str = "Z",
) -> DecodingProblem:
    """Convert an H-containing `ftqc_faults.audit.Circuit` into a `DecodingProblem` via `AuditModel`."""
    from ftqc_faults.audit.model import Model as AuditModel
    from .dem import transpose_bitmasks

    sec = sector.upper()
    p0 = parse_exact_probability(prior, allow_zero=False, allow_one=False, max_half=True)
    am = AuditModel(circuit)
    sel_dets = bb_fold_h_sector_detectors(circuit, sec)
    sel_map = {orig: new for new, orig in enumerate(sel_dets)}
    nd = len(sel_dets)
    n_obs = len(circuit.observables)
    obs_mask_all = (1 << n_obs) - 1

    dep_mult: dict[tuple[int, int], Fraction] = {}
    loc_sets: dict[tuple[int, int], set[int]] = {}
    first_wit: dict[tuple[int, int], tuple[int, str]] = {}

    for loc_idx, loc in enumerate(am.locations):
        k_modes = len(loc.faults)
        if k_modes == 0:
            continue
        loc_cnt: dict[tuple[int, int], int] = {}
        for label in sorted(loc.faults):
            d_raw, o_m, syn = am.signature(*loc.faults[label])
            if syn != 0:
                raise RefusalError("AUDIT-SYNDROME-NONZERO", f"Nonzero output syndrome at loc={loc_idx}")
            o_m &= obs_mask_all
            d_m = 0
            cur = d_raw
            while cur:
                lsb = cur & -cur
                mapped = sel_map.get(lsb.bit_length() - 1)
                if mapped is not None:
                    d_m |= 1 << mapped
                cur ^= lsb
            if d_m == 0 and o_m == 0:
                continue
            key = (d_m, o_m)
            loc_cnt[key] = loc_cnt.get(key, 0) + 1
            loc_sets.setdefault(key, set()).add(loc_idx)
            if key not in first_wit:
                first_wit[key] = (loc_idx, label)
        for key, cnt in loc_cnt.items():
            dep_mult[key] = dep_mult.get(key, Fraction(0, 1)) + Fraction(cnt, k_modes)

    if not dep_mult:
        raise RefusalError("TRIVIAL-AUDIT-MODEL", "AuditModel has zero nontrivial mechanisms")

    ordered = sorted(dep_mult.keys())
    num_mechs = len(ordered)
    mech_det = tuple(k[0] for k in ordered)
    mech_obs = tuple(k[1] for k in ordered)
    priors_t = tuple(min(Fraction(1, 2), dep_mult[k] * p0) for k in ordered)
    check_rows = transpose_bitmasks(mech_det, nd) if nd > 0 else ()
    obs_rows = transpose_bitmasks(mech_obs, n_obs) if n_obs > 0 else ()
    w_map = {j: first_wit[k] for j, k in enumerate(ordered)}

    return DecodingProblem.from_matrices(
        list(check_rows),
        list(obs_rows),
        num_mechs,
        name=name or getattr(circuit, "name", "circuit"),
        priors=list(priors_t),
        witness_map=w_map,
        source_meta={
            "kind": "audit_model_cluster",
            "sector": sec,
            "circuit_sha256": circuit.sha256(),
            "locations": len(am.locations),
            "dep_multiplicities": [f"{dep_mult[k].numerator}/{dep_mult[k].denominator}" for k in ordered],
            "location_multiplicities": [len(loc_sets[k]) for k in ordered],
        },
    )


def bb_fold_h_automorphism_perms(
    circuit: Any,
    problem: DecodingProblem,
    code_spec: Any,
    sector: str,
) -> list[list[int]]:
    """Diagonal translational automorphisms on bb_fold_h (pre-H & final data shift +Delta, post-H ancillas -Delta)."""
    from ftqc_codes import codes as fc_codes

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    meta = getattr(code, "meta", {}) or {}
    if meta.get("family") != "bb":
        raise RefusalError("INVALID-BB-CODE", f"Expected BB code, got {getattr(code, 'name', code_spec)!r}")
    l = int(meta["l"])
    m = int(meta["m"])
    half_n = l * m
    n = code.n
    sel_dets = bb_fold_h_sector_detectors(circuit, sector)
    h_tick = next(ti for ti, tk in enumerate(circuit.ticks) if any(op.name == "H" for op in tk))
    meas_by_tq = {(t, q): idx for idx, (t, _op, q, _basis) in enumerate(circuit.meas)}

    def shift_meas(mm: int, dx: int, dy: int) -> int:
        t, _op, q, _b = circuit.meas[mm]
        if q < n:
            h, idx = divmod(q, half_n)
            ix, iy = divmod(idx, m)
            nq = h * half_n + ((ix + dx) % l) * m + ((iy + dy) % m)
        else:
            s_idx, idx = divmod(q - n, half_n)
            ix, iy = divmod(idx, m)
            if t < h_tick:
                nq = n + s_idx * half_n + ((ix + dx) % l) * m + ((iy + dy) % m)
            else:
                nq = n + s_idx * half_n + ((ix - dx) % l) * m + ((iy - dy) % m)
        return meas_by_tq[(t, nq)]

    det_only: dict[int, list[int]] = {}
    for u in range(problem.num_mechanisms):
        det_only.setdefault(problem.mech_detectors[u], []).append(u)

    perms: list[list[int]] = []
    for dx, dy in ((1, 0), (0, 1)):
        dmap = {frozenset(circuit.detectors[d]): i for i, d in enumerate(sel_dets)}
        sp = [
            dmap[frozenset(shift_meas(mm, dx, dy) for mm in circuit.detectors[od])]
            for od in sel_dets
        ]
        perm: list[int] = []
        for u in range(problem.num_mechanisms):
            ndm = 0
            cur = problem.mech_detectors[u]
            while cur:
                lsb = cur & -cur
                ndm |= 1 << sp[lsb.bit_length() - 1]
                cur ^= lsb
            matches = det_only.get(ndm, [])
            if len(matches) != 1:
                raise RefusalError("AUTOMORPHISM-SYM-BROKEN", f"Non-unique shift image at dx={dx}, dy={dy}")
            perm.append(matches[0])
        perms.append(perm)
    return perms


def build_qldpc_memory_circuit(
    code_spec: str,
    *,
    rounds: int = 2,
    basis: str = "Z",
    flagged: bool = True,
    bad_hook: bool = False,
    schedule: str = "flagged",
) -> Any:
    """Build a scheduled CSS memory circuit (`flagged`, `bb_parallel`, `colored`, `bb_steane_x`, or `bb_steane_z`)."""
    sched = schedule.lower()
    if sched == "bb_parallel":
        return build_bb_parallel_memory_circuit(code_spec, rounds=rounds, basis=basis, bad_hook=bad_hook)
    if sched in ("bb_tcx", "bb_tcx_r1", "bb_tcx_r2"):
        use_rounds = 1 if sched == "bb_tcx_r1" else (2 if sched == "bb_tcx_r2" else rounds)
        return build_bb_transversal_cx_circuit(code_spec, rounds=use_rounds, basis=basis)
    if sched == "bb_fold_h":
        return build_bb_fold_h_circuit(code_spec, rounds=rounds, basis=basis)
    if sched in ("bb_steane_x", "bb_steane_z"):
        req_basis = "X" if sched == "bb_steane_x" else "Z"
        if basis.upper() != req_basis:
            raise RefusalError(
                "STEANE-SECTOR-MISMATCH",
                f"Schedule {schedule!r} requires basis={req_basis!r}, got {basis!r}",
            )
        return build_bb_steane_memory_circuit(code_spec, rounds=rounds, basis=req_basis)
    if sched == "colored":
        return build_css_colored_memory_circuit(code_spec, rounds=rounds, basis=basis)
    if sched in ("group_lp", "cpm_pp", "apm_crt"):
        from .lp_schedules import build_group_lp_memory_circuit
        return build_group_lp_memory_circuit(code_spec, rounds=rounds, basis=basis, bad_hook=bad_hook)
    if sched == "group_lp_uhr_fast":
        from ftqc_uhr_gadgets.interleaved_schedules import build_interleaved_pp_round_layers
        from .lp_schedules import build_group_lp_memory_circuit

        res_sched = build_interleaved_pp_round_layers(code_spec, bad_hook=bad_hook, verify=True)
        return build_group_lp_memory_circuit(
            code_spec,
            rounds=rounds,
            basis=basis,
            bad_hook=bad_hook,
            custom_round_layers=res_sched["round_layers"],
            schedule_variant="group_lp_uhr_fast",
        )
    if sched == "group_lp_uhr":
        from .lp_schedules import UHR_STRENGTHENED_TERM_ORDERS, build_group_lp_memory_circuit

        cname = str(getattr(code_spec, "name", code_spec)).lower()
        sp = next((v for k, v in UHR_STRENGTHENED_TERM_ORDERS.items() if k.lower() == cname), None)
        if sp is None:
            raise RefusalError("INVALID-SCHEDULE", f"No UHR strengthened term_order for {cname!r}")
        if "perm_x" in sp and "perm_z" in sp:
            tord = (sp["perm_x"], sp["perm_z"])
        else:
            tord = (sp["perm_a"], sp["perm_b"])
        return build_group_lp_memory_circuit(code_spec, rounds=rounds, basis=basis, bad_hook=bad_hook, term_order=tord)
    if sched != "flagged":
        raise RefusalError(
            "INVALID-SCHEDULE",
            f"Unknown schedule {schedule!r}; expected flagged, bb_parallel, colored, bb_steane_x, bb_steane_z, group_lp, group_lp_uhr, or group_lp_uhr_fast",
        )
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2
    from ftqc_faults.audit.circuit import Circuit
    from ftqc_faults.audit.library import with_idles

    code = fc_codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    b = basis.upper()
    if b not in ("X", "Z") or rounds < 1:
        raise RefusalError("INVALID-MEMORY-SPEC", f"Expected X/Z and rounds>=1, got basis={basis!r}, rounds={rounds}")

    n = code.n
    checks = code.hz if b == "Z" else code.hx
    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    raw_lx = [v for v in gf2.nullspace(code.hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(code.hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    logs = lz if b == "Z" else lx

    layers = [[("R" if b == "Z" else "RX", q) for q in range(n)]]
    nxt_q = n
    det_records: list[list[int]] = []
    prev_syn_recs: dict[int, int] | None = None
    meas_count = 0

    for _rnd in range(rounds):
        syns = [nxt_q + i for i in range(len(checks))]
        nxt_q += len(checks)
        flags = [nxt_q + i for i in range(len(checks))] if flagged else []
        if flagged:
            nxt_q += len(checks)
        chains = []
        for idx, chk in enumerate(checks):
            ds = gf2.supp(chk)
            if bad_hook and len(ds) >= 4:
                # Deliberately align check support order to maximize unflagged hook overlap
                ds = list(reversed(ds))
            s = syns[idx]
            if b == "Z":
                if flagged and len(ds) >= 4:
                    f = flags[idx]
                    ch = [("R", s), ("CX", ds[0], s), ("RX", f), ("CX", f, s)]
                    for d_q in ds[1:-1]:
                        ch.append(("CX", d_q, s))
                    ch += [("CX", f, s), ("MX", f), ("CX", ds[-1], s), ("M", s)]
                else:
                    ch = [("R", s)] + [("CX", d_q, s) for d_q in ds] + [("M", s)]
            else:
                if flagged and len(ds) >= 4:
                    f = flags[idx]
                    ch = [("RX", s), ("CX", s, ds[0]), ("R", f), ("CX", s, f)]
                    for d_q in ds[1:-1]:
                        ch.append(("CX", s, d_q))
                    ch += [("CX", s, f), ("M", f), ("CX", s, ds[-1]), ("MX", s)]
                else:
                    ch = [("RX", s)] + [("CX", s, d_q) for d_q in ds] + [("MX", s)]
            chains.append(ch)
        ptrs = [0] * len(chains)
        syn_recs: dict[int, int] = {}
        while any(ptrs[i] < len(chains[i]) for i in range(len(chains))):
            tick = []
            used: set[int] = set()
            for i, ch in enumerate(chains):
                if ptrs[i] < len(ch):
                    op = ch[ptrs[i]]
                    qs = set(op[1:])
                    if not (qs & used):
                        tick.append(op)
                        used |= qs
                        if op[0] in ("M", "MX"):
                            if op[1] in syns:
                                syn_recs[syns.index(op[1])] = meas_count
                            else:
                                det_records.append([meas_count])
                            meas_count += 1
                        ptrs[i] += 1
            layers.append(tick)
        if prev_syn_recs is None:
            for idx in range(len(checks)):
                det_records.append([syn_recs[idx]])
        else:
            for idx in range(len(checks)):
                det_records.append([prev_syn_recs[idx], syn_recs[idx]])
        prev_syn_recs = syn_recs

    final_tick = [("M" if b == "Z" else "MX", q) for q in range(n)]
    final_recs = {q: meas_count + q for q in range(n)}
    layers.append(final_tick)
    assert prev_syn_recs is not None
    for idx, chk in enumerate(checks):
        det_records.append([prev_syn_recs[idx]] + [final_recs[q] for q in gf2.supp(chk)])
    obs_records = [[final_recs[q] for q in gf2.supp(l)] for l in logs]
    tag = f"{code.name}_r{rounds}_{b}_" + ("flagged" if flagged else "unflagged")
    return Circuit(with_idles(layers, nxt_q), nxt_q, detectors=det_records, observables=obs_records, outputs=[], name=tag)


def problem_from_circuit_for_cluster(
    circuit: Any,
    *,
    prior: str | int | Fraction = "1/10000",
    name: str | None = None,
    sector: str = "ALL",
) -> DecodingProblem:
    """Convert an `ftqc_faults.audit.Circuit` into a `DecodingProblem` preserving exact LS & Dep multiplicities.

    When `sector` is `'X'` or `'Z'`, projects detectors to that measurement basis while
    retaining every physical gate location and fault mode in `circuit`.
    """
    from ftqc_faults.audit.record_model import RecordModel
    from .dem import transpose_bitmasks

    sec = sector.upper()
    if sec not in ("ALL", "X", "Z"):
        raise RefusalError("INVALID-SECTOR", f"sector must be ALL, X, or Z, got {sector!r}")

    p0 = parse_exact_probability(prior, allow_zero=False, allow_one=False, max_half=True)
    rm = RecordModel(circuit)
    if sec == "ALL":
        selected_dets = list(range(int(rm.nd)))
    else:
        selected_dets = [
            i
            for i, det in enumerate(circuit.detectors)
            if det and all(circuit.meas[j][3] == sec for j in det)
        ]
    sel_map = {orig: new for new, orig in enumerate(selected_dets)}
    nd = len(selected_dets)
    n_obs = len(circuit.observables)
    obs_mask_all = (1 << n_obs) - 1

    dep_mult: dict[tuple[int, int], Fraction] = {}
    loc_sets: dict[tuple[int, int], set[int]] = {}
    first_wit: dict[tuple[int, int], tuple[int, str]] = {}

    for loc_idx, group in enumerate(rm.groups):
        k_modes = len(group)
        if k_modes == 0:
            continue
        loc_cnt: dict[tuple[int, int], int] = {}
        for label in sorted(group):
            sig = int(group[label])
            if sec == "ALL":
                d_m = sig & ((1 << int(rm.nd)) - 1)
            else:
                raw_d = sig & rm.mask
                d_m = 0
                cur = raw_d
                while cur:
                    lsb = cur & -cur
                    bit = lsb.bit_length() - 1
                    mapped = sel_map.get(bit)
                    if mapped is not None:
                        d_m |= 1 << mapped
                    cur ^= lsb
            o_m = (sig >> int(rm.nd)) & obs_mask_all
            if d_m == 0 and o_m == 0:
                continue
            key = (d_m, o_m)
            loc_cnt[key] = loc_cnt.get(key, 0) + 1
            loc_sets.setdefault(key, set()).add(loc_idx)
            if key not in first_wit:
                first_wit[key] = (loc_idx, label)
        for key, cnt in loc_cnt.items():
            dep_mult[key] = dep_mult.get(key, Fraction(0, 1)) + Fraction(cnt, k_modes)

    if not dep_mult:
        raise RefusalError("TRIVIAL-RECORD-MODEL", "RecordModel has zero nontrivial mechanisms")

    ordered = sorted(dep_mult.keys())
    num_mechs = len(ordered)
    mech_det = tuple(k[0] for k in ordered)
    mech_obs = tuple(k[1] for k in ordered)
    priors_t = tuple(min(Fraction(1, 2), dep_mult[k] * p0) for k in ordered)
    check_rows = transpose_bitmasks(mech_det, nd) if nd > 0 else ()
    obs_rows = transpose_bitmasks(mech_obs, n_obs) if n_obs > 0 else ()
    w_map = {j: first_wit[k] for j, k in enumerate(ordered)}

    return DecodingProblem.from_matrices(
        list(check_rows),
        list(obs_rows),
        num_mechs,
        name=name or getattr(circuit, "name", "circuit"),
        priors=list(priors_t),
        witness_map=w_map,
        source_meta={
            "kind": "audit_record_model_cluster",
            "sector": sec,
            "circuit_sha256": circuit.sha256(),
            "locations": len(rm.groups),
            "dep_multiplicities": [f"{dep_mult[k].numerator}/{dep_mult[k].denominator}" for k in ordered],
            "location_multiplicities": [len(loc_sets[k]) for k in ordered],
        },
    )



def export_orbit_shard_problem(
    problem: DecodingProblem,
    decoder_spec: dict[str, Any],
    permutations: list[list[int]],
    physical_p: str | int | Fraction | None = None,
    *,
    max_cluster_size: int = 2,
    noise: str = "depolarizing",
    max_group_size: int = 512,
) -> dict[str, Any]:
    """Export canonical zero-float problem + verified automorphism group JSON for `orbit_cluster_enum`."""
    from .dem import bit_positions
    from .local_cluster_decoders import generate_check_automorphism_group

    if not isinstance(decoder_spec, dict) or str(decoder_spec.get("algorithm", "")).strip() != "equivariant_localized":
        raise RefusalError(
            "NON-EQUIVARIANT-DECODER-REFUSED",
            "Orbit-compressed cluster certification requires 'equivariant_localized' decoder",
        )
    det_range = int(decoder_spec.get("detector_range", 2))
    if det_range < 1:
        raise RefusalError("INVALID-DETECTOR-RANGE", f"detector_range must be >= 1, got {det_range}")
    base_dec = decoder_spec.get("base", "local_mwd")
    if isinstance(base_dec, str):
        base_cfg: dict[str, Any] = {"algorithm": base_dec}
    elif isinstance(base_dec, dict):
        base_cfg = dict(base_dec)
    else:
        raise RefusalError("INVALID-DECODER-SPEC", "Unsupported base decoder spec")
    if str(base_cfg.get("algorithm", "local_mwd")).strip() != "local_mwd":
        raise RefusalError("CPP-ACCEL-UNSUPPORTED-BASE", "C++ accelerator requires base='local_mwd'")
    if int(base_cfg.get("hop_pad", 0)) != 0:
        raise RefusalError("CPP-ACCEL-UNSUPPORTED-HOP", "C++ accelerator requires hop_pad == 0")

    group = generate_check_automorphism_group(problem, permutations, max_group_size=max_group_size)
    orbits = group["orbits"]
    radius = det_range + 1
    adj = _mechanism_power_graph(problem, radius)
    degree = max((len(a) for a in adj), default=0)
    weights, _max_mult, noise_norm = _mechanism_weights(problem, physical_p, noise)

    den_lcm = 1
    for w in weights:
        den_lcm = lcm(den_lcm, w.denominator)
    priors_num = [int((w * den_lcm).numerator) for w in weights]

    orb_coset_reps: list[list[int]] = []
    for orb in orbits:
        r_a = orb["root"]
        seen_v: dict[int, int] = {}
        for g_idx, mp in enumerate(group["mech_perms"]):
            v = mp[r_a]
            if v not in seen_v:
                seen_v[v] = g_idx
        orb_coset_reps.append([seen_v[v] for v in orb["members"]])

    return {
        "schema": "ftqc_decoders-orbit-accel-spec-1",
        "problem_sha256": problem.canonical_sha256(),
        "num_checks": problem.num_checks,
        "num_mechanisms": problem.num_mechanisms,
        "num_observables": problem.num_observables,
        "detector_range": det_range,
        "mechanism_radius": radius,
        "interaction_degree": degree,
        "max_cluster_size": max_cluster_size,
        "max_exact_dim": int(base_cfg.get("max_exact_dim", 14)),
        "osd_order": int(base_cfg.get("osd_order", 2)),
        "osd_search_depth": int(base_cfg.get("osd_search_depth", 24)),
        "bp_fallback": bool(base_cfg.get("bp_fallback", True)),
        "noise": noise_norm,
        "lcm_den": den_lcm,
        "weights": [int(x) for x in problem.weights],
        "priors_num": priors_num,
        "mech_det_indices": [bit_positions(m) for m in problem.mech_detectors],
        "mech_obs_indices": [bit_positions(m) for m in problem.mech_observables],
        "group": {
            "order": int(group["order"]),
            "orbits": [{"root": int(o["root"]), "size": int(o["size"])} for o in orbits],
            "mech_to_orbit": [int(x) for x in group["mech_to_orbit"]],
            "mech_perms": [list(p) for p in group["mech_perms"]],
            "mech_invs": [list(p) for p in group["mech_invs"]],
            "chk_perms": [list(p) for p in group["chk_perms"]],
        },
        "orb_coset_reps": orb_coset_reps,
    }


def normalize_cpp_orbit_shard(raw: dict[str, Any]) -> dict[str, Any]:
    """Reduce exact rational fractions returned by `orbit_cluster_enum` to canonical form."""
    out = dict(raw)
    for key in ("checked_counts", "failing_counts", "checked_weights", "failing_weights"):
        reduced = {}
        for k, val in out[key].items():
            fr = Fraction(str(val))
            reduced[str(k)] = f"{fr.numerator}/{fr.denominator}"
        out[key] = reduced
    return out


def eval_cluster_orbit_shard_cpp(
    problem: DecodingProblem,
    decoder_spec: dict[str, Any],
    permutations: list[list[int]],
    physical_p: str | int | Fraction | None = None,
    *,
    max_cluster_size: int = 2,
    noise: str = "depolarizing",
    orbit_start: int = 0,
    orbit_end: int | None = None,
    subshard_idx: int = 0,
    subshard_mod: int = 1,
    subshard_depth: int = 2,
    budget_cap: int = 500_000_000,
    decode_failures_only: bool = False,
    max_witnesses_per_size: int = 0,
    max_group_size: int = 512,
    binary_path: str | None = None,
    workdir: str | None = None,
) -> dict[str, Any]:
    """Run exact-integer C++17 `orbit_cluster_enum` and return canonical Python shard dict."""
    import json
    import os
    import shutil
    import subprocess
    import tempfile
    from pathlib import Path

    exe = binary_path or os.environ.get("FTQC_DECODERS_ORBIT_CPP") or str(
        Path(__file__).resolve().parent / "accel" / "orbit_cluster_enum"
    )
    if not os.path.isfile(exe) or not os.access(exe, os.X_OK):
        raise RefusalError("CPP-ACCEL-NOT-FOUND", f"C++ binary not executable: {exe}")

    spec = export_orbit_shard_problem(
        problem,
        decoder_spec,
        permutations,
        physical_p,
        max_cluster_size=max_cluster_size,
        noise=noise,
        max_group_size=max_group_size,
    )
    tmp_created = None
    if workdir is None:
        base_tmp = Path(__file__).resolve().parents[2] / "tmp"
        base_tmp.mkdir(parents=True, exist_ok=True)
        tmp_created = tempfile.mkdtemp(prefix="cpp_orb_", dir=str(base_tmp))
        wdir = Path(tmp_created)
    else:
        wdir = Path(workdir)
        wdir.mkdir(parents=True, exist_ok=True)
    try:
        sp = wdir / "spec.json"
        op = wdir / "out.json"
        sp.write_text(json.dumps(spec, separators=(",", ":")), encoding="utf-8")
        cmd = [
            exe,
            "--spec", str(sp),
            "--orbit-start", str(orbit_start),
            "--orbit-end", str(-1 if orbit_end is None else orbit_end),
            "--subshard-idx", str(subshard_idx),
            "--subshard-mod", str(subshard_mod),
            "--subshard-depth", str(subshard_depth),
            "--budget-cap", str(budget_cap),
            "-o", str(op),
        ]
        if decode_failures_only:
            cmd.append("--decode-failures-only")
        if max_witnesses_per_size > 0:
            cmd.extend(["--max-witnesses-per-size", str(max_witnesses_per_size)])
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            raise RefusalError("CPP-ACCEL-FAILED", f"rc={proc.returncode}: {proc.stderr.strip()}")
        raw = json.loads(op.read_text(encoding="utf-8"))
        res = normalize_cpp_shard(raw) if "normalize_cpp_shard" in globals() else normalize_cpp_orbit_shard(raw)
        p_parsed = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True) if physical_p is not None else None
        res["physical_p"] = f"{p_parsed.numerator}/{p_parsed.denominator}" if p_parsed is not None else None
        res["noise"] = spec["noise"]
        res["decode_failures_only"] = bool(decode_failures_only)
        return res
    finally:
        if tmp_created is not None:
            shutil.rmtree(tmp_created, ignore_errors=True)
