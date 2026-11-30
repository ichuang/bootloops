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
from math import comb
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
        for u in range(n):
            prod_all = scale
            prod_gt = scale
            for v in adj[u]:
                fac = scale + y_int[v]
                prod_all = _ceil_div(prod_all * fac, scale)
                if v > u:
                    prod_gt = _ceil_div(prod_gt * fac, scale)
            lhs = t_val * weights[u] * Fraction(prod_all, scale)
            rhs = Fraction(y_int[u], scale)
            if lhs > rhs:
                raise RefusalError(
                    "FORGED-KP-WITNESS",
                    f"Vertex {u} violates KP tree inequality: {lhs} > {rhs}",
                )
            root_bounds[u] = t_val * weights[u] * Fraction(prod_gt, scale)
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


def solve_kp_tree_witness(
    adj: list[frozenset[int]],
    weights: list[Fraction],
    *,
    t_scale: Fraction = Fraction(1, 1),
    directed: bool | None = None,
    max_iters: int = 80,
) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
    """Solve for an exact-rational heterogeneous BFS-tree / KP witness at scale `t_scale`.

    Uses integer-scaled fixed-point iteration `(Phi_t)` with upward rounding and verifies
    the final witness strictly with `verify_kp_tree_witness`.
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
    use_directed = (total_dir_edges <= 20_000) if directed is None else directed
    scale = _KP_SCALE
    w_num = [t_scale * w for w in weights]
    w_fix = [max(1, _ceil_div(wn.numerator * scale, wn.denominator)) for wn in w_num]

    if not use_directed:
        y = [max(1, wf) for wf in w_fix]
        nbr_lists = [sorted(a) for a in adj]
        converged = False
        for _ in range(max_iters):
            nxt = [0] * n
            max_rel_diff = 0
            cap_hit = False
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
            if max_rel_diff == 0:
                converged = True
                break
        if not converged:
            # Give a tiny 1% slack margin and check if exact inequality already holds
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
        if max_diff == 0:
            converged = True
            break
    if not converged:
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


def compute_kp_threshold_and_tail(
    problem: DecodingProblem,
    adj: list[frozenset[int]],
    physical_p: Fraction,
    noise: str,
    *,
    s_rem: int,
    exact_checked_weights: dict[int, Fraction] | None = None,
    bisect_steps: int = 18,
) -> dict[str, Any]:
    """Compute certified heterogeneous KP threshold `p_th_KP` and optimal-t tail bound at `s_rem`."""
    if physical_p <= 0:
        return {
            "kp_threshold_p": Fraction(1, 1),
            "kp_asymptotic_subthreshold_at_p": True,
            "kp_tail_ub": Fraction(0, 1),
            "kp_t_scale": Fraction(1, 1),
            "kp_witness_verified": True,
            "kp_witness_kind": "trivial_zero_p",
        }

    weights_at_p, _mm, _nn = _mechanism_weights(problem, physical_p, noise)
    # Unit-p multipliers `mult_u = weights_at_p[u] / physical_p`
    mults = [w / physical_p for w in weights_at_p]

    def feasible_at(p_cand: Fraction) -> tuple[bool, dict[str, Any] | None, list[Fraction] | None]:
        w_cand = [min(Fraction(1, 1), m * p_cand) for m in mults]
        return solve_kp_tree_witness(adj, w_cand, t_scale=Fraction(1, 1))

    # Find bracket [lo, hi] for p_th_KP
    ok_cur, wit_cur, rb_cur = feasible_at(physical_p)
    if ok_cur:
        lo = physical_p
        hi = min(Fraction(1, 2), physical_p * 2)
        while hi < Fraction(1, 2):
            ok_hi, _, _ = feasible_at(hi)
            if not ok_hi:
                break
            lo = hi
            hi = min(Fraction(1, 2), hi * 2)
        if hi == Fraction(1, 2) and feasible_at(hi)[0]:
            lo = hi
    else:
        hi = physical_p
        lo = physical_p / 2
        for _ in range(20):
            if feasible_at(lo)[0]:
                break
            hi = lo
            lo = lo / 2

    best_p = lo
    if hi > lo:
        a, b = lo, hi
        for _ in range(bisect_steps):
            mid = (a + b) / 2
            if feasible_at(mid)[0]:
                a = mid
            else:
                b = mid
        best_p = a

    if not ok_cur:
        return {
            "kp_threshold_p": best_p,
            "kp_asymptotic_subthreshold_at_p": False,
            "kp_tail_ub": None,
            "kp_t_scale": None,
            "kp_witness_verified": False,
            "kp_witness_kind": None,
        }

    # Optimize rational scaling t >= 1 at `physical_p` to minimize t^(-s_rem) * (sum_u y_u^root(t) - sum_{k<s_rem} t^k W_k)
    best_tail: Fraction | None = None
    best_t = Fraction(1, 1)
    best_wit = wit_cur

    def eval_t(t_val: Fraction) -> tuple[bool, Fraction | None, dict[str, Any] | None]:
        ok_t, wit_t, rb_t = solve_kp_tree_witness(adj, weights_at_p, t_scale=t_val)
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

    # Refine between t_lo and t_step using 8 binary steps, testing 0.8*t_max, 0.9*t_max, 0.95*t_max
    t_hi = t_step
    for _ in range(10):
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

    for frac in (Fraction(80, 100), Fraction(90, 100), Fraction(95, 100), Fraction(98, 100)):
        cand_t = max(Fraction(1, 1), t_lo * frac)
        ok_c, tail_c, wit_c = eval_t(cand_t)
        if ok_c and tail_c is not None and (best_tail is None or tail_c < best_tail):
            best_tail = tail_c
            best_t = cand_t
            best_wit = wit_c

    return {
        "kp_threshold_p": best_p,
        "kp_asymptotic_subthreshold_at_p": True,
        "kp_tail_ub": best_tail,
        "kp_t_scale": best_t,
        "kp_witness_verified": True,
        "kp_witness_kind": best_wit["kind"] if best_wit else None,
        "kp_witness": best_wit,
    }


def require_local_decoder(decoder_spec: str | dict[str, Any]) -> tuple[str | dict[str, Any], int]:
    """Verify `decoder_spec` is provably local on `G^(r+1)` and return `(base, detector_range)`."""
    if isinstance(decoder_spec, str):
        alg = decoder_spec.strip()
        if alg == "localized":
            return "union_find", 1
        raise RefusalError(
            "NON-LOCAL-DECODER-REFUSED",
            f"Decoder {alg!r} is not provably cluster-local; wrap in localized(base, detector_range>=1)",
        )
    if not isinstance(decoder_spec, dict):
        raise RefusalError("INVALID-DECODER-SPEC", "Decoder spec must be str or dict")

    alg = str(decoder_spec.get("algorithm", "")).strip()
    if alg != "localized":
        raise RefusalError(
            "NON-LOCAL-DECODER-REFUSED",
            f"Decoder algorithm {alg!r} is not provably cluster-local; require 'localized'",
        )
    r = int(decoder_spec.get("detector_range", 1))
    if r < 1:
        raise RefusalError(
            "INVALID-DETECTOR-RANGE",
            f"Hypergraph cluster certification requires detector_range >= 1, got {r}",
        )
    base = decoder_spec.get("base", {"algorithm": "bp_osd", "osd_order": 2})
    return base, r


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
        for src, dst in enumerate(perm):
            if problem.priors[src] != problem.priors[dst]:
                raise RefusalError(
                    "FORGED-ORBIT-PERMUTATION",
                    f"Permutation {idx} alters prior at mechanism {src} -> {dst}",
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

    checked_counts = {str(s): 0 for s in range(1, max_cluster_size + 1)}
    failing_counts = {str(s): 0 for s in range(1, max_cluster_size + 1)}
    checked_weights = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    failing_weights = {str(s): Fraction(0, 1) for s in range(1, max_cluster_size + 1)}
    first_failure: dict[str, Any] | None = None
    total = 0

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
        res = decode_localized(problem, syn, base=base_dec, detector_range=det_range)
        failed = (
            (not res.converged)
            or (problem.syndrome_of(res.error_mask) != syn)
            or (problem.observable_of(mask ^ res.error_mask) != 0)
        )
        if failed:
            failing_counts[s_key] += 1
            failing_weights[s_key] += w_prod
            if first_failure is None or s < first_failure["size"]:
                first_failure = {
                    "size": s,
                    "mechanisms": list(cluster),
                    "residual_observable": problem.observable_of(mask ^ res.error_mask),
                    "converged": res.converged,
                }

    return {
        "schema": "ftqc_decoders-cluster-shard-1",
        "problem_sha256": problem.canonical_sha256(),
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

    for sh in ordered:
        if sh.get("problem_sha256") != p_sha:
            raise RefusalError("SHARD-PROBLEM-MISMATCH", "Shard problem_sha256 does not match problem")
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
    q_max = max(weights, default=p)

    # Certified Peierls asymptotic convergence threshold (where animal factor e_hi * D * q_max < 1)
    if degree >= 1 and p > 0:
        # q_max = mult_eff * p
        mult_eff = q_max / p
        p_th_cert = Fraction(1, 1) / (_EULER_E_UPPER * degree * mult_eff) if mult_eff > 0 else Fraction(1, 1)
    else:
        p_th_cert = Fraction(1, 1)
    asymptotic_subthreshold = p < p_th_cert

    # Finite-size truncated cluster union bound:
    # sum_{s = t_cl+1}^{decoded_max} failing_weights[s] + remainder_at_{decoded_max + 1}
    fail_sum = sum((failing_weights[s] for s in range(t_cl + 1, decoded_max + 1)), Fraction(0, 1))
    s_rem = decoded_max + 1
    animal_rem_ub = Fraction(n, 1) * ((_EULER_E_UPPER * max(1, degree)) ** (s_rem - 1)) * (q_max ** s_rem)
    binom_rem_ub = comb(n, s_rem) * (q_max ** s_rem) if s_rem <= n else Fraction(0, 1)

    if rem_only_at_max and s_rem == max_s:
        exact_rem_ub = checked_weights[s_rem]
        rem_ub = min(exact_rem_ub, animal_rem_ub, binom_rem_ub)
        rem_source = "exact_connected_weight_min_animal_binom"
    else:
        rem_ub = min(animal_rem_ub, binom_rem_ub)
        rem_source = "animal_min_binom"

    total_ub = min(Fraction(1, 1), fail_sum + rem_ub)
    naive_union = min(Fraction(1, 1), comb(n, t_cl + 1) * (q_max ** (t_cl + 1))) if (t_cl + 1) <= n else Fraction(0, 1)

    _, hi_str = fraction_to_outward_strs(total_ub, digits=digits)
    _, rem_str = fraction_to_outward_strs(rem_ub, digits=digits)
    _, pth_str = fraction_to_outward_strs(p_th_cert, digits=digits)
    _, naive_str = fraction_to_outward_strs(naive_union, digits=digits)

    out: dict[str, Any] = {
        "mode": "cluster_cert",
        "status": "proved",
        "evidence_kind": "analytical_certified_cluster_bound",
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
        "remainder_source": rem_source,
        "checked_counts_by_size": {str(s): checked_counts[s] for s in range(1, max_s + 1)},
        "failing_counts_by_size": {str(s): failing_counts[s] for s in range(1, decoded_max + 1)},
        "first_failure": first_failure,
        "certified_threshold_p": pth_str,
        "asymptotic_subthreshold_at_p": asymptotic_subthreshold,
        "remainder_ub": rem_str,
        "ler_lo": "0",
        "ler_hi": hi_str,
        "ler_hi_exact": f"{total_ub.numerator}/{total_ub.denominator}",
        "naive_global_union_hi": naive_str,
    }
    if orbits is not None:
        out["verified_orbits_count"] = len(orbits)
    return out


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
    digits: int = 30,
) -> dict[str, Any]:
    """Single-process certified connected-cluster bound on `problem`."""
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


def build_qldpc_memory_circuit(
    code_spec: str,
    *,
    rounds: int = 2,
    basis: str = "Z",
    flagged: bool = True,
    bad_hook: bool = False,
) -> Any:
    """Build a scheduled CSS memory circuit (`1`-flag Chao-Reichardt checks for weight >= 4)."""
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
) -> DecodingProblem:
    """Convert an `ftqc_faults.audit.Circuit` into a `DecodingProblem` preserving exact LS & Dep multiplicities."""
    from ftqc_faults.audit.record_model import RecordModel
    from .dem import transpose_bitmasks

    p0 = parse_exact_probability(prior, allow_zero=False, allow_one=False, max_half=True)
    rm = RecordModel(circuit)
    nd = int(rm.nd)
    det_mask_all = (1 << nd) - 1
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
            d_m = sig & det_mask_all
            o_m = (sig >> nd) & obs_mask_all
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
            "circuit_sha256": circuit.sha256(),
            "locations": len(rm.groups),
            "dep_multiplicities": [f"{dep_mult[k].numerator}/{dep_mult[k].denominator}" for k in ordered],
            "location_multiplicities": [len(loc_sets[k]) for k in ordered],
        },
    )

