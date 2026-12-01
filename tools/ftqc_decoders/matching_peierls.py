"""Certified zero-float matching-graph Peierls bounds for graphlike QEC circuits and DEMs.

Extends `ftqc_decoders` beyond global union bounds (`C(N, t+1) p^(t+1) >= 1`) and
unverified `verified_component_radius` inputs by deriving a self-contained analytical
upper bound on equal-weight Minimum-Weight Perfect Matching (MWPM) logical failure:

  1. Graphlike extraction: Extracts the detector-sector matching graph from either an
     `ftqc_faults.audit.Circuit` (`RecordModel`, grouping all Pauli fault modes by
     physical location) or a `DecodingProblem` (static CSS code or Stim `.dem`).
     Strictly refuses non-graphlike mechanisms (`det_weight > 2`) without valid
     graphlike handling.
  2. Exact circuit distance (`d_circ`): Computes the shortest odd-observable cycle /
     boundary-to-boundary path in the 2-sheet covering graph `(detector, obs_parity)`
     with a replayable witness.
  3. Non-backtracking walk DP + Collatz-Wielandt tail: Bounds Pr[|F cap gamma| >= ceil(|gamma|/2)]
     via the exact rational Chernoff/generating-function weight
         w_t(e) = (1 + t * q_e) / sqrt(t)
     with exact integer-rounded fixed-point DP through length `l_exact` and a
     pure-rational Collatz-Wielandt spectral-radius tail bound `rho_ub < 1` for all
     lengths `> l_exact`.

Supports both uniform independent depolarizing (`depolarizing`) and adversarial
local-stochastic (`local-stochastic`) noise laws. Zero `float` or `complex` literals
or calls appear anywhere in this module.
"""

from __future__ import annotations

from collections import deque
from dataclasses import dataclass
from fractions import Fraction
from math import isqrt
from typing import Any

from .decimal_bounds import RefusalError, fraction_to_outward_strs, parse_exact_probability
from .dem import DecodingProblem, bit_positions

# Fixed-point integer precision for strictly upward-rounded transfer-matrix DP.
_FIX = 10 ** 40
_U_SCALE = 10 ** 12


def _to_fix_up(val: Fraction) -> int:
    """Smallest integer `k` with `k / _FIX >= val`."""
    if val <= 0:
        return 0
    return -((-val.numerator * _FIX) // val.denominator)


def _mul_fix_up(a: int, b: int) -> int:
    """Smallest integer `k` with `k / _FIX >= (a / _FIX) * (b / _FIX)`."""
    if a <= 0 or b <= 0:
        return 0
    return -((-a * b) // _FIX)


def _ceil_sqrt_fraction(val: Fraction, prec_den: int = 10 ** 6) -> Fraction:
    """Smallest rational `k / prec_den` with `(k / prec_den)^2 >= val`."""
    if val <= 0:
        return Fraction(0, 1)
    num = val.numerator * (prec_den * prec_den)
    den = val.denominator
    target = (num + den - 1) // den
    k = isqrt(target)
    while k * k < target:
        k += 1
    out = Fraction(k, prec_den)
    if out * out < val:
        raise AssertionError("ceil_sqrt_fraction invariant violated")
    return out


@dataclass(frozen=True)
class MatchingGraph:
    """Extracted sector matching graph with exact per-edge probabilities."""

    name: str
    num_detectors: int
    # Undirected merged edges: key=(u, v, obs) with u=-1 for boundary, else 0 <= u < v
    edge_probs: dict[tuple[int, int, int], Fraction]
    # Undetectable (det=0, obs=1) fault probability sum
    undetectable_logical_prob: Fraction
    # Witness metadata per edge key (locations or mechanism indices)
    edge_witness: dict[tuple[int, int, int], list[Any]]
    undetectable_witness: list[Any]
    num_locations: int
    noise_model: str
    sector: str
    obs_index: int
    circuit_sha256: str | None = None


def extract_matching_graph_from_circuit(
    circuit: Any,
    physical_p: str | int | Fraction,
    *,
    sector: str = "Z",
    noise: str = "depolarizing",
    obs_index: int = 0,
) -> MatchingGraph:
    """Extract a strict graphlike sector matching graph from an `ftqc_faults.audit.Circuit`."""
    from ftqc_faults.audit.record_model import RecordModel

    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    sec = sector.upper()
    if sec not in ("X", "Z", "ALL"):
        raise RefusalError("INVALID-SECTOR", f"sector must be X, Z, or ALL, got {sector!r}")
    noise_norm = noise.lower()
    if noise_norm not in ("depolarizing", "local-stochastic", "adversarial-pauli"):
        raise RefusalError("INVALID-NOISE-MODEL", f"Unsupported noise model {noise!r}")

    rm = RecordModel(circuit)
    if not (0 <= obs_index < len(circuit.observables)):
        raise RefusalError("INVALID-OBSERVABLE-INDEX", f"obs_index {obs_index} out of range")

    if sec == "ALL":
        selected = list(range(len(circuit.detectors)))
    else:
        selected = [
            i
            for i, det in enumerate(circuit.detectors)
            if det and all(circuit.meas[j][3] == sec for j in det)
        ]
    if not selected and rm.nd > 0:
        raise RefusalError("EMPTY-SECTOR-DETECTORS", f"No detectors found in sector {sec!r}")

    sel_map = {orig: new for new, orig in enumerate(selected)}
    nd_sel = len(selected)

    edge_locs: dict[tuple[int, int, int], set[int]] = {}
    edge_dep_mult: dict[tuple[int, int, int], Fraction] = {}
    edge_wit: dict[tuple[int, int, int], tuple[int, str]] = {}
    undet_locs: set[int] = set()
    undet_dep_mult = Fraction(0, 1)
    undet_wit: list[tuple[int, str]] = []

    for loc, group in enumerate(rm.groups):
        k_modes = len(group)
        if k_modes == 0:
            continue
        loc_edge_counts: dict[tuple[int, int, int], int] = {}
        loc_undet_count = 0
        for label in sorted(group):
            sig = int(group[label])
            raw_d = sig & rm.mask
            det = 0
            cur = raw_d
            while cur:
                lsb = cur & -cur
                bit = lsb.bit_length() - 1
                mapped = sel_map.get(bit)
                if mapped is not None:
                    det |= 1 << mapped
                cur ^= lsb
            obs = ((sig >> rm.nd) >> obs_index) & 1
            if det == 0 and obs == 0:
                continue
            w_det = det.bit_count()
            if w_det == 0:
                undet_locs.add(loc)
                loc_undet_count += 1
                if not undet_wit:
                    undet_wit = [(loc, label)]
                continue
            if w_det > 2:
                raise RefusalError(
                    "NON-GRAPHLIKE-MECHANISM",
                    f"Location {loc} ({label}) flips {w_det} > 2 detectors in sector {sec}",
                )
            if w_det == 1:
                u, v = -1, det.bit_length() - 1
            else:
                b0 = (det & -det).bit_length() - 1
                b1 = (det ^ (1 << b0)).bit_length() - 1
                u, v = (b0, b1) if b0 < b1 else (b1, b0)
            key = (u, v, obs)
            edge_locs.setdefault(key, set()).add(loc)
            loc_edge_counts[key] = loc_edge_counts.get(key, 0) + 1
            if key not in edge_wit:
                edge_wit[key] = (loc, label)

        for key, cnt in loc_edge_counts.items():
            edge_dep_mult[key] = edge_dep_mult.get(key, Fraction(0, 1)) + Fraction(cnt, k_modes)
        if loc_undet_count:
            undet_dep_mult += Fraction(loc_undet_count, k_modes)

    edge_probs: dict[tuple[int, int, int], Fraction] = {}
    for key in sorted(edge_locs):
        if noise_norm == "depolarizing":
            q = edge_dep_mult[key] * p
        else:
            q = Fraction(len(edge_locs[key]), 1) * p
        edge_probs[key] = min(Fraction(1, 1), q)

    if noise_norm == "depolarizing":
        undet_prob = min(Fraction(1, 1), undet_dep_mult * p)
    else:
        undet_prob = min(Fraction(1, 1), Fraction(len(undet_locs), 1) * p)

    circ_name = getattr(circuit, "name", None) or "circuit"
    return MatchingGraph(
        name=f"{circ_name}:{sec}",
        num_detectors=nd_sel,
        edge_probs=edge_probs,
        undetectable_logical_prob=undet_prob,
        edge_witness={k: [list(edge_wit[k])] for k in edge_probs},
        undetectable_witness=[list(x) for x in undet_wit],
        num_locations=len(rm.groups),
        noise_model=noise_norm,
        sector=sec,
        obs_index=obs_index,
        circuit_sha256=circuit.sha256(),
    )


def extract_matching_graph_from_problem(
    problem: DecodingProblem,
    physical_p: str | int | Fraction | None = None,
    *,
    noise: str = "depolarizing",
    obs_index: int = 0,
) -> MatchingGraph:
    """Extract a strict graphlike matching graph from a `DecodingProblem`."""
    noise_norm = noise.lower()
    if noise_norm not in ("depolarizing", "local-stochastic", "adversarial-pauli"):
        raise RefusalError("INVALID-NOISE-MODEL", f"Unsupported noise model {noise!r}")
    if not (0 <= obs_index < problem.num_observables):
        raise RefusalError("INVALID-OBSERVABLE-INDEX", f"obs_index {obs_index} out of range")
    if not problem.is_graphlike():
        raise RefusalError(
            "NON-GRAPHLIKE-MECHANISM",
            f"Problem {problem.name!r} has max detector column degree {problem.max_column_degree()} > 2",
        )

    p_override: Fraction | None = None
    if physical_p is not None:
        p_override = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)

    edge_probs: dict[tuple[int, int, int], Fraction] = {}
    edge_wit: dict[tuple[int, int, int], list[int]] = {}
    undet_prob = Fraction(0, 1)
    undet_wit: list[int] = []

    for j in range(problem.num_mechanisms):
        det = problem.mech_detectors[j]
        obs = (problem.mech_observables[j] >> obs_index) & 1
        pj = p_override if p_override is not None else problem.priors[j]
        if det == 0 and obs == 0:
            continue
        w_det = det.bit_count()
        if w_det == 0:
            undet_prob = min(Fraction(1, 1), undet_prob + pj)
            if not undet_wit:
                undet_wit = [j]
            continue
        if w_det == 1:
            u, v = -1, det.bit_length() - 1
        else:
            b0 = (det & -det).bit_length() - 1
            b1 = (det ^ (1 << b0)).bit_length() - 1
            u, v = (b0, b1) if b0 < b1 else (b1, b0)
        key = (u, v, obs)
        edge_probs[key] = min(Fraction(1, 1), edge_probs.get(key, Fraction(0, 1)) + pj)
        edge_wit.setdefault(key, []).append(j)

    return MatchingGraph(
        name=problem.name,
        num_detectors=problem.num_checks,
        edge_probs=edge_probs,
        undetectable_logical_prob=undet_prob,
        edge_witness=edge_wit,
        undetectable_witness=undet_wit,
        num_locations=problem.num_mechanisms,
        noise_model=noise_norm,
        sector="DEM",
        obs_index=obs_index,
        circuit_sha256=None,
    )


def _check_bulk_odd_cycle(nd: int, edge_probs: dict[tuple[int, int, int], Fraction]) -> bool:
    """Return True iff the bulk subgraph (`u >= 0`) contains any odd-observable cycle."""
    adj: list[list[tuple[int, int]]] = [[] for _ in range(nd)]
    for (u, v, obs) in edge_probs:
        if u >= 0:
            adj[u].append((v, obs))
            adj[v].append((u, obs))
    color = [-1] * nd
    for s in range(nd):
        if color[s] != -1:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            x = stack.pop()
            for y, o in adj[x]:
                if color[y] == -1:
                    color[y] = color[x] ^ o
                    stack.append(y)
                elif color[y] != (color[x] ^ o):
                    return True
    return False


def shortest_logical_path(mg: MatchingGraph, *, has_bulk_odd: bool) -> tuple[int | None, list[tuple[int, int, int]]]:
    """Exact shortest odd-observable cycle / `(B, 0) -> (B, 1)` path in the 2-sheet covering graph."""
    if mg.undetectable_logical_prob > 0 or mg.undetectable_witness:
        return 1, []

    nd = mg.num_detectors
    # Build 2-sheet adjacency for vertices 0..nd-1 (sheets 2*v + par) plus virtual boundary B (2*nd + par)
    b0_id = 2 * nd
    b1_id = 2 * nd + 1
    adj: list[list[tuple[int, tuple[int, int, int]]]] = [[] for _ in range(2 * nd + 2)]
    for key in sorted(mg.edge_probs):
        u, v, obs = key
        if u == -1:
            for par in (0, 1):
                s_b = 2 * nd + par
                s_v = 2 * v + (par ^ obs)
                adj[s_b].append((s_v, key))
                adj[s_v].append((s_b, key))
        else:
            for par in (0, 1):
                su = 2 * u + par
                sv = 2 * v + (par ^ obs)
                adj[su].append((sv, key))
                adj[sv].append((su, key))

    best_len: int | None = None
    best_edges: list[tuple[int, int, int]] = []

    def run_bfs(src: int, dst: int, min_bulk_node: int = 0) -> tuple[int | None, list[tuple[int, int, int]]]:
        parent: dict[int, tuple[int, tuple[int, int, int]]] = {}
        seen = {src}
        q = deque([(src, 0)])
        while q:
            cur, dist = q.popleft()
            if best_len is not None and dist >= best_len:
                break
            for nxt, key in adj[cur]:
                if nxt == dst:
                    # Reconstruct edge sequence
                    path = [key]
                    p = cur
                    while p != src:
                        prev_node, prev_key = parent[p]
                        path.append(prev_key)
                        p = prev_node
                    path.reverse()
                    return dist + 1, path
                if nxt >= 2 * nd:
                    continue  # Never pass through boundary internally
                if (nxt // 2) < min_bulk_node:
                    continue
                if nxt not in seen:
                    seen.add(nxt)
                    parent[nxt] = (cur, key)
                    q.append((nxt, dist + 1))
        return None, []

    # Boundary-to-boundary paths: (B, 0) -> (B, 1)
    l_bnd, p_bnd = run_bfs(b0_id, b1_id, min_bulk_node=0)
    if l_bnd is not None:
        best_len, best_edges = l_bnd, p_bnd

    if has_bulk_odd:
        for v0 in range(nd):
            l_c, p_c = run_bfs(2 * v0, 2 * v0 + 1, min_bulk_node=v0)
            if l_c is not None and (best_len is None or l_c < best_len):
                best_len, best_edges = l_c, p_c

    return best_len, best_edges


def certify_matching_peierls(
    mg: MatchingGraph,
    *,
    l_exact: int | None = None,
    auto_l_exact: bool = True,
    tail_ratio_target: Fraction = Fraction(1, 100),
    max_l_exact: int = 120,
    digits: int = 30,
) -> dict[str, Any]:
    """Compute a zero-float certified Peierls upper bound on equal-weight MWPM failure."""
    has_bulk_odd = _check_bulk_odd_cycle(mg.num_detectors, mg.edge_probs)
    d_circ, witness_path = shortest_logical_path(mg, has_bulk_odd=has_bulk_odd)

    if d_circ is None:
        return {
            "mode": "matching_peierls",
            "status": "proved",
            "evidence_kind": "analytical_matching_peierls_bound",
            "name": mg.name,
            "sector": mg.sector,
            "noise_model": mg.noise_model,
            "num_detectors": mg.num_detectors,
            "num_edges": len(mg.edge_probs),
            "num_locations": mg.num_locations,
            "d_circ": None,
            "has_bulk_odd_cycles": has_bulk_odd,
            "subthreshold_condition_met": True,
            "rho_ub": "0",
            "ler_lo": "0",
            "ler_hi": "0",
            "ler_hi_exact": "0/1",
            "witness": [],
        }

    # Trivial zero-noise case
    active_probs = [q for q in mg.edge_probs.values() if q > 0]
    if not active_probs and mg.undetectable_logical_prob == 0:
        return {
            "mode": "matching_peierls",
            "status": "proved",
            "evidence_kind": "analytical_matching_peierls_bound",
            "name": mg.name,
            "sector": mg.sector,
            "noise_model": mg.noise_model,
            "num_detectors": mg.num_detectors,
            "num_edges": len(mg.edge_probs),
            "num_locations": mg.num_locations,
            "d_circ": d_circ,
            "has_bulk_odd_cycles": has_bulk_odd,
            "subthreshold_condition_met": True,
            "rho_ub": "0",
            "ler_lo": "0",
            "ler_hi": "0",
            "ler_hi_exact": "0/1",
            "witness": [mg.edge_witness[k] for k in witness_path] if witness_path else mg.undetectable_witness,
        }

    q_mean = sum(active_probs, Fraction(0, 1)) / len(active_probs) if active_probs else Fraction(1, 10_000)
    # Choose Chernoff parameter sqrt_t >= 1 near 1 / sqrt(q_mean)
    sqrt_t = max(Fraction(1, 1), _ceil_sqrt_fraction(Fraction(1, 1) / max(q_mean, Fraction(1, 10 ** 12))))
    t_rat = sqrt_t * sqrt_t
    inv_sqrt_t = Fraction(1, 1) / sqrt_t

    def edge_weight_fix(key: tuple[int, int, int]) -> int:
        q_e = mg.edge_probs[key]
        w_rat = (Fraction(1, 1) + t_rat * q_e) * inv_sqrt_t
        return _to_fix_up(w_rat)

    nd = mg.num_detectors
    # Build directed bulk edges in 2-sheet covering graph
    # Entry: (src_sheet, dst_sheet, base_u, base_v, w_fix, edge_key)
    dir_edges: list[tuple[int, int, int, int, int, tuple[int, int, int]]] = []
    start_vec: list[tuple[int, int]] = []  # (dst_sheet, w_fix)
    end_map: dict[int, int] = {}  # src_sheet -> summed boundary w_fix

    for key in sorted(mg.edge_probs):
        u, v, obs = key
        wf = edge_weight_fix(key)
        if u == -1:
            start_vec.append((2 * v + obs, wf))
            sh_end = 2 * v + (1 ^ obs)
            end_map[sh_end] = end_map.get(sh_end, 0) + wf
        else:
            for par in (0, 1):
                dir_edges.append((2 * u + par, 2 * v + (par ^ obs), u, v, wf, key))
                dir_edges.append((2 * v + par, 2 * u + (par ^ obs), v, u, wf, key))

    m = len(dir_edges)
    out_of: list[list[int]] = [[] for _ in range(2 * nd)]
    for idx, (su, _dv, _bu, _bv, _wf, _ek) in enumerate(dir_edges):
        out_of[su].append(idx)

    # Non-backtracking predecessor lists: forbid immediately traversing the same undirected edge_key backwards
    pred_nb: list[list[int]] = [[] for _ in range(m)]
    adj_nb: list[list[int]] = [[] for _ in range(m)]
    for i, (_su1, dv1, _bu1, _bv1, _wf1, ek1) in enumerate(dir_edges):
        for j in out_of[dv1]:
            if dir_edges[j][5] != ek1:
                adj_nb[i].append(j)
                pred_nb[j].append(i)

    # Exact rational Collatz-Wielandt spectral-radius bound for transition operator T:
    # (T x)[j] = (w_j / _FIX) * sum_{i in pred_nb[j]} x[i]
    if m == 0:
        u_vec: list[int] = []
        rho_ub = Fraction(0, 1)
    else:
        u_vec = [_U_SCALE] * m
        for _ in range(60):
            nxt_u = [0] * m
            for j in range(m):
                wj = dir_edges[j][4]
                s = sum(u_vec[i] for i in pred_nb[j])
                nxt_u[j] = (wj * s) // _FIX
            mx = max(nxt_u)
            if mx == 0:
                break
            u_vec = [max(1, (x * _U_SCALE) // mx) for x in nxt_u]
        rho_ub = Fraction(0, 1)
        for j in range(m):
            wj = dir_edges[j][4]
            s = sum(u_vec[i] for i in pred_nb[j])
            r_j = Fraction(wj * s, _FIX * u_vec[j])
            if r_j > rho_ub:
                rho_ub = r_j

    target_l_exact = l_exact if l_exact is not None else max(40, d_circ + 15)
    if target_l_exact < d_circ + 2:
        target_l_exact = d_circ + 2

    use_auto = (l_exact is None) and auto_l_exact
    l_cap = max(target_l_exact, max_l_exact) if use_auto else target_l_exact

    total_ub = mg.undetectable_logical_prob
    # Length 2 boundary-to-boundary: (B, 0) -> (v, obs) -> (B, 1)
    l2_num = sum(wf * end_map.get(sh, 0) for sh, wf in start_vec)
    if l2_num > 0:
        total_ub += Fraction(l2_num, _FIX * _FIX)

    # Boundary-to-boundary walk DP for L = 3 .. l_actual
    state = [0] * m
    for sh, wf in start_vec:
        for idx in out_of[sh]:
            state[idx] += _mul_fix_up(wf, dir_edges[idx][4])

    subthreshold = rho_ub < Fraction(1, 1)
    end_dot_u = (
        sum(
            (Fraction(u_vec[j] * end_map.get(dir_edges[j][1], 0), _FIX) for j in range(m)),
            Fraction(0, 1),
        )
        if subthreshold
        else Fraction(0, 1)
    )
    rho_factor = (rho_ub / (Fraction(1, 1) - rho_ub)) if subthreshold else Fraction(0, 1)

    l_actual = target_l_exact
    tail_ub = Fraction(0, 1)

    for step in range(1, l_cap - 1):
        length = step + 2
        val_num = sum(state[j] * end_map.get(dir_edges[j][1], 0) for j in range(m))
        val_fix = -((-val_num) // _FIX)
        if val_fix > 0:
            term = Fraction(val_fix, _FIX)
            if length % 2 == 1:
                term *= inv_sqrt_t
            total_ub += term

        if length >= target_l_exact:
            l_actual = length
            if not subthreshold or not use_auto or has_bulk_odd or length >= l_cap:
                break
            c_u_cur = max(
                (Fraction(state[j], _FIX * u_vec[j]) for j in range(m) if state[j] > 0),
                default=Fraction(0, 1),
            )
            cur_tail = c_u_cur * end_dot_u * rho_factor
            if cur_tail <= tail_ratio_target * max(total_ub, Fraction(1, 10 ** 30)):
                break

        nxt_s = [0] * m
        for i in range(m):
            si = state[i]
            if si:
                for j in adj_nb[i]:
                    nxt_s[j] += _mul_fix_up(si, dir_edges[j][4])
        state = nxt_s

    # At end of loop, `state` holds exact-or-upper walks of total length `l_actual`.
    # If rho_ub < 1, T^r(state) <= c_u * rho_ub^r * u_vec for all r >= 1.
    if not subthreshold:
        total_ub = Fraction(1, 1)
    else:
        c_u = max(
            (Fraction(state[j], _FIX * u_vec[j]) for j in range(m) if state[j] > 0),
            default=Fraction(0, 1),
        )
        tail_ub += c_u * end_dot_u * rho_factor

        # If bulk odd-observable cycles exist (e.g. toric/periodic boundary), bound v0-rooted cycles too
        if has_bulk_odd:
            for v0 in range(nd):
                src_sheet = 2 * v0
                dst_sheet = 2 * v0 + 1
                cyc_state = [0] * m
                for idx in out_of[src_sheet]:
                    # Allowed if destination >= v0
                    if dir_edges[idx][3] >= v0:
                        cyc_state[idx] = dir_edges[idx][4]
                for step in range(1, l_actual + 1):
                    val_fix = sum(cyc_state[j] for j in range(m) if dir_edges[j][1] == dst_sheet)
                    if val_fix > 0:
                        term = Fraction(val_fix, _FIX)
                        if step % 2 == 1:
                            term *= inv_sqrt_t
                        total_ub += term
                    if step < l_actual:
                        nxt_c = [0] * m
                        for i in range(m):
                            si = cyc_state[i]
                            if si:
                                for j in adj_nb[i]:
                                    if dir_edges[j][3] >= v0:
                                        nxt_c[j] += _mul_fix_up(si, dir_edges[j][4])
                        cyc_state = nxt_c
                c_v0 = max(
                    (Fraction(cyc_state[j], _FIX * u_vec[j]) for j in range(m) if cyc_state[j] > 0),
                    default=Fraction(0, 1),
                )
                end_v0_u = sum(
                    (Fraction(u_vec[j], 1) for j in range(m) if dir_edges[j][1] == dst_sheet),
                    Fraction(0, 1),
                )
                tail_ub += c_v0 * end_v0_u * rho_factor

        total_ub = min(Fraction(1, 1), total_ub + tail_ub)

    _, rho_str = fraction_to_outward_strs(rho_ub, digits=digits)
    _, hi_str = fraction_to_outward_strs(total_ub, digits=digits)
    _, tail_str = fraction_to_outward_strs(tail_ub, digits=digits)

    wit_out = (
        [mg.edge_witness[k] for k in witness_path]
        if witness_path
        else mg.undetectable_witness
    )

    return {
        "mode": "matching_peierls",
        "status": "proved",
        "evidence_kind": "analytical_matching_peierls_bound",
        "assumption": (
            f"equal-weight MWPM on {mg.sector} sector under {mg.noise_model} noise; "
            "each physical location flips at most one graphlike edge per realization"
        ),
        "name": mg.name,
        "sector": mg.sector,
        "noise_model": mg.noise_model,
        "obs_index": mg.obs_index,
        "circuit_sha256": mg.circuit_sha256,
        "num_detectors": mg.num_detectors,
        "num_edges": len(mg.edge_probs),
        "num_locations": mg.num_locations,
        "d_circ": d_circ,
        "has_bulk_odd_cycles": has_bulk_odd,
        "l_exact": l_actual,
        "chernoff_t": f"{t_rat.numerator}/{t_rat.denominator}",
        "subthreshold_condition_met": subthreshold,
        "rho_ub": rho_str,
        "rho_ub_exact": f"{rho_ub.numerator}/{rho_ub.denominator}",
        "tail_ub": tail_str,
        "ler_lo": "0",
        "ler_hi": hi_str,
        "ler_hi_exact": f"{total_ub.numerator}/{total_ub.denominator}",
        "witness_d_circ": wit_out,
        "u_vector_len": len(u_vec),
    }


def verify_collatz_wielandt_witness(
    mg: MatchingGraph,
    rho_claimed: Fraction,
    u_vec: list[int],
) -> bool:
    """Independent verifier helper checking `(T u)[j] <= rho_claimed * u[j]` for every bulk edge."""
    if any(x <= 0 for x in u_vec):
        raise RefusalError("INVALID-COLLATZ-VECTOR", "Collatz-Wielandt vector must be strictly positive")
    active_probs = [q for q in mg.edge_probs.values() if q > 0]
    if not active_probs:
        return rho_claimed >= 0
    q_mean = sum(active_probs, Fraction(0, 1)) / len(active_probs)
    sqrt_t = max(Fraction(1, 1), _ceil_sqrt_fraction(Fraction(1, 1) / max(q_mean, Fraction(1, 10 ** 12))))
    t_rat = sqrt_t * sqrt_t
    inv_sqrt_t = Fraction(1, 1) / sqrt_t

    nd = mg.num_detectors
    dir_edges: list[tuple[int, int, int, int, int, tuple[int, int, int]]] = []
    for key in sorted(mg.edge_probs):
        u, v, obs = key
        if u >= 0:
            wf = _to_fix_up((Fraction(1, 1) + t_rat * mg.edge_probs[key]) * inv_sqrt_t)
            for par in (0, 1):
                dir_edges.append((2 * u + par, 2 * v + (par ^ obs), u, v, wf, key))
                dir_edges.append((2 * v + par, 2 * u + (par ^ obs), v, u, wf, key))

    if len(u_vec) != len(dir_edges):
        raise RefusalError("COLLATZ-VECTOR-LENGTH-MISMATCH", f"Expected {len(dir_edges)}, got {len(u_vec)}")
    out_of: list[list[int]] = [[] for _ in range(2 * nd)]
    for idx, (su, _dv, _bu, _bv, _wf, _ek) in enumerate(dir_edges):
        out_of[su].append(idx)
    pred_nb: list[list[int]] = [[] for _ in range(len(dir_edges))]
    for i, (_su1, dv1, _bu1, _bv1, _wf1, ek1) in enumerate(dir_edges):
        for j in out_of[dv1]:
            if dir_edges[j][5] != ek1:
                pred_nb[j].append(i)
    for j, (_su, _dv, _bu, _bv, wj, _ek) in enumerate(dir_edges):
        lhs = Fraction(wj * sum(u_vec[i] for i in pred_nb[j]), _FIX)
        rhs = rho_claimed * u_vec[j]
        if lhs > rhs:
            raise RefusalError(
                "FORGED-COLLATZ-BOUND",
                f"Edge {j} violates Collatz-Wielandt inequality: {lhs} > {rhs}",
            )
    return True
