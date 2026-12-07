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


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    """Exact rational division num / den without ast.Div."""
    return Fraction(num.numerator * den.denominator, num.denominator * den.numerator)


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
    noise_rates: tuple[tuple[str, Fraction], ...] | None = None


_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")
_DEFAULT_CHERNOFF_SQRT_T_GRID = (
    Fraction(8, 1),
    Fraction(15, 1),
    Fraction(25, 1),
    Fraction(38, 1),
    Fraction(55, 1),
    Fraction(80, 1),
)


def _parse_noise_rates_map(noise_rates: dict[str, Any] | None) -> dict[str, Fraction] | None:
    """Validate optional 5-class J3 noise_rates dict into exact Fractions."""
    if noise_rates is None:
        return None
    if not isinstance(noise_rates, dict):
        raise RefusalError("NOISE-RATE-MISMATCH", "noise_rates must be a dict")
    missing = [k for k in _RATE_KEYS if k not in noise_rates]
    extra = [k for k in noise_rates if k not in _RATE_KEYS]
    if missing or extra:
        raise RefusalError(
            "NOISE-RATE-MISMATCH",
            f"noise_rates keys must match {_RATE_KEYS}; missing={missing}, extra={extra}",
        )
    return {
        k: parse_exact_probability(noise_rates[k], allow_zero=True, allow_one=False, max_half=True)
        for k in _RATE_KEYS
    }


def _loc_op_rate_class(op: Any) -> str:
    """Map a RecordModel circuit operation to its 5-class physical rate key."""
    name = getattr(op, "name", "")
    if name == "I":
        return "p_idle"
    if name in ("R", "RX"):
        return "p_prep"
    if name in ("M", "MX"):
        return "p_meas"
    if len(getattr(op, "qs", ())) >= 2:
        return "p_2q"
    return "p_1q"


def extract_matching_graph_from_circuit(
    circuit: Any,
    physical_p: str | int | Fraction,
    *,
    sector: str = "Z",
    noise: str = "depolarizing",
    obs_index: int = 0,
    noise_rates: dict[str, str | int | Fraction] | None = None,
) -> MatchingGraph:
    """Extract a strict graphlike sector matching graph from an `ftqc_faults.audit.Circuit`."""
    from ftqc_faults.audit.record_model import RecordModel

    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    rates_map = _parse_noise_rates_map(noise_rates)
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
    edge_ls_prob: dict[tuple[int, int, int], Fraction] = {}
    edge_wit: dict[tuple[int, int, int], tuple[int, str]] = {}
    undet_locs: set[int] = set()
    undet_dep_mult = Fraction(0, 1)
    undet_ls_prob = Fraction(0, 1)
    undet_wit: list[tuple[int, str]] = []

    for loc, group in enumerate(rm.groups):
        k_modes = len(group)
        if k_modes == 0:
            continue
        loc_p = rates_map[_loc_op_rate_class(rm.locations[loc][2])] if rates_map is not None else Fraction(1, 1)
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
            edge_dep_mult[key] = edge_dep_mult.get(key, Fraction(0, 1)) + Fraction(cnt, k_modes) * loc_p
            edge_ls_prob[key] = edge_ls_prob.get(key, Fraction(0, 1)) + loc_p
        if loc_undet_count:
            undet_dep_mult += Fraction(loc_undet_count, k_modes) * loc_p
            undet_ls_prob += loc_p

    scale_p = Fraction(1, 1) if rates_map is not None else p
    edge_probs: dict[tuple[int, int, int], Fraction] = {}
    for key in sorted(edge_locs):
        if noise_norm == "depolarizing":
            q = edge_dep_mult[key] * scale_p
        else:
            q = edge_ls_prob[key] * scale_p
        edge_probs[key] = min(Fraction(1, 1), q)

    if noise_norm == "depolarizing":
        undet_prob = min(Fraction(1, 1), undet_dep_mult * scale_p)
    else:
        undet_prob = min(Fraction(1, 1), undet_ls_prob * scale_p)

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
        noise_rates=tuple((k, rates_map[k]) for k in _RATE_KEYS) if rates_map is not None else None,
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
    mgf_mode: str = "legacy",
    optimize_chernoff_t: bool = False,
    sqrt_t_grid: tuple[Fraction | int | str, ...] | None = None,
    fixed_cw_u: bool = False,
) -> dict[str, Any]:
    """Compute a zero-float certified Peierls upper bound on equal-weight MWPM failure.

    When `mgf_mode == "bernoulli"` (strictly limited to `depolarizing` graphs, else refused with
    `BERNOULLI-LS-FORBIDDEN`), uses the exact Bernoulli MGF edge factor `(1 + (t - 1) q_e) / sqrt(t)`
    via the monotone OR-dominator proof. Passing `optimize_chernoff_t=True` or `sqrt_t_grid` evaluates
    a fixed p-independent finite rational grid of Chernoff scales and returns the sharpest valid upper bound.
    """
    mgf_norm = str(mgf_mode).lower()
    if mgf_norm not in ("legacy", "bernoulli"):
        raise RefusalError("INVALID-MGF-MODE", f"Unsupported mgf_mode {mgf_mode!r}; expected legacy or bernoulli")
    if mgf_norm == "bernoulli" and mg.noise_model != "depolarizing":
        raise RefusalError(
            "BERNOULLI-LS-FORBIDDEN",
            f"Bernoulli MGF requires depolarizing noise_model, got {mg.noise_model!r}",
        )
    parsed_grid: tuple[Fraction, ...] | None = None
    if sqrt_t_grid is not None:
        if not sqrt_t_grid:
            raise RefusalError("INVALID-CHERNOFF-GRID", "sqrt_t_grid must be non-empty")
        pts: list[Fraction] = []
        for g_pt in sqrt_t_grid:
            r_pt = g_pt if isinstance(g_pt, Fraction) else Fraction(g_pt)
            if r_pt < Fraction(1, 1):
                raise RefusalError("INVALID-CHERNOFF-GRID", f"sqrt_t point {r_pt} must be >= 1")
            pts.append(r_pt)
        parsed_grid = tuple(pts)
    elif optimize_chernoff_t:
        parsed_grid = _DEFAULT_CHERNOFF_SQRT_T_GRID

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

    nd = mg.num_detectors
    # Precompute 2-sheet directed graph topology once across any Chernoff grid candidates
    sorted_keys = sorted(mg.edge_probs)
    dir_meta: list[tuple[int, int, int, int, tuple[int, int, int]]] = []
    start_keys: list[tuple[int, tuple[int, int, int]]] = []
    end_keys: dict[int, list[tuple[int, int, int]]] = {}
    for key in sorted_keys:
        u, v, obs = key
        if u == -1:
            start_keys.append((2 * v + obs, key))
            sh_end = 2 * v + (1 ^ obs)
            end_keys.setdefault(sh_end, []).append(key)
        else:
            for par in (0, 1):
                dir_meta.append((2 * u + par, 2 * v + (par ^ obs), u, v, key))
                dir_meta.append((2 * v + par, 2 * u + (par ^ obs), v, u, key))

    m = len(dir_meta)
    out_of: list[list[int]] = [[] for _ in range(2 * nd)]
    for idx, (su, _dv, _bu, _bv, _ek) in enumerate(dir_meta):
        out_of[su].append(idx)

    # Non-backtracking predecessor lists: forbid immediately traversing the same undirected edge_key backwards
    pred_nb: list[list[int]] = [[] for _ in range(m)]
    adj_nb: list[list[int]] = [[] for _ in range(m)]
    for i, (_su1, dv1, _bu1, _bv1, ek1) in enumerate(dir_meta):
        for j in out_of[dv1]:
            if dir_meta[j][4] != ek1:
                adj_nb[i].append(j)
                pred_nb[j].append(i)

    target_l_exact = l_exact if l_exact is not None else max(40, d_circ + 15)
    if target_l_exact < d_circ + 2:
        target_l_exact = d_circ + 2
    use_auto = (l_exact is None) and auto_l_exact
    l_cap = max(target_l_exact, max_l_exact) if use_auto else target_l_exact

    def _eval_for_sqrt_t(sqrt_t_val: Fraction) -> tuple[Fraction, Fraction, Fraction, int, bool, Fraction, int]:
        t_rat = sqrt_t_val * sqrt_t_val
        inv_sqrt_t = Fraction(sqrt_t_val.denominator, sqrt_t_val.numerator)

        key_wf: dict[tuple[int, int, int], int] = {}
        for key in sorted_keys:
            q_e = mg.edge_probs[key]
            if mgf_norm == "bernoulli":
                w_rat = (Fraction(1, 1) + (t_rat - Fraction(1, 1)) * q_e) * inv_sqrt_t
            else:
                w_rat = (Fraction(1, 1) + t_rat * q_e) * inv_sqrt_t
            key_wf[key] = _to_fix_up(w_rat)

        dir_edges = [(su, dv, bu, bv, key_wf[ek], ek) for (su, dv, bu, bv, ek) in dir_meta]
        start_vec = [(dst_sh, key_wf[ek]) for (dst_sh, ek) in start_keys]
        end_map = {sh: sum(key_wf[ek] for ek in eks) for sh, eks in end_keys.items()}

        if m == 0:
            u_vec: list[int] = []
            rho_ub = Fraction(0, 1)
        else:
            u_vec = [_U_SCALE] * m
            if not fixed_cw_u:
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

        total_ub = mg.undetectable_logical_prob
        l2_num = sum(wf * end_map.get(sh, 0) for sh, wf in start_vec)
        if l2_num > 0:
            total_ub += Fraction(l2_num, _FIX * _FIX)

        state = [0] * m
        for sh, wf in start_vec:
            for idx in out_of[sh]:
                state[idx] += _mul_fix_up(wf, dir_edges[idx][4])

        subthreshold = rho_ub < Fraction(1, 1)
        if not subthreshold:
            return Fraction(1, 1), rho_ub, Fraction(1, 1), target_l_exact, False, t_rat, len(u_vec)
        end_dot_u = sum(
            (Fraction(u_vec[j] * end_map.get(dir_edges[j][1], 0), _FIX) for j in range(m)),
            Fraction(0, 1),
        )
        rho_factor = _frac_div(rho_ub, Fraction(1, 1) - rho_ub)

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

        if not subthreshold:
            total_ub = Fraction(1, 1)
        else:
            c_u = max(
                (Fraction(state[j], _FIX * u_vec[j]) for j in range(m) if state[j] > 0),
                default=Fraction(0, 1),
            )
            tail_ub += c_u * end_dot_u * rho_factor

            if has_bulk_odd:
                for v0 in range(nd):
                    src_sheet = 2 * v0
                    dst_sheet = 2 * v0 + 1
                    cyc_state = [0] * m
                    for idx in out_of[src_sheet]:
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

        return total_ub, rho_ub, tail_ub, l_actual, subthreshold, t_rat, len(u_vec)

    if parsed_grid is not None:
        cand_results = [_eval_for_sqrt_t(pt) for pt in parsed_grid]
        best = min(cand_results, key=lambda r: (r[0], r[1], r[5]))
    else:
        q_mean = _frac_div(sum(active_probs, Fraction(0, 1)), Fraction(len(active_probs), 1)) if active_probs else Fraction(1, 10_000)
        sqrt_t_def = max(Fraction(1, 1), _ceil_sqrt_fraction(_frac_div(Fraction(1, 1), max(q_mean, Fraction(1, 10 ** 12)))))
        best = _eval_for_sqrt_t(sqrt_t_def)

    total_ub, rho_ub, tail_ub, l_actual, subthreshold, t_rat, u_len = best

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
        "mgf_mode": mgf_norm,
        "optimize_chernoff_t": bool(parsed_grid is not None),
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
        "u_vector_len": u_len,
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
    q_mean = _frac_div(sum(active_probs, Fraction(0, 1)), Fraction(len(active_probs), 1))
    sqrt_t = max(Fraction(1, 1), _ceil_sqrt_fraction(_frac_div(Fraction(1, 1), max(q_mean, Fraction(1, 10 ** 12)))))
    t_rat = sqrt_t * sqrt_t
    inv_sqrt_t = _frac_div(Fraction(1, 1), sqrt_t)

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
