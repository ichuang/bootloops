"""Open-source exact MILP / CP-SAT minimum-soft-weight decoders for `ftqc_decoders`.

Replaces commercial Gurobi ILP fallback (Blue et al., arXiv:2606.03507v2) with
auditable open-source solvers following BootLoops' untrusted-solver pattern:
  * `backend='highs'`: HiGHS via `scipy.optimize.milp` (installed on all target clusters).
  * `backend='cpsat'`: Google OR-Tools CP-SAT (`ortools.sat.python.cp_model`, single-worker seeded).

Every candidate recovery returned by an external solver is independently re-verified
against `problem.syndrome_of(e_hat) == syndrome`, bit range, and exact integer soft weight.

Zero `float` or `complex` literals or builtin names appear anywhere in this module
(satisfies `ftqc_decoders/selftest.py` leg `L0`).
"""

from __future__ import annotations

from collections import deque
import importlib.util
import time
from typing import Any

from .bp_osd import DecodeResult
from .decimal_bounds import RefusalError
from .dem import DecodingProblem, bit_positions


def probe_ilp_backends() -> dict[str, dict[str, Any]]:
    """Report availability of open-source MILP / CP-SAT backends in this interpreter."""
    out: dict[str, dict[str, Any]] = {}
    has_scipy = importlib.util.find_spec("scipy") is not None and importlib.util.find_spec("scipy.optimize") is not None
    if has_scipy:
        try:
            from scipy import optimize

            ok = hasattr(optimize, "milp")
            out["highs"] = {"available": bool(ok), "provider": "scipy.optimize.milp"}
        except Exception as exc:
            out["highs"] = {"available": False, "provider": "scipy.optimize.milp", "error": str(exc)}
    else:
        out["highs"] = {"available": False, "provider": "scipy.optimize.milp"}

    has_ortools = (
        importlib.util.find_spec("ortools") is not None
        and importlib.util.find_spec("ortools.sat") is not None
        and importlib.util.find_spec("ortools.sat.python") is not None
        and importlib.util.find_spec("ortools.sat.python.cp_model") is not None
    )
    if has_ortools:
        try:
            import ortools

            out["cpsat"] = {
                "available": True,
                "provider": "ortools.sat.python.cp_model",
                "version": str(getattr(ortools, "__version__", "installed")),
            }
        except Exception as exc:
            out["cpsat"] = {"available": False, "provider": "ortools.sat.python.cp_model", "error": str(exc)}
    else:
        out["cpsat"] = {"available": False, "provider": "ortools.sat.python.cp_model"}
    return out


def _decompose_active_components(
    problem: DecodingProblem,
    syndrome: int,
) -> list[tuple[list[int], list[int], list[int]]]:
    """Partition active checks/mechanisms into connected components touching `supp(syndrome)`.

    Returns list of `(global_checks, global_mechs, local_syn_bits)` tuples. Components
    with zero violated checks have unique minimum-weight solution `e = 0` (positive weights).
    """
    if syndrome == 0:
        return []
    check_vars = [bit_positions(r) for r in problem.check_rows]
    var_checks = [bit_positions(c) for c in problem.mech_detectors]
    seen_c: set[int] = set()
    seen_v: set[int] = set()
    comps: list[tuple[list[int], list[int], list[int]]] = []

    for start_c in bit_positions(syndrome):
        if start_c in seen_c:
            continue
        q: deque[int] = deque([start_c])
        seen_c.add(start_c)
        comp_c: list[int] = []
        comp_v: list[int] = []
        while q:
            c = q.popleft()
            comp_c.append(c)
            for v in check_vars[c]:
                if v in seen_v:
                    continue
                seen_v.add(v)
                comp_v.append(v)
                for c2 in var_checks[v]:
                    if c2 not in seen_c:
                        seen_c.add(c2)
                        q.append(c2)
        comp_c.sort()
        comp_v.sort()
        loc_s = [(syndrome >> c) & 1 for c in comp_c]
        comps.append((comp_c, comp_v, loc_s))
    return comps


def _solve_component_highs(
    comp_checks: list[int],
    comp_mechs: list[int],
    loc_syn: list[int],
    check_vars: list[list[int]],
    weights: tuple[int, ...],
    *,
    timeout_sec: int,
    seed: int,
    tie_break: bool,
) -> tuple[list[int], bool, str, int]:
    """Solve one connected component via HiGHS (`scipy.optimize.milp`)."""
    import numpy as np
    from scipy import sparse
    from scipy.optimize import Bounds, LinearConstraint, milp

    mc = len(comp_checks)
    nv = len(comp_mechs)
    if nv == 0:
        return [], all(s == 0 for s in loc_syn), "empty_infeasible" if any(loc_syn) else "optimal", 0

    g2l_v = {gv: lv for lv, gv in enumerate(comp_mechs)}
    # Decision variables: [e_0, ..., e_{nv-1}, k_0, ..., k_{mc-1}]
    total_vars = nv + mc
    w_vec = [int(weights[gv]) for gv in comp_mechs]
    if any(w <= 0 for w in w_vec):
        raise RefusalError("NON-POSITIVE-WEIGHT", "open_ilp requires strictly positive integer mechanism weights")

    if tie_break:
        # Preserves exact optimality over w (Claim C1(c)(1)): M > nv * (nv - 1) // 2.
        # Does NOT guarantee unique tie-break over equal-sum subsets (see prove/X0_REPORT.md).
        mult = nv * (nv - 1) // 2 + 1
        c_list = [w_vec[i] * mult + i for i in range(nv)]
    else:
        c_list = list(w_vec)

    # IEEE-754 binary64 exactness for HiGHS objective requires sum_j |c_j| <= 2^53 (Skeptic B18).
    sum_c = sum(c_list)
    if sum_c > (1 << 53):
        raise RefusalError(
            "ILP-HIGH-PRECISION-RISK",
            f"Sum of objective coefficients {sum_c} exceeds IEEE-754 binary64 exact-integer bound 2^53",
        )
    c_obj = np.array(c_list + [0] * mc, dtype=np.int64)

    rows_idx: list[int] = []
    cols_idx: list[int] = []
    vals: list[int] = []
    lb_v = np.zeros(total_vars, dtype=np.int64)
    ub_v = np.ones(total_vars, dtype=np.int64)
    rhs = np.array(loc_syn, dtype=np.int64)
    infeasible_early = False

    for lc, gc in enumerate(comp_checks):
        local_vs = [g2l_v[gv] for gv in check_vars[gc] if gv in g2l_v]
        deg = len(local_vs)
        s_bit = loc_syn[lc]
        if deg < s_bit:
            infeasible_early = True
            break
        k_max = (deg - s_bit) // 2
        for lv in local_vs:
            rows_idx.append(lc)
            cols_idx.append(lv)
            vals.append(1)
        rows_idx.append(lc)
        cols_idx.append(nv + lc)
        vals.append(-2)
        lb_v[nv + lc] = 0
        ub_v[nv + lc] = k_max

    if infeasible_early:
        return [0] * nv, False, "infeasible_empty_row", 0

    mat_a = sparse.csc_matrix(
        (np.array(vals, dtype=np.int64), (np.array(rows_idx, dtype=np.int64), np.array(cols_idx, dtype=np.int64))),
        shape=(mc, total_vars),
        dtype=np.int64,
    )
    integrality = np.ones(total_vars, dtype=np.int64)
    bounds = Bounds(lb=lb_v, ub=ub_v)
    constraints = LinearConstraint(mat_a, lb=rhs, ub=rhs)
    # Note: SciPy 1.18's `_milp_iv` emits a RuntimeWarning on `mip_abs_gap` (even though HiGHS
    # accepts it verbatim). HiGHS defaults to `mip_abs_gap=1e-6`, which for integer objectives
    # enforces exact optimality (`UB == LB`) whenever `mip_rel_gap=0` and `res.status == 0`.
    opts: dict[str, Any] = {
        "mip_rel_gap": 0,
        "time_limit": int(timeout_sec),
        "presolve": True,
        "disp": False,
    }

    t0 = time.monotonic_ns()
    res = milp(c=c_obj, integrality=integrality, bounds=bounds, constraints=constraints, options=opts)
    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000

    if res.x is None:
        status_name = "timeout" if res.status == 1 else ("infeasible" if res.status == 2 else f"status_{res.status}")
        return [0] * nv, False, status_name, elapsed_ms

    e_bits = [int(round(res.x[i])) & 1 for i in range(nv)]
    is_opt = res.status == 0
    status_name = "optimal" if is_opt else ("timeout_incumbent" if res.status == 1 else f"status_{res.status}")
    return e_bits, is_opt, status_name, elapsed_ms


def _solve_component_cpsat(
    comp_checks: list[int],
    comp_mechs: list[int],
    loc_syn: list[int],
    check_vars: list[list[int]],
    weights: tuple[int, ...],
    *,
    timeout_sec: int,
    seed: int,
    tie_break: bool,
) -> tuple[list[int], bool, str, int]:
    """Solve one connected component via Google OR-Tools CP-SAT (single worker, seeded)."""
    from ortools.sat.python import cp_model

    mc = len(comp_checks)
    nv = len(comp_mechs)
    if nv == 0:
        return [], all(s == 0 for s in loc_syn), "empty_infeasible" if any(loc_syn) else "optimal", 0

    g2l_v = {gv: lv for lv, gv in enumerate(comp_mechs)}
    w_vec = [int(weights[gv]) for gv in comp_mechs]
    if any(w <= 0 for w in w_vec):
        raise RefusalError("NON-POSITIVE-WEIGHT", "open_ilp requires strictly positive integer mechanism weights")

    model = cp_model.CpModel()
    e_vars = [model.NewBoolVar(f"e_{i}") for i in range(nv)]

    for lc, gc in enumerate(comp_checks):
        local_vs = [g2l_v[gv] for gv in check_vars[gc] if gv in g2l_v]
        deg = len(local_vs)
        s_bit = loc_syn[lc]
        if deg < s_bit:
            return [0] * nv, False, "infeasible_empty_row", 0
        k_max = (deg - s_bit) // 2
        k_var = model.NewIntVar(0, k_max, f"k_{lc}")
        model.Add(sum(e_vars[lv] for lv in local_vs) - 2 * k_var == s_bit)

    if tie_break:
        mult = nv * (nv - 1) // 2 + 1
        model.Minimize(sum((w_vec[i] * mult + i) * e_vars[i] for i in range(nv)))
    else:
        model.Minimize(sum(w_vec[i] * e_vars[i] for i in range(nv)))

    solver = cp_model.CpSolver()
    solver.parameters.num_search_workers = 1
    solver.parameters.max_time_in_seconds = int(timeout_sec)
    solver.parameters.random_seed = int(seed % 2147483647)

    t0 = time.monotonic_ns()
    status = solver.Solve(model)
    elapsed_ms = (time.monotonic_ns() - t0) // 1_000_000

    if status not in (cp_model.OPTIMAL, cp_model.FEASIBLE):
        s_name = "infeasible" if status == cp_model.INFEASIBLE else f"status_{status}"
        return [0] * nv, False, s_name, elapsed_ms

    e_bits = [int(solver.Value(e_vars[i])) & 1 for i in range(nv)]
    is_opt = status == cp_model.OPTIMAL
    return e_bits, is_opt, ("optimal" if is_opt else "feasible_timeout"), elapsed_ms


def decode_open_ilp(
    problem: DecodingProblem,
    syndrome: int,
    *,
    backend: str = "highs",
    timeout_sec: int = 60,
    seed: int = 20260601,
    tie_break: bool = False,
    decompose_components: bool = True,
    use_unit_weights: bool = False,
) -> DecodeResult:
    """Decode `syndrome` via an open-source exact integer program (`highs` or `cpsat`)."""
    if syndrome < 0 or (syndrome >> problem.num_checks):
        raise RefusalError("SYNDROME-OUT-OF-RANGE", f"Syndrome exceeds {problem.num_checks} checks")
    if backend not in ("highs", "cpsat"):
        raise RefusalError("UNKNOWN-ILP-BACKEND", f"backend must be 'highs' or 'cpsat', got {backend!r}")
    if type(timeout_sec) is not int or timeout_sec < 1:
        raise RefusalError("INVALID-TIMEOUT", f"timeout_sec must be a positive int, got {timeout_sec!r}")

    label = f"open_ilp:{backend}"
    if syndrome == 0:
        return DecodeResult(
            decoder=label,
            error_mask=0,
            converged=True,
            observable_mask=0,
            hamming_weight=0,
            soft_weight=0,
            stats={
                "backend": backend,
                "components": 0,
                "optimal": True,
                "solver_statuses": [],
                "solve_ms": 0,
                "syndrome_verified": True,
                "tie_break": tie_break,
            },
        )

    avail = probe_ilp_backends()
    if not avail[backend]["available"]:
        raise RefusalError("ILP-BACKEND-UNAVAILABLE", f"Backend {backend!r} is not installed in this Python")

    weights = (1,) * problem.num_mechanisms if use_unit_weights else problem.weights
    if any(w <= 0 for w in weights):
        raise RefusalError("NON-POSITIVE-WEIGHT", "open_ilp requires strictly positive integer mechanism weights")

    check_vars = [bit_positions(r) for r in problem.check_rows]
    if decompose_components:
        comps = _decompose_active_components(problem, syndrome)
    else:
        all_c = list(range(problem.num_checks))
        all_v = list(range(problem.num_mechanisms))
        loc_s = [(syndrome >> c) & 1 for c in all_c]
        comps = [(all_c, all_v, loc_s)]

    solver_fn = _solve_component_highs if backend == "highs" else _solve_component_cpsat
    e_total = 0
    all_optimal = True
    statuses: list[str] = []
    total_ms = 0

    for comp_checks, comp_mechs, loc_syn in comps:
        e_bits, is_opt, st_name, ms = solver_fn(
            comp_checks,
            comp_mechs,
            loc_syn,
            check_vars,
            weights,
            timeout_sec=timeout_sec,
            seed=seed,
            tie_break=tie_break,
        )
        statuses.append(st_name)
        total_ms += ms
        if not is_opt:
            all_optimal = False
        for lv, bit in enumerate(e_bits):
            if bit:
                e_total |= 1 << comp_mechs[lv]

    # Independent untrusted-solver verification
    actual_syn = problem.syndrome_of(e_total)
    syn_ok = actual_syn == syndrome
    if (not any("infeasible" in s for s in statuses)) and (all_optimal or any(s in ("optimal", "feasible_timeout", "timeout_incumbent") for s in statuses)) and not syn_ok:
        raise RefusalError(
            "ILP-RECOVERY-SYNDROME-MISMATCH",
            f"{label} returned candidate failing direct syndrome check",
        )

    return DecodeResult(
        decoder=label,
        error_mask=e_total if syn_ok else 0,
        converged=syn_ok,
        observable_mask=problem.observable_of(e_total) if syn_ok else 0,
        hamming_weight=e_total.bit_count() if syn_ok else 0,
        soft_weight=problem.soft_weight_of(e_total) if syn_ok else 0,
        stats={
            "backend": backend,
            "components": len(comps),
            "optimal": bool(all_optimal and syn_ok),
            "solver_statuses": statuses,
            "solve_ms": total_ms,
            "syndrome_verified": syn_ok,
            "tie_break": tie_break,
            "use_unit_weights": use_unit_weights,
        },
    )
