"""Checks of one part of an algorithm certificate: logical checks, macro boxes and factory slots."""

from __future__ import annotations

import copy
import hashlib
import json
from fractions import Fraction
from math import comb

from ftqc.exact import SIG, down, up


_QASM3_ARITH_CACHE: dict[tuple[Any, ...], dict[str, Any]] = {}


def _rat_up_str(val) -> str:
    f = Fraction(str(val))
    return "0" if f == 0 else str(up(f, SIG))


def _rat_down_str(val) -> str:
    f = Fraction(str(val))
    if f <= 0:
        return "0"
    if f == 1:
        return "1"
    return str(down(f, SIG))


def _rat(val, where: str) -> Fraction:
    if type(val) is bool or type(val) not in (int, str):
        raise ValueError(f"{where}: expected int or rational/decimal string, got {type(val).__name__}")
    try:
        return Fraction(val)
    except (ValueError, ZeroDivisionError):
        raise ValueError(f"{where}: invalid rational {val!r}") from None


def _nonneg_rat(val, where: str) -> Fraction:
    r = _rat(val, where)
    if r < 0:
        raise ValueError(f"{where}: negative value {r} forbidden")
    return r


def _pos_int(val, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected positive integer, got {val!r}")
    return val


def _nonneg_int(val, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected nonnegative integer, got {val!r}")
    return val


def _kmx_op_counts(circuit) -> dict[str, int]:
    counts: dict[str, int] = {}
    for op in circuit.ops:
        k = op.kind
        if k == "Z_POW" and op.angle in (Fraction(1, 4), Fraction(-1, 4), Fraction(7, 4)):
            k_key = "T" if op.angle == Fraction(1, 4) else "TDG"
        else:
            k_key = k
        counts[k_key] = counts.get(k_key, 0) + 1
        if op.condition is not None:
            counts["COND_FIXUP"] = counts.get("COND_FIXUP", 0) + 1
    return counts


def _block_op_counts(program: dict) -> dict[str, int]:
    counts: dict[str, int] = {}
    for op in program.get("ops", []):
        if not op:
            continue
        k = str(op[0])
        if k == "ERASE":
            counts["HMR"] = counts.get("HMR", 0) + 1
        elif k in ("AND", "CX", "XF", "DROP", "ZERO"):
            counts[k] = counts.get(k, 0) + 1
    return counts


def _run_logical_checks(checks: list, ft_program: dict | None = None, *, strict_v4: bool = False) -> list[dict]:
    if not isinstance(checks, list):
        raise ValueError("logical_checks must be a list")
    out = []
    for idx, chk in enumerate(checks):
        if not isinstance(chk, dict) or "kind" not in chk:
            raise ValueError(f"logical_checks[{idx}]: expected dict with kind")
        ck = chk["kind"]
        if ck == "kmx-hmr":
            from ftqc_uncompute.hmr import verified_quantum_action, verify_hmr_circuit
            from ftqc_uncompute.ir_kickmix import KickMixCircuit

            circuit = KickMixCircuit.from_kmx(chk["kmx"])
            res = verify_hmr_circuit(
                circuit,
                allow_branch_global_phase=bool(chk.get("allow_branch_global_phase", False)),
                check_scratch_clean=True,
                max_monomials=int(chk.get("max_monomials", 8192)),
            )
            if not res.valid or not res.phase_cancelled or not res.branch_injective or not res.scratch_cleaned:
                codes = [f.code for f in res.findings]
                raise ValueError(
                    f"logical_checks[{idx}] kmx-hmr failed ({codes}): uncompensated HMR phase or non-injective cleanup"
                )
            summary = {
                "kind": "kmx-hmr",
                "name": chk.get("name", f"kmx_{idx}"),
                "circuit_sha256": circuit.sha256(),
                "num_public_qubits": res.num_public_qubits,
                "num_hmr": res.num_hmr,
                "op_counts": _kmx_op_counts(circuit),
                "valid": True,
            }
            if "expected_phase_monomials" in chk:
                outputs, phase = verified_quantum_action(circuit)
                # Verify public wires are identity permutation if requested
                if chk.get("expect_basis_identity", False):
                    from ftqc_uncompute.gf2 import anf_var

                    expected_out = tuple(anf_var(i) for i in range(len(outputs)))
                    if outputs != expected_out:
                        raise ValueError(f"logical_checks[{idx}]: basis action is not identity")
                exp_phase = {int(k): _rat(v, "expected_phase") % Fraction(2) for k, v in chk["expected_phase_monomials"].items()}
                exp_phase = {k: v for k, v in exp_phase.items() if v != 0}
                if phase != exp_phase:
                    raise ValueError(
                        f"logical_checks[{idx}]: phase polynomial {phase} != expected {exp_phase}"
                    )
                summary["verified_phase_terms"] = len(phase)
            out.append(summary)
        elif ck == "block-program":
            from ftqc_uncompute import blocks

            bspec = dict(chk["spec"])
            if chk.get("bind_ft_program", False):
                if not isinstance(ft_program, dict) or "layers" not in ft_program:
                    raise ValueError("bind_ft_program=True requires ft_bound.program.layers")
                bspec["layers"] = ft_program["layers"]
            bres = blocks.certify(bspec)
            if bres.get("status") != "proved":
                raise ValueError(f"logical_checks[{idx}] block-program refused: {bres.get('deletions')}")
            out.append({
                "kind": "block-program",
                "name": chk.get("name", f"blocks_{idx}"),
                "program_sha256": bres["program_sha256"],
                "op_counts": _block_op_counts(bspec.get("program", {})),
                "status": "proved",
            })
        elif ck == "qasm3-arith":
            from ftqc_uncompute.arith_verify import verify_arithmetic_qasm3

            qasm_text = chk.get("qasm3")
            if qasm_text is None and chk.get("qasm3_path"):
                with open(str(chk["qasm3_path"]), "r", encoding="utf-8") as fh:
                    qasm_text = fh.read()
            if not isinstance(qasm_text, str) or not qasm_text.strip():
                raise ValueError(f"logical_checks[{idx}] qasm3-arith requires non-empty 'qasm3' text or 'qasm3_path'")
            pspec = chk.get("problem_spec")
            if not isinstance(pspec, dict):
                raise ValueError(f"logical_checks[{idx}] qasm3-arith requires dict 'problem_spec'")
            q_solver = chk.get("solver")
            q_timeout = int(chk.get("timeout", 600))
            q_maxm = int(chk.get("max_monomials", 8192))
            q_ck = (
                hashlib.sha256(qasm_text.encode("utf-8")).hexdigest(),
                json.dumps(pspec, sort_keys=True, separators=(",", ":")),
                None if q_solver is None else str(q_solver),
                q_timeout,
                q_maxm,
                bool(strict_v4),
            )
            cached_ares = _QASM3_ARITH_CACHE.get(q_ck)
            if cached_ares is not None:
                ares = copy.deepcopy(cached_ares)
            else:
                ares = verify_arithmetic_qasm3(
                    qasm_text,
                    pspec,
                    solver=q_solver,
                    timeout=q_timeout,
                    max_monomials=q_maxm,
                    include_dag_summary=strict_v4,
                )
                if not ares.get("valid", False):
                    raise ValueError(
                        f"logical_checks[{idx}] qasm3-arith failed verification: {ares.get('findings')}"
                    )
                if len(_QASM3_ARITH_CACHE) >= 16:
                    _QASM3_ARITH_CACHE.pop(next(iter(_QASM3_ARITH_CACHE)))
                _QASM3_ARITH_CACHE[q_ck] = copy.deepcopy(ares)
            q_entry = {
                "kind": "qasm3-arith",
                "name": chk.get("name", f"qasm3_{idx}"),
                "task": ares["task"],
                "width": ares["width"],
                "circuit_sha256": ares["circuit_sha256"],
                "problem_spec": pspec,
                "proof_method": ares["proof_method"],
                "lrat_verified": bool(ares.get("lrat_verified", False)),
                "op_counts": ares["op_counts"],
                "valid": True,
            }
            if strict_v4 and isinstance(ares.get("dag_summary"), dict):
                q_entry["dag_summary"] = ares["dag_summary"]
            out.append(q_entry)
        elif ck == "pebbling":
            from ftqc_uncompute.pebbling import PebbleDAG, PebbleStep, validate_pebbling_schedule

            dag = PebbleDAG.from_dict(chk["dag"])
            steps = [PebbleStep.from_dict(s) for s in chk["steps"]]
            pres = validate_pebbling_schedule(dag, steps, allow_spooky=bool(chk.get("allow_spooky", True)))
            if not pres.valid:
                raise ValueError(f"logical_checks[{idx}] pebbling invalid: {pres.errors}")
            out.append({
                "kind": "pebbling",
                "name": chk.get("name", f"pebble_{idx}"),
                "peak_pebbles": pres.peak_pebbles,
                "peak_ghosts": pres.peak_ghosts,
                "valid": True,
            })
        else:
            raise ValueError(f"logical_checks[{idx}]: unknown check kind {ck!r}")
    return out


def _manhattan(a: tuple[int, int], b: tuple[int, int]) -> int:
    return abs(a[0] - b[0]) + abs(a[1] - b[1])


def _validate_macro_boxes(
    sched: dict,
    interface: str,
    hardware: str,
    connectivity: str,
    closed_box: bool,
    *,
    strict: bool = False,
) -> dict:
    q_peak = _pos_int(sched["Q_peak"], "schedule.Q_peak")
    d_ticks = _pos_int(sched["D_ticks"], "schedule.D_ticks")
    boxes = sched.get("boxes")
    live_intervals = sched.get("live_intervals")
    if not isinstance(boxes, list) or not boxes:
        raise ValueError("macro-boxes schedule requires non-empty boxes list")
    if not isinstance(live_intervals, list) or not live_intervals:
        raise ValueError("macro-boxes schedule requires non-empty live_intervals list")

    if connectivity == "2D-Grid":
        grid = sched.get("grid")
        if not isinstance(grid, dict) or "rows" not in grid or "cols" not in grid:
            raise ValueError("2D-Grid macro-boxes schedule requires grid {rows, cols, couplings}")
        rows = _pos_int(grid["rows"], "grid.rows")
        cols = _pos_int(grid["cols"], "grid.cols")
        if rows * cols < q_peak:
            raise ValueError(f"2D-Grid {rows}x{cols} has fewer sites than Q_peak={q_peak}")
        couplings = grid.get("couplings", [])
        if strict and q_peak >= 2 and not couplings:
            raise ValueError("INVALID-GRID-FLOORPLAN: 2D-Grid macro-boxes schedule has empty grid.couplings")
        for idx, edge in enumerate(couplings):
            if (not isinstance(edge, list) or len(edge) != 2
                    or any(not isinstance(p, list) or len(p) != 2 for p in edge)):
                raise ValueError(f"grid.couplings[{idx}] must be [[r1,c1],[r2,c2]]")
            (r1, c1), (r2, c2) = edge[0], edge[1]
            if not (0 <= r1 < rows and 0 <= c1 < cols and 0 <= r2 < rows and 0 <= c2 < cols):
                raise ValueError(f"grid.couplings[{idx}] out of bounds")
            if _manhattan((r1, c1), (r2, c2)) != 1:
                raise ValueError(
                    f"grid.couplings[{idx}]: non-adjacent 2D-Grid coupling {(r1, c1)} <-> {(r2, c2)}"
                )

    # Discretize Q and T onto elementary coordinate breakpoints for exact 2D rectangle sweep
    q_cuts = {0, q_peak}
    t_cuts = {0, d_ticks}
    parsed_boxes = []
    factories_out = []
    retry_exhaustion = Fraction(0)
    produced_events: list[tuple[int, str, int, bool]] = []  # (ready_tick, kind, count, batch_correlated)
    consumed_events: list[tuple[int, str, int, str]] = []   # (use_tick, kind, count, batch_mode)

    total_locs = 0
    idle_locs = 0
    for idx, b in enumerate(boxes):
        if not isinstance(b, dict):
            raise ValueError(f"boxes[{idx}] must be a dict")
        bkind = b.get("kind")
        if bkind not in ("active", "idle", "factory"):
            raise ValueError(f"boxes[{idx}].kind must be active, idle, or factory")
        qs = _nonneg_int(b["q_start"], f"boxes[{idx}].q_start")
        qe = _pos_int(b["q_end"], f"boxes[{idx}].q_end")
        ts = _nonneg_int(b["t_start"], f"boxes[{idx}].t_start")
        te = _pos_int(b["t_end"], f"boxes[{idx}].t_end")
        if not (0 <= qs < qe <= q_peak and 0 <= ts < te <= d_ticks):
            raise ValueError(f"boxes[{idx}] rectangle [{qs},{qe})x[{ts},{te}) outside [0,{q_peak})x[0,{d_ticks})")
        if b.get("requires_native_ccz", False) and hardware != "native-CCZ":
            raise ValueError(f"boxes[{idx}] uses native-CCZ on hardware {hardware}")
        locs = _pos_int(b["locations"], f"boxes[{idx}].locations")
        area = (qe - qs) * (te - ts)
        if bkind == "idle" and locs < area:
            raise ValueError(f"boxes[{idx}] idle box has {locs} locations < {area} qubit-ticks")
        if strict and locs < area:
            raise ValueError(f"ACTIVE-LOCATIONS-UNDERSTATED: boxes[{idx}] ({bkind}) has locations={locs} < area={area}")
        total_locs += locs
        if bkind == "idle":
            idle_locs += locs
        q_cuts.update((qs, qe))
        t_cuts.update((ts, te))
        parsed_boxes.append((qs, qe, ts, te, bkind, b.get("name", f"box_{idx}")))

        if bkind == "factory":
            prod_spec = b.get("produces")
            if not isinstance(prod_spec, dict):
                raise ValueError(f"boxes[{idx}] factory requires produces dict")
            rkind = str(prod_spec["kind"])
            out_per = _pos_int(prod_spec.get("outputs_per_delivery", 1), f"boxes[{idx}].outputs_per_delivery")
            deliveries = _pos_int(prod_spec.get("deliveries", 1), f"boxes[{idx}].deliveries")
            p_acc = _nonneg_rat(prod_spec["accept_prob_lower"], f"boxes[{idx}].accept_prob_lower")
            if not (0 < p_acc <= 1):
                raise ValueError(f"boxes[{idx}]: accept_prob_lower must be in (0, 1]")
            retry_cap = _pos_int(prod_spec.get("retry_cap", 1), f"boxes[{idx}].retry_cap")
            retry_mode = prod_spec.get("retry_mode", "parallel")
            unit_q = _pos_int(prod_spec["unit_qubits"], f"boxes[{idx}].unit_qubits")
            unit_t = _pos_int(prod_spec["unit_ticks"], f"boxes[{idx}].unit_ticks")
            pool_meta: dict[str, int] = {}
            if retry_mode == "parallel":
                if (qe - qs) < deliveries * retry_cap * unit_q or (te - ts) < unit_t:
                    raise ValueError(f"boxes[{idx}] footprint too small for parallel retry_cap={retry_cap}")
            elif retry_mode == "sequential":
                if (qe - qs) < unit_q or (te - ts) < deliveries * retry_cap * unit_t:
                    raise ValueError(f"boxes[{idx}] footprint too small for sequential retry_cap={retry_cap}")
            elif retry_mode == "pooled":
                if "pool_size" not in prod_spec:
                    raise ValueError(f"INVALID-POOL-CONFIG: boxes[{idx}] pooled requires pool_size")
                pool_size = _pos_int(prod_spec["pool_size"], f"boxes[{idx}].pool_size")
                if pool_size < deliveries:
                    raise ValueError(
                        f"INVALID-POOL-CONFIG: boxes[{idx}] pool_size={pool_size} < deliveries={deliveries}"
                    )
                if "pool_mux_qubits" not in prod_spec:
                    raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] requires pool_mux_qubits")
                if "pool_drain_ticks" not in prod_spec:
                    raise ValueError(f"POOL-DRAIN-UNDERALLOCATED: boxes[{idx}] requires pool_drain_ticks")
                if "corridor_distance" not in prod_spec:
                    raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] requires corridor_distance")
                pool_mux_qubits = _pos_int(prod_spec["pool_mux_qubits"], f"boxes[{idx}].pool_mux_qubits")
                pool_drain_ticks = _pos_int(prod_spec["pool_drain_ticks"], f"boxes[{idx}].pool_drain_ticks")
                corr_width = _pos_int(prod_spec.get("corr_width", 1), f"boxes[{idx}].corr_width")
                corr_length = _pos_int(prod_spec.get("corr_length", 1), f"boxes[{idx}].corr_length")
                corr_d = _pos_int(prod_spec["corridor_distance"], f"boxes[{idx}].corridor_distance")
                if corr_d < 3 or corr_d % 2 == 0:
                    raise ValueError(f"boxes[{idx}].corridor_distance must be odd >= 3, got {corr_d}")
                k_out = _pos_int(
                    prod_spec.get("output_patches_per_delivery", out_per),
                    f"boxes[{idx}].output_patches_per_delivery",
                )
                if k_out < out_per:
                    raise ValueError(
                        f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] output_patches_per_delivery={k_out} < outputs_per_delivery={out_per}"
                    )
                min_mux = corr_width * corr_length * (2 * corr_d * corr_d)
                if pool_mux_qubits < min_mux:
                    raise ValueError(
                        f"POOL-CORRIDOR-UNDERALLOCATED: boxes[{idx}] pool_mux_qubits={pool_mux_qubits} < min_mux={min_mux}"
                    )
                min_drain = ((deliveries * k_out + corr_width - 1) // corr_width) * corr_d
                if pool_drain_ticks < min_drain:
                    raise ValueError(
                        f"POOL-DRAIN-UNDERALLOCATED: boxes[{idx}] pool_drain_ticks={pool_drain_ticks} < min_drain={min_drain}"
                    )
                if (qe - qs) < pool_size * unit_q + pool_mux_qubits or (te - ts) < unit_t + pool_drain_ticks:
                    raise ValueError(
                        f"POOL-FOOTPRINT-TOO-SMALL: boxes[{idx}] ({qe - qs}x{te - ts}) < pooled static requirement "
                        f"({pool_size * unit_q + pool_mux_qubits}x{unit_t + pool_drain_ticks})"
                    )
                pool_meta = {
                    "pool_size": pool_size,
                    "pool_mux_qubits": pool_mux_qubits,
                    "pool_drain_ticks": pool_drain_ticks,
                    "corr_width": corr_width,
                    "corr_length": corr_length,
                    "corridor_distance": corr_d,
                    "output_patches_per_delivery": k_out,
                    "pool_corridor_mem_windows": deliveries * k_out * ((pool_drain_ticks + corr_d - 1) // corr_d),
                    "pool_corridor_surg_windows": deliveries * k_out * corr_length,
                }
            else:
                raise ValueError(f"boxes[{idx}]: retry_mode must be parallel, sequential, or pooled")
            if p_acc < 1 and not bool(prod_spec.get("account_rejection", True)):
                raise ValueError(
                    f"boxes[{idx}]: postselection-conditioned error omits rejection / retry exhaustion probability"
                )
            p_rej = Fraction(1) - p_acc
            if retry_mode == "pooled":
                exhaust = sum(
                    (
                        Fraction(comb(pool_meta["pool_size"], j), 1)
                        * (p_acc ** j)
                        * (p_rej ** (pool_meta["pool_size"] - j))
                        for j in range(deliveries)
                    ),
                    Fraction(0, 1),
                )
            else:
                exhaust = deliveries * (p_rej ** retry_cap)
            retry_exhaustion += exhaust
            batch_corr = bool(prod_spec.get("batch_correlated", out_per > 1))
            if out_per > 1 and not batch_corr:
                if strict:
                    dec_reg = prod_spec.get("decoupling_registry_id")
                    if not isinstance(dec_reg, str) or not dec_reg:
                        raise ValueError(
                            f"FACTORY-FOOTPRINT-MISMATCH: boxes[{idx}] multi-output batch_correlated=False requires decoupling_registry_id"
                        )
                    from ftqc.registry import verify_registry_bound

                    verify_registry_bound(
                        kind="decoupling",
                        reg_id=dec_reg,
                        expected_sha256=prod_spec.get("decoupling_receipt_sha256"),
                    )
                elif not prod_spec.get("decoupling_receipt_sha256"):
                    raise ValueError(f"boxes[{idx}]: multi-output batch requires batch_correlated=True or decoupling receipt")
            produced_events.append((te, rkind, deliveries * out_per, batch_corr))
            f_entry = {
                "name": b.get("name", f"factory_{idx}"),
                "resource": rkind,
                "q_span": qe - qs,
                "t_span": te - ts,
                "unit_qubits": unit_q,
                "unit_ticks": unit_t,
                "deliveries": deliveries,
                "outputs_per_delivery": out_per,
                "total_outputs": deliveries * out_per,
                "retry_cap": retry_cap,
                "retry_mode": retry_mode,
                "accept_prob_lower": str(p_acc),
                "retry_exhaustion_upper": str(exhaust),
                "batch_correlated": batch_corr,
            }
            if pool_meta:
                f_entry.update(pool_meta)
            factories_out.append(f_entry)

        for cspec in b.get("consumes", []):
            ckind = str(cspec["kind"])
            ccount = _pos_int(cspec["count"], f"boxes[{idx}].consumes.count")
            bmode = str(cspec.get("batch_mode", "single"))
            consumed_events.append((ts, ckind, ccount, bmode))

    parsed_live = []
    has_input_at_0 = False
    has_output_at_end = False
    for idx, lv in enumerate(live_intervals):
        if not isinstance(lv, list) or len(lv) not in (4, 5):
            raise ValueError(f"live_intervals[{idx}] must be [q_start, q_end, t_start, t_end[, role]]")
        qs = _nonneg_int(lv[0], f"live_intervals[{idx}].q_start")
        qe = _pos_int(lv[1], f"live_intervals[{idx}].q_end")
        ts = _nonneg_int(lv[2], f"live_intervals[{idx}].t_start")
        te = _pos_int(lv[3], f"live_intervals[{idx}].t_end")
        role = str(lv[4]) if len(lv) == 5 else "wire"
        if not (0 <= qs < qe <= q_peak and 0 <= ts < te <= d_ticks):
            raise ValueError(f"live_intervals[{idx}] out of bounds")
        if role == "input" and ts == 0:
            has_input_at_0 = True
        if role == "output" and te == d_ticks:
            has_output_at_end = True
        q_cuts.update((qs, qe))
        t_cuts.update((ts, te))
        parsed_live.append((qs, qe, ts, te, role))

    if interface == "Type-I" and (has_input_at_0 or has_output_at_end):
        raise ValueError("Type-I classical-output schedule cannot declare unmeasured input/output boundary wires")

    # Exact elementary-cell check for pairwise box disjointness and complete live coverage
    qs_sorted = sorted(q_cuts)
    ts_sorted = sorted(t_cuts)
    q_idx = {v: i for i, v in enumerate(qs_sorted)}
    t_idx = {v: i for i, v in enumerate(ts_sorted)}
    nq_cells = len(qs_sorted) - 1
    nt_cells = len(ts_sorted) - 1
    owner = [[-1] * nt_cells for _ in range(nq_cells)]

    for b_i, (qs, qe, ts, te, _, bname) in enumerate(parsed_boxes):
        for qi in range(q_idx[qs], q_idx[qe]):
            row = owner[qi]
            for ti in range(t_idx[ts], t_idx[te]):
                if row[ti] != -1:
                    other_name = parsed_boxes[row[ti]][5]
                    raise ValueError(
                        f"same-tick physical qubit collision between {other_name!r} and {bname!r} "
                        f"on qubits [{qs_sorted[qi]},{qs_sorted[qi+1]}) ticks [{ts_sorted[ti]},{ts_sorted[ti+1]})"
                    )
                row[ti] = b_i

    live_mask = [[False] * nt_cells for _ in range(nq_cells)]
    for qs, qe, ts, te, _, _ in parsed_boxes:
        for qi in range(q_idx[qs], q_idx[qe]):
            for ti in range(t_idx[ts], t_idx[te]):
                live_mask[qi][ti] = True

    for qs, qe, ts, te, role in parsed_live:
        for qi in range(q_idx[qs], q_idx[qe]):
            for ti in range(t_idx[ts], t_idx[te]):
                live_mask[qi][ti] = True
                if owner[qi][ti] == -1:
                    raise ValueError(
                        f"live region ({role}) uncovered on qubits [{qs_sorted[qi]},{qs_sorted[qi+1]}) "
                        f"ticks [{ts_sorted[ti]},{ts_sorted[ti+1]}): missing mandatory live-wire Idle box"
                    )

    v_active = 0
    peak_live = 0
    for ti in range(nt_cells):
        dt = ts_sorted[ti + 1] - ts_sorted[ti]
        live_q_at_t = sum((qs_sorted[qi + 1] - qs_sorted[qi]) for qi in range(nq_cells) if live_mask[qi][ti])
        peak_live = max(peak_live, live_q_at_t)
        v_active += live_q_at_t * dt

    # Check causal supply vs consumption and batch-correlation honesty
    kinds_used = {c[1] for c in consumed_events} | {p[1] for p in produced_events}
    for rk in sorted(kinds_used):
        prods = sorted((t_r, cnt, bcorr) for t_r, k, cnt, bcorr in produced_events if k == rk)
        cons = sorted((t_u, cnt, bmode) for t_u, k, cnt, bmode in consumed_events if k == rk)
        any_corr = any(bcorr for _, _, bcorr in prods)
        for t_u, cnt, bmode in cons:
            if any_corr and bmode == "independent":
                raise ValueError(
                    f"resource {rk!r}: batch-correlated magic outputs treated as independent"
                )
        if closed_box:
            # Verify cumulative ready supply >= cumulative consumption at every consumption tick
            avail = 0
            p_ptr = 0
            for t_u, cnt, _ in cons:
                while p_ptr < len(prods) and prods[p_ptr][0] <= t_u:
                    avail += prods[p_ptr][1]
                    p_ptr += 1
                if avail < cnt:
                    raise ValueError(
                        f"closed-box violation: resource {rk!r} needs {cnt} at tick {t_u}, only {avail} physically produced"
                    )
                avail -= cnt

    peak_fac_q = max(
        (
            sum(
                qe - qs
                for qs, qe, ts, te, bk, _ in parsed_boxes
                if bk == "factory" and ts <= ts_sorted[ti] and te >= ts_sorted[ti + 1]
            )
            for ti in range(nt_cells)
        ),
        default=0,
    )

    if len(parsed_boxes) <= 256:
        layout_boxes = [
            {
                "name": bname,
                "kind": bk,
                "q_start": qs,
                "q_end": qe,
                "t_start": ts,
                "t_end": te,
            }
            for qs, qe, ts, te, bk, bname in parsed_boxes
        ]
        layout_aggregated = False
    else:
        # Aggregate into at most 128 phase bands per kind for compact self-depicting receipts
        step = max(1, (len(parsed_boxes) + 127) // 128)
        layout_boxes = []
        for idx in range(0, len(parsed_boxes), step):
            chunk = parsed_boxes[idx : idx + step]
            layout_boxes.append({
                "name": f"band_{idx // step}_{chunk[0][4]}",
                "kind": chunk[0][4],
                "q_start": min(c[0] for c in chunk),
                "q_end": max(c[1] for c in chunk),
                "t_start": min(c[2] for c in chunk),
                "t_end": max(c[3] for c in chunk),
                "count": len(chunk),
            })
        layout_aggregated = True

    return {
        "mode": "macro-boxes",
        "Q_peak": q_peak,
        "peak_live_qubits": peak_live,
        "peak_factory_qubits": peak_fac_q,
        "D_ticks": d_ticks,
        "V_QxD": q_peak * d_ticks,
        "V_active": v_active,
        "box_count": len(parsed_boxes),
        "location_counts": {"total": total_locs, "idle_boxes": idle_locs},
        "factories": factories_out,
        "retry_exhaustion_upper": retry_exhaustion,
        "schedule_layout": {
            "mode": "macro-boxes",
            "aggregated": layout_aggregated,
            "total_boxes": len(parsed_boxes),
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "boxes": layout_boxes,
            "live_intervals": [
                {"q_start": qs, "q_end": qe, "t_start": ts, "t_end": te, "role": role}
                for qs, qe, ts, te, role in parsed_live[:256]
            ],
            "produced": [
                {"t_ready": tr, "kind": rk, "count": cnt, "batch_correlated": bc}
                for tr, rk, cnt, bc in produced_events[:128]
            ],
            "consumed": [
                {"t_use": tu, "kind": rk, "count": cnt, "batch_mode": bm}
                for tu, rk, cnt, bm in consumed_events[:128]
            ],
        },
    }


def _certify_surface_in_qldpc_slot(
    qscheme: str,
    qf: dict,
    rkind: str,
    p: Fraction,
    dec_noise: str,
    sched_info: dict,
    ncnt: int,
    closed_box: bool,
    *,
    strict_v4: bool,
    eff_rates: dict[str, Fraction] | None = None,
) -> tuple[Fraction, dict]:
    """Certify any SURFACE_ROUND_FACTORY_SCHEMES entry cleanly inside qLDPC engines (enforcing 6x clock & pooled corridor pricing in v4)."""
    from ftqc.registry import verify_registry_bound
    from .surface_magic_factory import (
        _PPR_CATALOG_SCHEMES,
        _SGJ_SCHEMES,
        _TWO_STAGE_SCHEMES,
        certify_surface_ccz_factory,
        certify_surface_ppr_factory,
        certify_surface_rm15_factory,
        certify_surface_sgj_factory,
        certify_surface_two_stage_ccz_factory,
        load_bound_cache_receipts,
        verify_and_price_pooled_surface_boxes,
    )

    if qf.get("receipt_cache_paths") is not None:
        _CACHE_RECORDS.extend(load_bound_cache_receipts(qf["receipt_cache_paths"]))

    fac_p = max([p] + [Fraction(v) for v in eff_rates.values()]) if eff_rates else p
    base_spec: dict[str, Any] = {"physical_p": f"{fac_p.numerator}/{fac_p.denominator}", "noise": dec_noise}
    po_fac = qf.get("peierls_options")
    if po_fac is not None:
        base_spec["peierls_options"] = po_fac
    if eff_rates is not None:
        base_spec["noise_rates"] = {k: f"{Fraction(v).numerator}/{Fraction(v).denominator}" for k, v in eff_rates.items()}

    use_reg = (
        fac_p > 0
        and qscheme in ("surface-ccz", "surface-rm15")
        and isinstance(qf.get("registry_id"), str)
        and bool(qf.get("registry_id"))
        and (eff_rates is None or all(Fraction(v) <= fac_p for v in eff_rates.values()))
    )
    if use_reg:
        req_d0 = _pos_int(qf.get("d0", 9), f"{rkind}.d0")
        req_d1 = _pos_int(qf.get("d1", 13 if qscheme == "surface-rm15" else 15), f"{rkind}.d1")
        req_d2 = _pos_int(qf.get("d2", 17 if qscheme == "surface-rm15" else 19), f"{rkind}.d2")
        _fe, fpay, _fsha = verify_registry_bound(
            kind="magic_factory",
            reg_id=str(qf["registry_id"]),
            expected_sha256=qf.get("registry_sha256"),
        )
        fpar = _fe.get("parameters", {})
        if str(fpar.get("scheme", "")) != qscheme:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: scheme {fpar.get('scheme')!r} != {qscheme!r}")
        if int(fpar.get("d0", 0)) != req_d0 or int(fpar.get("d1", 0)) != req_d1 or int(fpar.get("d2", 0)) != req_d2:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: distances mismatch for {rkind!r}")
        if qscheme == "surface-rm15" and int(fpar.get("stages", 0)) != int(qf.get("stages", 2)):
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: stages mismatch for {rkind!r}")
        if str(fpar.get("noise", "")) != dec_noise or Fraction(str(fpar.get("physical_p", "0"))) < fac_p:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: noise/p < {dec_noise}/{fac_p}")
        req_mgf = str((po_fac or {}).get("mgf_mode", "legacy")).lower() if isinstance(po_fac, dict) else "legacy"
        par_mgf = str(fpar.get("mgf_mode", "legacy")).lower()
        if po_fac is not None and par_mgf != req_mgf:
            raise ValueError(f"FACTORY-REGISTRY-MISMATCH: mgf_mode {par_mgf!r} != {req_mgf!r}")
        der = dict(fpay.get("result", fpay))
    elif qscheme == "surface-rm15":
        der = certify_surface_rm15_factory({
            **base_spec,
            "d0": _pos_int(qf.get("d0", 9), f"{rkind}.d0"),
            "d1": _pos_int(qf.get("d1", 13), f"{rkind}.d1"),
            "d2": _pos_int(qf.get("d2", 17), f"{rkind}.d2"),
            "stages": _pos_int(qf.get("stages", 2), f"{rkind}.stages"),
        })
    elif qscheme == "surface-ccz":
        der = certify_surface_ccz_factory({
            **base_spec,
            "d0": _pos_int(qf.get("d0", 9), f"{rkind}.d0"),
            "d1": _pos_int(qf.get("d1", 15), f"{rkind}.d1"),
            "d2": _pos_int(qf.get("d2", 19), f"{rkind}.d2"),
            "output_kind": rkind,
        })
    elif qscheme in _PPR_CATALOG_SCHEMES:
        der = certify_surface_ppr_factory({
            **base_spec,
            "scheme": qscheme,
            "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
            "d_fac": _pos_int(qf.get("d_fac", qf.get("d1", 15)), f"{rkind}.d_fac"),
        })
    elif qscheme in _TWO_STAGE_SCHEMES:
        der = certify_surface_two_stage_ccz_factory({
            **base_spec,
            "scheme": qscheme,
            "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
            "d1": _pos_int(qf.get("d1", 9), f"{rkind}.d1"),
            "d2": _pos_int(qf.get("d2", 15), f"{rkind}.d2"),
        })
    elif qscheme in _SGJ_SCHEMES:
        d2_v = _pos_int(qf.get("d2", qf.get("d_fac", 15)), f"{rkind}.d2")
        sgj_spec = {
            **base_spec,
            "scheme": qscheme,
            "d0": _pos_int(qf.get("d0", 3), f"{rkind}.d0"),
            "d_fac": _pos_int(qf.get("d_fac", qf.get("d2", qf.get("d1", 15))), f"{rkind}.d_fac"),
            "d1": _pos_int(qf.get("d1", min(9, d2_v)), f"{rkind}.d1"),
            "d2": d2_v,
            "r_inj": _pos_int(qf.get("r_inj", 6), f"{rkind}.r_inj"),
            "output_kind": rkind,
        }
        if qf.get("noise_rates") is not None:
            sgj_spec["noise_rates"] = qf["noise_rates"]
        if qf.get("peierls_options") is not None:
            sgj_spec["peierls_options"] = qf["peierls_options"]
        der = certify_surface_sgj_factory(sgj_spec)
    else:
        raise ValueError(f"Unknown surface scheme {qscheme!r}")

    m_unit = Fraction(der["output_error_exact"])
    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")

    der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
    der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
    if "unit_rounds" in der and int(der["unit_ticks"]) < 6 * der_rounds:
        raise ValueError(
            f"MIXED-CLOCK-FACTORY-UNIT: derived {rkind} unit_ticks={der['unit_ticks']} < 6*{der_rounds}"
        )
    req_phys_ticks = der_phys if strict_v4 else der_rounds
    der_out = int(der.get("outputs_per_delivery", 1))
    der_corr = bool(der.get("batch_correlated", False))

    for fb in matching_boxes:
        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
        if int(fb["unit_qubits"]) < int(der["unit_qubits"]):
            raise ValueError(
                f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} unit_qubits={fb['unit_qubits']} < {der['unit_qubits']}"
            )
        if int(fb["unit_ticks"]) < req_phys_ticks:
            if strict_v4:
                raise ValueError(
                    f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks={fb['unit_ticks']} < 6*{der_rounds}={req_phys_ticks} physical ticks"
                )
            raise ValueError(
                f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) < derived ({der['unit_qubits']}x{der['unit_ticks']})"
            )
        if strict_v4:
            if int(fb.get("outputs_per_delivery", 1)) != der_out:
                raise ValueError(
                    f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {der_out}"
                )
            if der_corr and not bool(fb.get("batch_correlated", False)):
                raise ValueError(
                    f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must set batch_correlated=True"
                )

    pool_corr_err = verify_and_price_pooled_surface_boxes(
        matching_boxes,
        qf,
        der,
        rkind,
        fac_p,
        dec_noise,
        strict_v4=strict_v4,
        default_d=_pos_int(qf.get("d2", qf.get("d_fac", 15)), f"{rkind}.d2"),
        eff_rates=eff_rates,
        peierls_options=po_fac,
    )

    info = {
        "scheme": qscheme,
        "output_error_upper": _rat_up_str(der.get("output_error_exact", der["output_error_upper"])),
        "accept_prob_lower": _rat_down_str(der.get("accept_prob_lower_exact", der["accept_prob_lower"])),
        "unit_qubits": der["unit_qubits"],
        "unit_ticks": req_phys_ticks,
        "unit_rounds": der_rounds,
    }
    if pool_corr_err > 0:
        info["pool_corridor_error_upper"] = _rat_up_str(pool_corr_err)
    return ncnt * m_unit + pool_corr_err, info


def _sanitize_factory_receipt_dict(obj: Any) -> Any:
    """Convert Fractions recursively to 'p/q' strings and strip display *_sci keys for judge compatibility."""
    if isinstance(obj, Fraction):
        return f"{obj.numerator}/{obj.denominator}"
    if isinstance(obj, dict):
        return {
            str(k): _sanitize_factory_receipt_dict(v)
            for k, v in obj.items()
            if not str(k).endswith("_sci")
        }
    if isinstance(obj, list):
        return [_sanitize_factory_receipt_dict(v) for v in obj]
    return obj


def _verify_cnot2_and_mem_uhr_registries(
    qscheme: str,
    qf: dict,
    rkind: str,
    bcode: str,
    p: Fraction,
    noise_model: str,
    dec_cfg: Any,
    pinned_noise_rates: dict[str, Fraction] | None,
    cnot2_default_ticks: int,
    *,
    require_both_sectors: bool,
) -> tuple[Fraction | None, int, Fraction, int, int]:
    """Verify live CNOT2 and memory cluster_cert registries, enforcing X+Z sector coverage for UHR schemes."""
    from ftqc.registry import verify_registry_cluster_term

    if p == 0:
        return None, cnot2_default_ticks, Fraction(0, 1), _pos_int(qf.get("mem_ticks", max(1, cnot2_default_ticks - 1)), f"{rkind}.mem_ticks"), 0

    cnot2_ids: list[tuple[str, str | None, str | None]] = []
    if qf.get("cnot2_registry_id"):
        cnot2_ids.append((str(qf["cnot2_registry_id"]), qf.get("cnot2_registry_sha256"), qf.get("cnot2_sector")))
    if qf.get("cnot2_registry_id_z"):
        cnot2_ids.append((str(qf["cnot2_registry_id_z"]), qf.get("cnot2_registry_sha256_z"), "Z"))
    if qf.get("cnot2_registry_id_x"):
        cnot2_ids.append((str(qf["cnot2_registry_id_x"]), qf.get("cnot2_registry_sha256_x"), "X"))
    if not cnot2_ids:
        raise ValueError(
            f"NAIVE-2X-CNOT-FORBIDDEN: {rkind} ({qscheme}) requires registered cnot2_registry_id(_z/_x)"
        )

    cnot2_ler = Fraction(0, 1)
    cnot2_ticks = 0
    blk_n_reg = 0
    seen_cnot2_secs: set[str] = set()
    for rid, rsha, sec_hint in cnot2_ids:
        vcr = verify_registry_cluster_term(
            {"registry_id": rid, "registry_sha256": rsha},
            physical_p=p,
            noise_model=noise_model,
            decoder_cfg=dec_cfg,
            pinned_noise_rates=pinned_noise_rates,
        )
        v_code = str(vcr.get("code") or "")
        if require_both_sectors and not v_code:
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: {rid!r} missing code metadata for {bcode!r}")
        if v_code and v_code.lower() != bcode.lower():
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode!r} != {v_code!r}")
        if require_both_sectors and str(vcr.get("circuit_kind", "")) == "memory":
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: cnot2 slot {rid!r} points to circuit_kind='memory'")
        if int(vcr["r_cert"]) < 1:
            raise ValueError(f"INSUFFICIENT-CIRCUIT-TCL: 2-block CNOT {rid!r} has t_cl={vcr['r_cert']} < 1")
        sec = str(vcr.get("sector") or "").upper() if require_both_sectors else str(vcr.get("sector") or sec_hint or "Z").upper()
        if require_both_sectors:
            if sec not in ("X", "Z"):
                raise ValueError(f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) cnot2 {rid!r} requires explicit X/Z sector, got {sec!r}")
            seen_cnot2_secs.add(sec)
        elif sec in ("XZ", "ALL"):
            seen_cnot2_secs.update(("X", "Z"))
        else:
            seen_cnot2_secs.add(sec)
        cnot2_ler += vcr["ler_exact"]
        cnot2_ticks = max(cnot2_ticks, int(vcr.get("window_ticks", 21)))
        if int(vcr.get("physical_qubits_per_block", 0)) > 0:
            blk_n_reg = max(blk_n_reg, int(vcr["physical_qubits_per_block"]))
    if require_both_sectors and not {"X", "Z"}.issubset(seen_cnot2_secs):
        raise ValueError(
            f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) cnot2 must cover both X and Z sectors, got {sorted(seen_cnot2_secs)}"
        )

    mem_ids: list[tuple[str, str | None, str | None]] = []
    if qf.get("mem_registry_id_z"):
        mem_ids.append((str(qf["mem_registry_id_z"]), qf.get("mem_registry_sha256_z"), "Z"))
    if qf.get("mem_registry_id_x"):
        mem_ids.append((str(qf["mem_registry_id_x"]), qf.get("mem_registry_sha256_x"), "X"))
    if not mem_ids and qf.get("mem_registry_id"):
        mem_ids.append((str(qf["mem_registry_id"]), qf.get("mem_registry_sha256"), qf.get("mem_sector")))
    if not mem_ids:
        raise ValueError(f"CLUSTER-UNVERIFIED: {rkind} requires mem_registry_id(_z/_x)")

    mem_ler = Fraction(0, 1)
    mem_ticks = 0
    seen_mem_secs: set[str] = set()
    for rid, rsha, sec_hint in mem_ids:
        vm = verify_registry_cluster_term(
            {"registry_id": rid, "registry_sha256": rsha},
            physical_p=p,
            noise_model=noise_model,
            decoder_cfg=dec_cfg,
            pinned_noise_rates=pinned_noise_rates,
        )
        v_mcode = str(vm.get("code") or "")
        if require_both_sectors and not v_mcode:
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: mem slot {rid!r} missing code metadata for {bcode!r}")
        if v_mcode and v_mcode.lower() != bcode.lower():
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: factory code {bcode!r} != {v_mcode!r}")
        if int(vm["r_cert"]) < 1:
            raise ValueError(f"INSUFFICIENT-CIRCUIT-TCL: memory term {rid!r} has t_cl={vm['r_cert']} < 1")
        sec = str(vm.get("sector") or "").upper() if require_both_sectors else str(vm.get("sector") or sec_hint or "Z").upper()
        if require_both_sectors:
            if sec not in ("X", "Z"):
                raise ValueError(f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) mem {rid!r} requires explicit X/Z sector, got {sec!r}")
            seen_mem_secs.add(sec)
        elif sec in ("XZ", "ALL"):
            seen_mem_secs.update(("X", "Z"))
        else:
            seen_mem_secs.add(sec)
        mem_ler += vm["ler_exact"]
        mem_ticks = max(mem_ticks, int(vm.get("window_ticks", 20)))
    if require_both_sectors and not {"X", "Z"}.issubset(seen_mem_secs):
        raise ValueError(
            f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) mem must cover both X and Z sectors, got {sorted(seen_mem_secs)}"
        )

    return cnot2_ler, cnot2_ticks, mem_ler, mem_ticks, blk_n_reg


def _certify_v4_qldpc_factory_slot(
    qscheme: str,
    qf: dict,
    rkind: str,
    p: Fraction,
    noise_model: str,
    dec_noise: str,
    dec_cfg: Any,
    sched_info: dict,
    ncnt: int,
    closed_box: bool,
    pinned_noise_rates: dict[str, Fraction] | None,
) -> tuple[Fraction, dict]:
    """Certify Tracks F1, F2, F3 & UHR G1-G3 legitimate qLDPC factories inside `ftqc_algo_cert-4`."""
    from ftqc.registry import verify_registry_bound, verify_registry_cluster_term
    from ftqc_codes import codes as fcodes, gf2 as fgf2
    from .qldpc_magic_factories import (
        SURFACE_ROUND_FACTORY_SCHEMES,
        certify_qldpc_3d_tricycle_factory,
        certify_qldpc_transversal_cnot_distill,
    )
    from ftqc_decoders.two_block_cnot import build_two_block_transversal_cnot_circuit
    from .surface_magic_factory import assert_no_pooled_retry_boxes

    matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
    if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
        raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")
    assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")

    if qscheme in ("qldpc-transversal-cnot-distill", "qldpc-triorth-ag-ccz", "uhr-transversal-cnot-distill"):
        from ftqc_codes.uhr_css import load_uhr_css_code

        bcode = str(qf["code"])
        c_obj = load_uhr_css_code(bcode)
        s0_spec = qf.get("stage0_seed")
        if qscheme == "uhr-transversal-cnot-distill" and isinstance(s0_spec, dict) and s0_spec.get("mode") == "uhr_convolved_injection":
            s0_code = str(s0_spec.get("code", ""))
            if not s0_code or s0_code.lower() != bcode.lower():
                raise ValueError(f"STAGE0-CODE-MISMATCH: factory code {bcode!r} != stage0_seed.code {s0_code!r}")
        blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
        blk_n = _pos_int(qf.get("physical_qubits_per_block", c_obj.n + len(c_obj.hx) + len(c_obj.hz)), f"{rkind}.physical_qubits_per_block")
        sched_name = str(qf.get("schedule", "group_lp"))
        cnot2_def_ticks = 21
        if p == 0:
            _, cnot2_def_ticks = build_two_block_transversal_cnot_circuit(c_obj, rounds=2, basis="Z", schedule=sched_name)
        cnot2_ler, cnot2_ticks, mem_ler, mem_ticks, blk_n_reg = _verify_cnot2_and_mem_uhr_registries(
            qscheme,
            qf,
            rkind,
            bcode,
            p,
            noise_model,
            dec_cfg,
            pinned_noise_rates,
            cnot2_def_ticks,
            require_both_sectors=(qscheme == "uhr-transversal-cnot-distill"),
        )
        blk_n = max(blk_n, blk_n_reg)
        spec_in = dict(qf)
        spec_in["scheme"] = qscheme
        spec_in["physical_p"] = f"{p.numerator}/{p.denominator}"
        spec_in["noise"] = dec_noise
        der = certify_qldpc_transversal_cnot_distill(
            spec_in,
            cnot2_ler_exact=cnot2_ler,
            mem_ler_exact=mem_ler,
            block_n=blk_n,
            block_k=blk_k,
            cnot2_ticks=cnot2_ticks,
            mem_ticks=mem_ticks,
            strict=True,
        )
    elif qscheme == "uhr-two-tier-rs-ccz":
        from ftqc_uhr_gadgets.two_tier_uhr_factory import certify_uhr_two_tier_rs_ccz_factory

        from ftqc_codes.uhr_css import load_uhr_css_code

        bcode = str(qf["code"])
        c_obj = load_uhr_css_code(bcode)
        blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
        blk_n = _pos_int(qf.get("physical_qubits_per_block", c_obj.n + len(c_obj.hx) + len(c_obj.hz)), f"{rkind}.physical_qubits_per_block")
        outer_code = qf.get("outer_code")
        if not isinstance(outer_code, dict):
            raise ValueError(f"{rkind} (uhr-two-tier-rs-ccz) requires outer_code {{n_outer, d_outer}}")
        sched_name = str(qf.get("schedule", "group_lp_uhr"))
        cnot2_def_ticks = 21
        if p == 0:
            _, cnot2_def_ticks = build_two_block_transversal_cnot_circuit(c_obj, rounds=2, basis="Z", schedule=sched_name)
        cnot2_ler, cnot2_ticks, mem_ler, mem_ticks, blk_n_reg = _verify_cnot2_and_mem_uhr_registries(
            qscheme,
            qf,
            rkind,
            bcode,
            p,
            noise_model,
            dec_cfg,
            pinned_noise_rates,
            cnot2_def_ticks,
            require_both_sectors=True,
        )
        blk_n = max(blk_n, blk_n_reg)
        spec_in = dict(qf)
        if str(spec_in.get("delivery_mode", "")) != "unpack_to_inner_uhr":
            raise ValueError(
                "INVALID-UHR-DELIVERY-MODE: windowed-cluster-cert requires delivery_mode='unpack_to_inner_uhr' (unconcatenated consumer block)"
            )
        in_out_per_batch = None
        if p == 0:
            p_in_ccz = Fraction(0, 1)
            cnot2_err_use = Fraction(0, 1)
        elif isinstance(qf.get("inner_factory"), dict):
            infac = qf["inner_factory"]
            insch = str(infac.get("scheme", ""))
            if insch in ("two-tier-rs-ccz", "uhr-two-tier-rs-ccz"):
                raise ValueError(f"RECURSIVE-TWO-TIER-FACTORY: inner_factory cannot use {insch!r}")
            if insch in SURFACE_ROUND_FACTORY_SCHEMES:
                _ie_tot, ires = _certify_surface_in_qldpc_slot(
                    insch, infac, f"{rkind}.inner_factory", p, dec_noise, {"factories": []}, 1, False, strict_v4=True
                )
            else:
                _ie_tot, ires = _certify_v4_qldpc_factory_slot(
                    insch, infac, f"{rkind}.inner_factory", p, noise_model, dec_noise, dec_cfg, {"factories": []}, 1, False, pinned_noise_rates
                )
            p_in_ccz = _nonneg_rat(ires.get("output_error_exact", ires.get("output_error_upper", "1")), f"{rkind}.inner_factory.output_error")
            in_q = int(ires.get("unit_qubits", 0))
            in_t = int(ires.get("unit_ticks", 0))
            if in_q <= 0 or in_t <= 0:
                raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: {rkind}.inner_factory missing unit_qubits/unit_ticks")
            spec_in["inner_factory_unit_qubits"] = max(int(qf.get("inner_factory_unit_qubits", 0)), in_q)
            spec_in["inner_factory_unit_ticks"] = max(int(qf.get("inner_factory_unit_ticks", 0)), in_t)
            if "outputs_per_batch" in ires:
                in_out_per_batch = _pos_int(int(ires["outputs_per_batch"]), f"{rkind}.inner_factory.outputs_per_batch")
            cnot2_err_use = Fraction(0, 1) if cnot2_ler is None else cnot2_ler
        elif isinstance(qf.get("inner_ccz_registry_id"), str) and qf["inner_ccz_registry_id"]:
            _ie, ipay, _isha = verify_registry_bound(
                kind="magic_factory",
                reg_id=str(qf["inner_ccz_registry_id"]),
                expected_sha256=qf.get("inner_ccz_registry_sha256"),
            )
            ires = ipay.get("result", ipay)
            p_in_ccz = _nonneg_rat(ires.get("output_error_exact", ires.get("output_error_upper", "1")), f"{rkind}.inner_ccz_registry.output_error")
            in_q = int(ires.get("unit_qubits", 0))
            in_t = int(ires.get("unit_ticks", 0))
            if str(ires.get("mode", "")).startswith("surface-") and "unit_rounds" not in ires:
                in_t = 6 * in_t
            if in_q <= 0 or in_t <= 0:
                raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: registry[{qf['inner_ccz_registry_id']}] missing positive unit_qubits/unit_ticks")
            spec_in["inner_factory_unit_qubits"] = max(int(qf.get("inner_factory_unit_qubits", 0)), in_q)
            spec_in["inner_factory_unit_ticks"] = max(int(qf.get("inner_factory_unit_ticks", 0)), in_t)
            if "outputs_per_batch" in ires:
                in_out_per_batch = _pos_int(int(ires["outputs_per_batch"]), f"{rkind}.inner.outputs_per_batch")
            cnot2_err_use = Fraction(0, 1) if cnot2_ler is None else cnot2_ler
        else:
            raise ValueError(
                f"UNVERIFIED-TIER1-SEED: {rkind} ({qscheme}) requires live inner_factory or inner_ccz_registry_id"
            )
        der = certify_uhr_two_tier_rs_ccz_factory(
            spec_in,
            p_in_ccz,
            cnot2_err_use,
            outer_code={"n_outer": int(outer_code["n_outer"]), "d_outer": int(outer_code["d_outer"])},
            k_in=blk_k,
            p_mem_blk=mem_ler,
            phys_q_per_blk=blk_n,
            t_tcx=cnot2_ticks,
            t_mem=mem_ticks,
            inner_outputs_per_batch=in_out_per_batch,
            strict=True,
        )
    elif qscheme == "uhr-native-ccz":
        from ftqc_uhr_gadgets.girth_and_ccz_codes import certify_uhr_native_ccz_factory

        bq = _nonneg_int(qf.get("bridge_qubits", 0), f"{rkind}.bridge_qubits")
        bt = _nonneg_int(qf.get("bridge_ticks", 0), f"{rkind}.bridge_ticks")
        if p == 0:
            wx = Fraction(0, 1)
            wz = Fraction(0, 1)
            tcl_x = 1
            tcl_z = 1
            wt_x = _pos_int(qf.get("window_ticks_x", 20), f"{rkind}.window_ticks_x")
            wt_z = _pos_int(qf.get("window_ticks_z", 20), f"{rkind}.window_ticks_z")
            b_ler = Fraction(0, 1)
        else:
            vx = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_x", "")), "registry_sha256": qf.get("window_registry_sha256_x")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            vz = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_z", "")), "registry_sha256": qf.get("window_registry_sha256_z")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            fkind_g3 = str(qf.get("factory_kind", "gprw_64_6_4_css"))
            exp_codes_g3 = (
                {"gprw_64_6_4_css", "gprw_64_6_4_2ccz"}
                if fkind_g3 == "gprw_64_6_4_css" and not qf.get("code")
                else {str(qf.get("code", "")).lower()}
            )
            vx_code = str(vx.get("code") or "").lower()
            vz_code = str(vz.get("code") or "").lower()
            if not vx_code or not vz_code or (exp_codes_g3 != {""} and (vx_code not in exp_codes_g3 or vz_code not in exp_codes_g3)):
                raise ValueError(
                    f"REGISTRY-PARAM-MISMATCH: uhr-native-ccz expected code in {sorted(exp_codes_g3)}, got ({vx.get('code')!r}, {vz.get('code')!r})"
                )
            if vx_code != vz_code:
                raise ValueError(
                    f"REGISTRY-PARAM-MISMATCH: uhr-native-ccz X/Z codes differ ({vx.get('code')!r} vs {vz.get('code')!r})"
                )
            sx = str(vx.get("sector") or "").upper()
            sz = str(vz.get("sector") or "").upper()
            if sx != "X" or sz != "Z":
                raise ValueError(f"MISSING-SECTOR-REGISTRY: {rkind} ({qscheme}) requires explicit X and Z sectors, got ({sx!r}, {sz!r})")
            wx, wz = vx["ler_exact"], vz["ler_exact"]
            tcl_x, tcl_z = int(vx["r_cert"]), int(vz["r_cert"])
            wt_x = int(vx.get("window_ticks", qf.get("window_ticks_x", 20)))
            wt_z = int(vz.get("window_ticks", qf.get("window_ticks_z", 20)))
            if qf.get("bridge_registry_id"):
                vb = verify_registry_cluster_term(
                    {"registry_id": str(qf["bridge_registry_id"]), "registry_sha256": qf.get("bridge_registry_sha256")},
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=pinned_noise_rates,
                )
                b_ler = vb["ler_exact"]
            elif bq > 0:
                raise ValueError(f"UNCOSTED-BRIDGE-ERROR: {rkind} ({qscheme}) with bridge_qubits={bq} requires bridge_registry_id")
            else:
                b_ler = Fraction(0, 1)
        spec_in = dict(qf)
        spec_in["physical_p"] = f"{p.numerator}/{p.denominator}"
        spec_in["noise"] = dec_noise
        if p > 0:
            reg_pb = max(int(vx.get("physical_qubits_per_block", 0)), int(vz.get("physical_qubits_per_block", 0)))
            if reg_pb > 0:
                spec_in["physical_qubits_per_block"] = max(int(qf.get("physical_qubits_per_block", 0)), reg_pb)
        der = certify_uhr_native_ccz_factory(
            spec_in,
            window_ler_x=wx,
            window_ler_z=wz,
            t_cl_x=tcl_x,
            t_cl_z=tcl_z,
            window_ticks_x=wt_x,
            window_ticks_z=wt_z,
            bridge_ler_exact=b_ler,
            bridge_qubits=bq,
            bridge_ticks=bt,
            strict=True,
        )
    elif qscheme == "qldpc-3d-tricycle-ccz":
        fkind = str(qf.get("factory_kind", "tricycle_3d"))
        if p == 0:
            wx = Fraction(0, 1)
            wz = Fraction(0, 1)
            tcl_x = 1
            tcl_z = 1
            wt_x = _pos_int(qf.get("window_ticks_x", 44), f"{rkind}.window_ticks_x")
            wt_z = _pos_int(qf.get("window_ticks_z", 32), f"{rkind}.window_ticks_z")
            b_ler = Fraction(0, 1)
        else:
            vx = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_x", "")), "registry_sha256": qf.get("window_registry_sha256_x")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            vz = verify_registry_cluster_term(
                {"registry_id": str(qf.get("window_registry_id_z", "")), "registry_sha256": qf.get("window_registry_sha256_z")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=pinned_noise_rates,
            )
            wx, wz = vx["ler_exact"], vz["ler_exact"]
            tcl_x, tcl_z = int(vx["r_cert"]), int(vz["r_cert"])
            wt_x, wt_z = int(vx.get("window_ticks", 44)), int(vz.get("window_ticks", 32))
            if qf.get("bridge_registry_id"):
                vb = verify_registry_cluster_term(
                    {"registry_id": str(qf["bridge_registry_id"]), "registry_sha256": qf.get("bridge_registry_sha256")},
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=pinned_noise_rates,
                )
                b_ler = vb["ler_exact"]
            else:
                b_ler = _nonneg_rat(qf.get("bridge_error_exact", "0"), f"{rkind}.bridge_error_exact")
        spec_in = dict(qf)
        spec_in["physical_p"] = f"{p.numerator}/{p.denominator}"
        spec_in["noise"] = dec_noise
        der = certify_qldpc_3d_tricycle_factory(
            spec_in,
            window_ler_x=wx,
            window_ler_z=wz,
            t_cl_x=tcl_x,
            t_cl_z=tcl_z,
            window_ticks_x=wt_x,
            window_ticks_z=wt_z,
            bridge_ler_exact=b_ler,
            bridge_qubits=_nonneg_int(qf.get("bridge_qubits", 0), f"{rkind}.bridge_qubits"),
            bridge_ticks=_nonneg_int(qf.get("bridge_ticks", 0), f"{rkind}.bridge_ticks"),
            strict=True,
        )
    else:
        raise ValueError(f"Unknown v4 qLDPC factory scheme {qscheme!r}")

    m_unit = Fraction(der["output_error_exact"])
    out_per = int(der["outputs_per_batch"])
    for fb in matching_boxes:
        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der['accept_prob_lower']}")
        if (
            int(fb["unit_qubits"]) < int(der["unit_qubits"])
            or int(fb["unit_ticks"]) < int(der["unit_ticks"])
            or int(fb.get("outputs_per_delivery", 1)) != out_per
        ):
            raise ValueError(
                f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}, out={fb.get('outputs_per_delivery', 1)}) "
                f"vs derived ({der['unit_qubits']}x{der['unit_ticks']}, out={out_per})"
            )
        if not bool(fb.get("batch_correlated", False)):
            raise ValueError(f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must set batch_correlated=True")

    n_batches = sum(int(fb["deliveries"]) for fb in matching_boxes) if matching_boxes else ((ncnt + out_per - 1) // out_per)
    der_out = _sanitize_factory_receipt_dict(der)
    if "output_error_exact" in der_out or "output_error_upper" in der_out:
        der_out["output_error_upper"] = _rat_up_str(der_out.get("output_error_exact", der_out["output_error_upper"]))
    if "accept_prob_lower_exact" in der_out or "accept_prob_lower" in der_out:
        der_out["accept_prob_lower"] = _rat_down_str(der_out.get("accept_prob_lower_exact", der_out["accept_prob_lower"]))
    return n_batches * m_unit, der_out


_CACHE_RECORDS: list[dict] = []
