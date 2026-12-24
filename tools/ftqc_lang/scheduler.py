"""Verified spacetime box & timer synthesizer / checker for FTQL (zero floats, zero ast.Div)."""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from .placed_factory import verify_placed_factory_netlist
from .units import ceil_div, exact_fraction, exact_nonneg_int, exact_pos_int, raise_refusal


def _boxes_overlap_2d(a: dict[str, Any], b: dict[str, Any]) -> bool:
    return not (
        int(a["q_end"]) <= int(b["q_start"])
        or int(b["q_end"]) <= int(a["q_start"])
        or int(a["t_end"]) <= int(b["t_start"])
        or int(b["t_end"]) <= int(a["t_start"])
    )


def _rect_covered_by_data_boxes(
    q0: int, q1: int, t0: int, t1: int, cover_boxes: list[dict[str, Any]]
) -> None:
    """Verify 2D interval [q0, q1) x [t0, t1) is completely covered by active/idle boxes."""
    q_cuts = sorted({q0, q1} | {int(b["q_start"]) for b in cover_boxes if q0 < int(b["q_start"]) < q1} | {int(b["q_end"]) for b in cover_boxes if q0 < int(b["q_end"]) < q1})
    t_cuts = sorted({t0, t1} | {int(b["t_start"]) for b in cover_boxes if t0 < int(b["t_start"]) < t1} | {int(b["t_end"]) for b in cover_boxes if t0 < int(b["t_end"]) < t1})
    for qi in range(len(q_cuts) - 1):
        qa, qb = q_cuts[qi], q_cuts[qi + 1]
        for ti in range(len(t_cuts) - 1):
            ta, tb = t_cuts[ti], t_cuts[ti + 1]
            ok = any(
                int(b["q_start"]) <= qa and qb <= int(b["q_end"]) and int(b["t_start"]) <= ta and tb <= int(b["t_end"])
                for b in cover_boxes
            )
            if not ok:
                raise ValueError(
                    f"MISSING-LIVE-IDLE: live interval slice qubits [{qa},{qb}) x ticks [{ta},{tb}) lacks active or idle box coverage"
                )


def _verify_factory_prod_spec(
    prod: dict[str, Any],
    q_span: int,
    t_span: int,
    label: str,
    clock_unit: str | None,
    fdecl: dict[str, Any] | None = None,
) -> None:
    retry_mode = str(prod.get("retry_mode", "parallel"))
    unit_q = exact_pos_int(prod["unit_qubits"], f"{label}.unit_qubits")
    unit_t = exact_pos_int(prod["unit_ticks"], f"{label}.unit_ticks")
    deliveries = exact_pos_int(prod.get("deliveries", 1), f"{label}.deliveries")
    retry_cap = exact_pos_int(prod.get("retry_cap", 1), f"{label}.retry_cap")
    out_per = exact_pos_int(prod.get("outputs_per_delivery", 1), f"{label}.outputs_per_delivery")
    if out_per > 1 and not bool(prod.get("batch_correlated", False)):
        raise_refusal(
            "BATCH-CORRELATED-REQUIRED",
            f"BATCH-CORRELATED-REQUIRED: {label} outputs_per_delivery={out_per} > 1 requires batch_correlated=True",
            explanation={"code": "BATCH-CORRELATED-REQUIRED", "entity": label, "outputs_per_delivery": out_per},
        )
    p_acc = exact_fraction(prod["accept_prob_lower"], f"{label}.accept_prob_lower")
    if not (0 < p_acc <= 1):
        raise ValueError(f"INVALID-FACTORY: {label}.accept_prob_lower must be in (0, 1]")
    if clock_unit == "physical_ticks" and prod.get("factory_clock_unit") == "surface_rounds_unconverted":
        raise_refusal(
            "MIXED-CLOCK-FACTORY-UNIT",
            f"MIXED-CLOCK-FACTORY-UNIT: {label} marks factory_clock_unit='surface_rounds_unconverted'",
            explanation={"code": "MIXED-CLOCK-FACTORY-UNIT", "entity": label, "clock_unit": clock_unit},
        )
    if retry_mode == "parallel":
        req_q = deliveries * retry_cap * unit_q
        if q_span < req_q or t_span < unit_t:
            raise_refusal(
                "FACTORY-FOOTPRINT-MISMATCH",
                f"FACTORY-FOOTPRINT-MISMATCH: {label} ({q_span}x{t_span}) too small for parallel retry_cap={retry_cap}",
                explanation={
                    "code": "FACTORY-FOOTPRINT-MISMATCH",
                    "entity": label,
                    "actual_qubits": q_span,
                    "required_qubits": req_q,
                    "actual_ticks": t_span,
                    "required_ticks": unit_t,
                },
            )
    elif retry_mode == "sequential":
        req_t = deliveries * retry_cap * unit_t
        if q_span < unit_q or t_span < req_t:
            raise_refusal(
                "FACTORY-FOOTPRINT-MISMATCH",
                f"FACTORY-FOOTPRINT-MISMATCH: {label} ({q_span}x{t_span}) too small for sequential retry_cap={retry_cap}",
                explanation={
                    "code": "FACTORY-FOOTPRINT-MISMATCH",
                    "entity": label,
                    "actual_qubits": q_span,
                    "required_qubits": unit_q,
                    "actual_ticks": t_span,
                    "required_ticks": req_t,
                },
            )
    elif retry_mode == "pooled":
        pool_size = exact_pos_int(prod["pool_size"], f"{label}.pool_size")
        if pool_size < deliveries:
            raise ValueError(f"INVALID-POOL-CONFIG: {label} pool_size={pool_size} < deliveries={deliveries}")
        pool_mux = exact_pos_int(prod["pool_mux_qubits"], f"{label}.pool_mux_qubits")
        pool_drain = exact_pos_int(prod["pool_drain_ticks"], f"{label}.pool_drain_ticks")
        corr_d = exact_pos_int(prod["corridor_distance"], f"{label}.corridor_distance")
        corr_w = exact_pos_int(prod.get("corr_width", 1), f"{label}.corr_width")
        corr_l = exact_pos_int(prod.get("corr_length", 1), f"{label}.corr_length")
        if corr_d < 3 or corr_d % 2 == 0:
            raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: {label}.corridor_distance must be odd >= 3, got {corr_d}")
        k_out = exact_pos_int(prod.get("output_patches_per_delivery", out_per), f"{label}.output_patches_per_delivery")
        if k_out < out_per:
            raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: {label} output_patches_per_delivery < outputs_per_delivery")
        min_mux = corr_w * corr_l * (2 * corr_d * corr_d)
        if pool_mux < min_mux:
            raise ValueError(f"POOL-CORRIDOR-UNDERALLOCATED: {label} pool_mux_qubits={pool_mux} < min_mux={min_mux}")
        is_surf_corr = (
            bool(prod.get("_scale_drain_6x", False))
            or bool(prod.get("surface_round_corridor", False))
            or (fdecl is not None and str(fdecl.get("kind", "")) in ("surface_factory", "borrowed_id_factory"))
        )
        kappa_mult = 6 if (clock_unit == "physical_ticks" and is_surf_corr) else 1
        min_drain = kappa_mult * ceil_div(deliveries * k_out, corr_w) * corr_d
        if pool_drain < min_drain:
            raise ValueError(f"POOL-DRAIN-UNDERALLOCATED: {label} pool_drain_ticks={pool_drain} < min_drain={min_drain}")
        if q_span < pool_size * unit_q + pool_mux or t_span < unit_t + pool_drain:
            raise ValueError(
                f"POOL-FOOTPRINT-TOO-SMALL: {label} ({q_span}x{t_span}) < ({pool_size * unit_q + pool_mux}x{unit_t + pool_drain})"
            )
    else:
        raise ValueError(f"INVALID-FACTORY: {label} retry_mode must be parallel, sequential, or pooled")


def _factory_box_dims(prod: dict[str, Any], *, clock_unit: str | None) -> tuple[int, int]:
    """Compute minimal valid (q_span, t_span) for a declarative factory prod descriptor."""
    rmode = str(prod.get("retry_mode", "parallel"))
    uq = exact_pos_int(prod["unit_qubits"], "factory.unit_qubits")
    ut = exact_pos_int(prod["unit_ticks"], "factory.unit_ticks")
    deliv = exact_pos_int(prod.get("deliveries", 1), "factory.deliveries")
    rcap = exact_pos_int(prod.get("retry_cap", 1), "factory.retry_cap")
    if rmode == "parallel":
        return deliv * rcap * uq, ut
    if rmode == "sequential":
        return uq, deliv * rcap * ut
    if rmode == "pooled":
        psize = exact_pos_int(prod["pool_size"], "factory.pool_size")
        pmux = exact_pos_int(prod["pool_mux_qubits"], "factory.pool_mux_qubits")
        pdrain = exact_pos_int(prod["pool_drain_ticks"], "factory.pool_drain_ticks")
        return psize * uq + pmux, ut + pdrain
    raise ValueError(f"INVALID-FACTORY: unknown retry_mode {rmode!r}")


def _pick_field(prim: dict[str, Any], fallback: dict[str, Any], key: str, default: Any = None) -> Any:
    val = prim.get(key)
    if val is not None and val != "auto":
        return val
    fval = fallback.get(key)
    if fval is not None and fval != "auto":
        return fval
    return default


def _build_pooled_prod(pool_cfg: dict[str, Any], fac_lookup: dict[str, dict[str, Any]]) -> dict[str, Any]:
    rkind = str(pool_cfg["resource"])
    fdecl = fac_lookup.get(rkind, {})
    unit_q = exact_pos_int(_pick_field(pool_cfg, fdecl, "unit_qubits", 0), f"pool({rkind}).unit_qubits")
    unit_t = exact_pos_int(_pick_field(pool_cfg, fdecl, "unit_ticks", 0), f"pool({rkind}).unit_ticks")
    p_acc = str(_pick_field(pool_cfg, fdecl, "accept_prob_lower", "1"))
    out_per = exact_pos_int(_pick_field(pool_cfg, fdecl, "outputs_per_delivery", 1), f"pool({rkind}).outputs_per_delivery")
    deliv = exact_pos_int(_pick_field(pool_cfg, {}, "deliveries", 1), f"pool({rkind}).deliveries")
    corr_d = exact_pos_int(pool_cfg["corridor_distance"], f"pool({rkind}).corridor_distance")
    corr_w = exact_pos_int(_pick_field(pool_cfg, {}, "corr_width", 1), f"pool({rkind}).corr_width")
    corr_l = exact_pos_int(_pick_field(pool_cfg, {}, "corr_length", 1), f"pool({rkind}).corr_length")
    k_out = exact_pos_int(
        _pick_field(pool_cfg, fdecl, "output_patches_per_delivery", out_per),
        f"pool({rkind}).output_patches_per_delivery",
    )
    pool_size = exact_pos_int(pool_cfg["pool_size"], f"pool({rkind}).pool_size")
    pool_mux = exact_pos_int(
        _pick_field(pool_cfg, {}, "pool_mux_qubits", corr_w * corr_l * (2 * corr_d * corr_d)),
        f"pool({rkind}).pool_mux_qubits",
    )
    scale_6x = (fdecl.get("kind") == "surface_factory") or bool(pool_cfg.get("surface_round_corridor", False))
    min_drain_phys = (6 if scale_6x else 1) * ceil_div(deliv * k_out, corr_w) * corr_d
    pool_drain = exact_pos_int(
        _pick_field(pool_cfg, {}, "pool_drain_ticks", min_drain_phys),
        f"pool({rkind}).pool_drain_ticks",
    )
    prod = {
        "kind": rkind,
        "outputs_per_delivery": out_per,
        "deliveries": deliv,
        "accept_prob_lower": p_acc,
        "account_rejection": bool(pool_cfg.get("account_rejection", True)),
        "batch_correlated": bool(_pick_field(pool_cfg, fdecl, "batch_correlated", out_per > 1)),
        "retry_mode": "pooled",
        "retry_cap": exact_pos_int(_pick_field(pool_cfg, fdecl, "retry_cap", 1), f"pool({rkind}).retry_cap"),
        "unit_qubits": unit_q,
        "unit_ticks": unit_t,
        "pool_size": pool_size,
        "pool_mux_qubits": pool_mux,
        "pool_drain_ticks": pool_drain,
        "corridor_distance": corr_d,
        "corr_width": corr_w,
        "corr_length": corr_l,
        "output_patches_per_delivery": k_out,
    }
    if bool(pool_cfg.get("surface_round_corridor", False)):
        prod["surface_round_corridor"] = True
    if fdecl.get("decoupling_registry_id"):
        prod["decoupling_registry_id"] = fdecl["decoupling_registry_id"]
    return prod


def _synthesize_waves_schedule(
    sched_cfg: dict[str, Any],
    fac_lookup: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    clock_unit = sched_cfg["clock_unit"]
    q_data_core = exact_pos_int(sched_cfg["data_qubits"], "schedule.data_qubits")
    q_bridge = exact_nonneg_int(sched_cfg.get("bridge_qubits", 0), "schedule.bridge_qubits")
    q_pipe = exact_nonneg_int(sched_cfg.get("pipeline_buffer_qubits", 0), "schedule.pipeline_buffer_qubits")
    q_data_span = q_data_core + q_bridge + q_pipe
    warmup_t = exact_nonneg_int(sched_cfg.get("warmup_ticks", 0), "schedule.warmup_ticks")
    tail_t = exact_nonneg_int(sched_cfg.get("tail_ticks", 0), "schedule.tail_ticks")
    waves = sched_cfg.get("waves", [])
    if not waves:
        raise ValueError("INVALID-SCHEDULE: schedule_waves requires non-empty waves list")

    boxes: list[dict[str, Any]] = []
    max_fac_q = 0
    wave_plans: list[dict[str, Any]] = []
    for w_idx, w in enumerate(waves):
        act_t = exact_pos_int(w["active_ticks"], f"waves[{w_idx}].active_ticks")
        cons_raw = w.get("consumes", {})
        if isinstance(cons_raw, dict):
            cons_list = [{"kind": str(k), "count": exact_pos_int(v, f"waves[{w_idx}].consumes.{k}"), "batch_mode": str(w.get("batch_mode", "batch"))} for k, v in sorted(cons_raw.items()) if v]
        else:
            cons_list = list(cons_raw)
        facs_raw = list(w.get("factories", []))
        fac_items = []
        tot_fac_q = 0
        tot_fac_t = 0
        for f_idx, f_spec in enumerate(facs_raw):
            rmode = str(f_spec.get("retry_mode", "parallel"))
            if rmode == "pooled":
                prod = _build_pooled_prod(f_spec, fac_lookup)
            else:
                rkind = str(f_spec["resource"])
                fdecl = fac_lookup.get(rkind, {})
                unit_q = exact_pos_int(_pick_field(f_spec, fdecl, "unit_qubits", 0), f"waves[{w_idx}].fac[{f_idx}].unit_qubits")
                unit_t = exact_pos_int(_pick_field(f_spec, fdecl, "unit_ticks", 0), f"waves[{w_idx}].fac[{f_idx}].unit_ticks")
                out_per = exact_pos_int(_pick_field(f_spec, fdecl, "outputs_per_delivery", 1), "outputs_per_delivery")
                prod = {
                    "kind": rkind,
                    "outputs_per_delivery": out_per,
                    "deliveries": exact_pos_int(_pick_field(f_spec, {}, "deliveries", 1), "deliveries"),
                    "accept_prob_lower": str(_pick_field(f_spec, fdecl, "accept_prob_lower", "1")),
                    "account_rejection": bool(f_spec.get("account_rejection", True)),
                    "batch_correlated": bool(_pick_field(f_spec, fdecl, "batch_correlated", out_per > 1)),
                    "retry_mode": rmode,
                    "retry_cap": exact_pos_int(_pick_field(f_spec, fdecl, "retry_cap", 1), "retry_cap"),
                    "unit_qubits": unit_q,
                    "unit_ticks": unit_t,
                }
                oppd = _pick_field(f_spec, fdecl, "output_patches_per_delivery")
                if oppd is not None:
                    prod["output_patches_per_delivery"] = exact_pos_int(oppd, "output_patches_per_delivery")
                if fdecl.get("unit_rounds") is not None:
                    prod["unit_rounds"] = exact_pos_int(fdecl["unit_rounds"], "unit_rounds")
            dq, dt = _factory_box_dims(prod, clock_unit=clock_unit)
            dq = exact_pos_int(f_spec.get("q_span", dq), "factory.q_span")
            dt = exact_pos_int(f_spec.get("t_span", dt), "factory.t_span")
            if dq < _factory_box_dims(prod, clock_unit=clock_unit)[0] or dt < _factory_box_dims(prod, clock_unit=clock_unit)[1]:
                raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: wave {w_idx} factory {f_idx} shrunk below minimum footprint")
            fac_items.append((f_spec.get("name", f"fac_w{w_idx}_{f_idx}"), prod, dq, dt))
            tot_fac_q += dq
            tot_fac_t = max(tot_fac_t, dt)
        max_fac_q = max(max_fac_q, tot_fac_q)
        lead_t = exact_nonneg_int(w.get("factory_lead_ticks", tot_fac_t), f"waves[{w_idx}].factory_lead_ticks")
        if lead_t < tot_fac_t:
            raise ValueError(f"NON-CAUSAL-FACTORY-SUPPLY: wave {w_idx} factory_lead_ticks={lead_t} < factory dur={tot_fac_t}")
        wave_plans.append({"name": w.get("name", f"wave_{w_idx}"), "act_t": act_t, "lead_t": lead_t, "cons": cons_list, "facs": fac_items})

    q_peak = q_data_span + max_fac_q
    t_cur = 0
    if warmup_t > 0:
        boxes.append({
            "name": "data_warmup_idle",
            "kind": "idle",
            "q_start": 0,
            "q_end": q_data_span,
            "t_start": 0,
            "t_end": warmup_t,
            "locations": q_data_span * warmup_t,
        })
        t_cur = warmup_t

    for wp in wave_plans:
        t_wave_start = t_cur
        if wp["lead_t"] > 0:
            t_prep_end = t_wave_start + wp["lead_t"]
            boxes.append({
                "name": f"{wp['name']}_prep_idle",
                "kind": "idle",
                "q_start": 0,
                "q_end": q_data_span,
                "t_start": t_wave_start,
                "t_end": t_prep_end,
                "locations": q_data_span * wp["lead_t"],
            })
            qf_cur = q_data_span
            for fname, prod, dq, dt in wp["facs"]:
                t_fs = t_prep_end - dt
                boxes.append({
                    "name": fname,
                    "kind": "factory",
                    "q_start": qf_cur,
                    "q_end": qf_cur + dq,
                    "t_start": t_fs,
                    "t_end": t_prep_end,
                    "locations": dq * dt,
                    "produces": prod,
                })
                qf_cur += dq
            t_cur = t_prep_end
        t_act_end = t_cur + wp["act_t"]
        act_box: dict[str, Any] = {
            "name": f"{wp['name']}_active",
            "kind": "active",
            "q_start": 0,
            "q_end": q_data_span,
            "t_start": t_cur,
            "t_end": t_act_end,
            "locations": q_data_span * wp["act_t"],
        }
        if wp["cons"]:
            act_box["consumes"] = wp["cons"]
        boxes.append(act_box)
        t_cur = t_act_end

    if tail_t > 0:
        boxes.append({
            "name": "data_tail_idle",
            "kind": "idle",
            "q_start": 0,
            "q_end": q_data_span,
            "t_start": t_cur,
            "t_end": t_cur + tail_t,
            "locations": q_data_span * tail_t,
        })
        t_cur += tail_t

    out: dict[str, Any] = {
        "mode": "macro-boxes",
        "clock_unit": clock_unit,
        "Q_peak": q_peak,
        "D_ticks": t_cur,
        "boxes": boxes,
        "live_intervals": [[0, q_data_span, 0, t_cur, sched_cfg.get("live_label", "data")]],
    }
    if sched_cfg.get("reaction_latency_ticks", 0) > 0:
        out["reaction_latency"] = sched_cfg["reaction_latency_ticks"]
    if sched_cfg.get("grid") is not None:
        out["grid"] = sched_cfg["grid"]
    if sched_cfg.get("grid_floorplan") is not None:
        out["grid_floorplan"] = sched_cfg["grid_floorplan"]
    return out


def _synthesize_pooled_schedule(
    sched_cfg: dict[str, Any],
    fac_lookup: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    prod = _build_pooled_prod(sched_cfg["factory_pool"], fac_lookup)
    dq, dt = _factory_box_dims(prod, clock_unit=sched_cfg["clock_unit"])
    q_data = exact_pos_int(sched_cfg["data_qubits"], "data_qubits") + exact_nonneg_int(sched_cfg.get("bridge_qubits", 0), "bridge_qubits") + exact_nonneg_int(sched_cfg.get("pipeline_buffer_qubits", 0), "pipeline_buffer_qubits")
    warm = sched_cfg.get("warmup_ticks")
    t_warm = dt if warm is None else exact_pos_int(warm, "warmup_ticks")
    if t_warm < dt:
        raise ValueError(f"POOL-DRAIN-UNDERALLOCATED: warmup_ticks={t_warm} < unit_ticks+pool_drain_ticks={dt}")
    act_t = exact_pos_int(sched_cfg["active_ticks"], "active_ticks")
    d_ticks = t_warm + act_t
    q_peak = q_data + dq
    boxes = [
        {
            "name": "data_warmup_idle",
            "kind": "idle",
            "q_start": 0,
            "q_end": q_data,
            "t_start": 0,
            "t_end": t_warm,
            "locations": q_data * t_warm,
        },
        {
            "name": str(sched_cfg["factory_pool"].get("name", "pooled_fac_w0")),
            "kind": "factory",
            "q_start": q_data,
            "q_end": q_peak,
            "t_start": 0,
            "t_end": t_warm,
            "locations": dq * t_warm,
            "produces": prod,
        },
        {
            "name": "arith_active_w0",
            "kind": "active",
            "q_start": 0,
            "q_end": q_data,
            "t_start": t_warm,
            "t_end": d_ticks,
            "locations": q_data * act_t,
            "consumes": sched_cfg["consumes"],
        },
    ]
    out: dict[str, Any] = {
        "mode": "macro-boxes",
        "clock_unit": sched_cfg["clock_unit"],
        "Q_peak": q_peak,
        "D_ticks": d_ticks,
        "boxes": boxes,
        "live_intervals": [[0, q_data, 0, d_ticks, sched_cfg.get("live_label", "data")]],
    }
    if sched_cfg.get("grid") is not None:
        out["grid"] = sched_cfg["grid"]
    if sched_cfg.get("grid_floorplan") is not None:
        out["grid_floorplan"] = sched_cfg["grid_floorplan"]
    return out



def _synthesize_placed_factories_schedule(
    sched_cfg: dict[str, Any],
    fac_lookup: dict[str, dict[str, Any]],
    problem_meta: dict[str, Any] | None = None,
    *,
    strict: bool = False,
) -> dict[str, Any]:
    placed_map = dict(sched_cfg.get("placed_factories") or {})
    verified_pf: dict[str, dict[str, Any]] = {}
    eff_fac_lookup = dict(fac_lookup)

    pf_p = exact_fraction(problem_meta["p"], "problem.p") if (problem_meta and problem_meta.get("p") is not None) else None
    pf_nm = str(problem_meta["noise_model"]) if (problem_meta and problem_meta.get("noise_model")) else None
    prob_nr = (
        {k: exact_fraction(v, f"problem.noise_rates.{k}") for k, v in problem_meta["noise_rates"].items()}
        if (problem_meta and isinstance(problem_meta.get("noise_rates"), dict))
        else None
    )

    # Verify all netlists referenced via placed_factories or factory(kind='placed_factory')
    all_keys = set(placed_map.keys()) | {
        k for k, v in fac_lookup.items() if str(v.get("kind", "")) == "placed_factory"
    }
    import json as _json

    for rkind in sorted(all_keys):
        if rkind not in fac_lookup:
            raise ValueError(f"PLACED-FACTORY-INVALID: resource {rkind!r} missing from architecture factories")
        fdecl = dict(fac_lookup[rkind])
        if str(fdecl.get("kind", "")) != "placed_factory":
            raise ValueError(
                f"PLACED-FACTORY-INVALID: resource {rkind!r} has factory kind {fdecl.get('kind')!r}, expected 'placed_factory'"
            )
        raw_pm = placed_map.get(rkind)
        raw_fd = fdecl["params"].get("netlist") if isinstance(fdecl.get("params"), dict) else None
        if isinstance(raw_pm, dict) and isinstance(raw_fd, dict):
            if _json.dumps(raw_pm, sort_keys=True) != _json.dumps(raw_fd, sort_keys=True):
                raise ValueError(
                    f"PLACED-FACTORY-INVALID: placed_factories[{rkind!r}] netlist disagrees with architecture factory({rkind!r}).params.netlist"
                )
        raw_nl = raw_pm if raw_pm is not None else raw_fd
        if not isinstance(raw_nl, dict):
            raise ValueError(f"PLACED-FACTORY-INVALID: resource {rkind!r} lacks netlist dict")
        raw_fnr = fdecl.get("noise_rates")
        f_nr = (
            {k: exact_fraction(v, f"factory({rkind}).noise_rates.{k}") for k, v in raw_fnr.items()}
            if isinstance(raw_fnr, dict)
            else prob_nr
        )
        eff_p = max([pf_p] + list(f_nr.values())) if (pf_p is not None and f_nr) else pf_p
        pf_conn = str((problem_meta or {}).get("connectivity") or fdecl.get("connectivity") or "2D-Grid")
        pf_audit = verify_placed_factory_netlist(
            raw_nl,
            physical_p=eff_p,
            noise_model=pf_nm,
            noise_rates=f_nr,
            connectivity=pf_conn,
            require_certified_oracles=False,
            strict=strict,
        )
        verified_pf[rkind] = pf_audit
        n_del_out = int(pf_audit["deliveries"])
        k_out = int(pf_audit["outputs_per_delivery"])
        eff_fac_lookup[rkind] = {
            **fdecl,
            "resource": rkind,
            "unit_qubits": int(pf_audit["Q_fac"]),
            "unit_ticks": int(pf_audit["D_fac"]),
            "outputs_per_delivery": n_del_out * k_out,
            "output_patches_per_delivery": n_del_out * k_out,
            "accept_prob_lower": "1",
            "batch_correlated": (n_del_out * k_out > 1),
            "retry_mode": "parallel",
            "retry_cap": 1,
        }

    # Shallow-clone waves normalizing placed factory slots to outer bounding macro-box (1 delivery of n_del_out*k_out)
    cfg_waves = dict(sched_cfg)
    new_waves = []
    for w in sched_cfg.get("waves", []):
        nw = dict(w)
        nfacs = []
        max_dt_w = 0
        for fs in w.get("factories", []):
            nfs = dict(fs)
            rk = str(nfs["resource"])
            if rk in verified_pf:
                pf_q = int(verified_pf[rk]["Q_fac"])
                pf_t = int(verified_pf[rk]["D_fac"])
                if nfs.get("unit_qubits") not in (None, "auto") and int(nfs["unit_qubits"]) < pf_q:
                    raise_refusal(
                        "FACTORY-FOOTPRINT-MISMATCH",
                        f"FACTORY-FOOTPRINT-MISMATCH: wave placed_factory {rk!r} unit_qubits={nfs['unit_qubits']} < Q_fac={pf_q}",
                        explanation={"code": "FACTORY-FOOTPRINT-MISMATCH", "entity": rk, "actual": int(nfs["unit_qubits"]), "required": pf_q, "deficit": pf_q - int(nfs["unit_qubits"])},
                    )
                if nfs.get("unit_ticks") not in (None, "auto") and int(nfs["unit_ticks"]) < pf_t:
                    raise_refusal(
                        "FACTORY-FOOTPRINT-MISMATCH",
                        f"FACTORY-FOOTPRINT-MISMATCH: wave placed_factory {rk!r} unit_ticks={nfs['unit_ticks']} < D_fac={pf_t}",
                        explanation={"code": "FACTORY-FOOTPRINT-MISMATCH", "entity": rk, "actual": int(nfs["unit_ticks"]), "required": pf_t, "deficit": pf_t - int(nfs["unit_ticks"])},
                    )
                pf_opd = int(verified_pf[rk]["deliveries"]) * int(verified_pf[rk]["outputs_per_delivery"])
                if nfs.get("outputs_per_delivery") not in (None, "auto") and int(nfs["outputs_per_delivery"]) > pf_opd:
                    raise_refusal(
                        "FACTORY-FOOTPRINT-MISMATCH",
                        f"FACTORY-FOOTPRINT-MISMATCH: wave placed_factory {rk!r} outputs_per_delivery={nfs['outputs_per_delivery']} > {pf_opd}",
                        explanation={"code": "FACTORY-FOOTPRINT-MISMATCH", "entity": rk, "actual": int(nfs["outputs_per_delivery"]), "required": pf_opd},
                    )
                nfs.setdefault("deliveries", 1)
                nfs["retry_mode"] = "parallel"
                nfs["retry_cap"] = 1
                nfs["accept_prob_lower"] = "1"
                dt_rk = pf_t
                max_dt_w = max(max_dt_w, dt_rk)
            nfacs.append(nfs)
        nw["factories"] = nfacs
        if nw.get("factory_lead_ticks") is None:
            nw["factory_lead_ticks"] = max_dt_w
        new_waves.append(nw)
    cfg_waves["waves"] = new_waves

    sched = _synthesize_waves_schedule(cfg_waves, eff_fac_lookup)
    sched["placed_factories"] = verified_pf
    return sched


def compile_and_verify_schedule_and_lowering(
    *,
    sched_cfg: dict[str, Any],
    lowering_cfg: dict[str, Any] | None,
    factories_decl: list[dict[str, Any]],
    problem_meta: dict[str, Any],
    qasm_text: str | None,
    strict_v3: bool,
    strict_v4: bool,
    require_zero_wait: bool,
) -> tuple[dict[str, Any], dict[str, Any] | None]:
    """Synthesize schedule boxes (when declarative) and verify all timers, causality, idles, & DAG bounds."""
    from ftqc_compose.grid_layout import validate_grid_floorplan
    from ftqc_compose.schedule_checks import verify_schedule_causality
    from ftqc_uncompute.qasm_dag import (
        analyze_qasm3_dag,
        compute_min_active_depth,
        compute_min_active_depth_from_pairs,
    )
    from ftqc_compose.qldpc_magic_factories import SURFACE_ROUND_FACTORY_SCHEMES

    skind = sched_cfg.get("sched_kind")
    if skind == "native-study":
        return {"mode": "native-study", "study": sched_cfg["study"]}, None

    fac_lookup = {str(f["resource"]): f for f in factories_decl}
    if skind in ("waves", "pooled") and any(str(f.get("kind", "")) == "placed_factory" for f in fac_lookup.values()):
        raise ValueError(
            f"PLACED-FACTORY-INVALID: schedule kind {skind!r} cannot be used with factory(kind='placed_factory'); use schedule_placed_factories"
        )
    if skind == "waves":
        sched = _synthesize_waves_schedule(sched_cfg, fac_lookup)
    elif skind == "pooled":
        sched = _synthesize_pooled_schedule(sched_cfg, fac_lookup)
    elif skind == "placed-factories":
        sched = _synthesize_placed_factories_schedule(sched_cfg, fac_lookup, problem_meta=problem_meta, strict=strict_v4)
    elif skind == "macro-boxes":
        sched = {
            "mode": "macro-boxes",
            "Q_peak": sched_cfg["Q_peak"],
            "D_ticks": sched_cfg["D_ticks"],
            "boxes": sched_cfg["boxes"],
            "live_intervals": sched_cfg["live_intervals"],
        }
        if sched_cfg.get("clock_unit") is not None:
            sched["clock_unit"] = sched_cfg["clock_unit"]
        if sched_cfg.get("reaction_latency_ticks") is not None:
            sched["reaction_latency"] = sched_cfg["reaction_latency_ticks"]
        if sched_cfg.get("grid") is not None:
            sched["grid"] = sched_cfg["grid"]
        if sched_cfg.get("grid_floorplan") is not None:
            sched["grid_floorplan"] = sched_cfg["grid_floorplan"]
    else:
        raise ValueError(f"INVALID-SCHEDULE: unknown schedule kind {skind!r}")

    clock_unit = sched.get("clock_unit")
    if strict_v4 and clock_unit not in ("physical_ticks", "surface_rounds"):
        raise ValueError("CLOCK-UNIT-MISSING: ftqc_algo_cert-4 requires clock_unit in ('physical_ticks', 'surface_rounds')")

    q_peak = exact_pos_int(sched["Q_peak"], "schedule.Q_peak")
    d_ticks = exact_pos_int(sched["D_ticks"], "schedule.D_ticks")
    boxes = sched["boxes"]
    live_intervals = sched["live_intervals"]

    # 1. Pairwise 2D disjointness, containment, locations, and factory rules
    cover_boxes: list[dict[str, Any]] = []
    for idx, b in enumerate(boxes):
        qs = exact_nonneg_int(b["q_start"], f"boxes[{idx}].q_start")
        qe = exact_pos_int(b["q_end"], f"boxes[{idx}].q_end")
        ts = exact_nonneg_int(b["t_start"], f"boxes[{idx}].t_start")
        te = exact_pos_int(b["t_end"], f"boxes[{idx}].t_end")
        if not (0 <= qs < qe <= q_peak and 0 <= ts < te <= d_ticks):
            raise ValueError(f"BOX-OUT-OF-BOUNDS: boxes[{idx}] [{qs},{qe})x[{ts},{te}) outside [0,{q_peak})x[0,{d_ticks})")
        area = (qe - qs) * (te - ts)
        locs = exact_pos_int(b["locations"], f"boxes[{idx}].locations")
        if locs < area:
            raise ValueError(f"ACTIVE-LOCATIONS-UNDERSTATED: boxes[{idx}] locations={locs} < area={area}")
        for jdx in range(idx):
            if _boxes_overlap_2d(b, boxes[jdx]):
                raise ValueError(f"BOX-OVERLAP: boxes[{idx}] ({b.get('name')!r}) overlaps boxes[{jdx}] ({boxes[jdx].get('name')!r})")
        if b.get("kind") in ("active", "idle"):
            cover_boxes.append(b)
        elif b.get("kind") == "factory":
            prod = b.get("produces")
            if not isinstance(prod, dict):
                raise ValueError(f"INVALID-FACTORY: boxes[{idx}] missing produces")
            rkind = str(prod["kind"])
            fdecl = fac_lookup.get(rkind)
            if strict_v4 and clock_unit == "physical_ticks":
                sch = str((fdecl or {}).get("scheme", prod.get("scheme", "")) or "")
                fk_decl = str((fdecl or {}).get("kind", "") or prod.get("factory_kind", ""))
                ur = (fdecl or {}).get("unit_rounds", prod.get("unit_rounds"))
                if (sch in SURFACE_ROUND_FACTORY_SCHEMES or fk_decl == "borrowed_id_factory") and ur is not None and int(prod["unit_ticks"]) < 6 * int(ur):
                    raise_refusal(
                        "MIXED-CLOCK-FACTORY-UNIT",
                        f"MIXED-CLOCK-FACTORY-UNIT: factory {b.get('name', rkind)!r} unit_ticks={prod['unit_ticks']} < 6 * {ur} = {6 * int(ur)}",
                        explanation={
                            "code": "MIXED-CLOCK-FACTORY-UNIT",
                            "entity": str(b.get("name", rkind)),
                            "actual": int(prod["unit_ticks"]),
                            "required": 6 * int(ur),
                            "deficit": 6 * int(ur) - int(prod["unit_ticks"]),
                        },
                    )
            _verify_factory_prod_spec(prod, qe - qs, te - ts, f"boxes[{idx}]", clock_unit, fdecl=fdecl)

    # 2. Complete spectator-idle coverage across every live interval
    for iv_idx, iv in enumerate(live_intervals):
        q0, q1, t0, t1 = int(iv[0]), int(iv[1]), int(iv[2]), int(iv[3])
        if q0 >= q1 or t0 >= t1 or q1 > q_peak or t1 > d_ticks:
            raise ValueError(f"MISSING-LIVE-IDLE: live_intervals[{iv_idx}]={iv} invalid")
        _rect_covered_by_data_boxes(q0, q1, t0, t1, cover_boxes)

    # 3. Causal factory delivery verification (zero-wait when requested)
    verify_schedule_causality(sched, require_zero_wait=require_zero_wait)

    # 4. 2D-Grid floorplan check when connectivity == "2D-Grid"
    if strict_v3 and problem_meta.get("connectivity") == "2D-Grid":
        sched_info_stub = {
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "factories": [
                {"name": b.get("name", f"f_{i}"), "retry_mode": b["produces"].get("retry_mode", "parallel")}
                for i, b in enumerate(boxes)
                if b.get("kind") == "factory"
            ],
        }
        validate_grid_floorplan(sched, sched_info_stub, strict=True)

    # 5. Lowering & Timer / QASM3 DAG verification (and auto-synthesis of anchored dependencies)
    if lowering_cfg is None:
        return sched, None

    lmap = dict(lowering_cfg)
    prob_lat = exact_nonneg_int(problem_meta.get("latency_ticks") or 0, "problem.latency_ticks")
    dlat = exact_nonneg_int(lmap.get("reaction_latency_ticks", 0), "lowering_map.reaction_latency_ticks")
    if strict_v3 and dlat < prob_lat:
        raise ValueError(f"REACTION-LATENCY-VIOLATION: reaction_latency_ticks={dlat} < problem.latency_ticks={prob_lat}")

    active_boxes = [b for b in boxes if b.get("kind") == "active"]
    t_first_active = min((int(b["t_start"]) for b in active_boxes), default=0)
    t_last_active = max((int(b["t_end"]) for b in active_boxes), default=d_ticks)
    active_span = (t_last_active - t_first_active) if active_boxes else d_ticks

    dag = analyze_qasm3_dag(qasm_text) if qasm_text else None
    if strict_v4 and dag is not None:
        tau_op = exact_pos_int(lmap.get("nonclifford_op_ticks") or 1, "lowering_map.nonclifford_op_ticks")
        k_pipe = exact_pos_int(lmap.get("pipeline_depth") or 1, "lowering_map.pipeline_depth")
        min_d_v2 = compute_min_active_depth(dag, tau_op, dlat, k_pipe)
        if d_ticks < min_d_v2 or active_span < min_d_v2:
            raise ValueError(
                f"DEPTH-BELOW-LOGICAL-DAG: D_ticks={d_ticks}, active_span={active_span} < D_v2={min_d_v2}"
            )
        if lmap.get("min_logical_depth_ticks") is None:
            lmap["min_logical_depth_ticks"] = max(min_d_v2, active_span)
        elif int(lmap["min_logical_depth_ticks"]) > d_ticks:
            raise ValueError(
                f"DEPTH-BELOW-LOGICAL-DAG: D_ticks={d_ticks} < min_logical_depth_ticks={lmap['min_logical_depth_ticks']}"
            )
        if lmap.get("live_duration_ticks") is None:
            lmap["live_duration_ticks"] = d_ticks

        res_equiv = lmap.get("resource_to_magic_units", {})
        if isinstance(res_equiv, dict):
            for rk_e, rv_e in res_equiv.items():
                if type(rv_e) is not int or rv_e != 1:
                    raise ValueError(
                        f"MAGIC-UNIT-OVERRIDE-FORBIDDEN: resource_to_magic_units[{rk_e!r}]={rv_e!r} != 1 forbidden under ftqc_algo_cert-4"
                    )
        magic_w = lmap.get("magic_resource_weights")
        if isinstance(magic_w, dict):
            for mk in ("T", "TDG", "AND", "CCX", "CCZ", "CSWAP"):
                if mk in magic_w and (type(magic_w[mk]) is not int or magic_w[mk] < 1):
                    raise ValueError(
                        f"MAGIC-UNIT-OVERRIDE-FORBIDDEN: cannot weaken magic_resource_weights[{mk!r}]={magic_w[mk]!r} < 1"
                    )
        cons_timeline: list[tuple[int, int]] = []
        for ab in active_boxes:
            c_units = sum(int(cs["count"]) * int(res_equiv.get(str(cs["kind"]), 1)) for cs in ab.get("consumes", []))
            if c_units > 0:
                cons_timeline.append((int(ab["t_start"]), c_units))

        cond_fixups = int(dag.get("op_counts", {}).get("COND_FIXUP", 0))
        m_cond_comm = int(dag.get("M_cond_comm", 0))
        meas_prefixes = dag.get("measurement_prefixes", [])
        deps = lmap.get("conditional_dependencies")
        if deps is None and cond_fixups > 0:
            # Synthesize exact anchored conditional dependencies against DAG measurement prefixes
            synth: list[dict[str, int]] = []
            count_need = max(m_cond_comm, len(meas_prefixes) if m_cond_comm > 0 else 0)
            for idx in range(count_need):
                mp = meas_prefixes[idx] if idx < len(meas_prefixes) else meas_prefixes[-1]
                d_pref = compute_min_active_depth_from_pairs(mp["prefix_pareto"], tau_op, dlat, k_pipe)
                tm_min = t_first_active + d_pref
                need_nc = int(mp.get("min_prefix_nc", 0))
                if cons_timeline and need_nc > 0:
                    acc = 0
                    for tb, cnt in sorted(cons_timeline):
                        acc += cnt
                        if acc >= need_nc:
                            tm_min = max(tm_min, tb)
                            break
                tf_min = tm_min + 1 + dlat
                if tf_min > t_last_active:
                    raise ValueError(
                        f"UNANCHORED-CONDITIONAL-DEP: synthesized t_fix={tf_min} > last active tick {t_last_active}; increase active_ticks or pipeline depth"
                    )
                synth.append({"t_meas": tm_min, "t_fix": tf_min})
            lmap["conditional_dependencies"] = synth
            deps = synth
        elif deps is None:
            lmap["conditional_dependencies"] = []
            deps = []

        if cond_fixups > 0:
            if m_cond_comm > 0 and len(deps) < m_cond_comm:
                raise ValueError(
                    f"UNANCHORED-CONDITIONAL-DEP: DAG requires >= {m_cond_comm} conditional_dependencies, got {len(deps)}"
                )
            for idx, dep in enumerate(deps):
                tm = exact_nonneg_int(dep["t_meas"], f"dep[{idx}].t_meas")
                tf = exact_nonneg_int(dep["t_fix"], f"dep[{idx}].t_fix")
                if tf < tm + 1 + dlat:
                    raise ValueError(f"REACTION-LATENCY-VIOLATION: dep[{idx}] t_fix={tf} < t_meas+1+Delta_lat={tm + 1 + dlat}")
                if tf > t_last_active:
                    raise ValueError(f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] t_fix={tf} > t_last_active={t_last_active}")
                if meas_prefixes:
                    mp = meas_prefixes[idx] if idx < len(meas_prefixes) else meas_prefixes[-1]
                    d_pref = compute_min_active_depth_from_pairs(mp["prefix_pareto"], tau_op, dlat, k_pipe)
                    if tm < t_first_active + d_pref:
                        raise ValueError(
                            f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] t_meas={tm} < prefix bound {t_first_active + d_pref}"
                        )
                    need_nc = int(mp.get("min_prefix_nc", 0))
                    if cons_timeline and need_nc > 0:
                        started_nc = sum(cnt for tb, cnt in cons_timeline if tb <= tm)
                        if started_nc < need_nc:
                            raise ValueError(
                                f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] t_meas={tm} sees {started_nc} < {need_nc} non-Clifford starts"
                            )
    else:
        if lmap.get("min_logical_depth_ticks") is None:
            lmap["min_logical_depth_ticks"] = d_ticks
        if lmap.get("conditional_dependencies") is None:
            lmap["conditional_dependencies"] = []

    return sched, lmap
