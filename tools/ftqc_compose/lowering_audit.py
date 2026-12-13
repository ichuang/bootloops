"""Logical-to-physical lowering and universal schedule causality audit (`ftqc_algo_cert-3`).

Binds verified `logical_checks` (e.g., `qasm3-arith`, `kmx-hmr`, `block-program`) to physical
schedule boxes, consumed magic resources, Clifford/cluster windows, active-box locations,
classical feed-forward reaction latency Delta_lat, and zero-wait/causal factory supply.

Zero IEEE-754 floats; integer and Fraction arithmetic only.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"LOWERING-MISSING: {where}: expected nonnegative int, got {val!r}")
    return val


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"LOWERING-MISSING: {where}: expected positive int, got {val!r}")
    return val


_MAGIC_GATE_KEYS = ("T", "TDG", "AND", "CCX", "CCZ", "CSWAP")


def _classify_magic_resource(
    rkind: str,
    fac_meta: dict[str, Any] | None,
) -> str:
    """Classify resource into 'T_FAMILY', 'CCZ_FAMILY', or 'NON_MAGIC' (`B1` / `P-FTQL-3'`).

    Derived factory metadata (kind/scheme/magic_kind) takes strict precedence over
    the contestant-chosen resource label so an ancilla factory or CCZ factory
    cannot masquerade under a spoofed resource key like 't'.
    """
    rk = str(rkind or "").lower()
    if isinstance(fac_meta, dict):
        fk = str(fac_meta.get("kind") or fac_meta.get("factory_kind") or "").lower()
        sch = str(fac_meta.get("scheme") or "").lower()
        role = str(fac_meta.get("role") or "").lower()
        mtype = str(fac_meta.get("magic_kind") or fac_meta.get("magic_type") or "").lower()
        if (
            fk == "ancilla_factory"
            or "ancilla" in fk
            or "ancilla" in sch
            or "steane" in sch
            or "knill" in sch
            or "cat" in sch
            or role == "ancilla"
        ):
            if rk in ("t", "tdg", "ccz", "ccx", "and"):
                raise ValueError(
                    f"MAGIC-TYPE-MISMATCH: non-magic ancilla factory ({fk}/{sch}) cannot supply magic resource {rkind!r}"
                )
            return "NON_MAGIC"
        if mtype in ("ccz", "ccx", "and"):
            if rk == "t" or rk == "tdg" or rk.startswith("t_"):
                raise ValueError(
                    f"MAGIC-TYPE-MISMATCH: CCZ-family factory (magic_kind={mtype!r}) cannot be declared under T resource {rkind!r}"
                )
            return "CCZ_FAMILY"
        if mtype in ("t", "tdg"):
            if rk in ("ccz", "ccx", "and") or rk.startswith(("ccz_", "ccx_", "and_")):
                raise ValueError(
                    f"MAGIC-TYPE-MISMATCH: T-family factory (magic_kind={mtype!r}) cannot declare resource {rkind!r} (declare as T-family)"
                )
            return "T_FAMILY"
        if "ccz" in sch or "ccx" in sch or "tofoli" in sch or "and2" in sch:
            if rk == "t" or rk == "tdg" or rk.startswith("t_"):
                raise ValueError(
                    f"MAGIC-TYPE-MISMATCH: CCZ-family factory ({sch}) cannot be declared under T resource {rkind!r}"
                )
            return "CCZ_FAMILY"
        if any(
            tok in sch for tok in ("15-to-1", "15to1", "jones", "litinski", "rm15", "surface-t", "bravyi", "distill-t")
        ) or sch.endswith("-t"):
            if rk in ("ccz", "ccx", "and") or rk.startswith(("ccz_", "ccx_", "and_")):
                raise ValueError(
                    f"MAGIC-TYPE-MISMATCH: T-family factory ({sch}) cannot declare resource {rkind!r} (declare as T-family)"
                )
            return "T_FAMILY"

    if rk in ("std", "ancilla", "cat", "plus", "zero") or "ancilla" in rk or "steane" in rk or "knill" in rk:
        return "NON_MAGIC"
    if rk in ("ccz", "ccx", "and") or rk.startswith(("ccz_", "ccx_", "and_")) or "ccz" in rk:
        return "CCZ_FAMILY"
    if rk in ("t", "tdg", "magic") or rk.startswith(("t_", "tdg_")):
        return "T_FAMILY"
    if isinstance(fac_meta, dict):
        return "T_FAMILY"
    return "NON_MAGIC"


def extract_required_logical_counts(logical_out: list[dict[str, Any]]) -> dict[str, int]:
    """Aggregate lower-bound logical operation counts verified across `logical_checks`."""
    req = {
        "and_ops": 0,
        "ccx_ops": 0,
        "ccz_ops": 0,
        "t_ops": 0,
        "cx_ops": 0,
        "hmr_ops": 0,
        "cond_fixups": 0,
        "magic_ops_total": 0,
        "clifford_ops_total": 0,
    }
    for chk in logical_out:
        counts = chk.get("op_counts")
        if isinstance(counts, dict):
            a = int(counts.get("AND", 0))
            ccx = int(counts.get("CCX", 0)) + int(counts.get("CSWAP", 0))
            ccz = int(counts.get("CCZ", 0))
            t = int(counts.get("T", 0)) + int(counts.get("TDG", 0))
            cx = int(counts.get("CX", 0)) + int(counts.get("CZ", 0)) + 3 * int(counts.get("SWAP", 0))
            hmr = int(counts.get("HMR", 0))
            cond = int(counts.get("COND_FIXUP", 0))
            req["and_ops"] += a
            req["ccx_ops"] += ccx
            req["ccz_ops"] += ccz
            req["t_ops"] += t
            req["cx_ops"] += cx
            req["hmr_ops"] += hmr
            req["cond_fixups"] += cond
            req["magic_ops_total"] += a + ccx + ccz + t
            req["clifford_ops_total"] += cx + hmr
    return req


def verify_schedule_causality(sched: dict[str, Any], *, require_zero_wait: bool = False) -> dict[str, Any]:
    """Verify causal factory supply >= consumption across all waves/engines (single- and multi-wave)."""
    if sched.get("mode") != "macro-boxes":
        return {"checked": True, "mode": sched.get("mode")}

    boxes = sched.get("boxes", [])
    prod_events: list[tuple[int, str, int]] = []
    cons_events: list[tuple[int, str, int]] = []
    prod_by_tick: dict[str, Counter[int]] = defaultdict(Counter)
    cons_by_tick: dict[str, Counter[int]] = defaultdict(Counter)

    for b in boxes:
        bk = b.get("kind")
        if bk == "factory" and isinstance(b.get("produces"), dict):
            rk = str(b["produces"]["kind"])
            te = int(b["t_end"])
            out_cnt = int(b["produces"].get("deliveries", 1)) * int(b["produces"].get("outputs_per_delivery", 1))
            prod_events.append((te, rk, out_cnt))
            prod_by_tick[rk][te] += out_cnt
        for c in b.get("consumes", []):
            rk = str(c["kind"])
            ts = int(b["t_start"])
            cnt = int(c["count"])
            cons_events.append((ts, rk, cnt))
            cons_by_tick[rk][ts] += cnt

    kinds = sorted({rk for _, rk, _ in prod_events} | {rk for _, rk, _ in cons_events})
    for rk in kinds:
        prods = sorted((t, c) for t, k, c in prod_events if k == rk)
        cons = sorted((t, c) for t, k, c in cons_events if k == rk)
        avail = 0
        p_idx = 0
        for tu, cnt in cons:
            while p_idx < len(prods) and prods[p_idx][0] <= tu:
                avail += prods[p_idx][1]
                p_idx += 1
            if avail < cnt:
                raise ValueError(
                    f"NON-CAUSAL-FACTORY-SUPPLY: resource {rk!r} consumes {cnt} at tick {tu}, only {avail} ready"
                )
            avail -= cnt
        if require_zero_wait and prod_by_tick[rk] != cons_by_tick[rk]:
            raise ValueError(
                f"UNBUFFERED-WAIT-ANCILLA: resource {rk!r} factory delivery ticks != consumption ticks"
            )

    return {"checked": True, "mode": "macro-boxes", "resources": kinds}


def _audit_lowering_v4(
    spec: dict[str, Any],
    logical_out: list[dict[str, Any]],
    sched_info: dict[str, Any],
    ft_info: dict[str, Any],
    lmap: dict[str, Any],
    req: dict[str, int],
    delta_lat: int,
) -> dict[str, Any]:
    """Enforce Theorem J7-1-v2 and Theorem J9-1-v2 strict lowering checks for `ftqc_algo_cert-4`."""
    from .qasm_dag import compute_min_active_depth, compute_min_active_depth_from_pairs
    from .qldpc_magic_factories import SURFACE_ROUND_FACTORY_SCHEMES

    sched = spec.get("schedule", {})
    ftb = spec.get("ft_bound", {})
    ft_eng = str(ftb.get("engine", ""))

    # 1. Theorem J9-1-v2 clock unit & universal mixed-clock prohibition
    clock_unit = sched.get("clock_unit")
    if clock_unit not in ("surface_rounds", "physical_ticks"):
        raise ValueError(
            "CLOCK-UNIT-MISSING: ftqc_algo_cert-4 requires schedule.clock_unit in ('surface_rounds', 'physical_ticks')"
        )
    clock_kappa = 6 if clock_unit == "surface_rounds" else 1
    if ft_eng in ("windowed-cluster-cert", "windowed-percolation-cert", "concat-rs-bb", "concat-rs-uhr", "aft-correlated-cert", "composed-zones"):
        if clock_unit != "physical_ticks":
            raise ValueError(
                f"CLOCK-UNIT-MISSING: engine {ft_eng!r} requires clock_unit='physical_ticks', got {clock_unit!r}"
            )
        if ft_eng in ("aft-correlated-cert", "aft-correlated-cert-2") and spec.get("connectivity") != "All-to-All":
            raise ValueError(
                f"AFT-CONNECTIVITY-VIOLATION: aft-correlated-cert requires All-to-All, got {spec.get('connectivity')!r}"
            )
        if ft_eng == "composed-zones":
            qldpc_facs = {
                str(f["resource"]): f
                for f in ftb.get("factories", [])
                if isinstance(f, dict) and f.get("kind") == "surface_factory"
            }
            der_facs = ft_info.get("factories", {})
        else:
            qldpc_facs = ftb.get("surface_factories", {}) if ft_eng in ("aft-correlated-cert", "aft-correlated-cert-2") else ftb.get("qldpc_factories", {})
            der_facs = ft_info.get("aft_factories", {}) if ft_eng in ("aft-correlated-cert", "aft-correlated-cert-2") else ft_info.get("qldpc_factories", {})
        for rkind, qf in qldpc_facs.items():
            qscheme = str(qf.get("scheme", ""))
            if qscheme in SURFACE_ROUND_FACTORY_SCHEMES:
                der_entry = der_facs.get(rkind, {})
                der_rounds = int(der_entry.get("unit_rounds", der_entry.get("unit_ticks", 0)))
                for fb in sched_info.get("factories", []):
                    if fb.get("resource") == rkind:
                        if fb.get("factory_clock_unit") == "surface_rounds_unconverted" or (
                            der_rounds > 0 and int(fb["unit_ticks"]) < 6 * der_rounds
                        ):
                            raise ValueError(
                                f"MIXED-CLOCK-FACTORY-UNIT: factory {fb.get('name', rkind)!r} declares "
                                f"unit_ticks={fb['unit_ticks']} < 6 * {der_rounds} = {6 * der_rounds} physical ticks"
                            )

    # 2. Theorem J7-1-v2 DAG critical-path lower bound & space-paid pipelining
    dag_summaries = [
        chk["dag_summary"]
        for chk in logical_out
        if chk.get("kind") == "qasm3-arith" and isinstance(chk.get("dag_summary"), dict)
    ]
    has_qasm = any(chk.get("kind") == "qasm3-arith" for chk in logical_out)
    if has_qasm and not dag_summaries:
        raise ValueError("LOWERING-MISSING: ftqc_algo_cert-4 requires qasm3-arith dag_summary")

    k_pipe = _pos_int(lmap.get("pipeline_depth", 1), "lowering_map.pipeline_depth")
    tau_op_raw = lmap.get("nonclifford_op_ticks")
    if dag_summaries and tau_op_raw is None:
        raise ValueError("LOWERING-MISSING: ftqc_algo_cert-4 requires lowering_map.nonclifford_op_ticks")
    tau_op = _pos_int(1 if tau_op_raw is None else tau_op_raw, "lowering_map.nonclifford_op_ticks")
    if k_pipe > tau_op:
        raise ValueError(
            f"UNPAID-PIPELINING-BUFFER: pipeline_depth k_pipe={k_pipe} exceeds nonclifford_op_ticks tau_op={tau_op}"
        )

    b_pipe = _nonneg_int(lmap.get("pipeline_buffer_qubits", 0), "lowering_map.pipeline_buffer_qubits")
    a_contend = _pos_int(lmap.get("contended_buffer_qubits_per_stage", 1), "lowering_map.contended_buffer_qubits_per_stage")
    if k_pipe >= 2 and b_pipe < a_contend * (k_pipe - 1):
        raise ValueError(
            f"UNPAID-PIPELINING-BUFFER: pipeline_depth={k_pipe} requires pipeline_buffer_qubits >= {a_contend * (k_pipe - 1)}, got {b_pipe}"
        )

    boxes = sched.get("boxes", []) if sched.get("mode") == "macro-boxes" else []
    active_boxes = [b for b in boxes if b.get("kind") == "active"]
    t_first_active = min((int(b["t_start"]) for b in active_boxes), default=0)
    t_last_active = max((int(b["t_end"]) for b in active_boxes), default=int(sched_info["D_ticks"]))
    active_span = (t_last_active - t_first_active) if active_boxes else int(sched_info["D_ticks"])

    min_d_v2 = 0
    if dag_summaries:
        dag0 = dag_summaries[0]
        min_d_v2 = max(compute_min_active_depth(dg, tau_op, delta_lat, k_pipe) for dg in dag_summaries)
        if int(sched_info["D_ticks"]) < min_d_v2 or active_span < min_d_v2:
            raise ValueError(
                f"DEPTH-BELOW-LOGICAL-DAG: schedule D_ticks={sched_info['D_ticks']} active_span={active_span} < D_v2={min_d_v2}"
            )

        # 3. Theorem J7-1-v2 conditional dependency anchor rule
        cond_fixups = int(dag0.get("op_counts", {}).get("COND_FIXUP", 0))
        m_cond_comm = int(dag0.get("M_cond_comm", 0))
        meas_prefixes = dag0.get("measurement_prefixes", [])
        deps = lmap.get("conditional_dependencies", [])
        res_equiv = lmap.get("resource_to_magic_units", {})
        magic_map = lmap.get("magic_resource_weights", {"T": 1, "TDG": 1, "AND": 1, "CCX": 1, "CCZ": 1})
        cons_timeline: list[tuple[int, int]] = []
        for ab in active_boxes:
            c_units = 0
            for c_spec in ab.get("consumes", []):
                rk = str(c_spec.get("kind", ""))
                mult = int(res_equiv.get(rk, 1))
                c_units += int(c_spec.get("count", 0)) * mult
            if c_units > 0:
                cons_timeline.append((int(ab["t_start"]), c_units))
        if cond_fixups > 0:
            if m_cond_comm > 0 and len(deps) < m_cond_comm:
                raise ValueError(
                    f"UNANCHORED-CONDITIONAL-DEP: DAG requires >= {m_cond_comm} conditional dependencies, got {len(deps)}"
                )
            for idx, dep in enumerate(deps):
                t_m = _nonneg_int(dep["t_meas"], f"conditional_dependencies[{idx}].t_meas")
                t_f = _nonneg_int(dep["t_fix"], f"conditional_dependencies[{idx}].t_fix")
                if t_f > t_last_active:
                    raise ValueError(
                        f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] t_fix={t_f} > last active tick {t_last_active}"
                    )
                if meas_prefixes:
                    mp = meas_prefixes[idx] if idx < len(meas_prefixes) else meas_prefixes[-1]
                    d_pref = compute_min_active_depth_from_pairs(mp["prefix_pareto"], tau_op, delta_lat, k_pipe)
                    if t_m < t_first_active + d_pref:
                        raise ValueError(
                            f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] t_meas={t_m} < causal prefix bound {t_first_active + d_pref}"
                        )
                    need_nc = int(mp.get("min_prefix_nc", 0))
                    if cons_timeline and need_nc > 0:
                        started_nc = sum(cnt for tb, cnt in cons_timeline if tb <= t_m)
                        if started_nc < need_nc:
                            raise ValueError(
                                f"UNANCHORED-CONDITIONAL-DEP: dep[{idx}] t_meas={t_m} sees only {started_nc} < {need_nc} causal non-Clifford consumptions"
                            )

    # 4. Per-sector Window Wall & pipeline qubit reservation on qLDPC & AFT windowed engines
    if ft_eng in ("windowed-cluster-cert", "windowed-percolation-cert", "concat-rs-uhr", "aft-correlated-cert", "composed-zones") or (
        ft_eng == "concat-rs-bb" and isinstance(lmap.get("block_packing"), dict)
    ):
        bp = lmap.get("block_packing")
        if not isinstance(bp, dict):
            raise ValueError("LOWERING-MISSING: ftqc_algo_cert-4 qLDPC engine requires lowering_map.block_packing")
        req_k = _pos_int(bp["required_logical_qubits"], "block_packing.required_logical_qubits")
        k_blk = _pos_int(bp["k_block"], "block_packing.k_block")
        n_blk = _pos_int(bp["n_blocks"], "block_packing.n_blocks")
        dag_w = max((int(dg.get("width", 0)) for dg in dag_summaries), default=0)
        if dag_w > 0 and req_k < dag_w:
            raise ValueError(f"LOWERING-PACKING-INSUFFICIENT: required_logical_qubits={req_k} < QASM width={dag_w}")

        rb = ft_info.get("resource_breakdown", {})
        q_peak = int(rb.get("Q_peak", sched_info.get("Q_peak", 0)))
        fac_q = int(rb.get("factory_qubits", ft_info.get("factory_qubits", 0)))
        bridge_q = int(ftb.get("knill_ancilla_qubits", ftb.get("surgery_bridge_qubits", rb.get("knill_ancilla_qubits", rb.get("surgery_bridge_qubits", ft_info.get("surgery_bridge_qubits", 0))))))
        non_fac_q = q_peak - fac_q
        blocks = ft_info.get("blocks") or ft_info.get("certified_cluster_terms", [])
        mem_blocks = [
            blk
            for blk in blocks
            if blk.get("source") == "live_windowed_qldpc_cluster"
            or (
                str(blk.get("role", "")) in ("", "spectator_idle", "data_window", "memory", "idle")
                and str(blk.get("circuit_kind", "")) not in ("two_block_cnot", "transversal_cnot")
            )
        ]
        req_phys_blk = max((int(blk.get("physical_qubits_per_block", 0)) for blk in mem_blocks), default=0)

        if k_pipe >= 2:
            logical_capacity_ok = (n_blk * k_blk >= max(req_k, dag_w) + b_pipe)
            phys_buffer_ok = (req_phys_blk > 0 and non_fac_q >= n_blk * req_phys_blk + bridge_q + b_pipe)
            if not (logical_capacity_ok or phys_buffer_ok):
                raise ValueError(
                    f"UNPAID-PIPELINING-BUFFER: pipeline_buffer_qubits={b_pipe} not covered by logical capacity "
                    f"({n_blk * k_blk} vs {max(req_k, dag_w) + b_pipe}) or non-factory physical budget"
                )
        if ft_eng == "composed-zones" and isinstance(ft_info.get("zones"), list) and ft_info["zones"]:
            sum_zone_phys = sum(int(z.get("total_physical_qubits", 0)) for z in ft_info["zones"])
            knill_br_q = sum(
                int(br.get("bridge_qubits", 0))
                for br in ft_info.get("bridges", [])
                if br.get("kind") == "placement_b_knill"
            )
            non_knill_br_q = sum(
                int(br.get("bridge_qubits", 0))
                for br in ft_info.get("bridges", [])
                if br.get("kind") != "placement_b_knill"
            )
            res_bar_ftb = int(ftb.get("reserved_barrier_qubits", 0))
            req_aux_la = non_knill_br_q + max(knill_br_q, res_bar_ftb)
            if non_fac_q < sum_zone_phys + req_aux_la:
                raise ValueError(
                    f"UNCOSTED-ANCILLA-RETRY: non-factory qubits {non_fac_q} < zones({sum_zone_phys}) + aux({req_aux_la})"
                )
        elif req_phys_blk > 0 and non_fac_q < n_blk * req_phys_blk + bridge_q:
            raise ValueError(
                f"UNCOSTED-ANCILLA-RETRY: non-factory qubits {non_fac_q} < n_blocks({n_blk}) * {req_phys_blk} + bridge({bridge_q})"
            )

        d_live = _pos_int(lmap.get("live_duration_ticks", sched_info["D_ticks"]), "lowering_map.live_duration_ticks")
        if d_live < int(sched_info["D_ticks"]) or (min_d_v2 > 0 and d_live < min_d_v2):
            raise ValueError(
                f"WINDOW-WALL-UNDERCOUNT: live_duration_ticks={d_live} < max(D_ticks={sched_info['D_ticks']}, D_v2={min_d_v2})"
            )

        x_wins = 0
        z_wins = 0
        win_ticks_x = 0
        win_ticks_z = 0
        for blk in mem_blocks:
            cnt = int(blk.get("count", 1))
            sec = str(blk.get("sector", "XZ")).upper()
            wt = int(blk.get("window_ticks", lmap.get("window_ticks", 20)))
            if blk.get("source") == "live_windowed_qldpc_cluster":
                x_wins += cnt
                z_wins += cnt
                win_ticks_x = max(win_ticks_x, wt)
                win_ticks_z = max(win_ticks_z, wt)
                continue
            if sec in ("X", "XZ"):
                x_wins += cnt
                win_ticks_x = max(win_ticks_x, wt)
            if sec in ("Z", "XZ"):
                z_wins += cnt
                win_ticks_z = max(win_ticks_z, wt)

        if x_wins == 0 or z_wins == 0 or win_ticks_x <= 0 or win_ticks_z <= 0:
            raise ValueError(
                f"WINDOW-WALL-UNDERCOUNT: missing certified memory windows in X ({x_wins}) or Z ({z_wins}) sector"
            )
        if bool(lmap.get("window_ticks_certified", False)):
            if any(
                str(blk.get("model_scope", "")) == "static" and int(blk.get("window_ticks", 0)) > 20
                for blk in mem_blocks
            ):
                raise ValueError("WINDOW-TICKS-INFLATED: static memory cluster term cannot certify window_ticks > 20")
            if "window_ticks" in lmap and int(lmap["window_ticks"]) > min(win_ticks_x, win_ticks_z):
                raise ValueError(
                    f"WINDOW-TICKS-INFLATED: lowering_map.window_ticks={lmap['window_ticks']} > certified min=({win_ticks_x}, {win_ticks_z})"
                )
        min_nw_x = n_blk * ((d_live + win_ticks_x - 1) // win_ticks_x)
        min_nw_z = n_blk * ((d_live + win_ticks_z - 1) // win_ticks_z)
        if bool(lmap.get("omit_spectator_idles", False)):
            raise ValueError("AFT-SPECTATOR-IDLE-MISSING: lowering_map omits spectator idles")
        if x_wins < min_nw_x or z_wins < min_nw_z:
            raise ValueError(
                f"WINDOW-WALL-UNDERCOUNT: (X={x_wins}, Z={z_wins}) < required per-sector Window Wall ({min_nw_x}, {min_nw_z}) "
                f"for n_blk={n_blk}, d_live={d_live}, T_win=({win_ticks_x}, {win_ticks_z})"
            )

    return {
        "strict_v4": True,
        "clock_unit": clock_unit,
        "clock_kappa": clock_kappa,
        "min_logical_depth_v2": min_d_v2,
        "pipeline_depth": k_pipe,
        "pipeline_buffer_qubits": b_pipe,
        "active_span_ticks": active_span,
    }


def audit_lowering(
    spec: dict[str, Any],
    logical_out: list[dict[str, Any]],
    sched_info: dict[str, Any],
    ft_info: dict[str, Any],
    *,
    strict: bool = True,
    strict_v4: bool = False,
) -> dict[str, Any]:
    """Audit binding between verified `logical_checks`, `lowering_map`, `schedule`, and `ft_bound`."""
    if strict and not logical_out:
        raise ValueError("LOWERING-MISSING: ftqc_algo_cert-3 requires non-empty verified logical_checks")

    sched = spec.get("schedule", {})
    ftb = spec.get("ft_bound", {})

    # Enforce active-box non-trivial location counts globally in strict mode
    if sched.get("mode") == "macro-boxes":
        for idx, b in enumerate(sched.get("boxes", [])):
            bk = b.get("kind")
            if strict and bk in ("active", "factory"):
                area = (int(b["q_end"]) - int(b["q_start"])) * (int(b["t_end"]) - int(b["t_start"]))
                locs = int(b["locations"])
                if locs < area:
                    raise ValueError(
                        f"ACTIVE-LOCATIONS-UNDERSTATED: boxes[{idx}] ({bk} {b.get('name', '')!r}) "
                        f"declares locations={locs} < box area={area}"
                    )

    causality_summary = verify_schedule_causality(sched, require_zero_wait=bool(spec.get("require_zero_wait", False)))

    req = extract_required_logical_counts(logical_out)
    lmap = spec.get("lowering_map")
    if lmap is None:
        if strict:
            raise ValueError("LOWERING-MISSING: ftqc_algo_cert-3 requires explicit lowering_map")
        return {"validated": False, "reason": "legacy-no-lowering-map", "causality": causality_summary}

    if not isinstance(lmap, dict):
        raise ValueError("LOWERING-MISSING: lowering_map must be a dict")

    # 1. Classical reaction latency enforcement
    delta_lat = _nonneg_int(lmap.get("reaction_latency_ticks", 0), "lowering_map.reaction_latency_ticks")
    for idx, dep in enumerate(lmap.get("conditional_dependencies", [])):
        t_m = _nonneg_int(dep["t_meas"], f"conditional_dependencies[{idx}].t_meas")
        t_f = _nonneg_int(dep["t_fix"], f"conditional_dependencies[{idx}].t_fix")
        if t_f < t_m + 1 + delta_lat:
            raise ValueError(
                f"REACTION-LATENCY-VIOLATION: dep[{idx}] t_fix={t_f} < t_meas+1+Delta_lat={t_m + 1 + delta_lat}"
            )

    min_d_ticks = _pos_int(lmap.get("min_logical_depth_ticks", 1), "lowering_map.min_logical_depth_ticks")
    if int(sched_info["D_ticks"]) < min_d_ticks:
        raise ValueError(
            f"LOWERING-MISSING: schedule D_ticks={sched_info['D_ticks']} < lowering min_logical_depth_ticks={min_d_ticks}"
        )

    # 2. Check magic-resource conservation (directional typed conservation under v4 `B1`)
    ft_eng = ftb.get("engine", "")
    strict_v4_mode = bool(
        strict_v4
        or (int(spec.get("schema_version") or 0) >= 4)
        or (spec.get("cert_schema") == "ftqc_algo_cert-4")
        or (ft_eng == "composed-zones")
    )
    magic_map = lmap.get("magic_resource_weights", {"T": 1, "TDG": 1, "AND": 1, "CCX": 1, "CCZ": 1})
    res_equiv = lmap.get("resource_to_magic_units", {})

    if strict and strict_v4_mode:
        if isinstance(res_equiv, dict):
            for rk_e, rv_e in res_equiv.items():
                if type(rv_e) is not int or rv_e != 1:
                    raise ValueError(
                        f"MAGIC-UNIT-OVERRIDE-FORBIDDEN: resource_to_magic_units[{rk_e!r}]={rv_e!r} != 1 forbidden under ftqc_algo_cert-4"
                    )
        if isinstance(magic_map, dict):
            for mk in _MAGIC_GATE_KEYS:
                if mk in magic_map:
                    mw = magic_map[mk]
                    if type(mw) is not int or mw < 1:
                        raise ValueError(
                            f"MAGIC-UNIT-OVERRIDE-FORBIDDEN: cannot weaken magic_resource_weights[{mk!r}]={mw!r} < 1 under ftqc_algo_cert-4"
                        )

    needed_magic_units = (
        int(magic_map.get("T", 1)) * req["t_ops"]
        + int(magic_map.get("AND", 1)) * req["and_ops"]
        + int(magic_map.get("CCX", 1)) * req["ccx_ops"]
        + int(magic_map.get("CCZ", 1)) * req["ccz_ops"]
    )

    # Index factory metadata from both ft_bound.factories (list/dict) and derived ft_info.factories
    fac_meta_by_res: dict[str, dict[str, Any]] = {}
    raw_ftb_facs = ftb.get("factories")
    if isinstance(raw_ftb_facs, list):
        for fm in raw_ftb_facs:
            if isinstance(fm, dict) and fm.get("resource") is not None:
                fac_meta_by_res[str(fm["resource"])] = fm
    elif isinstance(raw_ftb_facs, dict):
        for rk_f, fm in raw_ftb_facs.items():
            if isinstance(fm, dict):
                fac_meta_by_res[str(rk_f)] = fm
    raw_info_facs = ft_info.get("factories")
    if isinstance(raw_info_facs, dict):
        for rk_f, fm in raw_info_facs.items():
            if isinstance(fm, dict):
                merged_fm = dict(fac_meta_by_res.get(str(rk_f), {}))
                merged_fm.update(fm)
                fac_meta_by_res[str(rk_f)] = merged_fm

    res_supply_map: dict[str, int] = {}
    covered_magic_units = 0
    if ft_eng in (
        "windowed-matching-peierls",
        "windowed-cluster-cert",
        "windowed-percolation-cert",
        "windowed-symplectic-cluster-cert",
        "concat-rs-bb",
        "concat-rs-uhr",
        "concat-2d-grid",
        "aft-correlated-cert",
        "aft-correlated-cert-2",
        "composed-zones",
    ):
        cons_res = ftb.get("consumed_resources", {})
        for rkind, rcnt in cons_res.items():
            rc_i = int(rcnt)
            res_supply_map[str(rkind)] = res_supply_map.get(str(rkind), 0) + rc_i
            mult = 1 if strict_v4_mode else int(res_equiv.get(rkind, 1))
            if strict_v4_mode:
                fam_c = _classify_magic_resource(str(rkind), fac_meta_by_res.get(str(rkind)))
                if fam_c != "NON_MAGIC":
                    covered_magic_units += rc_i * mult
            else:
                covered_magic_units += rc_i * mult
    elif ft_eng == "cone-tail":
        led = ft_info.get("ledger", {})
        res_dict = led.get("resources", {})
        for rkind, rcnt in res_dict.items():
            if rkind == "std":
                continue
            rc_i = int(rcnt)
            res_supply_map[str(rkind)] = res_supply_map.get(str(rkind), 0) + rc_i
            mult = 1 if strict_v4_mode else int(res_equiv.get(rkind, 1))
            covered_magic_units += rc_i * mult
    elif ft_eng == "composed-cone-stages":
        agg = ft_info.get("aggregated_resources", {})
        for rkind, rcnt in agg.items():
            rc_i = int(rcnt)
            res_supply_map[str(rkind)] = res_supply_map.get(str(rkind), 0) + rc_i
            mult = 1 if strict_v4_mode else int(res_equiv.get(rkind, 1))
            covered_magic_units += rc_i * mult
    elif ft_eng == "exrec-renorm":
        wl_counts = ftb.get("renorm_spec", {}).get("workload", {}).get("logical_counts", {})
        cov_ex = int(wl_counts.get("magic", 0))
        covered_magic_units += cov_ex
        res_supply_map["t"] = cov_ex

    if strict and needed_magic_units > 0 and covered_magic_units < needed_magic_units:
        raise ValueError(
            f"LOWERING-MISSING: ft_bound covers only {covered_magic_units} magic units < required logical {needed_magic_units}"
        )

    if strict and strict_v4_mode and res_supply_map:
        sup_t = 0
        sup_ccz = 0
        for rk_s, cnt_s in res_supply_map.items():
            fam = _classify_magic_resource(rk_s, fac_meta_by_res.get(rk_s))
            if fam == "T_FAMILY":
                sup_t += cnt_s
            elif fam == "CCZ_FAMILY":
                sup_ccz += cnt_s
        calls_n = max(1, int(spec.get("calls", 1)))
        n_t_req = calls_n * int(req["t_ops"])
        n_ccz_req = calls_n * (int(req["ccz_ops"]) + int(req["ccx_ops"]) + int(req["and_ops"]))
        if n_t_req > sup_t:
            raise ValueError(
                f"MAGIC-TYPE-MISMATCH: required logical T/TDG gates ({n_t_req}) exceed T-family supply ({sup_t}); "
                f"CCZ supply ({sup_ccz}) cannot pay for T/TDG gates"
            )
        surplus_t = sup_t - n_t_req
        if n_ccz_req > sup_ccz + (surplus_t // 4):
            raise ValueError(
                f"MAGIC-TYPE-MISMATCH: required CCZ/CCX/AND gates ({n_ccz_req}) exceed "
                f"CCZ-family supply ({sup_ccz}) + floor((T_sup - T_ops)/4) ({surplus_t // 4})"
            )

    # 3. Check Clifford/window count coverage for windowed engines
    if strict and ft_eng == "windowed-matching-peierls":
        total_windows = sum(int(w.get("count", 1)) for w in ftb.get("clifford_windows", []))
        min_windows = int(lmap.get("min_clifford_windows", req["clifford_ops_total"] + req["magic_ops_total"]))
        if total_windows < min_windows:
            raise ValueError(
                f"LOWERING-MISSING: clifford_windows total count {total_windows} < lowered requirement {min_windows}"
            )
        min_spec_mem = int(lmap.get("min_spectator_memory_windows", 0))
        if min_spec_mem > 0:
            spec_mem = sum(
                int(w.get("count", 1))
                for w in ftb.get("clifford_windows", [])
                if str(w.get("kind")) == "surface_memory"
            )
            if spec_mem < min_spec_mem:
                raise ValueError(
                    f"SPECTATOR-MEMORY-MISSING: surface_memory windows {spec_mem} < required {min_spec_mem}"
                )
    elif strict and ft_eng == "windowed-percolation-cert":
        total_perc_wins = sum(int(c.get("count", 1)) for c in ftb.get("certified_percolation_terms", []))
        min_windows = int(lmap.get("min_percolation_windows", lmap.get("min_cluster_windows", 1)))
        if total_perc_wins < min_windows:
            raise ValueError(
                f"LOWERING-MISSING: percolation windows count {total_perc_wins} < lowered requirement {min_windows}"
            )
        bp = lmap.get("block_packing")
        if isinstance(bp, dict):
            req_k = int(bp["required_logical_qubits"])
            k_blk = int(bp["k_block"])
            n_blk = int(bp["n_blocks"])
            if n_blk <= 0 or k_blk <= 0 or n_blk * k_blk < req_k:
                raise ValueError(
                    f"LOWERING-PACKING-INSUFFICIENT: {n_blk} * {k_blk} = {n_blk * k_blk} < required {req_k}"
                )
            if total_perc_wins < n_blk:
                raise ValueError(
                    f"LOWERING-MISSING: percolation windows count {total_perc_wins} < n_blocks {n_blk}"
                )
            min_bridge = int(bp.get("min_bridge_qubits", 0))
            if min_bridge > 0 and int(ftb.get("surgery_bridge_qubits", 0)) < min_bridge:
                raise ValueError(
                    f"SURGERY-BRIDGE-UNDERPRICED: surgery_bridge_qubits {ftb.get('surgery_bridge_qubits', 0)} < {min_bridge}"
                )
            req_phys_blk = max((int(blk.get("physical_qubits_per_block", 0)) for blk in ft_info.get("blocks", [])), default=0)
            rb = ft_info.get("resource_breakdown", {})
            non_fac_q = int(rb.get("Q_peak", 0)) - int(rb.get("factory_qubits", 0)) - int(rb.get("surgery_bridge_qubits", 0))
            if req_phys_blk > 0 and non_fac_q < n_blk * req_phys_blk:
                raise ValueError(
                    f"UNCOSTED-ANCILLA-RETRY: non-factory qubits {non_fac_q} < n_blocks({n_blk}) * physical_qubits_per_block({req_phys_blk})"
                )
    elif strict and ft_eng == "windowed-symplectic-cluster-cert":
        total_symp_wins = sum(int(c.get("count", 1)) for c in ftb.get("certified_symplectic_cluster_terms", []))
        min_windows = int(lmap.get("min_symplectic_cluster_windows", lmap.get("min_cluster_windows", 1)))
        if total_symp_wins < min_windows:
            raise ValueError(
                f"LOWERING-MISSING: symplectic cluster windows count {total_symp_wins} < lowered requirement {min_windows}"
            )
        bp = lmap.get("block_packing")
        if isinstance(bp, dict):
            req_k = int(bp["required_logical_qubits"])
            k_blk = int(bp["k_block"])
            n_blk = int(bp["n_blocks"])
            if n_blk <= 0 or k_blk <= 0 or n_blk * k_blk < req_k:
                raise ValueError(
                    f"LOWERING-PACKING-INSUFFICIENT: {n_blk} * {k_blk} = {n_blk * k_blk} < required {req_k}"
                )
            if total_symp_wins < n_blk:
                raise ValueError(
                    f"LOWERING-MISSING: symplectic cluster windows count {total_symp_wins} < n_blocks {n_blk}"
                )
            min_bridge = int(bp.get("min_bridge_qubits", 0))
            if min_bridge > 0 and int(ftb.get("surgery_bridge_qubits", 0)) < min_bridge:
                raise ValueError(
                    f"SURGERY-BRIDGE-UNDERPRICED: surgery_bridge_qubits {ftb.get('surgery_bridge_qubits', 0)} < {min_bridge}"
                )
            req_phys_blk = max((int(blk.get("physical_qubits_per_block", 0)) for blk in ft_info.get("blocks", [])), default=0)
            rb = ft_info.get("resource_breakdown", {})
            non_fac_q = int(rb.get("Q_peak", 0)) - int(rb.get("factory_qubits", 0)) - int(rb.get("surgery_bridge_qubits", 0))
            if req_phys_blk > 0 and non_fac_q < n_blk * req_phys_blk:
                raise ValueError(
                    f"UNCOSTED-ANCILLA-RETRY: non-factory/non-bridge qubits {non_fac_q} < n_blocks({n_blk}) * physical_qubits_per_block({req_phys_blk})"
                )
    elif strict and ft_eng in ("windowed-cluster-cert", "concat-rs-bb", "concat-rs-uhr"):
        total_cluster_wins = sum(int(c.get("count", 1)) for c in ftb.get("certified_cluster_terms", []))
        if "qldpc_study" in ftb:
            total_cluster_wins += int(lmap.get("live_qldpc_windows", 1))
        min_windows = int(lmap.get("min_cluster_windows", 1))
        if total_cluster_wins < min_windows:
            raise ValueError(
                f"LOWERING-MISSING: cluster windows count {total_cluster_wins} < lowered requirement {min_windows}"
            )
        bp = lmap.get("block_packing")
        if isinstance(bp, dict):
            req_k = int(bp["required_logical_qubits"])
            k_blk = int(bp["k_block"])
            n_blk = int(bp["n_blocks"])
            if n_blk <= 0 or k_blk <= 0 or n_blk * k_blk < req_k:
                raise ValueError(
                    f"LOWERING-PACKING-INSUFFICIENT: {n_blk} * {k_blk} = {n_blk * k_blk} < required {req_k}"
                )
            if total_cluster_wins < n_blk:
                raise ValueError(
                    f"LOWERING-MISSING: cluster windows count {total_cluster_wins} < n_blocks {n_blk}"
                )
            min_bridge = int(bp.get("min_bridge_qubits", 0))
            if min_bridge > 0 and int(ftb.get("surgery_bridge_qubits", 0)) < min_bridge:
                raise ValueError(
                    f"SURGERY-BRIDGE-UNDERPRICED: surgery_bridge_qubits {ftb.get('surgery_bridge_qubits', 0)} < {min_bridge}"
                )

    elif strict and ft_eng == "aft-correlated-cert":
        if spec.get("connectivity") != "All-to-All":
            raise ValueError("AFT-CONNECTIVITY-VIOLATION: aft-correlated-cert requires All-to-All connectivity")
        total_aft_wins = sum(int(w.get("count", 1)) for w in ftb.get("aft_windows", []))
        min_aft = int(lmap.get("min_aft_windows", 1))
        if total_aft_wins < min_aft:
            raise ValueError(
                f"LOWERING-MISSING: aft_windows total count {total_aft_wins} < lowered requirement {min_aft}"
            )
    elif strict and ft_eng == "composed-zones":
        if not ft_info.get("zones"):
            raise ValueError("COMPOSED-ZONES-MISSING: ft_info.zones cannot be empty")
        if not ft_info.get("blocks"):
            raise ValueError("LOWERING-MISSING: composed-zones requires non-empty certified blocks")
    elif strict and ft_eng == "aft-correlated-cert-2":
        pv_done = ft_info.get("placed_verification")
        q_sha = None
        for chk in spec.get("logical_checks", []):
            if isinstance(chk, dict) and chk.get("kind") == "qasm3-arith" and isinstance(chk.get("qasm3"), str):
                import hashlib

                q_sha = hashlib.sha256(chk["qasm3"].encode("utf-8")).hexdigest()
                break
        if not (isinstance(pv_done, dict) and pv_done.get("verified") and q_sha and pv_done.get("qasm_sha256") == q_sha):
            from ftqc_aft.placed_verify import verify_placed_spec

            verify_placed_spec(spec, strict=True)
    elif ft_eng == "concat-2d-grid":
        from .concat_2d_grid import validate_concat_2d_grid_lowering

        validate_concat_2d_grid_lowering(spec, logical_out, sched_info, ft_info, strict=strict)

    pw_lmap = lmap.get("placed_windows") if isinstance(lmap, dict) else None
    need_nl_check = pw_lmap is not None or bool(spec.get("strict_netlist", False)) or (strict and ft_eng == "composed-zones")
    div_lbl = str(spec.get("division_name") or spec.get("division_id") or ftb.get("division_name") or ftb.get("division_id") or "")
    if need_nl_check and div_lbl:
        low_div = div_lbl.lower()
        if spec.get("connectivity") == "All-to-All" and ("2d-grid" in low_div or "2d_grid" in low_div or "grid surface" in low_div):
            raise ValueError(f"DIVISION-LABEL-MISMATCH: All-to-All incompatible with division {div_lbl!r}")
        if spec.get("connectivity") == "2D-Grid" and "all-to-all" in low_div:
            raise ValueError(f"DIVISION-LABEL-MISMATCH: 2D-Grid incompatible with division {div_lbl!r}")
    qasm_chks_nl = [c for c in spec.get("logical_checks", []) if isinstance(c, dict) and isinstance(c.get("qasm3"), str)]
    if strict and len({c["qasm3"] for c in qasm_chks_nl}) > 1:
        raise ValueError("ARITH-BINDING-SPLIT: multiple distinct qasm3 logical_checks forbidden under strict lowering audit")
    q_chk_nl = qasm_chks_nl[0] if qasm_chks_nl else None
    if need_nl_check and q_chk_nl is not None:
        from ftqc_lang.composed_zones import validate_netlist_against_composed_zones
        from ftqc_lang.netlist_checker import verify_placed_netlist

        if strict and ft_eng == "composed-zones" and (not isinstance(pw_lmap, list) or not pw_lmap):
            raise ValueError(
                "LOWERING-MISSING: strict composed-zones requires non-empty lowering_map.placed_windows when QASM3 is present"
            )
        act_boxes_nl = [b for b in spec.get("schedule", {}).get("boxes", []) if b.get("kind") == "active"]
        act_span_nl = (
            max(int(b["t_end"]) for b in act_boxes_nl) - min(int(b["t_start"]) for b in act_boxes_nl)
            if act_boxes_nl
            else int(spec.get("schedule", {}).get("D_ticks", 0))
        )
        bridges_nl = ftb.get("bridges", [])
        res_bar_nl = lmap.get("reserved_barrier_qubits") if isinstance(lmap, dict) else None
        if res_bar_nl is None:
            res_bar_nl = ftb.get("reserved_barrier_qubits")
        if res_bar_nl is None:
            res_bar_nl = sum(
                int(br.get("bridge_qubits", 0))
                for br in bridges_nl
                if br.get("kind") == "placement_b_knill"
            )
        res_br_nl = None
        if ft_eng == "composed-zones":
            fac_q_nl = int(sched_info.get("peak_factory_qubits", 0)) or sum(
                int(fb.get("q_span", 0)) for fb in sched_info.get("factories", [])
            )
            zone_q_nl = sum(int(z.get("total_physical_qubits", 0)) for z in ft_info.get("zones", []))
            res_br_nl = max(0, int(sched_info.get("Q_peak", 0)) - fac_q_nl - zone_q_nl - int(res_bar_nl or 0))
        from ftqc_lang.ir import _derive_netlist_oracle_constraints

        _o_min_wt, _z_d_blk, _z_st_blk = (
            _derive_netlist_oracle_constraints(ftb.get("zones", []))
            if ft_eng == "composed-zones" and isinstance(ftb, dict)
            else ({}, {}, {})
        )
        nl_audit = verify_placed_netlist(
            qasm_text=q_chk_nl["qasm3"],
            placed_windows=pw_lmap if isinstance(pw_lmap, list) else [],
            magic_templates=lmap.get("magic_templates") if isinstance(lmap, dict) else None,
            reaction_latency_ticks=int(lmap.get("reaction_latency_ticks", 0)) if isinstance(lmap, dict) else 0,
            active_span_ticks=act_span_nl,
            reserved_barrier_qubits=int(res_bar_nl or 0),
            bridges=bridges_nl,
            min_aft_windows_declared=lmap.get("min_aft_windows") if isinstance(lmap, dict) else None,
            connectivity=spec.get("connectivity"),
            division_name=div_lbl or None,
            reserved_bridge_qubits=res_br_nl,
            oracle_min_window_ticks=_o_min_wt or None,
            zone_distance_by_block=_z_d_blk or None,
            zone_stride_by_block=_z_st_blk or None,
        )
        if strict and ft_eng == "composed-zones":
            validate_netlist_against_composed_zones(nl_audit, ftb, ft_info, sched_info)

    if strict and ft_eng in ("concat-rs-bb", "concat-rs-uhr"):
        lp_map = lmap.get("lowering_path")
        lgl_ft = ftb.get("logical_gate_lowering")
        lp_ft = lgl_ft.get("path") if isinstance(lgl_ft, dict) else None
        if lp_map not in ("path1_fetch_alu", "path2_transversal_rs") or lp_ft != lp_map:
            raise ValueError(
                f"C77-UNCOSTED-OUTER-LOGICAL-GATE: concat-rs-bb requires matching lowering_path & logical_gate_lowering.path in ('path1_fetch_alu', 'path2_transversal_rs'), got {lp_map!r} / {lp_ft!r}"
            )
        if lp_map == "path1_fetch_alu":
            hot_alu = lgl_ft.get("hot_alu", {}) if isinstance(lgl_ft, dict) else {}
            lg1 = lgl_ft.get("lg1_transfer", {}) if isinstance(lgl_ft, dict) else {}
            d_outer_v = int(ftb.get("outer_code", {}).get("d_outer", 3))
            n_outer_v = int(ftb.get("outer_code", {}).get("n_outer", 6))
            if int(hot_alu.get("d_hot", 0)) < 5 or int(lg1.get("d_hot", 0)) < 5:
                raise ValueError("C78-HOT-ALU-UNSHIELDED: d_hot < 5")
            if int(lg1.get("r_maj", 0)) < d_outer_v or int(lg1.get("w_blk", 0)) < n_outer_v:
                raise ValueError("C78-LG1-UNDERWEIGHT-SUPPORT: r_maj < d_outer or w_blk < n_outer")
            if bool(ftb.get("direct_magic_into_multi_block_rs", False)):
                raise ValueError("C79-DIRECT-MAGIC-INJECTION-INTO-RS: forbidden")
        elif lp_map == "path2_transversal_rs":
            q_facs = ftb.get("qldpc_factories", {})
            for rk, qf in (q_facs.items() if isinstance(q_facs, dict) else ()):
                if isinstance(qf, dict) and str(qf.get("scheme", "")) not in ("two-tier-rs-ccz", "uhr-two-tier-rs-ccz"):
                    raise ValueError(f"C79-INVALID-PATH2-MAGIC: {rk!r} uses {qf.get('scheme')!r}")

    out = {
        "validated": True,
        "reaction_latency_ticks": delta_lat,
        "required_logical_counts": req,
        "needed_magic_units": needed_magic_units,
        "covered_magic_units": covered_magic_units,
        "causality": causality_summary,
    }
    if strict_v4:
        out["v4_audit"] = _audit_lowering_v4(spec, logical_out, sched_info, ft_info, lmap, req, delta_lat)
    return out
