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


def audit_lowering(
    spec: dict[str, Any],
    logical_out: list[dict[str, Any]],
    sched_info: dict[str, Any],
    ft_info: dict[str, Any],
    *,
    strict: bool = True,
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

    # 2. Check magic-resource conservation (logical T/CCX/CCZ/AND -> ft_bound consumed_resources or cone ledger)
    ft_eng = ftb.get("engine", "")
    # Cost weight per logical op: e.g. T=1 magic unit, CCX/CCZ/AND = 4 T or 1 ccz/and2, or explicit mapping
    magic_map = lmap.get("magic_resource_weights", {"T": 1, "TDG": 1, "AND": 1, "CCX": 1, "CCZ": 1})
    needed_magic_units = (
        int(magic_map.get("T", 1)) * req["t_ops"]
        + int(magic_map.get("AND", 1)) * req["and_ops"]
        + int(magic_map.get("CCX", 1)) * req["ccx_ops"]
        + int(magic_map.get("CCZ", 1)) * req["ccz_ops"]
    )

    covered_magic_units = 0
    if ft_eng in ("windowed-matching-peierls", "windowed-cluster-cert", "windowed-percolation-cert", "windowed-symplectic-cluster-cert", "concat-rs-bb", "concat-2d-grid"):
        cons_res = ftb.get("consumed_resources", {})
        res_equiv = lmap.get("resource_to_magic_units", {})
        for rkind, rcnt in cons_res.items():
            mult = int(res_equiv.get(rkind, 1))
            covered_magic_units += int(rcnt) * mult
    elif ft_eng == "cone-tail":
        led = ft_info.get("ledger", {})
        res_dict = led.get("resources", {})
        res_equiv = lmap.get("resource_to_magic_units", {})
        for rkind, rcnt in res_dict.items():
            if rkind == "std":
                continue
            mult = int(res_equiv.get(rkind, 1))
            covered_magic_units += int(rcnt) * mult
    elif ft_eng == "composed-cone-stages":
        agg = ft_info.get("aggregated_resources", {})
        res_equiv = lmap.get("resource_to_magic_units", {})
        for rkind, rcnt in agg.items():
            mult = int(res_equiv.get(rkind, 1))
            covered_magic_units += int(rcnt) * mult
    elif ft_eng == "exrec-renorm":
        wl_counts = ftb.get("renorm_spec", {}).get("workload", {}).get("logical_counts", {})
        covered_magic_units += int(wl_counts.get("magic", 0))

    if strict and needed_magic_units > 0 and covered_magic_units < needed_magic_units:
        raise ValueError(
            f"LOWERING-MISSING: ft_bound covers only {covered_magic_units} magic units < required logical {needed_magic_units}"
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
    elif strict and ft_eng in ("windowed-cluster-cert", "concat-rs-bb"):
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

    elif ft_eng == "concat-2d-grid":
        from .concat_2d_grid import validate_concat_2d_grid_lowering

        validate_concat_2d_grid_lowering(spec, logical_out, sched_info, ft_info, strict=strict)

    if strict and ft_eng == "concat-rs-bb":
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
                if isinstance(qf, dict) and str(qf.get("scheme", "")) != "two-tier-rs-ccz":
                    raise ValueError(f"C79-INVALID-PATH2-MAGIC: {rk!r} uses {qf.get('scheme')!r}")

    return {
        "validated": True,
        "reaction_latency_ticks": delta_lat,
        "required_logical_counts": req,
        "needed_magic_units": needed_magic_units,
        "covered_magic_units": covered_magic_units,
        "causality": causality_summary,
    }
