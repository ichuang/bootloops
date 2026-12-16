"""Compile/lift L-PPM compute & factory DAG schedules onto certified Price Cards (Grid & Free)."""
from __future__ import annotations

import copy
import re
from typing import Any, Dict, List, Set, Tuple

try:
    from verifier.core.lppm_expr import BoolExpr as _BoolExpr
except ImportError:
    _BoolExpr = None


def _expr_vars(expr_val: Any) -> Set[str]:
    if expr_val is None:
        return set()
    if _BoolExpr is not None:
        return set(_BoolExpr(str(expr_val)).vars)
    return {tok for tok in re.findall(r"[A-Za-z_][A-Za-z0-9_]*", str(expr_val))}


def _flatten_io(io_spec: Dict[str, Any]) -> List[str]:
    out: List[str] = []
    for v in io_spec.values():
        if isinstance(v, list):
            for item in v:
                if isinstance(item, list):
                    out.extend(str(q) for q in item)
                else:
                    out.append(str(item))
        elif isinstance(v, str):
            out.append(v)
    return out


def count_factory_primitives(fac: Dict[str, Any], *, d_mem: int = 1) -> Tuple[Dict[str, int], int]:
    """Count exact active physical card primitives (IO, PPM_IN, PPM_X, MEM) inside a factory."""
    del d_mem
    sched = fac["schedule"]
    by_t = {int(c["t"]): c for c in sched["cycles"]}
    t_run = int(sched["T_run"])
    counts = {"IO": 0, "PPM_IN": 0, "PPM_X": 0, "MEM": 0}
    alive: Set[str] = set()
    w_peak = int(sched.get("W_peak", 0))
    obs_w = 0
    for t in range(1, t_run + 1):
        cyc = by_t.get(t)
        if cyc:
            for op in cyc.get("alloc", []):
                kind = op.get("op")
                if kind == "INIT":
                    counts["IO"] += 1
                    alive.add(str(op["q"]))
                elif kind == "MAGIC_IN":
                    qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
                    alive.update(qs)
                elif kind == "RAW_T":
                    alive.add(str(op["q"]))
            obs_w = max(obs_w, len(alive))
            for op in cyc.get("ppms", []):
                supp = set((op.get("pauli") or {}).keys()) | set((op.get("cond_pauli") or {}).keys())
                if len(supp) <= 1:
                    counts["PPM_IN"] += 1
                else:
                    counts["PPM_X"] += 1
            counts["MEM"] += len(alive)
            for op in cyc.get("meas", []):
                counts["IO"] += 1
                alive.discard(str(op["q"]))
        else:
            counts["MEM"] += len(alive)
    eff_w = max(w_peak, obs_w, 1)
    return {k: v for k, v in counts.items() if v > 0}, eff_w


def lift_schedule(
    comp_in: Dict[str, Any],
    dag_in: Dict[str, Any],
    card: Dict[str, Any],
    contract: Dict[str, Any],
    *,
    board: str,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Lift a logical `(compute, dag)` onto `card` under `contract` (`grid` or `free`)."""
    comp = copy.deepcopy(comp_in)
    dag = copy.deepcopy(dag_in)
    prims = {p["primitive"]: p for p in card["primitives"]}
    ell = int(contract["reaction_latency_ticks"])
    target_eps = "1e-6" if board == "anchored" else "1e-3"

    inj_err_obj = prims["INJ"]["certified_error"]
    inj_eps_str = (
        inj_err_obj.get("measured_upper")
        if board == "measured"
        else (inj_err_obj.get("anchored_upper") or inj_err_obj.get("measured_upper"))
    )
    dag["p_raw"] = str(inj_eps_str)
    dag["target_epsilon"] = target_eps

    fp_mem = int(prims["MEM"]["footprint_qubits"])
    d_mem = int(prims["MEM"]["duration_ticks"])
    d_ppm_in = int(prims["PPM_IN"]["duration_ticks"])
    d_ppm_x = int(prims["PPM_X"]["duration_ticks"])
    d_inj = int(prims["INJ"]["duration_ticks"])
    d_io = int(prims["IO"]["duration_ticks"])

    for fac in dag.get("factories", []):
        for inp in fac.get("inputs", []):
            inp["twirl"] = "M_T=S*X"
        pcounts, eff_w = count_factory_primitives(fac, d_mem=d_mem)
        fac["physical_primitive_counts"] = pcounts
        fac["physical_w_peak"] = eff_w * fp_mem

    all_qubits: List[str] = list(_flatten_io(comp["io_qubits"]))
    seen_q: Set[str] = set(all_qubits)
    for cyc in comp["cycles"]:
        for op in cyc.get("alloc", []):
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            for q in qs:
                if q not in seen_q:
                    seen_q.add(q)
                    all_qubits.append(q)

    blocks: Dict[str, Dict[str, Any]] = {}
    q_to_block: Dict[str, Dict[str, Any]] = {}
    for idx, q in enumerate(all_qubits):
        bid = f"b{idx}"
        blocks[bid] = {"coord": [idx, 0]}
        q_to_block[q] = {"block": bid, "slot": 0}

    cycle_start_tick: Dict[str, int] = {}
    ppm_ops_phys: Dict[str, List[Dict[str, Any]]] = {}
    bit_meas_tick: Dict[str, int] = {}
    batch_first_use_tick: Dict[str, int] = {}
    prev_end = 0

    def _cond_ready(expr_val: Any) -> int:
        req = 1
        for v in _expr_vars(expr_val):
            req = max(req, bit_meas_tick[v] + ell + 1)
        return req

    for cyc in comp["cycles"]:
        ct = int(cyc["t"])
        t0 = prev_end + 1
        for op in cyc.get("pre_clif", []):
            t0 = max(t0, _cond_ready(op.get("cond")))

        cycle_start_tick[str(ct)] = t0

        alloc_end: Dict[str, int] = {}
        max_alloc_end = t0 - 1
        for op in cyc.get("alloc", []):
            kind = op["op"]
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            if kind == "MAGIC_IN":
                bid = str(op["batch_id"])
                prev_u = batch_first_use_tick.get(bid)
                batch_first_use_tick[bid] = t0 if prev_u is None else min(prev_u, t0)
                continue
            dur_a = d_inj if kind == "RAW_T" else d_io
            a_end = t0 + dur_a - 1
            for q in qs:
                b = q_to_block[q]["block"]
                alloc_end[b] = max(alloc_end.get(b, 0), a_end)
            max_alloc_end = max(max_alloc_end, a_end)

        block_busy_until: Dict[str, int] = dict(alloc_end)
        max_op_end = max(t0, max_alloc_end)
        cyc_ppm_meta: List[Dict[str, Any]] = []

        ppms = cyc.get("ppms", [])
        for idx_p, op in enumerate(ppms):
            supp_q = list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys())
            supp_blocks = sorted({str(q_to_block[str(q)]["block"]) for q in supp_q})
            pt0 = max(t0, _cond_ready(op.get("cond")))
            for _, ent in (op.get("cond_pauli") or {}).items():
                pt0 = max(pt0, _cond_ready(ent.get("cond")))
            for b in supp_blocks:
                if b in block_busy_until:
                    pt0 = max(pt0, block_busy_until[b] + 1)

            if len(supp_blocks) <= 1:
                pt1 = pt0 + d_ppm_in - 1
                cyc_ppm_meta.append({"t_start": pt0})
            else:
                tile = f"tile_c{ct}_p{idx_p}"
                pt1 = pt0 + d_ppm_x - 1
                cyc_ppm_meta.append({"t_start": pt0, "routing_tiles": [tile]})

            for b in supp_blocks:
                block_busy_until[b] = pt1
            bit_meas_tick[str(op["out"])] = pt1
            max_op_end = max(max_op_end, pt1)

        if ppms:
            ppm_ops_phys[str(ct)] = cyc_ppm_meta

        for op in cyc.get("post_clif", []):
            max_op_end = max(max_op_end, _cond_ready(op.get("cond")))

        has_pre = bool(ppms or cyc.get("alloc"))
        meas_list = cyc.get("meas", [])
        if meas_list:
            mt0 = (max_op_end + 1) if has_pre else t0
            for op in meas_list:
                mt0 = max(mt0, _cond_ready(op.get("cond")))
            mt1 = mt0 + d_io - 1
            for op in meas_list:
                bit_meas_tick[str(op["out"])] = mt1
            max_op_end = max(max_op_end, mt1)

        prev_end = max(t0 + d_mem - 1, max_op_end)

    for b in dag.get("batches", []):
        bid = b["batch_id"]
        if bid in batch_first_use_tick:
            b["t_done_phys"] = max(1, batch_first_use_tick[bid] - 1)
        else:
            b["t_done_phys"] = max(1, int(b["t_done"]) * d_mem)

    comp["physical"] = {
        "card_digest": card["card_digest"],
        "blocks": blocks,
        "qubit_to_block": q_to_block,
        "cycle_start_tick": cycle_start_tick,
        "ppm_ops": ppm_ops_phys,
    }
    return comp, dag
