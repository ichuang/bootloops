"""Compile/lift L-PPM compute & factory DAG schedules onto certified Price Cards (Grid & Free)."""
from __future__ import annotations

import copy
import gzip
import json
import re
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

try:
    from verifier.core.lppm_expr import BoolExpr as _BoolExpr
except ImportError:
    _BoolExpr = None

try:
    from lppm_reference import dag as _lppm_dag
except ImportError:
    _lppm_dag = None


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


def _reject_float(tok: str) -> None:
    raise ValueError(f"floating-point literal {tok!r} in exact-arithmetic input")


def _load_json_exact(path: Path) -> Dict[str, Any]:
    with (gzip.open(path, "rt", encoding="utf-8") if path.suffix == ".gz" else path.open("rt", encoding="utf-8")) as fh:
        return json.load(fh, parse_float=_reject_float, parse_constant=_reject_float)


def _find_factory_file(name: str, search_dirs: Optional[List[Path]] = None) -> Path:
    here = Path(__file__).resolve()
    candidates: List[Path] = []
    if search_dirs:
        for d in search_dirs:
            candidates.append(d / name)
    for base in (
        here.parent / "data",
        here.parent.parent / "lppm_reference" / "data" / "menu",
        here.parents[2] / "uhr_ftqc_arithmetic_competition" / "factories" / "schedules" / "track1",
        here.parents[2] / "custom_msd_arithmetic_competition" / "factories" / "schedules" / "track1",
    ):
        candidates.append(base / name)
        if name.endswith(".json.gz"):
            candidates.append(base / name.replace(".json.gz", "_cczout.json.gz"))
    for p in candidates:
        if p.is_file():
            return p
    raise FileNotFoundError(f"Could not locate factory schedule {name!r} in {candidates[:4]}")


def wire_miniature_factories(
    comp_in: Dict[str, Any],
    *,
    factory_dir: Optional[Path] = None,
    t_factory_name: str = "T1_15T_1T_d3.json.gz",
    ccz_factory_name: str = "T1_8T_1CCZ_d2.json.gz",
    include_l0: bool = False,
    track: str = "track1",
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Assign batch_id/state_idx to MAGIC_IN ops in `comp_in` and build `lppm-factory-dag-v1`."""
    if _lppm_dag is None:
        raise ImportError("lppm_reference.dag is required for wire_miniature_factories")
    comp = copy.deepcopy(comp_in)
    sdirs = [Path(factory_dir)] if factory_dir else None
    t_ccz = _lppm_dag.load_factory(str(_find_factory_file(ccz_factory_name, sdirs)))
    if include_l0:
        t_l0 = _lppm_dag.load_factory(str(_find_factory_file(t_factory_name, sdirs)))
        stack = [t_l0, t_ccz]
    else:
        stack = [t_ccz]

    magic_ev: List[Tuple[int, List[str], Dict[str, Any]]] = []
    for cyc in comp.get("cycles", []):
        ct = int(cyc["t"])
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
                magic_ev.append((ct, qs, op))

    if not magic_ev:
        dag = {
            "schema_version": "lppm-factory-dag-v1",
            "track": track,
            "p_raw": "0.001",
            "target_epsilon": "1e-3",
            "factories": [],
            "batches": [],
            "inter_stage_links": [],
        }
        return comp, dag

    dag = _lppm_dag.build_dag(magic_ev, stack, track=track)
    return comp, dag


def prepend_l0_stage(
    dag_in: Dict[str, Any],
    l0_factory: Optional[Dict[str, Any]] = None,
    *,
    factory_dir: Optional[Path] = None,
    l0_id: Optional[str] = None,
) -> Dict[str, Any]:
    """Idempotently prepend an L0 factory stage before all RAW_T-consuming factories."""
    dag = copy.deepcopy(dag_in)
    facs: List[Dict[str, Any]] = dag.get("factories", [])
    if not facs:
        return dag

    if l0_factory is None:
        sdirs = [Path(factory_dir)] if factory_dir else None
        l0_factory = _load_json_exact(_find_factory_file("T1_15T_1T_d3.json.gz", sdirs))

    base_fid = str(l0_factory["id"])
    eff_base_id = str(l0_id) if l0_id is not None else f"L0_{base_fid}"

    raw_consumers: Dict[str, Dict[str, Any]] = {}
    for fac in facs:
        has_raw = any(inp.get("source") == "RAW_T" for inp in fac.get("inputs", []))
        if has_raw:
            fid = str(fac["id"])
            if fid in (base_fid, eff_base_id) or fid.startswith(("L0_T1_15T_", "L0_T1_14T_", "L0_T1_20T_", "L0_prep_")):
                continue
            raw_consumers[fid] = fac

    if not raw_consumers:
        return dag

    l0_fac = copy.deepcopy(l0_factory)
    existing_ids = {str(f["id"]) for f in facs}
    eff_l0_id = eff_base_id if eff_base_id not in existing_ids else f"L0_prep_{base_fid}"
    l0_fac["id"] = eff_l0_id
    for inp in l0_fac.get("inputs", []):
        inp["twirl"] = "M_T=S*X"
    m_l0 = int(l0_fac["outputs"]["m_F"])

    # Record input slot (port, idx) -> consumption cycle tau inside each parent factory
    par_slots: Dict[str, List[Tuple[int, int, int]]] = {}
    for fid, par in raw_consumers.items():
        tau_map: Dict[Tuple[int, int], int] = {}
        raw_ports = {
            int(inp.get("port", idx_i))
            for idx_i, inp in enumerate(par.get("inputs", []))
            if inp.get("source") == "RAW_T"
        }
        for idx_i, inp in enumerate(par.get("inputs", [])):
            if inp.get("source") == "RAW_T":
                inp.setdefault("port", idx_i)
                inp["source"] = eff_l0_id
                inp["twirl"] = "M_T=S*X"
        for cyc in par.get("schedule", {}).get("cycles", []):
            new_alloc = []
            for op in cyc.get("alloc", []):
                if op.get("op") == "RAW_T" and int(op.get("input_port", 0)) in raw_ports:
                    port = int(op.get("input_port", 0))
                    idx = int(op["input_idx"])
                    tau_map[(port, idx)] = int(cyc["t"])
                    new_alloc.append({
                        "op": "MAGIC_IN",
                        "qubits": [op["q"]],
                        "state_type": "T",
                        "input_port": port,
                        "input_idx": idx,
                    })
                else:
                    new_alloc.append(op)
            cyc["alloc"] = new_alloc
        par_slots[fid] = sorted((port, idx, tau) for (port, idx), tau in tau_map.items())

    # Deal L0 batches to all parent batches preserving SPECIFICATION 4.3 independence
    # Group slots across parent batches ordered by (t_done, batch_id)
    par_batches = sorted(
        [b for b in dag.get("batches", []) if str(b["factory_id"]) in raw_consumers],
        key=lambda b: (int(b["t_done"]), str(b["batch_id"])),
    )
    slots_all: List[Tuple[int, int, str, int, int, int]] = []  # (slot_rank, ptd, pb_id, port, idx, t_use)
    for b in par_batches:
        pb_id = str(b["batch_id"])
        ptd = int(b["t_done"])
        par = raw_consumers[str(b["factory_id"])]
        t_par = int(par["schedule"]["T_run"])
        for slot_rank, (port, idx, tau) in enumerate(par_slots[str(b["factory_id"])]):
            slots_all.append((slot_rank, ptd, pb_id, port, idx, ptd - t_par + tau))
    slots_all.sort()

    outgoing: Dict[str, List[str]] = {}
    for lnk in dag.get("inter_stage_links", []):
        outgoing.setdefault(str(lnk["from_batch"]), []).append(str(lnk["to_batch"]))
    downstream_cache: Dict[str, Set[str]] = {}

    def _downstream(bid: str) -> Set[str]:
        if bid not in downstream_cache:
            s: Set[str] = {bid}
            for nxt in outgoing.get(bid, ()):
                s.update(_downstream(nxt))
            downstream_cache[bid] = s
        return downstream_cache[bid]

    child_groups: List[List[Tuple[str, int, int, int]]] = []
    if m_l0 <= 1:
        for _, _, pb_id, port, idx, t_use in slots_all:
            child_groups.append([(pb_id, port, idx, t_use)])
    else:
        open_groups: List[Tuple[List[Tuple[str, int, int, int]], Set[str]]] = []
        for _, _, pb_id, port, idx, t_use in slots_all:
            cone = _downstream(pb_id)
            placed_idx = -1
            for gi, (g_slots, g_cones) in enumerate(open_groups):
                if not (cone & g_cones):
                    g_slots.append((pb_id, port, idx, t_use))
                    g_cones.update(cone)
                    placed_idx = gi
                    break
            if placed_idx >= 0:
                if len(open_groups[placed_idx][0]) >= m_l0:
                    child_groups.append(open_groups.pop(placed_idx)[0])
            else:
                if len(open_groups) >= 128:
                    child_groups.append(open_groups.pop(0)[0])
                open_groups.append(([(pb_id, port, idx, t_use)], set(cone)))
        for g_slots, _ in open_groups:
            child_groups.append(g_slots)

    new_batches: List[Dict[str, Any]] = []
    new_links: List[Dict[str, Any]] = []
    for j, grp in enumerate(child_groups):
        bid = f"{eff_l0_id}_b{j}"
        td = min(c[3] for c in grp) - 1
        new_batches.append({"batch_id": bid, "factory_id": eff_l0_id, "t_done": td})
        for si, (pb_id, port, idx, _) in enumerate(grp):
            new_links.append({
                "from_batch": bid,
                "from_state_idx": si,
                "to_batch": pb_id,
                "to_input_port": port,
                "to_input_idx": idx,
            })

    dag["factories"] = [l0_fac] + facs
    dag["batches"] = new_batches + list(dag.get("batches", []))
    dag["inter_stage_links"] = new_links + list(dag.get("inter_stage_links", []))
    return dag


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
            busy: Set[str] = set()
            for op in cyc.get("alloc", []):
                kind = op.get("op")
                if kind == "INIT":
                    counts["IO"] += 1
                    q = str(op["q"])
                    alive.add(q)
                    busy.add(q)
                elif kind == "MAGIC_IN":
                    qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
                    alive.update(qs)
                elif kind == "RAW_T":
                    alive.add(str(op["q"]))
            obs_w = max(obs_w, len(alive))
            for op in cyc.get("ppms", []):
                supp = set((op.get("pauli") or {}).keys()) | set((op.get("cond_pauli") or {}).keys())
                busy.update(str(q) for q in supp)
                if len(supp) <= 1:
                    counts["PPM_IN"] += 1
                else:
                    counts["PPM_X"] += 1
            for op in cyc.get("meas", []):
                counts["IO"] += 1
                q = str(op["q"])
                busy.add(q)
                alive.discard(q)
            counts["MEM"] += len(alive - busy)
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
    auto_l0: bool = True,
    l0_factory: Optional[Dict[str, Any]] = None,
    factory_dir: Optional[Path] = None,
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

    if auto_l0 and inj_eps_str is not None and Decimal(str(inj_eps_str)) > Decimal("0.0015"):
        dag = prepend_l0_stage(dag, l0_factory=l0_factory, factory_dir=factory_dir)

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
        for op in cyc.get("post_clif", []):
            req = 1
            for v in _expr_vars(op.get("cond")):
                if v in bit_meas_tick:
                    req = max(req, bit_meas_tick[v] + ell + 1)
            t0 = max(t0, req)

        cycle_start_tick[str(ct)] = t0

        block_busy_until: Dict[str, int] = {}
        max_op_end = t0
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
                block_busy_until[b] = max(block_busy_until.get(b, t0 - 1), a_end)
            max_op_end = max(max_op_end, a_end)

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
