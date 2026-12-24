"""Compile/lift L-PPM compute & factory DAG schedules onto certified Price Cards (Grid & Free)."""
from __future__ import annotations

import copy
import gzip
import json
import re
from bisect import bisect_right
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

try:
    from verifier.core.lppm_expr import BoolExpr as _BoolExpr
except ImportError:
    _BoolExpr = None

try:
    from ftqc_lppm.reference import dag as _lppm_dag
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
        here.parent.parent / "ftqc_lppm" / "reference" / "data" / "menu",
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


def _teleport_magic_inputs(comp: Dict[str, Any], dag: Dict[str, Any]) -> Set[str]:
    """Insert paid moves from the factory's output patches to fresh compute patches."""
    qubit_names = set(_flatten_io(comp["io_qubits"]))
    bit_names = set()
    for cyc in comp["cycles"]:
        for op in cyc.get("alloc", []):
            qubit_names.update(op["qubits"] if "qubits" in op else [op["q"]])
        for op in cyc.get("ppms", []) + cyc.get("meas", []):
            bit_names.add(op["out"])

    def fresh(prefix: str, used: Set[str]) -> str:
        n = len(used)
        name = f"{prefix}{n}"
        while name in used:
            n += 1
            name = f"{prefix}{n}"
        used.add(name)
        return name

    destinations: Dict[str, str] = {}
    insertion_ticks = []
    cycles = []
    t_comp = int(comp.get("T_comp", comp["cycles"][-1]["t"]))
    for cyc in comp["cycles"]:
        old_t = int(cyc["t"])
        original_allocs = cyc.get("alloc", [])
        magic = [op for op in original_allocs if op["op"] == "MAGIC_IN"]
        corrections = []
        if magic:
            expanded_t = old_t + len(insertion_ticks)
            insertion_ticks.append(old_t)
            moves: Dict[str, Any] = {"t": expanded_t, "alloc": list(magic), "ppms": [], "meas": []}
            for op in magic:
                sources = op["qubits"] if "qubits" in op else [op["q"]]
                for source in sources:
                    dest = fresh("_hybrid_patch_", qubit_names)
                    zz = fresh("_hybrid_zz_", bit_names)
                    x = fresh("_hybrid_x_", bit_names)
                    destinations[source] = dest
                    moves["alloc"].append({"op": "INIT", "q": dest, "basis": "+"})
                    moves["ppms"].append({"op": "PPM", "pauli": {source: "Z", dest: "Z"}, "out": zz})
                    moves["meas"].append({"op": "MEAS_1Q", "q": source, "basis": "X", "out": x})
                    corrections.extend([
                        {"op": "LOCAL_CLIF", "q": dest, "gate": "X", "cond": zz},
                        {"op": "LOCAL_CLIF", "q": dest, "gate": "Z", "cond": x},
                    ])
            cycles.append(moves)
            cyc["alloc"] = [op for op in original_allocs if op["op"] != "MAGIC_IN"]

        for key in ("pre_clif", "post_clif", "meas"):
            for op in cyc.get(key, []):
                op["q"] = destinations.get(op["q"], op["q"])
        for op in cyc.get("ppms", []):
            for key in ("pauli", "cond_pauli"):
                if key in op:
                    op[key] = {destinations.get(q, q): entry for q, entry in op[key].items()}
        if corrections:
            cyc["pre_clif"] = corrections + cyc.get("pre_clif", [])
        cyc["t"] = old_t + len(insertion_ticks)
        cycles.append(cyc)

    comp["cycles"] = cycles
    comp["T_comp"] = t_comp + len(insertion_ticks)
    for batch in dag.get("batches", []):
        done = int(batch["t_done"])
        batch["t_done"] = done + bisect_right(insertion_ticks, done)
    return set(destinations)


def _emit_physical_timeline(
    comp: Dict[str, Any],
    dag: Dict[str, Any],
    *,
    compute_card: Dict[str, Any],
    cards: Dict[str, Dict[str, Any]],
    prims: Dict[str, Dict[str, Any]],
    block_label_for_qubit: Any,
    cycle_owner_labels: Any,
    hybrid: bool,
    contract: Dict[str, Any],
    default_d_mem: int,
    zero_cycle1_done: bool,
    interface_label: Optional[str] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Shared physical block allocation, latency-aware cycle retiming, and physical section emitter."""
    ell = int(contract["reaction_latency_ticks"])
    durations = {
        label: {name: int(prim["duration_ticks"]) for name, prim in table.items()}
        for label, table in prims.items()
    }

    # REVERIFY_V2_CAUSAL_PATCH
    fac_label_e = "fac" if (hybrid and "fac" in durations) else ("cpu" if "cpu" in durations else next(iter(durations)))
    dur_fac = durations[fac_label_e]

    def _factory_t_run_phys(fac_obj: Dict[str, Any]) -> int:
        if "factory_card" in fac_obj:
            fc_lbl = str(fac_obj["factory_card"])
            if fc_lbl in cards and "duration_ticks" in cards[fc_lbl]:
                return int(cards[fc_lbl]["duration_ticks"])
        sched_f = fac_obj.get("schedule") or {}
        tr_f = int(sched_f.get("T_run", 1))
        by_t_f = {int(c["t"]): c for c in sched_f.get("cycles", [])}
        tot_p = 0
        for tf in range(1, tr_f + 1):
            cf = by_t_f.get(tf)
            cdur = dur_fac["MEM"]
            if cf:
                for opf in cf.get("alloc", []):
                    k_f = opf.get("op")
                    if k_f == "INIT":
                        cdur = max(cdur, dur_fac["IO"])
                    elif k_f == "RAW_T":
                        cdur = max(cdur, dur_fac["INJ"])
                for opf in cf.get("ppms", []):
                    sf = set((opf.get("pauli") or {}).keys()) | set((opf.get("cond_pauli") or {}).keys())
                    cdur = max(cdur, dur_fac["PPM_IN"] if len(sf) <= 1 else dur_fac["PPM_X"])
                if cf.get("meas"):
                    cdur = max(cdur, dur_fac["IO"])
            tot_p += cdur
        return tot_p

    fac_t_run_phys: Dict[str, int] = {
        str(fac["id"]): _factory_t_run_phys(fac) for fac in dag.get("factories", [])
    }
    batches_map = {str(b["batch_id"]): b for b in dag.get("batches", [])}
    feeders_by_to: Dict[str, List[str]] = defaultdict(list)
    for lnk in dag.get("inter_stage_links", []):
        feeders_by_to[str(lnk["to_batch"])].append(str(lnk["from_batch"]))
    earliest_td_cache: Dict[str, int] = {}

    def _earliest_td(bid: str) -> int:
        if bid in earliest_td_cache:
            return earliest_td_cache[bid]
        bobj = batches_map.get(bid)
        if not bobj:
            return 1
        if "factory_id" not in bobj:
            earliest_td_cache[bid] = 0
            return 0
        trp = fac_t_run_phys.get(str(bobj["factory_id"]), 0)
        max_in = max((_earliest_td(fb) for fb in feeders_by_to.get(bid, [])), default=0)
        res = (max_in + trp) if trp > 0 else max(1, max_in)
        earliest_td_cache[bid] = res
        return res

    if not zero_cycle1_done:
        for bid in batches_map:
            _earliest_td(bid)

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
    block_labels: Dict[str, str] = {}
    for idx, q in enumerate(all_qubits):
        bid = f"b{idx}"
        blocks[bid] = {"coord": [idx, 0]}
        q_to_block[q] = {"block": bid, "slot": 0}
        label = block_label_for_qubit(q)
        block_labels[bid] = label
        if hybrid:
            blocks[bid]["card"] = label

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
        if not zero_cycle1_done:
            for op in cyc.get("alloc", []):
                if op.get("op") == "MAGIC_IN":
                    bid_op = str(op["batch_id"])
                    if bid_op in earliest_td_cache:
                        t0 = max(t0, earliest_td_cache[bid_op] + 1)
        for op in cyc.get("pre_clif", []):
            t0 = max(t0, _cond_ready(op.get("cond")))
        for op in cyc.get("post_clif", []):
            req = 1
            for v in _expr_vars(op.get("cond")):
                if v in bit_meas_tick:
                    req = max(req, bit_meas_tick[v] + ell + 1)
            t0 = max(t0, req)

        if hybrid:
            for op in cyc.get("meas", []):
                t0 = max(t0, _cond_ready(op.get("cond")))
        cycle_start_tick[str(ct)] = t0

        cycle_labels = cycle_owner_labels(cyc, block_labels, q_to_block)
        block_busy_until: Dict[str, int] = {}
        max_op_end = t0
        for op in cyc.get("alloc", []):
            kind = op["op"]
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            cycle_labels.update(block_labels[q_to_block[q]["block"]] for q in qs)
            if kind == "MAGIC_IN":
                bid = str(op["batch_id"])
                prev_u = batch_first_use_tick.get(bid)
                batch_first_use_tick[bid] = t0 if prev_u is None else min(prev_u, t0)
                continue
            pname = "INJ" if kind == "RAW_T" else "IO"
            for q in qs:
                b = q_to_block[q]["block"]
                a_end = t0 + durations[block_labels[b]][pname] - 1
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

            owners = {block_labels[b] for b in supp_blocks}
            cycle_labels.update(owners)
            label = next(iter(owners), "cpu")
            pmeta: Dict[str, Any] = {"t_start": pt0}
            if len(owners) > 1:
                if interface_label is None:
                    raise ValueError("Cross-card PPM requires an interface_card")
                label = interface_label
                pmeta["via"] = label
            pname = "PPM_IN" if len(supp_blocks) <= 1 else "PPM_X"
            if pname == "PPM_X":
                pmeta["routing_tiles"] = [f"tile_c{ct}_p{idx_p}"]
            pt1 = pt0 + durations[label][pname] - 1
            cyc_ppm_meta.append(pmeta)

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
            for op in meas_list:
                b = q_to_block[op["q"]]["block"]
                mt1 = mt0 + durations[block_labels[b]]["IO"] - 1
                bit_meas_tick[str(op["out"])] = mt1
                max_op_end = max(max_op_end, mt1)

        cycle_min = max((durations[label]["MEM"] for label in cycle_labels), default=1)
        prev_end = max(t0 + cycle_min - 1, max_op_end)

    for b in dag.get("batches", []):
        bid = str(b["batch_id"])
        if zero_cycle1_done:
            if bid in batch_first_use_tick:
                b["t_done_phys"] = max(0, batch_first_use_tick[bid] - 1)
            else:
                b["t_done_phys"] = max(1, int(b["t_done"]) * default_d_mem)
        else:
            min_td = earliest_td_cache.get(bid, 0 if "factory_id" not in b else 1)
            if bid in batch_first_use_tick:
                b["t_done_phys"] = max(min_td, batch_first_use_tick[bid] - 1)
            else:
                b["t_done_phys"] = max(min_td, int(b["t_done"]) * default_d_mem)

    if not zero_cycle1_done:
        for _ in range(len(batches_map) + 1):
            changed = False
            for lnk in dag.get("inter_stage_links", []):
                fb, tb = str(lnk["from_batch"]), str(lnk["to_batch"])
                if fb in batches_map and tb in batches_map:
                    tb_f = str(batches_map[tb]["factory_id"])
                    tr_to = fac_t_run_phys.get(tb_f, 0)
                    req_to = int(batches_map[fb]["t_done_phys"]) + tr_to
                    if int(batches_map[tb]["t_done_phys"]) < req_to:
                        batches_map[tb]["t_done_phys"] = req_to
                        changed = True
            if not changed:
                break

    comp["physical"] = {
        "card_digest": compute_card["card_digest"],
        "blocks": blocks,
        "qubit_to_block": q_to_block,
        "cycle_start_tick": cycle_start_tick,
        "ppm_ops": ppm_ops_phys,
    }
    if hybrid:
        comp["physical"].pop("card_digest")
        comp["physical"]["schema"] = "uhr-ftqc-physical-v2"
        comp["physical"]["cards"] = {
            label: {key: raw[key] for key in ("card_id", "card_digest")}
            for label, raw in cards.items()
        }
    return comp, dag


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
    factory_card: Optional[Dict[str, Any]] = None,
    interface_card: Optional[Dict[str, Any]] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Lift onto one card, or opt in to a surface QROM/LCU lift with a factory card and ZZ interface."""
    comp = copy.deepcopy(comp_in)
    dag = copy.deepcopy(dag_in)
    hybrid = factory_card is not None or interface_card is not None
    cards = {"cpu": card}
    if hybrid:
        if factory_card is None or interface_card is None:
            raise ValueError("A mixed-distance lift needs both factory_card and interface_card")
        if comp.get("benchmark_id") not in {"01_qrom_4096x32", "02_lcu_select_256x64", "m01_qrom_16x4"}:
            raise ValueError("Mixed-distance lifting is available for the QROM and LCU selection benchmarks")
        if any(raw["family"] != "surface" or int(raw["block"]["k"]) != 1 for raw in (card, factory_card)):
            raise ValueError("Mixed-distance lifting needs two single-logical-qubit surface cards")
        party_digests = {party["card_digest"] for party in interface_card["parties"].values()}
        if len(party_digests) != 2 or party_digests != {raw["card_digest"] for raw in (card, factory_card)}:
            raise ValueError("The interface must bind the compute and factory cards")
        cards.update(fac=factory_card, f2c=interface_card)
        if any(raw["contract"] != contract["contract_name"] for raw in cards.values()):
            raise ValueError("All cards must use the selected contract")

    prims = {label: {p["primitive"]: p for p in raw["primitives"]} for label, raw in cards.items()}
    fac_label = "fac" if hybrid else "cpu"
    target_eps = "1e-6" if board == "anchored" else "1e-3"

    injection = prims[fac_label]["INJ"]
    inj_err_obj = injection["certified_error"]
    inj_eps_str = (
        inj_err_obj.get("measured_upper")
        if board == "measured" or hybrid
        else (inj_err_obj.get("anchored_upper") or inj_err_obj.get("measured_upper"))
    )

    if auto_l0 and inj_eps_str is not None and Decimal(str(inj_eps_str)) > Decimal("0.0015"):
        dag = prepend_l0_stage(dag, l0_factory=l0_factory, factory_dir=factory_dir)

    if hybrid:
        dag.pop("p_raw", None)
        magic_sources = _teleport_magic_inputs(comp, dag)
    else:
        dag["p_raw"] = str(inj_eps_str)
        magic_sources = set()
    dag["target_epsilon"] = target_eps

    fac_mem = prims[fac_label]["MEM"]
    fp_mem = int(fac_mem["footprint_qubits"])
    fac_d_mem = int(fac_mem["duration_ticks"])

    for fac in dag.get("factories", []):
        for inp in fac.get("inputs", []):
            inp["twirl"] = "M_T=S*X"
        pcounts, eff_w = count_factory_primitives(fac, d_mem=fac_d_mem)
        fac["physical_primitive_counts"] = pcounts
        fac["physical_w_peak"] = eff_w * fp_mem
        if hybrid:
            fac["card"] = fac_label

    return _emit_physical_timeline(
        comp,
        dag,
        compute_card=card,
        cards=cards,
        prims=prims,
        block_label_for_qubit=lambda q: fac_label if q in magic_sources else "cpu",
        cycle_owner_labels=lambda cyc, bl, q2b: (
            {bl[q2b[op["q"]]["block"]] for key in ("pre_clif", "post_clif", "meas") for op in cyc.get(key, [])}
            if hybrid else {"cpu"}
        ),
        hybrid=hybrid,
        contract=contract,
        default_d_mem=fac_d_mem,
        zero_cycle1_done=False,
        interface_label="f2c" if hybrid else None,
    )


def lift_schedule_with_factory_card(
    comp_in: Dict[str, Any],
    dag_in: Optional[Dict[str, Any]],
    *,
    compute_card: Dict[str, Any],
    factory_card: Dict[str, Any],
    output_card: Optional[Dict[str, Any]] = None,
    interface_card: Optional[Dict[str, Any]] = None,
    contract: Dict[str, Any],
    board: str = "anchored",
    track: str = "track1",
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Lift a compute schedule (+ optional top-stage L-PPM DAG) onto a Factory Price Card (v2)."""
    if factory_card.get("schema_version") != "uhr-ftqc-factory-card-v1":
        raise ValueError("factory_card must have schema_version='uhr-ftqc-factory-card-v1'")
    if board not in (factory_card.get("board_eligibility") or []):
        raise ValueError(f"Factory card {factory_card.get('card_id')!r} not eligible for board={board!r}")
    out_card = output_card if output_card is not None else compute_card
    if out_card["card_digest"] != factory_card["output_card"]["card_digest"]:
        raise ValueError("output_card digest disagrees with factory_card.output_card")
    if int(compute_card["block"]["k"]) != 1 or int(out_card["block"]["k"]) != 1:
        raise ValueError("lift_schedule_with_factory_card requires k=1 slot-0 component cards")

    same_output_card = (out_card["card_digest"] == compute_card["card_digest"])
    cards: Dict[str, Dict[str, Any]] = {"cpu": compute_card, "fac": factory_card}
    out_label = "cpu"
    iface_label: Optional[str] = None
    if not same_output_card:
        if interface_card is None or interface_card.get("schema_version") != "uhr-ftqc-interface-v1":
            raise ValueError("Cross-card delivery requires a certified uhr-ftqc-interface-v1 interface_card")
        party_digests = {p["card_digest"] for p in interface_card["parties"].values()}
        if party_digests != {compute_card["card_digest"], out_card["card_digest"]}:
            raise ValueError("interface_card party digests do not match compute_card and output_card")
        out_label = "out"
        iface_label = "f2c"
        cards["out"] = out_card
        cards["f2c"] = interface_card

    cname = contract.get("contract_name") or contract.get("contract_id")
    for lbl, raw in cards.items():
        if cname and raw["contract"] != cname:
            raise ValueError(f"Card {lbl!r} contract {raw['contract']!r} != {cname!r}")

    prims = {
        lbl: {p["primitive"]: p for p in raw["primitives"]}
        for lbl, raw in cards.items()
        if raw.get("schema_version") != "uhr-ftqc-factory-card-v1"
    }
    cpu_mem = prims["cpu"]["MEM"]
    cpu_fp_mem = int(cpu_mem["footprint_qubits"])
    cpu_d_mem = int(cpu_mem["duration_ticks"])
    target_eps = "1e-6" if board == "anchored" else "1e-3"

    comp = copy.deepcopy(comp_in)
    out_st = factory_card["output_state"]
    fc_stype = str(out_st["state_type"])
    fc_width = int(out_st["width"])
    fc_mF = int(out_st["m_F"])
    fc_id = f"fc_{factory_card['card_id']}"

    comp_magic_types = {
        str(op.get("state_type", fc_stype))
        for cyc in comp["cycles"]
        for op in cyc.get("alloc", [])
        if op.get("op") == "MAGIC_IN"
    }

    # Mode A: factory_card directly supplies all compute MAGIC_IN states (matching state_type)
    if dag_in is None or comp_magic_types == {fc_stype}:
        magic_ops = [
            (int(cyc["t"]), op)
            for cyc in comp["cycles"]
            for op in cyc.get("alloc", [])
            if op.get("op") == "MAGIC_IN"
        ]
        # Assign m_F slots sequentially across magic events, keeping batches unique within each logical cycle
        batches: List[Dict[str, Any]] = []
        cur_bid = ""
        cur_t = -1
        cur_slot = fc_mF
        b_idx = 0
        for ct, op in magic_ops:
            if cur_slot >= fc_mF or ct == cur_t:
                cur_bid = f"{fc_id}_b{b_idx}"
                b_idx += 1
                cur_slot = 0
                cur_t = ct
                batches.append({"batch_id": cur_bid, "factory_id": fc_id, "t_done": max(0, ct - 1)})
            op["batch_id"] = cur_bid
            op["state_idx"] = cur_slot
            op["state_type"] = fc_stype
            if "qubits" in op and len(op["qubits"]) == 1 and "q" not in op and fc_width == 1:
                pass
            cur_slot += 1

        dag: Dict[str, Any] = {
            "schema_version": "lppm-factory-dag-v1",
            "track": track,
            "target_epsilon": target_eps,
            "factories": [{
                "id": fc_id,
                "factory_card": "fac",
                "inputs": [],
                "outputs": {
                    "m_F": fc_mF,
                    "states": [
                        {"state_type": fc_stype, "qubits": [f"o_{si}_{qi}" for qi in range(fc_width)]}
                        for si in range(fc_mF)
                    ],
                },
            }],
            "batches": batches,
            "inter_stage_links": [],
        }
        magic_sources = _teleport_magic_inputs(comp, dag) if not same_output_card else set()
        return _emit_physical_timeline(
            comp,
            dag,
            compute_card=compute_card,
            cards=cards,
            prims=prims,
            block_label_for_qubit=lambda q: out_label if q in magic_sources else "cpu",
            cycle_owner_labels=lambda cyc, bl, q2b: {
                bl[q2b[op["q"]]["block"]] for key in ("pre_clif", "post_clif", "meas") for op in cyc.get(key, [])
            },
            hybrid=True,
            contract=contract,
            default_d_mem=int(prims[out_label]["MEM"]["duration_ticks"]),
            zero_cycle1_done=False,
            interface_label=iface_label,
        )

    # Mode B: factory_card supplies |T> inputs into an existing top L-PPM factory DAG stage
    if fc_stype != "T" or fc_width != 1:
        raise ValueError(
            f"Direct MAGIC_IN mismatch ({comp_magic_types} vs {fc_stype}) and cannot act as |T> L0 feeder"
        )
    dag = copy.deepcopy(dag_in)
    dag.pop("p_raw", None)
    dag["target_epsilon"] = target_eps
    orig_facs = {f["id"]: f for f in dag.get("factories", [])}
    batch_by_id = {b["batch_id"]: b for b in dag.get("batches", [])}

    # Find which factories in dag feed top-level compute or consume RAW_T/L0 |T>
    consumed_by_comp = {
        str(op["batch_id"])
        for cyc in comp["cycles"]
        for op in cyc.get("alloc", [])
        if op.get("op") == "MAGIC_IN"
    }
    top_fids = {batch_by_id[bid]["factory_id"] for bid in consumed_by_comp if bid in batch_by_id}
    # If all top_fids take inputs from upstream |T> factories or RAW_T, replace upstream |T> subtree with fc_id:
    keep_fids = set(top_fids)
    # Include intermediate non-T factories if needed; replace any T-producing child (or RAW_T) directly with fc_id!
    top_facs: List[Dict[str, Any]] = []
    replaced_t_fids: Set[str] = set()
    for fid in orig_facs:
        f = orig_facs[fid]
        out_types = {s.get("state_type") for s in (f.get("outputs") or {}).get("states", [])}
        if fid not in top_fids and out_types == {"T"}:
            replaced_t_fids.add(fid)

    # Rewire remaining factories to consume from fc_id wherever they previously consumed RAW_T or a replaced T feeder
    parent_demand_slots: List[Tuple[int, str, int, int, int]] = []  # (t_use, pb_id, port, idx, slot_rank)
    tau_cache: Dict[str, List[Tuple[int, int, int]]] = {}

    for fid, f in orig_facs.items():
        if fid in replaced_t_fids:
            continue
        fc = copy.deepcopy(f)
        fc["card"] = "cpu"
        t_ports: Set[int] = set()
        for pi, inp in enumerate(fc.get("inputs", [])):
            inp["twirl"] = "M_T=S*X"
            if inp["source"] == "RAW_T" or inp["source"] in replaced_t_fids:
                inp["source"] = fc_id
                inp["state_type"] = "T"
                inp["width"] = 1
                if iface_label is not None:
                    inp["handoff_interface"] = iface_label
                t_ports.add(pi)
        tau_list: List[Tuple[int, int, int]] = []
        for cyc in fc["schedule"]["cycles"]:
            new_alloc = []
            for op in cyc.get("alloc", []):
                kind = op.get("op")
                pi = int(op.get("input_port", 0))
                if kind == "RAW_T" or (kind == "MAGIC_IN" and pi in t_ports):
                    ii = int(op["input_idx"])
                    tau_list.append((pi, ii, int(cyc["t"])))
                    new_alloc.append({
                        "op": "MAGIC_IN",
                        "qubits": op["qubits"] if "qubits" in op else [op["q"]],
                        "state_type": "T",
                        "input_port": pi,
                        "input_idx": ii,
                    })
                else:
                    new_alloc.append(op)
            cyc["alloc"] = new_alloc
        tau_cache[fid] = sorted(tau_list)
        pcounts, eff_w = count_factory_primitives(fc, d_mem=cpu_d_mem)
        fc["physical_primitive_counts"] = pcounts
        fc["physical_w_peak"] = eff_w * cpu_fp_mem
        top_facs.append(fc)

    kept_batches = [copy.deepcopy(b) for b in dag.get("batches", []) if b["factory_id"] not in replaced_t_fids]
    kept_links = [
        copy.deepcopy(l) for l in dag.get("inter_stage_links", [])
        if batch_by_id[l["from_batch"]]["factory_id"] not in replaced_t_fids
        and batch_by_id[l["to_batch"]]["factory_id"] not in replaced_t_fids
    ]

    for b in kept_batches:
        pb_id = b["batch_id"]
        pfid = b["factory_id"]
        ptd = int(b["t_done"])
        t_run = int(orig_facs[pfid]["schedule"]["T_run"])
        for rnk, (pi, ii, tau) in enumerate(tau_cache[pfid]):
            parent_demand_slots.append((ptd - t_run + tau, rnk, pb_id, pi, ii))
    parent_demand_slots.sort()

    # Pack m_F slots across distinct parent batches (zero batch-sharing inside the same parent batch!)
    new_fc_batches: List[Dict[str, Any]] = []
    new_fc_links: List[Dict[str, Any]] = []
    fc_groups: List[Tuple[List[Tuple[str, int, int, int]], Set[str]]] = []
    for t_use, _rnk, pb_id, pi, ii in parent_demand_slots:
        placed = False
        for grp_slots, grp_parents in fc_groups:
            if len(grp_slots) < fc_mF and pb_id not in grp_parents:
                grp_slots.append((pb_id, pi, ii, t_use))
                grp_parents.add(pb_id)
                placed = True
                break
        if not placed:
            fc_groups.append(([(pb_id, pi, ii, t_use)], {pb_id}))
    for idx_b, (grp_slots, _) in enumerate(fc_groups):
        bid = f"{fc_id}_b{idx_b}"
        td = max(0, min(x[3] for x in grp_slots) - 1)
        new_fc_batches.append({"batch_id": bid, "factory_id": fc_id, "t_done": td, "t_done_phys": max(0, td * cpu_d_mem)})
        for si, (pb_id, pi, ii, _) in enumerate(grp_slots):
            new_fc_links.append({
                "from_batch": bid,
                "from_state_idx": si,
                "to_batch": pb_id,
                "to_input_port": pi,
                "to_input_idx": ii,
            })

    fc_decl = {
        "id": fc_id,
        "factory_card": "fac",
        "inputs": [],
        "outputs": {
            "m_F": fc_mF,
            "states": [{"state_type": "T", "qubits": [f"t_{si}"]} for si in range(fc_mF)],
        },
    }
    dag["factories"] = [fc_decl] + top_facs
    dag["batches"] = new_fc_batches + kept_batches
    dag["inter_stage_links"] = new_fc_links + kept_links
    dag["track"] = track

    return _emit_physical_timeline(
        comp,
        dag,
        compute_card=compute_card,
        cards=cards,
        prims=prims,
        block_label_for_qubit=lambda _q: "cpu",
        cycle_owner_labels=lambda _cyc, _bl, _q2b: {"cpu"},
        hybrid=True,
        contract=contract,
        default_d_mem=cpu_d_mem,
        zero_cycle1_done=False,
        interface_label=None,
    )


def lift_hybrid_gross_surface(
    comp_in: Dict[str, Any],
    dag_in: Dict[str, Any],
    compute_card: Dict[str, Any],
    storage_card: Dict[str, Any],
    contract: Dict[str, Any],
    *,
    board: str = "measured",
    auto_l0: bool = True,
    l0_factory: Optional[Dict[str, Any]] = None,
    factory_dir: Optional[Path] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Minimal Iteration-1 Two-Card Hybrid Lifter (F37, Claim I2').

    Packs persistent `io_qubits` onto compressed `role="storage"` blocks of `storage_card`
    (up to k_S logical qubits per storage block, continuously charged MEM_S over full life),
    keeps dynamic magic/scratch on `role="compute"` blocks of `compute_card`, and emits explicit
    `transfers` (`IO_S + IO_C + PPM_X_C`, staggered sequentially on each storage block) just before
    each storage qubit's first active operation!
    """
    comp, dag = lift_schedule(
        comp_in, dag_in, compute_card, contract,
        board=board, auto_l0=auto_l0, l0_factory=l0_factory, factory_dir=factory_dir,
    )
    s_prims = {p["primitive"]: p for p in storage_card["primitives"]}
    c_prims = {p["primitive"]: p for p in compute_card["primitives"]}
    k_s = int(storage_card["block"]["k"])
    d_io_s = int(s_prims["IO"]["duration_ticks"])
    d_io_c = int(c_prims["IO"]["duration_ticks"])
    d_ppm_x = int(c_prims["PPM_X"]["duration_ticks"])
    d_xfer = max(d_io_s, d_io_c) + d_ppm_x

    io_list = list(_flatten_io(comp["io_qubits"]))
    first_use_cyc_idx: Dict[str, int] = {}
    for c_i, cyc in enumerate(comp["cycles"]):
        touched: Set[str] = set()
        for op in cyc.get("ppms", []):
            touched.update(str(q) for q in (op.get("pauli") or {}).keys())
            touched.update(str(q) for q in (op.get("cond_pauli") or {}).keys())
        for op in cyc.get("meas", []):
            touched.add(str(op["q"]))
        for q in touched:
            if q in io_list and q not in first_use_cyc_idx:
                first_use_cyc_idx[q] = c_i

    # Order persistent qubits by first use so staggered transfers start cleanly
    io_ordered = sorted(io_list, key=lambda q: (first_use_cyc_idx.get(q, 10**9), q))
    blocks: Dict[str, Dict[str, Any]] = {}
    q_to_block: Dict[str, Dict[str, Any]] = {}
    stor_free_tick: Dict[str, int] = {}

    # Pack io_ordered onto role="storage" blocks up to k_s slots per block
    stor_slot_of_q: Dict[str, Tuple[str, int]] = {}
    comp_stage_of_q: Dict[str, Tuple[str, int]] = {}
    n_stor_blks = max(1, (len(io_ordered) + k_s - 1) // k_s)
    for b_idx in range(n_stor_blks):
        sb = f"s{b_idx}"
        blocks[sb] = {"role": "storage", "coord": [-b_idx - 1, 0]}
        stor_free_tick[sb] = 1
    next_comp_idx = 0
    for idx_q, q in enumerate(io_ordered):
        sb = f"s{idx_q // k_s}"
        ss = idx_q % k_s
        q_to_block[q] = {"block": sb, "slot": ss}
        stor_slot_of_q[q] = (sb, ss)
        cb = f"c_io_{next_comp_idx}"
        next_comp_idx += 1
        blocks[cb] = {"role": "compute", "coord": [next_comp_idx, 0]}
        comp_stage_of_q[q] = (cb, 0)

    # Dynamic alloc qubits directly on compute blocks
    for cyc in comp["cycles"]:
        for op in cyc.get("alloc", []):
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            for q in qs:
                if q not in q_to_block:
                    cb = f"c_dyn_{next_comp_idx}"
                    next_comp_idx += 1
                    blocks[cb] = {"role": "compute", "coord": [next_comp_idx, 0]}
                    q_to_block[q] = {"block": cb, "slot": 0}

    # Schedule non-overlapping transfers S -> C and shift cycle_start_tick / ppm_ops if needed
    transfers: List[Dict[str, Any]] = []
    q_ready_tick: Dict[str, int] = {}
    for q in io_ordered:
        sb, ss = stor_slot_of_q[q]
        cb, cs = comp_stage_of_q[q]
        tx = stor_free_tick[sb]
        stor_free_tick[sb] = tx + max(d_io_s, d_io_c) + 1
        transfers.append({
            "q": q,
            "from_block": sb,
            "from_slot": ss,
            "to_block": cb,
            "to_slot": cs,
            "t_start": tx,
            "routing_tiles": [f"xfer_tile_{q}"],
        })
        q_ready_tick[q] = tx + d_xfer

    # Shift cycle timings forward cleanly so every cycle starts AFTER required qubit transfers finish AND maintains order & latency
    c_prims = {p["primitive"]: p for p in compute_card["primitives"]}
    ell = int(contract["reaction_latency_ticks"])
    d_mem_c = int(c_prims["MEM"]["duration_ticks"])
    d_ppm_in_c = int(c_prims["PPM_IN"]["duration_ticks"])
    d_ppm_x_c = int(c_prims["PPM_X"]["duration_ticks"])
    d_inj_c = int(c_prims["INJ"]["duration_ticks"])
    d_io_c2 = int(c_prims["IO"]["duration_ticks"])

    orig_starts = comp["physical"]["cycle_start_tick"]
    orig_ppms = comp["physical"]["ppm_ops"]
    bit_meas_tick: Dict[str, int] = {}
    new_starts: Dict[str, int] = {}
    new_ppms: Dict[str, List[Dict[str, Any]]] = {}
    batches_map = {str(b["batch_id"]): b for b in dag.get("batches", [])}
    batch_first_use_new: Dict[str, int] = {}
    prev_end = 0

    for cyc in comp["cycles"]:
        ct = str(cyc["t"])
        t0 = max(prev_end + 1, int(orig_starts[ct]))
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                if bid in batches_map:
                    t0 = max(t0, int(batches_map[bid]["t_done_phys"]) + 1)
        for op in cyc.get("pre_clif", []):
            for v in _expr_vars(op.get("cond")):
                t0 = max(t0, bit_meas_tick[v] + ell + 1)
        for op in cyc.get("ppms", []):
            supp = list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys())
            for sq in supp:
                if sq in q_ready_tick:
                    t0 = max(t0, q_ready_tick[sq] + 1)
        for op in cyc.get("meas", []):
            if str(op["q"]) in q_ready_tick:
                t0 = max(t0, q_ready_tick[str(op["q"])] + 1)

        new_starts[ct] = t0
        block_busy: Dict[str, int] = {}
        max_op_end = t0
        for op in cyc.get("alloc", []):
            kind = op["op"]
            if kind == "MAGIC_IN":
                bid = str(op["batch_id"])
                batch_first_use_new.setdefault(bid, t0)
                continue
            qs = [str(x) for x in op["qubits"]] if "qubits" in op else [str(op["q"])]
            dur_a = d_inj_c if kind == "RAW_T" else d_io_c2
            a_end = t0 + dur_a - 1
            for q in qs:
                b = q_to_block[q]["block"]
                block_busy[b] = max(block_busy.get(b, t0 - 1), a_end)
            max_op_end = max(max_op_end, a_end)

        c_ppm_list: List[Dict[str, Any]] = []
        for idx_p, op in enumerate(cyc.get("ppms", [])):
            pt0 = t0
            for v in _expr_vars(op.get("cond")):
                pt0 = max(pt0, bit_meas_tick[v] + ell + 1)
            for _, ent in (op.get("cond_pauli") or {}).items():
                for v in _expr_vars(ent.get("cond")):
                    pt0 = max(pt0, bit_meas_tick[v] + ell + 1)
            supp_q = [str(x) for x in (list((op.get("pauli") or {}).keys()) + list((op.get("cond_pauli") or {}).keys()))]
            supp_b = {comp_stage_of_q[q][0] if q in comp_stage_of_q else q_to_block[q]["block"] for q in supp_q}
            for b in supp_b:
                if b in block_busy:
                    pt0 = max(pt0, block_busy[b] + 1)
            if len(supp_b) <= 1:
                pt1 = pt0 + d_ppm_in_c - 1
                c_ppm_list.append({"t_start": pt0})
            else:
                pt1 = pt0 + d_ppm_x_c - 1
                c_ppm_list.append({"t_start": pt0, "routing_tiles": [f"htile_c{ct}_p{idx_p}"]})
            for b in supp_b:
                block_busy[b] = pt1
            bit_meas_tick[str(op["out"])] = pt1
            max_op_end = max(max_op_end, pt1)
        if c_ppm_list:
            new_ppms[ct] = c_ppm_list

        for op in cyc.get("post_clif", []):
            for v in _expr_vars(op.get("cond")):
                max_op_end = max(max_op_end, bit_meas_tick[v] + ell + 1)

        has_pre = bool(cyc.get("ppms") or cyc.get("alloc"))
        meas_list = cyc.get("meas", [])
        if meas_list:
            mt0 = (max_op_end + 1) if has_pre else t0
            for op in meas_list:
                for v in _expr_vars(op.get("cond")):
                    mt0 = max(mt0, bit_meas_tick[v] + ell + 1)
            mt1 = mt0 + d_io_c2 - 1
            for op in meas_list:
                bit_meas_tick[str(op["out"])] = mt1
            max_op_end = max(max_op_end, mt1)

        prev_end = max(t0 + d_mem_c - 1, max_op_end)

    for b in dag.get("batches", []):
        bid = str(b["batch_id"])
        if bid in batch_first_use_new:
            b["t_done_phys"] = max(int(b["t_done_phys"]), batch_first_use_new[bid] - 1)

    comp["physical"] = {
        "card_digest": compute_card["card_digest"],
        "storage_card_digest": storage_card["card_digest"],
        "blocks": blocks,
        "qubit_to_block": q_to_block,
        "transfers": transfers,
        "cycle_start_tick": new_starts,
        "ppm_ops": new_ppms,
    }
    return comp, dag
