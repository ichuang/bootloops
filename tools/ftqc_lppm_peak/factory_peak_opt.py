"""Pass 1A/1B: SHA-pinned empty-cycle trimming, streaming list packing, and peak-box (W_peak * T_run) optimization."""
from __future__ import annotations

import copy
import random
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from ftqc_lppm_factories.compiler import (  # noqa: E402
    _audit_schedule_causality_strict,
    _delay_allocs_in_schedule,
    _extract_cond_vars,
    _schedule_volume,
    compress_lppm_schedule,
)

from .box_audit import _ensure_comp_imports, find_comp_root, leading_empty_cycles  # noqa: E402

PINNED_BUNDLE_IDS = frozenset({"L1_8T_CCZ", "L2_F8_24CCZ_4CCZ"})
_COND_RESERVED = frozenset({"0", "1", "and", "or", "not", "xor", "true", "false", "True", "False"})


def pinned_factory_ids(
    factories: Sequence[Dict[str, Any]],
    *,
    comp_root: str | Path | None = None,
) -> Set[str]:
    """Collect SHA-256-pinned factory IDs plus all transitive input factories they rely on."""
    pinned: Set[str] = set(PINNED_BUNDLE_IDS)
    croot = find_comp_root(comp_root)
    if croot is not None:
        try:
            _ensure_comp_imports(croot)
            from proven_bundles import FACTORIES_SHA256  # type: ignore

            pinned.update(str(k) for k in FACTORIES_SHA256.keys())
        except Exception:
            pass
    by_id = {str(f["id"]): f for f in factories}
    queue = [fid for fid in pinned if fid in by_id]
    res = set(queue)
    while queue:
        fid = queue.pop()
        for inp in by_id[fid].get("inputs", []):
            src = str(inp["source"])
            if src != "RAW_T" and src in by_id and src not in res:
                res.add(src)
                queue.append(src)
    res.update(pinned)
    return res


def trim_leading_empty_cycles(
    fac: Dict[str, Any],
    *,
    pinned_ids: Optional[Set[str]] = None,
) -> Tuple[Dict[str, Any], int]:
    """Theorem 3.1: trim L_0 leading empty cycles, keeping clock-cancellation invariant."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac), 0
    l0 = leading_empty_cycles(fac)
    t_run = int(fac["schedule"]["T_run"])
    if l0 <= 0 or l0 >= t_run:
        return copy.deepcopy(fac), 0
    out = copy.deepcopy(fac)
    trimmed = out["schedule"]["cycles"][l0:]
    for idx, cyc in enumerate(trimmed, start=1):
        cyc["t"] = idx
    out["schedule"]["cycles"] = trimmed
    out["schedule"]["T_run"] = len(trimmed)
    return out, l0


def _trailing_empty_cycles(fac: Dict[str, Any]) -> int:
    """Count trailing cycles with zero alloc/pre_clif/ppms/post_clif/meas ops."""
    cnt = 0
    for cyc in reversed(fac["schedule"]["cycles"]):
        if any(cyc.get(k) for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas")):
            break
        cnt += 1
    return cnt


def _trim_trailing_empty_cycles(
    fac: Dict[str, Any],
    *,
    pinned_ids: Optional[Set[str]] = None,
    sym_guard: bool = False,
) -> Tuple[Dict[str, Any], int]:
    """Drop empty trailing cycles when causality and Guard G3 hold."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac), 0
    l_tail = _trailing_empty_cycles(fac)
    t_run = int(fac["schedule"]["T_run"])
    if l_tail <= 0 or l_tail >= t_run:
        return copy.deepcopy(fac), 0
    out = copy.deepcopy(fac)
    out["schedule"]["cycles"] = out["schedule"]["cycles"][: t_run - l_tail]
    out["schedule"]["T_run"] = len(out["schedule"]["cycles"])
    if not _audit_schedule_causality_strict(out):
        return copy.deepcopy(fac), 0
    if sym_guard and not _passes_symbol_late_alloc_guard(out):
        return copy.deepcopy(fac), 0
    return out, l_tail


def _peak_score(fac: Dict[str, Any]) -> Tuple[int, int, int, int]:
    v_run, t_run, w_peak = _schedule_volume(fac)
    return (w_peak * t_run, w_peak, v_run, t_run)


def _vrun_score(fac: Dict[str, Any]) -> Tuple[int, int, int, int]:
    v_run, t_run, w_peak = _schedule_volume(fac)
    return (v_run, w_peak, t_run, w_peak * t_run)


def _passes_symbol_late_alloc_guard(fac: Dict[str, Any]) -> bool:
    """Guard G3: symbol_macwilliams rejects any allocation inside cycles[-1]."""
    if fac.get("error_model", {}).get("method") != "symbol_macwilliams":
        return True
    cycles = fac["schedule"]["cycles"]
    if not cycles:
        return True
    return len(cycles[-1].get("alloc", [])) == 0


def _op_qubits_and_bits(op: Dict[str, Any]) -> Tuple[Set[str], Set[str], Set[str]]:
    qs: Set[str] = set()
    if "pauli" in op:
        qs.update(str(q) for q in op["pauli"].keys())
        if isinstance(op.get("cond_pauli"), dict):
            qs.update(str(q) for q in op["cond_pauli"].keys())
    elif "qubits" in op:
        qs.update(str(q) for q in op["qubits"])
    elif "q" in op:
        qs.add(str(op["q"]))
    read_bits: Set[str] = set()
    conds_list = [op["cond"]] if op.get("cond") else []
    if isinstance(op.get("cond_pauli"), dict):
        for spec in op["cond_pauli"].values():
            if isinstance(spec, dict) and spec.get("cond"):
                conds_list.append(spec["cond"])
    for c_ex in conds_list:
        for v in _extract_cond_vars(str(c_ex)):
            if v not in _COND_RESERVED and not v.isdigit():
                read_bits.add(v)
    prod_bits: Set[str] = set()
    if op.get("out"):
        prod_bits.add(str(op["out"]))
    return qs, read_bits, prod_bits


def _pull_meas_asap(fac: Dict[str, Any]) -> Dict[str, Any]:
    """Pull every non-output MEAS_1Q ASAP to its last active qubit use / cond-bit readiness."""
    out = copy.deepcopy(fac)
    sch = out["schedule"]
    cycles = sch["cycles"]
    out_set = {str(q) for q in sch.get("output_qubits", [])}
    last_q_use: Dict[str, int] = {}
    bit_prod_t: Dict[str, int] = {}

    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) or []:
            qs = op["qubits"] if "qubits" in op else [op["q"]]
            for q in qs:
                qs_s = str(q)
                if tc > last_q_use.get(qs_s, 0):
                    last_q_use[qs_s] = tc
        for key in ("pre_clif", "post_clif"):
            for op in cyc.get(key, []) or []:
                qs_s = str(op["q"])
                if tc > last_q_use.get(qs_s, 0):
                    last_q_use[qs_s] = tc
        for op in cyc.get("ppms", []) or []:
            for q in list(op.get("pauli", {})) + list((op.get("cond_pauli") or {}).keys()):
                qs_s = str(q)
                if tc > last_q_use.get(qs_s, 0):
                    last_q_use[qs_s] = tc
            if op.get("out"):
                bit_prod_t[str(op["out"])] = tc
        for op in cyc.get("meas", []) or []:
            if op.get("out"):
                bit_prod_t[str(op["out"])] = tc

    cyc_by_t = {int(cyc["t"]): cyc for cyc in cycles}
    moved = False
    for cyc in cycles:
        tc = int(cyc["t"])
        meas_list = cyc.get("meas")
        if not meas_list:
            continue
        keep: List[Dict[str, Any]] = []
        for op in meas_list:
            q = str(op["q"])
            if q in out_set:
                keep.append(op)
                continue
            _, rbits, _ = _op_qubits_and_bits(op)
            t_min_bit = max((bit_prod_t[b] + 1 for b in rbits if b in bit_prod_t), default=1)
            t_early = max(last_q_use.get(q, 1), t_min_bit)
            if t_early < tc and t_early in cyc_by_t:
                cyc_by_t[t_early].setdefault("meas", []).append(op)
                moved = True
            else:
                keep.append(op)
        if keep:
            cyc["meas"] = keep
        elif "meas" in cyc:
            del cyc["meas"]

    if not moved:
        return copy.deepcopy(fac)
    if _audit_schedule_causality_strict(out):
        return out
    return copy.deepcopy(fac)


def _collect_schedule_events(fac: Dict[str, Any]) -> Tuple[int, List[Dict[str, Any]]]:
    events: List[Dict[str, Any]] = []
    for cyc in fac["schedule"]["cycles"]:
        tc = int(cyc["t"])
        for rank, stage in enumerate(("alloc", "pre_clif", "ppms", "post_clif", "meas")):
            for op in cyc.get(stage, []) or []:
                qs, rbits, pbits = _op_qubits_and_bits(op)
                events.append({
                    "t": tc,
                    "rank": rank,
                    "stage": stage,
                    "op": op,
                    "qs": qs,
                    "rbits": rbits,
                    "pbits": pbits,
                })
    return int(fac["schedule"]["T_run"]), events


def _rebuild_from_events(fac: Dict[str, Any], t_run: int, events: Sequence[Dict[str, Any]]) -> Dict[str, Any]:
    out = copy.deepcopy(fac)
    cycles = [{"t": t, "alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []} for t in range(1, t_run + 1)]
    for ev in sorted(events, key=lambda e: (e["t"], e["rank"])):
        t_idx = int(ev["t"]) - 1
        cycles[t_idx][ev["stage"]].append(copy.deepcopy(ev["op"]))
    for cyc in cycles:
        for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            if not cyc[k]:
                del cyc[k]
    out["schedule"]["T_run"] = t_run
    out["schedule"]["cycles"] = cycles
    return out


def _build_event_index(events: Sequence[Dict[str, Any]]) -> Tuple[Dict[str, List[int]], Dict[str, List[int]]]:
    """Pre-index event indices by qubit and classical bit for O(degree) window queries."""
    by_q: Dict[str, List[int]] = {}
    by_bit: Dict[str, List[int]] = {}
    for idx, ev in enumerate(events):
        for q in ev["qs"]:
            by_q.setdefault(q, []).append(idx)
        for b in ev["rbits"] | ev["pbits"]:
            by_bit.setdefault(b, []).append(idx)
    return by_q, by_bit


def _bundle_window(
    bundle_idxs: Sequence[int],
    events: Sequence[Dict[str, Any]],
    by_q: Dict[str, List[int]],
    by_bit: Dict[str, List[int]],
    t_run: int,
    sym_guard: bool,
) -> Tuple[int, int]:
    """Compute exact feasible cycle interval [t_min, t_max] for shifting a coupled event bundle."""
    b_set = set(bundle_idxs)
    t_min = 1
    t_max = t_run
    for idx in bundle_idxs:
        ev = events[idx]
        if ev["stage"] == "alloc" and sym_guard:
            t_max = max(1, min(t_max, t_run - 1))
        qs = ev["qs"]
        rbits = ev["rbits"]
        pbits = ev["pbits"]
        nbrs: Set[int] = set()
        for q in qs:
            nbrs.update(by_q.get(q, ()))
        for b in rbits | pbits:
            nbrs.update(by_bit.get(b, ()))
        nbrs.difference_update(b_set)
        for j in nbrs:
            other = events[j]
            same_q = bool(qs & other["qs"])
            other_later = (other["t"], other["rank"], j) > (ev["t"], ev["rank"], idx)
            if same_q:
                if other["stage"] == "alloc":
                    t_min = max(t_min, other["t"] + (1 if other["rank"] >= ev["rank"] else 0))
                elif ev["stage"] == "alloc":
                    t_max = min(t_max, other["t"] - (1 if other["rank"] <= ev["rank"] else 0))
                elif ev["stage"] == "meas":
                    t_min = max(t_min, other["t"] + (1 if other["rank"] >= ev["rank"] else 0))
                elif other["stage"] == "meas":
                    t_max = min(t_max, other["t"] - (1 if other["rank"] <= ev["rank"] else 0))
                elif other_later:
                    t_max = min(t_max, other["t"] - (1 if other["rank"] <= ev["rank"] else 0))
                else:
                    t_min = max(t_min, other["t"] + (1 if other["rank"] >= ev["rank"] else 0))
            if pbits & other["rbits"]:
                t_max = min(t_max, other["t"] - 1)
            if rbits & other["pbits"]:
                t_min = max(t_min, other["t"] + 1)
            if t_min > t_max:
                return t_min, t_max
    return t_min, t_max


def _coupled_ppm_bundle(
    idx: int,
    events: Sequence[Dict[str, Any]],
    by_q: Dict[str, List[int]],
) -> List[int]:
    """Group a PPM event with exclusive same-cycle INIT/MEAS_1Q endpoints on its support."""
    ev = events[idx]
    if ev["stage"] != "ppms":
        return [idx]
    t0 = ev["t"]
    bundle: Set[int] = {idx}
    for q in ev["qs"]:
        same_t_ops = [j for j in by_q.get(q, ()) if events[j]["t"] == t0]
        if any(events[j]["stage"] in ("pre_clif", "post_clif") for j in same_t_ops):
            continue
        if any(j != idx and events[j]["stage"] == "ppms" for j in same_t_ops):
            continue
        for j in same_t_ops:
            st = events[j]["stage"]
            if st == "alloc" and events[j]["qs"] <= ev["qs"]:
                bundle.add(j)
            elif st == "meas":
                bundle.add(j)
    return sorted(bundle)


def _normalize_endpoints(
    fac: Dict[str, Any],
    *,
    pinned_ids: Optional[Set[str]],
    sym_guard: bool,
) -> Dict[str, Any]:
    """Trim empty edges and pull/push endpoints monotonically."""
    cur, _ = trim_leading_empty_cycles(fac, pinned_ids=pinned_ids)
    cur, _ = _trim_trailing_empty_cycles(cur, pinned_ids=pinned_ids, sym_guard=sym_guard)
    cur = _delay_allocs_in_schedule(cur)
    cur = _pull_meas_asap(cur)
    cur, _ = trim_leading_empty_cycles(cur, pinned_ids=pinned_ids)
    cur, _ = _trim_trailing_empty_cycles(cur, pinned_ids=pinned_ids, sym_guard=sym_guard)
    return cur


def _compact_thin_boundary_cycles(
    fac: Dict[str, Any],
    *,
    pinned_ids: Optional[Set[str]],
    sym_guard: bool,
) -> Dict[str, Any]:
    """Iteratively collapse sparse head (t=1) or tail (t=T_run) cycles to reduce T_run."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    cur = copy.deepcopy(fac)
    if str(cur["id"]) in pinned_ids:
        return cur
    cur_score = _peak_score(cur)

    while int(cur["schedule"]["T_run"]) >= 2:
        t_run, events = _collect_schedule_events(cur)
        head_exists = any(ev["t"] == 1 for ev in events)
        if not head_exists:
            break
        ev_head = copy.deepcopy(events)
        for ev in ev_head:
            if ev["t"] == 1:
                ev["t"] = 2
        cand = _rebuild_from_events(cur, t_run, ev_head)
        if _audit_schedule_causality_strict(cand):
            cand = _normalize_endpoints(cand, pinned_ids=pinned_ids, sym_guard=sym_guard)
            if _audit_schedule_causality_strict(cand) and _passes_symbol_late_alloc_guard(cand):
                sc = _peak_score(cand)
                if sc < cur_score:
                    cur = cand
                    cur_score = sc
                    continue
        break

    while int(cur["schedule"]["T_run"]) >= 2:
        t_run, events = _collect_schedule_events(cur)
        n_ppms = sum(1 for ev in events if ev["stage"] == "ppms")
        tail_cyc = cur["schedule"]["cycles"][-1]
        n_tail_ppms = len(tail_cyc.get("ppms", []))
        n_tail_alloc = len(tail_cyc.get("alloc", []))
        n_tail_ops = sum(len(tail_cyc.get(k, [])) for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"))
        if n_tail_ops == 0 or (n_tail_ppms == 0 and n_tail_alloc == 0) or n_tail_ops < max(4, n_ppms // 10):
            ev_tail = copy.deepcopy(events)
            for ev in ev_tail:
                if ev["t"] == t_run:
                    ev["t"] = t_run - 1
            cand = _rebuild_from_events(cur, t_run, ev_tail)
            if _audit_schedule_causality_strict(cand):
                cand = _normalize_endpoints(cand, pinned_ids=pinned_ids, sym_guard=sym_guard)
                if _audit_schedule_causality_strict(cand) and _passes_symbol_late_alloc_guard(cand):
                    sc = _peak_score(cand)
                    if sc < cur_score:
                        cur = cand
                        cur_score = sc
                        continue
        break

    return cur


def _split_peak_cycle(fac: Dict[str, Any], *, sym_guard: bool) -> Optional[Dict[str, Any]]:
    """Try splitting the highest-occupancy cycle into two to halve PPM/alloc spikes."""
    t_run, events = _collect_schedule_events(fac)
    if t_run <= 0:
        return None
    _, _, w_peak = _schedule_volume(fac)
    diff = [0] * (t_run + 2)
    alloc_t: Dict[str, int] = {}
    meas_t: Dict[str, int] = {}
    used_t: Dict[str, int] = {}
    out_set = set(fac["schedule"]["output_qubits"])
    for cyc in fac["schedule"]["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            for q in (op["qubits"] if "qubits" in op else [op["q"]]):
                alloc_t[str(q)] = tc
        for key in ("pre_clif", "post_clif"):
            for op in cyc.get(key, []):
                q = str(op["q"])
                if q not in used_t or tc > used_t[q]:
                    used_t[q] = tc
        for op in cyc.get("ppms", []):
            for q in op["pauli"]:
                qs = str(q)
                if qs not in used_t or tc > used_t[qs]:
                    used_t[qs] = tc
        for op in cyc.get("meas", []):
            meas_t[str(op["q"])] = tc
    for q, t0 in alloc_t.items():
        t1 = t_run if q in out_set else meas_t.get(q, used_t.get(q, t0))
        diff[t0] += 1
        diff[t1 + 1] -= 1
    occ = []
    cur = 0
    for t in range(1, t_run + 1):
        cur += diff[t]
        occ.append(cur)
    peak_ts = [t + 1 for t, v in enumerate(occ) if v == w_peak]
    best: Optional[Dict[str, Any]] = None
    best_sc = _peak_score(fac)
    for t_pk in peak_ts[:2]:
        ev_copy = copy.deepcopy(events)
        for ev in ev_copy:
            if ev["t"] > t_pk:
                ev["t"] += 1
        cand_idxs = [i for i, ev in enumerate(ev_copy) if ev["t"] == t_pk and ev["stage"] in ("ppms", "alloc")]
        if len(cand_idxs) < 2:
            continue
        move_set = set(cand_idxs[len(cand_idxs) // 2 :])
        moved_q: Set[str] = set()
        for i in move_set:
            moved_q.update(ev_copy[i]["qs"])
        for i, ev in enumerate(ev_copy):
            if ev["t"] == t_pk and (i in move_set or (ev["qs"] <= moved_q and ev["stage"] == "meas")):
                ev["t"] = t_pk + 1
        cand = _pull_meas_asap(_delay_allocs_in_schedule(_rebuild_from_events(fac, t_run + 1, ev_copy)))
        if _audit_schedule_causality_strict(cand) and (not sym_guard or _passes_symbol_late_alloc_guard(cand)):
            sc = _peak_score(cand)
            if sc < best_sc:
                best = cand
                best_sc = sc
    return best


def stream_pack_factory(
    fac: Dict[str, Any],
    w_cap: int,
    *,
    pinned_ids: Optional[Set[str]] = None,
) -> Dict[str, Any]:
    """Bounded-width dependency-preserving O(|E| log |E|) list scheduler for factory schedules."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if w_cap < 1 or str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac)

    sch = fac["schedule"]
    cycles = sch["cycles"]
    out_set = {str(q) for q in sch.get("output_qubits", [])}
    sym_guard = fac.get("error_model", {}).get("method") == "symbol_macwilliams"

    alloc_groups: List[Dict[str, Any]] = []
    alloc_gid_of: Dict[str, int] = {}
    stage_ranks = {"pre_clif": 1, "ppms": 2, "post_clif": 3, "meas": 4}
    nodes: List[Dict[str, Any]] = []

    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) or []:
            qs = [str(q) for q in (op["qubits"] if "qubits" in op else [op["q"]])]
            gid = len(alloc_groups)
            alloc_groups.append({"orig_t": tc, "op": copy.deepcopy(op), "qs": set(qs)})
            for q in qs:
                alloc_gid_of[q] = gid
        for stage in ("pre_clif", "ppms", "post_clif", "meas"):
            rk = stage_ranks[stage]
            for op in cyc.get(stage, []) or []:
                qs, rbits, pbits = _op_qubits_and_bits(op)
                nodes.append({
                    "idx": len(nodes),
                    "orig_t": tc,
                    "rank": rk,
                    "stage": stage,
                    "op": copy.deepcopy(op),
                    "qs": qs,
                    "rbits": rbits,
                    "pbits": pbits,
                })

    if not nodes:
        return copy.deepcopy(fac)

    n_nodes = len(nodes)
    adj: List[List[Tuple[int, int]]] = [[] for _ in range(n_nodes)]
    rem_preds = [0] * n_nodes
    last_on_q: Dict[str, int] = {}
    prod_of_bit: Dict[str, int] = {}
    rem_q_ops: Dict[str, int] = {}

    for i, nd in enumerate(nodes):
        for q in nd["qs"]:
            rem_q_ops[q] = rem_q_ops.get(q, 0) + 1
            if q in last_on_q:
                u = last_on_q[q]
                nu = nodes[u]
                if nu["stage"] == "ppms" and nd["stage"] == "ppms":
                    gap = 1
                elif nu["orig_t"] < nd["orig_t"] and nu["rank"] >= nd["rank"]:
                    gap = 1
                else:
                    gap = 0
                adj[u].append((i, gap))
                rem_preds[i] += 1
            last_on_q[q] = i
        for b in nd["pbits"]:
            prod_of_bit[b] = i

    for i, nd in enumerate(nodes):
        for b in nd["rbits"]:
            if b in prod_of_bit:
                u = prod_of_bit[b]
                if u != i:
                    nu = nodes[u]
                    gap = 1 if nu["orig_t"] < nd["orig_t"] else 0
                    adj[u].append((i, gap))
                    rem_preds[i] += 1

    used_gids = {alloc_gid_of[q] for nd in nodes for q in nd["qs"] if q in alloc_gid_of}
    unused_gids = [gid for gid in range(len(alloc_groups)) if gid not in used_gids]

    live_q: Set[str] = set()
    live_gids: Set[int] = set()
    sched_allocs: Dict[int, List[Dict[str, Any]]] = {}
    for gid in unused_gids:
        live_gids.add(gid)
        live_q.update(alloc_groups[gid]["qs"])
        sched_allocs.setdefault(1, []).append(alloc_groups[gid]["op"])

    earliest_t = [1] * n_nodes
    ready: List[int] = [i for i in range(n_nodes) if rem_preds[i] == 0]
    sched_nodes: Dict[int, List[Dict[str, Any]]] = {}

    unsched = n_nodes
    cur_t = 1
    while unsched > 0:
        used_ppm_q: Set[str] = set()
        freed_q: Set[str] = set()
        ops_this_t = 0
        while True:
            cand_best = None
            cand_key = None
            for i in ready:
                if earliest_t[i] > cur_t:
                    continue
                nd = nodes[i]
                if nd["stage"] == "ppms" and (nd["qs"] & used_ppm_q):
                    continue
                need_g = {
                    alloc_gid_of[q] for q in nd["qs"]
                    if q in alloc_gid_of and alloc_gid_of[q] not in live_gids
                }
                born_qs = {q for gid in need_g for q in alloc_groups[gid]["qs"]} - live_q
                new_alloc = len(born_qs)
                if new_alloc > 0 and ops_this_t > 0 and (len(live_q) + new_alloc) > w_cap:
                    continue
                if nd["stage"] == "meas":
                    tier = 0
                elif new_alloc == 0:
                    tier = 1
                else:
                    tier = 2
                unlocks = sum(1 for q in nd["qs"] if rem_q_ops[q] == 1 and q not in out_set)
                k = (tier, -unlocks, new_alloc, nd["orig_t"], nd["rank"], i)
                if cand_key is None or k < cand_key:
                    cand_key = k
                    cand_best = (i, need_g, born_qs)
            if cand_best is None:
                break
            i, need_g, born_qs = cand_best
            ready.remove(i)
            nd = nodes[i]
            ops_this_t += 1
            unsched -= 1
            for gid in sorted(need_g):
                live_gids.add(gid)
                sched_allocs.setdefault(cur_t, []).append(alloc_groups[gid]["op"])
            live_q.update(born_qs)
            if nd["stage"] == "ppms":
                used_ppm_q.update(nd["qs"])
            if nd["stage"] == "meas":
                for q in nd["qs"]:
                    if q not in out_set:
                        freed_q.add(q)
            for q in nd["qs"]:
                rem_q_ops[q] -= 1
            sched_nodes.setdefault(cur_t, []).append(nd)
            for nxt, gap in adj[i]:
                if cur_t + gap > earliest_t[nxt]:
                    earliest_t[nxt] = cur_t + gap
                rem_preds[nxt] -= 1
                if rem_preds[nxt] == 0:
                    ready.append(nxt)
        live_q.difference_update(freed_q)
        cur_t += 1

    new_t_run = max(1, cur_t - 1)
    new_cycles: List[Dict[str, Any]] = []
    for t in range(1, new_t_run + 1):
        cyc: Dict[str, Any] = {"t": t}
        if sched_allocs.get(t):
            cyc["alloc"] = sched_allocs[t]
        ns_at_t = sorted(sched_nodes.get(t, ()), key=lambda nd: (nd["rank"], nd["idx"]))
        for nd in ns_at_t:
            cyc.setdefault(nd["stage"], []).append(nd["op"])
        new_cycles.append(cyc)

    out_cand = copy.deepcopy(fac)
    out_cand["schedule"]["T_run"] = new_t_run
    out_cand["schedule"]["cycles"] = new_cycles
    if sym_guard and not _passes_symbol_late_alloc_guard(out_cand):
        new_t_run += 1
        out_cand["schedule"]["T_run"] = new_t_run
        out_cand["schedule"]["cycles"].append({"t": new_t_run})
    out_cand = _normalize_endpoints(out_cand, pinned_ids=pinned_ids, sym_guard=sym_guard)
    if _audit_schedule_causality_strict(out_cand) and _passes_symbol_late_alloc_guard(out_cand):
        return out_cand
    return copy.deepcopy(fac)


def optimize_factory_peak(
    fac: Dict[str, Any],
    *,
    seed: int = 20261212,
    sa_steps: int = 128,
    try_compress: bool = False,
    compress_restarts: int = 16,
    objective: str = "wt",
    pinned_ids: Optional[Set[str]] = None,
    comp_root: str | Path | None = None,
    upstream_factories: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Optimize one factory for minimum W_peak*T_run (objective='wt') or V_run (objective='v_min')."""
    score_fn = _vrun_score if objective == "v_min" else _peak_score
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac)

    best = copy.deepcopy(fac)
    best, _ = trim_leading_empty_cycles(best, pinned_ids=pinned_ids)
    sym_guard = best.get("error_model", {}).get("method") == "symbol_macwilliams"
    norm = _normalize_endpoints(best, pinned_ids=pinned_ids, sym_guard=sym_guard)
    if _audit_schedule_causality_strict(norm) and _passes_symbol_late_alloc_guard(norm):
        if score_fn(norm) < score_fn(best):
            best = norm
    compact = _compact_thin_boundary_cycles(best, pinned_ids=pinned_ids, sym_guard=sym_guard)
    if score_fn(compact) < score_fn(best):
        best = compact
    best_score = score_fn(best)

    # Bounded-width streaming sweep
    out_len = len(best["schedule"].get("output_qubits", []))
    _bp_v, _bp_t, bp_w = _schedule_volume(best)
    seen_caps: Set[int] = set()
    for pct in (50, 60, 70, 80, 90, 95):
        w_try = max(out_len + 2, (bp_w * pct) // 100)
        if w_try >= bp_w or w_try in seen_caps:
            continue
        seen_caps.add(w_try)
        sp_cand = stream_pack_factory(best, w_try, pinned_ids=pinned_ids)
        sp_sc = score_fn(sp_cand)
        if sp_sc < best_score:
            best = sp_cand
            best_score = sp_sc

    rng = random.Random(seed)
    cur = copy.deepcopy(best)
    cur_score = best_score
    init_temp = max(8, cur_score[0] // 8)

    if sa_steps > 0:
        t_run, events = _collect_schedule_events(cur)
        by_q, by_bit = _build_event_index(events)
        for step in range(sa_steps):
            if not events:
                break
            idx = rng.randrange(len(events))
            if (step & 1) == 0 and events[idx]["stage"] == "ppms":
                b_idxs = _coupled_ppm_bundle(idx, events, by_q)
            else:
                b_idxs = [idx]
            lo, hi = _bundle_window(b_idxs, events, by_q, by_bit, t_run, sym_guard)
            if hi <= lo:
                continue
            old_ts = [(j, events[j]["t"]) for j in b_idxs]
            anchor_t = events[idx]["t"]
            new_t = rng.randint(lo, hi)
            if new_t == anchor_t:
                continue
            for j, _ot in old_ts:
                events[j]["t"] = new_t
            cand = _rebuild_from_events(cur, t_run, events)
            cand_jit = _pull_meas_asap(_delay_allocs_in_schedule(cand))
            if not (_audit_schedule_causality_strict(cand_jit) and _passes_symbol_late_alloc_guard(cand_jit)):
                for j, ot in old_ts:
                    events[j]["t"] = ot
                continue
            sc = score_fn(cand_jit)
            delta = sc[0] - cur_score[0]
            if delta <= 0:
                accept = True
            else:
                temp = max(1, (sa_steps - step) * init_temp // sa_steps)
                accept = rng.randrange(temp + delta * 8) < temp
            if accept:
                cur = cand_jit
                cur_score = sc
                if sc < best_score:
                    best = copy.deepcopy(cand_jit)
                    best_score = sc
                t_run, events = _collect_schedule_events(cur)
                by_q, by_bit = _build_event_index(events)
            else:
                for j, ot in old_ts:
                    events[j]["t"] = ot

    split_cand = _split_peak_cycle(best, sym_guard=sym_guard)
    if split_cand is not None and score_fn(split_cand) < best_score:
        best = split_cand
        best_score = score_fn(best)

    if try_compress:
        try:
            comp_cand = compress_lppm_schedule(best, restarts=compress_restarts, seed=seed)
            comp_cand = _normalize_endpoints(comp_cand, pinned_ids=pinned_ids, sym_guard=sym_guard)
            if _audit_schedule_causality_strict(comp_cand) and _passes_symbol_late_alloc_guard(comp_cand):
                if score_fn(comp_cand) < best_score:
                    best = comp_cand
                    best_score = score_fn(best)
        except Exception:
            pass

    final_cand = _compact_thin_boundary_cycles(
        _normalize_endpoints(best, pinned_ids=pinned_ids, sym_guard=sym_guard),
        pinned_ids=pinned_ids,
        sym_guard=sym_guard,
    )
    if _audit_schedule_causality_strict(final_cand) and _passes_symbol_late_alloc_guard(final_cand):
        if score_fn(final_cand) < best_score:
            best = final_cand

    if comp_root is not None:
        croot = find_comp_root(comp_root)
        if croot is not None:
            facs_by_id: Dict[str, Dict[str, Any]] = dict(upstream_factories or {})
            facs_by_id[str(best["id"])] = best
            has_all_inputs = all(
                str(inp["source"]) == "RAW_T" or str(inp["source"]) in facs_by_id
                for inp in best.get("inputs", [])
            )
            if has_all_inputs:
                _ensure_comp_imports(croot)
                from factory_audit import audit_one_factory  # type: ignore

                res = audit_one_factory(best["id"], facs_by_id, seed=seed)
                if not res.get("ok"):
                    return copy.deepcopy(fac)
    return best


def optimize_factory_for_dag(
    fac: Dict[str, Any],
    *,
    e_a_frac: Fraction,
    t_comp: int,
    max_v_run_inc: Optional[int] = None,
    pinned_ids: Optional[Set[str]] = None,
    comp_root: str | Path | None = None,
    upstream_factories: Optional[Dict[str, Dict[str, Any]]] = None,
    seed: int = 20261212,
) -> Dict[str, Any]:
    """Optimize one factory targeting exact DAG ceiling allocation ceil(E[A]*T_run/T_comp)*W_peak."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids or t_comp < 1:
        return copy.deepcopy(fac)

    orig_v, orig_t, orig_w = _schedule_volume(fac)
    sym_guard = fac.get("error_model", {}).get("method") == "symbol_macwilliams"
    out_len = len(fac["schedule"].get("output_qubits", []))

    def _dag_score(cand: Dict[str, Any]) -> Tuple[int, int, int, int]:
        v_r, t_r, w_p = _schedule_volume(cand)
        f_val = e_a_frac * Fraction(t_r, t_comp)
        num = f_val.numerator
        den = f_val.denominator
        copies = (num + den - 1) // den if num > 0 else 0
        return (copies * w_p, v_r, w_p, t_r)

    best = copy.deepcopy(fac)
    best_sc = _dag_score(best)

    candidates: List[Dict[str, Any]] = [
        optimize_factory_peak(
            fac,
            seed=seed,
            sa_steps=64,
            try_compress=False,
            pinned_ids=pinned_ids,
        )
    ]
    seen_caps: Set[int] = set()
    for pct in (20, 25, 30, 35, 40, 45, 50, 60, 70, 80, 90, 95):
        w_try = max(out_len + 8, (orig_w * pct) // 100)
        if w_try >= orig_w or w_try in seen_caps:
            continue
        seen_caps.add(w_try)
        candidates.append(stream_pack_factory(fac, w_try, pinned_ids=pinned_ids))

    for cand in candidates:
        if not (_audit_schedule_causality_strict(cand) and _passes_symbol_late_alloc_guard(cand)):
            continue
        v_r, _t_r, _w_p = _schedule_volume(cand)
        if max_v_run_inc is not None and v_r > orig_v + max_v_run_inc:
            continue
        sc = _dag_score(cand)
        if sc < best_sc:
            best = copy.deepcopy(cand)
            best_sc = sc

    if comp_root is not None:
        croot = find_comp_root(comp_root)
        if croot is not None:
            facs_by_id: Dict[str, Dict[str, Any]] = dict(upstream_factories or {})
            facs_by_id[str(best["id"])] = best
            has_all_inputs = all(
                str(inp["source"]) == "RAW_T" or str(inp["source"]) in facs_by_id
                for inp in best.get("inputs", [])
            )
            if has_all_inputs:
                _ensure_comp_imports(croot)
                from factory_audit import audit_one_factory  # type: ignore

                res = audit_one_factory(best["id"], facs_by_id, seed=seed)
                if not res.get("ok"):
                    return copy.deepcopy(fac)
    return best


def _op_axis_on_q(op: Dict[str, Any], stage: str, q: str) -> str:
    """Return conservative commuting axis ('Z', 'X', 'Y', 'I', or 'NONCOMM') for `op` on qubit `q`."""
    if stage == "ppms":
        if op.get("cond") or op.get("cond_pauli"):
            return "NONCOMM"
        pauli = op.get("pauli") or {}
        pchar = pauli.get(q)
        return str(pchar) if pchar in ("X", "Y", "Z") else "NONCOMM"
    if stage in ("pre_clif", "post_clif"):
        if op.get("cond"):
            return "NONCOMM"
        gates = op.get("gate")
        glist = [gates] if isinstance(gates, str) else list(gates or [])
        if all(g == "I" for g in glist):
            return "I"
        if all(g in ("I", "Z", "S", "Sdg") for g in glist):
            return "Z"
        if all(g in ("I", "X") for g in glist):
            return "X"
    return "NONCOMM"


def _axes_commute(a: str, b: str) -> bool:
    if a == "NONCOMM" or b == "NONCOMM":
        return False
    return a == "I" or b == "I" or a == b


def _greedy_commuting_pack(
    n_nodes: int,
    nodes: Sequence[Dict[str, Any]],
    preds: Sequence[List[Tuple[int, int]]],
    succs: Sequence[List[Tuple[int, int]]],
    alloc_groups: Sequence[Dict[str, Any]],
    alloc_gid_of: Dict[str, int],
    out_set: Set[str],
    w_cap: int,
    t_cap: int,
    sym_guard: bool,
    rng: random.Random,
) -> Optional[List[int]]:
    """Fast commuting-aware list scheduler respecting non-commuting edges, cond bits, and PPM disjointness."""
    rem_preds = [len(preds[i]) for i in range(n_nodes)]
    earliest = [1] * n_nodes
    ready = [i for i in range(n_nodes) if rem_preds[i] == 0]
    t_of = [0] * n_nodes
    live_gids: Set[int] = set()
    live_q: Set[str] = set()
    rem_ops_q: Dict[str, int] = {}
    for nd in nodes:
        for q in nd["qs"]:
            rem_ops_q[q] = rem_ops_q.get(q, 0) + 1
    used_gids = {alloc_gid_of[q] for nd in nodes for q in nd["qs"] if q in alloc_gid_of}
    for gid in range(len(alloc_groups)):
        if gid not in used_gids:
            live_gids.add(gid)
            live_q.update(alloc_groups[gid]["qs"])

    unsched = n_nodes
    cur_t = 1
    while unsched > 0:
        if cur_t > t_cap:
            return None
        used_ppm_q: Set[str] = set()
        freed_q: Set[str] = set()
        ops_at_t = 0
        while True:
            best_i = -1
            best_key = None
            best_need_g: Set[int] = set()
            best_born: Set[str] = set()
            for i in ready:
                if earliest[i] > cur_t:
                    continue
                nd = nodes[i]
                if nd["stage"] == "ppms" and (nd["qs"] & used_ppm_q):
                    continue
                need_g = {
                    alloc_gid_of[q] for q in nd["qs"]
                    if q in alloc_gid_of and alloc_gid_of[q] not in live_gids
                }
                if sym_guard and cur_t >= t_cap and any(alloc_groups[g]["is_magic"] for g in need_g):
                    continue
                born = {q for gid in need_g for q in alloc_groups[gid]["qs"]} - live_q
                n_new = len(born)
                if n_new > 0 and ops_at_t > 0 and (len(live_q) + n_new) > w_cap:
                    continue
                if n_new > 0 and (len(live_q) + n_new) > w_cap + 64 and cur_t < t_cap:
                    pass
                unlocks = sum(1 for q in nd["qs"] if rem_ops_q[q] == 1 and q not in out_set)
                tier = 0 if (n_new == 0 and unlocks > 0) else (1 if n_new == 0 else 2)
                tie = rng.randrange(1024)
                key = (tier, -unlocks, n_new, nd["rank"], tie, i)
                if best_key is None or key < best_key:
                    best_key = key
                    best_i = i
                    best_need_g = need_g
                    best_born = born
            if best_i < 0:
                break
            ready.remove(best_i)
            t_of[best_i] = cur_t
            ops_at_t += 1
            unsched -= 1
            nd = nodes[best_i]
            for gid in best_need_g:
                live_gids.add(gid)
            live_q.update(best_born)
            if nd["stage"] == "ppms":
                used_ppm_q.update(nd["qs"])
            for q in nd["qs"]:
                rem_ops_q[q] -= 1
                if rem_ops_q[q] == 0 and q not in out_set and not nd["term_q_set"] and q not in nd["cond_wait_qs"]:
                    freed_q.add(q)
            for nxt, gap in succs[best_i]:
                if cur_t + gap > earliest[nxt]:
                    earliest[nxt] = cur_t + gap
                rem_preds[nxt] -= 1
                if rem_preds[nxt] == 0:
                    ready.append(nxt)
        live_q.difference_update(freed_q)
        cur_t += 1
    return t_of


def optimize_factory_commuting_pool(
    fac: Dict[str, Any],
    *,
    seeds: Sequence[int] = (20261212, 20261213, 20261214, 20261215),
    budget_iters: int = 1500,
    objective: str = "wt",
    v_cap_num: int = 125,
    v_cap_den: int = 100,
    t_max_extra: int = 4,
    pinned_ids: Optional[Set[str]] = None,
) -> List[Dict[str, Any]]:
    """Optimize commuting PPM/Clifford factory schedules cleanly using integer LAHC + commuting pack."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return [copy.deepcopy(fac)]

    sch = fac.get("schedule", {})
    cycles = sch.get("cycles", [])
    orig_t = int(sch.get("T_run", len(cycles)))
    if orig_t < 1 or not cycles:
        return [copy.deepcopy(fac)]
    out_set = {str(q) for q in sch.get("output_qubits", [])}
    sym_guard = fac.get("error_model", {}).get("method") == "symbol_macwilliams"
    orig_v, _, orig_w = _schedule_volume(fac)

    # Identify which meas output bits are read anywhere by active ops or endpoint frames
    active_read_bits: Set[str] = set()
    for cyc in cycles:
        for stage in ("pre_clif", "ppms", "post_clif", "meas"):
            for op in cyc.get(stage, []) or []:
                _, rbits, _ = _op_qubits_and_bits(op)
                active_read_bits.update(rbits)

    # Collect alloc groups
    alloc_groups: List[Dict[str, Any]] = []
    alloc_gid_of: Dict[str, int] = {}
    stage_ranks = {"pre_clif": 1, "ppms": 2, "post_clif": 3, "meas": 4}
    raw_ops: List[Dict[str, Any]] = []
    meas_by_q: Dict[str, Dict[str, Any]] = {}
    last_ppm_t_on_q: Dict[str, int] = {}
    max_rank_on_q: Dict[str, Tuple[int, int]] = {}
    all_q_set: Set[str] = set()

    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) or []:
            qs = [str(q) for q in (op["qubits"] if "qubits" in op else [op["q"]])]
            gid = len(alloc_groups)
            alloc_groups.append({
                "orig_t": tc,
                "op": copy.deepcopy(op),
                "qs": set(qs),
                "is_magic": op.get("op") in ("RAW_T", "MAGIC_IN"),
            })
            for q in qs:
                alloc_gid_of[q] = gid
                all_q_set.add(q)
        for stage in ("pre_clif", "ppms", "post_clif", "meas"):
            rk = stage_ranks[stage]
            for idx_in_st, op in enumerate(cyc.get(stage, []) or []):
                qs, rbits, pbits = _op_qubits_and_bits(op)
                all_q_set.update(qs)
                for q in qs:
                    cur_mr = max_rank_on_q.get(q, (0, 0))
                    if (tc, rk) > cur_mr:
                        max_rank_on_q[q] = (tc, rk)
                if stage == "ppms":
                    for q in qs:
                        if tc > last_ppm_t_on_q.get(q, 0):
                            last_ppm_t_on_q[q] = tc
                raw_ops.append({
                    "orig_t": tc,
                    "rank": rk,
                    "idx_in_st": idx_in_st,
                    "stage": stage,
                    "op": copy.deepcopy(op),
                    "qs": qs,
                    "rbits": rbits,
                    "pbits": pbits,
                })

    if not raw_ops:
        return [copy.deepcopy(fac)]

    # Attach leading unconditional diagonal pre_clif (Z/S/Sdg/I with no prior ops on q and >=1 later op on q)
    # and terminal post_clif + terminal meas onto qubit lifetime endpoints so they float JIT cleanly.
    other_ops_by_q: Dict[str, List[Tuple[int, int]]] = {}
    for item in raw_ops:
        if item["stage"] not in ("alloc", "meas"):
            for q in item["qs"]:
                other_ops_by_q.setdefault(q, []).append((item["orig_t"], item["rank"]))
    for q in other_ops_by_q:
        other_ops_by_q[q].sort()

    lead_pre_fixups: Dict[str, List[Dict[str, Any]]] = {}
    term_fixups: Dict[str, List[Dict[str, Any]]] = {}
    term_meas: Dict[str, Dict[str, Any]] = {}
    nodes: List[Dict[str, Any]] = []
    for item in raw_ops:
        st = item["stage"]
        op = item["op"]
        if st == "pre_clif":
            q = str(op["q"])
            ax = _op_axis_on_q(op, "pre_clif", q)
            q_evs = other_ops_by_q.get(q, [])
            # First active op on q and has at least one subsequent PPM on q
            has_later_ppm = any(
                it2["stage"] == "ppms" and q in it2["qs"] and (it2["orig_t"], it2["rank"]) > (item["orig_t"], item["rank"])
                for it2 in raw_ops
            )
            if ax in ("I", "Z") and not op.get("cond") and q_evs and q_evs[0] == (item["orig_t"], item["rank"]) and has_later_ppm:
                lead_pre_fixups.setdefault(q, []).append(op)
                continue
        if st == "meas":
            q = str(op["q"])
            ob = str(op.get("out", ""))
            if ob and ob not in active_read_bits and q not in out_set:
                term_meas[q] = op
                continue
        if st == "post_clif":
            q = str(op["q"])
            # Terminal post_clif: at or after last PPM on q, with no subsequent non-meas ops on q,
            # and same qubit's meas is terminal
            if (
                q not in out_set
                and item["orig_t"] >= last_ppm_t_on_q.get(q, 0)
                and item["orig_t"] == max_rank_on_q.get(q, (0, 0))[0]
                and (not any(
                    it2["stage"] == "ppms" and q in it2["qs"] and it2["orig_t"] > item["orig_t"]
                    for it2 in raw_ops
                ))
            ):
                # Also verify no cond bit is read elsewhere; post_clif has no out bit
                term_fixups.setdefault(q, []).append(op)
                continue
        item_c = dict(item)
        item_c["idx"] = len(nodes)
        item_c["term_q_set"] = set()
        item_c["cond_wait_qs"] = set()
        nodes.append(item_c)

    # Verify every non-out meas we skipped matched term_meas cleanly
    # (If a terminal post_clif exists on q where meas WAS kept as active node, put it back to active nodes)
    re_add_qs = [q for q in term_fixups if q not in term_meas]
    if re_add_qs:
        return [copy.deepcopy(fac)]

    n_nodes = len(nodes)
    if n_nodes == 0:
        return [copy.deepcopy(fac)]

    # Build exact commuting-aware precedence DAG
    by_q_nodes: Dict[str, List[int]] = {}
    prod_of_bit: Dict[str, int] = {}
    for i, nd in enumerate(nodes):
        for q in nd["qs"]:
            by_q_nodes.setdefault(q, []).append(i)
        for b in nd["pbits"]:
            prod_of_bit[b] = i

    edge_map: Dict[Tuple[int, int], int] = {}

    def _add_edge(u: int, v: int, gap: int) -> None:
        if u == v:
            return
        prev = edge_map.get((u, v))
        if prev is None or gap > prev:
            edge_map[(u, v)] = gap

    for q, idxs in by_q_nodes.items():
        # Preserve causal order between any pair on q that do NOT commute
        m = len(idxs)
        for a_i in range(m):
            u = idxs[a_i]
            nu = nodes[u]
            ax_u = _op_axis_on_q(nu["op"], nu["stage"], q)
            for b_i in range(a_i + 1, m):
                v = idxs[b_i]
                nv = nodes[v]
                ax_v = _op_axis_on_q(nv["op"], nv["stage"], q)
                if not _axes_commute(ax_u, ax_v):
                    gap = 1 if (nu["stage"] == "ppms" and nv["stage"] == "ppms") or (nu["orig_t"] < nv["orig_t"] and nu["rank"] >= nv["rank"]) or (nu["stage"] == "post_clif" and nv["stage"] == "ppms") else 0
                    _add_edge(u, v, gap)
                elif nu["stage"] == "pre_clif" and nv["stage"] == "ppms" and a_i == 0:
                    # Anchor diagonal init pre_clif before first PPM on q (gap=0 keeps it JIT in same cycle)
                    pass

    for v, nv in enumerate(nodes):
        for b in nv["rbits"]:
            if b in prod_of_bit:
                _add_edge(prod_of_bit[b], v, 1)

    preds: List[List[Tuple[int, int]]] = [[] for _ in range(n_nodes)]
    succs: List[List[Tuple[int, int]]] = [[] for _ in range(n_nodes)]
    for (u, v), gap in edge_map.items():
        succs[u].append((v, gap))
        preds[v].append((u, gap))

    # Map terminal qubit rbits (bits needed by term_fixups[q] or term_meas[q]) -> list of q
    term_rbits_by_q: Dict[str, Set[int]] = {}
    term_readers_of_node: List[Set[str]] = [set() for _ in range(n_nodes)]
    for q in all_q_set:
        if q in out_set:
            continue
        rbs: Set[str] = set()
        for fop in term_fixups.get(q, ()):
            _, rb, _ = _op_qubits_and_bits(fop)
            rbs.update(rb)
        if q in term_meas:
            _, rb, _ = _op_qubits_and_bits(term_meas[q])
            rbs.update(rb)
        pnodes = {prod_of_bit[b] for b in rbs if b in prod_of_bit}
        if pnodes:
            term_rbits_by_q[q] = pnodes
            for pn in pnodes:
                term_readers_of_node[pn].add(q)

    # Precompute sibling qubits in the same alloc group for fast O(1) birth_t eval
    alloc_peers: Dict[str, Set[str]] = {}
    for g in alloc_groups:
        qs_g = set(g["qs"])
        for q in qs_g:
            alloc_peers[q] = qs_g

    all_qs_list = sorted(all_q_set)
    ppm_idxs = [i for i, nd in enumerate(nodes) if nd["stage"] == "ppms"]
    move_idxs = [i for i in range(n_nodes) if nodes[i]["stage"] == "ppms"]
    if not move_idxs:
        return [copy.deepcopy(fac)]
    sym_banned_qs = {q for g in alloc_groups if sym_guard and g["is_magic"] for q in g["qs"]}

    # Fast exact LAHC evaluator + reconstructor for target cycle horizon `T_target`
    def _run_lahc(t_init: List[int], t_target: int, rng: random.Random, iters: int) -> Tuple[List[int], int, int, int]:
        t_of = list(t_init)
        # ppm_at[(q, t)] -> node idx or -1
        ppm_at: Dict[str, List[int]] = {q: [-1] * (t_target + 1) for q in all_qs_list}
        ops_ts_q: Dict[str, List[int]] = {q: [] for q in all_qs_list}
        for i, tc in enumerate(t_of):
            nd = nodes[i]
            for q in nd["qs"]:
                ops_ts_q[q].append(tc)
                if nd["stage"] == "ppms":
                    ppm_at[q][tc] = i

        q_span: Dict[str, Tuple[int, int]] = {}
        occ = [0] * (t_target + 2)

        def _compute_q_interval(q: str) -> Tuple[int, int]:
            peers = alloc_peers.get(q, (q,))
            b_t = t_target + 1
            for pq in peers:
                ts_pq = ops_ts_q.get(pq)
                if ts_pq:
                    mn = min(ts_pq)
                    if mn < b_t:
                        b_t = mn
            if b_t > t_target:
                b_t = 1
            if q in out_set:
                d_t = t_target
            else:
                ts_q = ops_ts_q.get(q)
                d_t = max(ts_q) if ts_q else b_t
                pnodes = term_rbits_by_q.get(q)
                if pnodes:
                    for pn in pnodes:
                        req = t_of[pn] + 1
                        if req > d_t:
                            d_t = req
                if d_t > t_target:
                    d_t = t_target
                if d_t < b_t:
                    d_t = b_t
            return b_t, d_t

        for q in all_qs_list:
            bq, dq = _compute_q_interval(q)
            q_span[q] = (bq, dq)
            for t in range(bq, dq + 1):
                occ[t] += 1

        def _obj_from_occ(oc: List[int]) -> Tuple[int, int, int, int, int]:
            wp = 0
            vr = 0
            sq = 0
            for t in range(1, t_target + 1):
                v = oc[t]
                if v > wp:
                    wp = v
                vr += v
                sq += v * v
            v_over = max(0, vr * v_cap_den - orig_v * v_cap_num)
            if objective == "v_min":
                return (v_over, vr, wp, t_target, sq)
            return (v_over, wp * t_target, wp, sq, vr)

        cur_obj = _obj_from_occ(occ)
        best_t = list(t_of)
        best_obj = cur_obj
        lahc_L = 32
        lahc_buf = [cur_obj] * lahc_L

        def _bounds(i: int, skip_idx: int = -1) -> Tuple[int, int]:
            lb = 1
            ub = t_target - 1 if (sym_guard and bool(nodes[i]["qs"] & sym_banned_qs) and len(alloc_peers[next(iter(nodes[i]["qs"] & sym_banned_qs))]) == 1) else t_target
            for u, gap in preds[i]:
                if u != skip_idx:
                    cand_lb = t_of[u] + gap
                    if cand_lb > lb:
                        lb = cand_lb
            for v, gap in succs[i]:
                if v != skip_idx:
                    cand_ub = t_of[v] - gap
                    if cand_ub < ub:
                        ub = cand_ub
            if term_readers_of_node[i]:
                # Terminal meas/post_clif on reader qubits cannot exceed t_target
                if t_target - 1 < ub:
                    ub = t_target - 1
            return lb, ub

        def _affected_qs(idxs_changed: Sequence[int]) -> Set[str]:
            aff: Set[str] = set()
            for ii in idxs_changed:
                for q in nodes[ii]["qs"]:
                    aff.update(alloc_peers.get(q, (q,)))
                aff.update(term_readers_of_node[ii])
            return aff

        for step in range(iters):
            # 60% peak-guided node pick, 40% uniform random PPM
            if rng.randrange(10) < 6:
                cur_wp = max(occ[1 : t_target + 1])
                peak_ts = [t for t in range(1, t_target + 1) if occ[t] >= cur_wp - 1]
                t_pick = peak_ts[rng.randrange(len(peak_ts))] if peak_ts else rng.randint(1, t_target)
                cand_u = [
                    u for u in move_idxs
                    if any(q_span[q][0] <= t_pick <= q_span[q][1] for q in nodes[u]["qs"])
                ]
                u = cand_u[rng.randrange(len(cand_u))] if cand_u else move_idxs[rng.randrange(len(move_idxs))]
            else:
                u = move_idxs[rng.randrange(len(move_idxs))]

            tu = t_of[u]
            lb_u, ub_u = _bounds(u)
            if lb_u > ub_u:
                continue

            # Try single move or commuting swap with a blocking PPM on u's qubits
            t_try = rng.randint(lb_u, ub_u)
            if t_try == tu:
                continue

            u_qs = nodes[u]["qs"]
            blockers = {ppm_at[q][t_try] for q in u_qs if ppm_at[q][t_try] >= 0 and ppm_at[q][t_try] != u}
            swap_v = -1
            if not blockers:
                moves = ((u, t_try),)
            elif len(blockers) == 1:
                v = next(iter(blockers))
                if nodes[v]["stage"] != "ppms":
                    continue
                lb_v, ub_v = _bounds(v, skip_idx=u)
                if tu < lb_v or tu > ub_v:
                    continue
                # Ensure u doesn't read/produce condition to v in wrong order if adjacent
                bad_edge = False
                for nxt, gap in succs[u]:
                    if nxt == v and tu + gap > t_try:
                        bad_edge = True
                        break
                for nxt, gap in succs[v]:
                    if nxt == u and t_try + gap > tu:
                        bad_edge = True
                        break
                if bad_edge:
                    continue
                v_qs = nodes[v]["qs"]
                # Check disjointness of v at tu (excluding u) and u at t_try (excluding v)
                ok_disjoint = True
                for q in v_qs:
                    occ_id = ppm_at[q][tu]
                    if occ_id >= 0 and occ_id != u and occ_id != v:
                        ok_disjoint = False
                        break
                if not ok_disjoint:
                    continue
                swap_v = v
                moves = ((u, t_try), (v, tu))
            else:
                continue

            # Apply tentative move
            aff_qs = _affected_qs([m[0] for m in moves])
            old_t_map = {m[0]: t_of[m[0]] for m in moves}
            old_spans = {q: q_span[q] for q in aff_qs}
            for mi, nt in moves:
                ot = old_t_map[mi]
                t_of[mi] = nt
                for q in nodes[mi]["qs"]:
                    ops_ts_q[q].remove(ot)
                    ops_ts_q[q].append(nt)
                    if nodes[mi]["stage"] == "ppms":
                        ppm_at[q][ot] = -1
            for mi, nt in moves:
                if nodes[mi]["stage"] == "ppms":
                    for q in nodes[mi]["qs"]:
                        ppm_at[q][nt] = mi

            sym_bad = False
            if sym_guard:
                for q in aff_qs:
                    if q in sym_banned_qs:
                        peers = alloc_peers[q]
                        if min(min(ops_ts_q[pq]) for pq in peers if ops_ts_q[pq]) >= t_target:
                            sym_bad = True
                            break

            if not sym_bad:
                for q in aff_qs:
                    bq_old, dq_old = old_spans[q]
                    bq_new, dq_new = _compute_q_interval(q)
                    q_span[q] = (bq_new, dq_new)
                    for tt in range(bq_old, dq_old + 1):
                        occ[tt] -= 1
                    for tt in range(bq_new, dq_new + 1):
                        occ[tt] += 1
                new_obj = _obj_from_occ(occ)
                h_idx = step % lahc_L
                if new_obj <= cur_obj or new_obj <= lahc_buf[h_idx]:
                    cur_obj = new_obj
                    if new_obj < best_obj:
                        best_obj = new_obj
                        best_t = list(t_of)
                    lahc_buf[h_idx] = cur_obj
                    continue
                # Revert occ & spans
                for q in aff_qs:
                    bq_new, dq_new = q_span[q]
                    bq_old, dq_old = old_spans[q]
                    for tt in range(bq_new, dq_new + 1):
                        occ[tt] -= 1
                    for tt in range(bq_old, dq_old + 1):
                        occ[tt] += 1
                    q_span[q] = old_spans[q]

            # Revert moves
            for mi, nt in moves:
                if nodes[mi]["stage"] == "ppms":
                    for q in nodes[mi]["qs"]:
                        ppm_at[q][nt] = -1
            for mi, ot in old_t_map.items():
                nt = t_of[mi]
                t_of[mi] = ot
                for q in nodes[mi]["qs"]:
                    ops_ts_q[q].remove(nt)
                    ops_ts_q[q].append(ot)
                    if nodes[mi]["stage"] == "ppms":
                        ppm_at[q][ot] = mi

        occ_b = [0] * (t_target + 2)
        for q in all_qs_list:
            peers = alloc_peers.get(q, (q,))
            b_t = min(
                (min(best_t[ii] for ii in range(n_nodes) if pq in nodes[ii]["qs"]) for pq in peers if any(pq in nodes[ii]["qs"] for ii in range(n_nodes))),
                default=1,
            )
            if q in out_set:
                d_t = t_target
            else:
                d_t = max((best_t[ii] for ii in range(n_nodes) if q in nodes[ii]["qs"]), default=b_t)
                for pn in term_rbits_by_q.get(q, ()):
                    if best_t[pn] + 1 > d_t:
                        d_t = best_t[pn] + 1
                d_t = min(t_target, max(b_t, d_t))
            for tt in range(b_t, d_t + 1):
                occ_b[tt] += 1
        return best_t, max(occ_b[1 : t_target + 1]), t_target, sum(occ_b[1 : t_target + 1])

    def _build_fac(t_of: List[int], t_target: int) -> Optional[Dict[str, Any]]:
        new_cycles: List[Dict[str, Any]] = [{"t": t} for t in range(1, t_target + 1)]
        first_op_q: Dict[str, int] = {}
        last_op_q: Dict[str, int] = {}
        bit_t: Dict[str, int] = {}

        # Sort active nodes cleanly preserving original intra-cycle order on equal (t, rank)
        for i in sorted(range(n_nodes), key=lambda k: (t_of[k], nodes[k]["rank"], nodes[k]["orig_t"], nodes[k]["idx_in_st"])):
            nd = nodes[i]
            tc = t_of[i]
            new_cycles[tc - 1].setdefault(nd["stage"], []).append(copy.deepcopy(nd["op"]))
            for q in nd["qs"]:
                if q not in first_op_q or tc < first_op_q[q]:
                    first_op_q[q] = tc
                if q not in last_op_q or tc > last_op_q[q]:
                    last_op_q[q] = tc
            for b in nd["pbits"]:
                bit_t[b] = tc

        for g in alloc_groups:
            bt = min((first_op_q[q] for q in g["qs"] if q in first_op_q), default=1)
            new_cycles[bt - 1].setdefault("alloc", []).append(copy.deepcopy(g["op"]))
        for q in sorted(lead_pre_fixups):
            ft = first_op_q.get(q, 1)
            for lpop in lead_pre_fixups[q]:
                new_cycles[ft - 1].setdefault("pre_clif", []).append(copy.deepcopy(lpop))

        for q in sorted(term_meas):
            mop = copy.deepcopy(term_meas[q])
            t_end = last_op_q.get(q, 1)
            for fop in term_fixups.get(q, ()):
                _, rb, _ = _op_qubits_and_bits(fop)
                for b in rb:
                    if b in bit_t and bit_t[b] + 1 > t_end:
                        t_end = bit_t[b] + 1
            _, rb_m, _ = _op_qubits_and_bits(mop)
            for b in rb_m:
                if b in bit_t and bit_t[b] + 1 > t_end:
                    t_end = bit_t[b] + 1
            if t_end > t_target:
                return None
            for fop in term_fixups.get(q, ()):
                new_cycles[t_end - 1].setdefault("post_clif", []).append(copy.deepcopy(fop))
            new_cycles[t_end - 1].setdefault("meas", []).append(mop)

        cand = copy.deepcopy(fac)
        cand["schedule"]["T_run"] = t_target
        cand["schedule"]["cycles"] = new_cycles
        cand = _normalize_endpoints(cand, pinned_ids=pinned_ids, sym_guard=sym_guard)
        if _audit_schedule_causality_strict(cand) and (not sym_guard or _passes_symbol_late_alloc_guard(cand)):
            return cand
        return None

    # Build starting schedules across feasible T_target values
    max_q_deg = max((sum(1 for i in by_q_nodes[q] if nodes[i]["stage"] == "ppms") for q in by_q_nodes), default=1)
    t_grid: List[int] = [orig_t]
    if max_q_deg < orig_t:
        for dt_dn in range(max_q_deg, min(orig_t, max_q_deg + 4)):
            t_grid.append(dt_dn)
    for dt in range(1, t_max_extra + 1):
        if dt <= 4 or dt in (6, 8, 12, 16):
            t_grid.append(orig_t + dt)
    t_grid = list(dict.fromkeys(t_grid))

    starts_by_t: Dict[int, List[List[int]]] = {orig_t: [[nd["orig_t"] for nd in nodes]]}
    for t_tgt in t_grid:
        if t_tgt > orig_t:
            starts_by_t.setdefault(t_tgt, []).append([nd["orig_t"] for nd in nodes])

    # Add greedy commuting list-packed starts
    avg_w = max(1, (orig_v + orig_t - 1) // orig_t)
    for w_try in sorted({max(1, (orig_w * pct) // 100) for pct in (60, 75, 85, 92)} | {avg_w, orig_w + 4}):
        t_lim = orig_t + max(4, t_max_extra)
        g_t = _greedy_commuting_pack(
            n_nodes, nodes, preds, succs, alloc_groups, alloc_gid_of, out_set,
            w_try, t_lim, sym_guard, random.Random(seeds[0] + w_try),
        )
        if g_t is not None:
            actual_t = max(max(g_t), orig_t if sym_guard else 1)
            # Check valid terminal post_clif/meas bound inside actual_t
            max_end = actual_t
            bit_prod_g = {b: g_t[nd["idx"]] for nd in nodes for b in nd["pbits"]}
            for q in term_meas:
                for fop in term_fixups.get(q, ()):
                    _, rb, _ = _op_qubits_and_bits(fop)
                    for b in rb:
                        if b in bit_prod_g and bit_prod_g[b] + 1 > max_end:
                            max_end = bit_prod_g[b] + 1
            if sym_guard:
                max_b_magic = max(
                    (min(g_t[i] for q in g["qs"] for i in by_q_nodes.get(q, ()) if g_t[i] > 0) for g in alloc_groups if g["is_magic"] and any(q in by_q_nodes for q in g["qs"])),
                    default=0,
                )
                if max_b_magic >= max_end:
                    max_end = max_b_magic + 1
            if max_end <= orig_t + max(8, t_max_extra):
                starts_by_t.setdefault(max_end, []).append(g_t)

    pool: Dict[Tuple[int, int, int], Dict[str, Any]] = {(orig_w, orig_t, orig_v): copy.deepcopy(fac)}
    for t_tgt in sorted(starts_by_t):
        inits = starts_by_t[t_tgt][:3]
        for s_idx, t_init in enumerate(inits):
            for sd in seeds[: (2 if len(starts_by_t) > 3 else len(seeds))]:
                rng = random.Random(sd + 131 * t_tgt + 17 * s_idx)
                bt, _bw, _bt, _bv = _run_lahc(t_init, t_tgt, rng, budget_iters)
                cand = _build_fac(bt, t_tgt)
                if cand is None:
                    continue
                cv, ct, cw = _schedule_volume(cand)
                if cv * v_cap_den <= orig_v * v_cap_num:
                    wtv = (cw, ct, cv)
                    if wtv not in pool:
                        pool[wtv] = cand

    return list(pool.values())


def optimize_factory_commuting_ppm(
    fac: Dict[str, Any],
    *,
    seeds: Sequence[int] = (20261212, 20261213, 20261214, 20261215),
    budget_iters: int = 1500,
    mode: str = "wt",
    v_cap_num: int = 115,
    v_cap_den: int = 100,
    t_max_extra: int = 0,
    pinned_ids: Optional[Set[str]] = None,
) -> Dict[str, Any]:
    """Return best commuting-PPM factory schedule for `mode='wt'`, `'w_min'`, or `'v_min'` (min V_run)."""
    pool_obj = "v_min" if mode == "v_min" else "wt"
    cands = optimize_factory_commuting_pool(
        fac,
        seeds=seeds,
        budget_iters=budget_iters,
        objective=pool_obj,
        v_cap_num=v_cap_num,
        v_cap_den=v_cap_den,
        t_max_extra=t_max_extra,
        pinned_ids=pinned_ids,
    )
    if mode == "w_min":
        def _key_w(c: Dict[str, Any]) -> Tuple[int, int, int]:
            v, t, w = _schedule_volume(c)
            return (w, w * t, v)
        return min(cands, key=_key_w)
    if mode == "v_min":
        return min(cands, key=_vrun_score)
    def _key_wt(c: Dict[str, Any]) -> Tuple[int, int, int]:
        v, t, w = _schedule_volume(c)
        return (w * t, w, v)
    return min(cands, key=_key_wt)


def optimize_factory_vrun(
    fac: Dict[str, Any],
    *,
    seeds: Sequence[int] = (20261212, 20261213, 20261214, 20261215),
    budget_iters: int = 1800,
    sa_steps: int = 256,
    compress_restarts: int = 16,
    t_max_extra: int = 4,
    pinned_ids: Optional[Set[str]] = None,
    comp_root: str | Path | None = None,
    upstream_factories: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Combined strict V_run optimizer: commuting PPM LAHC (`v_min`) + SA + scheduler compression."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac)
    sym_guard = fac.get("error_model", {}).get("method") == "symbol_macwilliams"
    cands: List[Dict[str, Any]] = [copy.deepcopy(fac)]
    c1 = optimize_factory_commuting_ppm(
        fac,
        seeds=seeds,
        budget_iters=budget_iters,
        mode="v_min",
        v_cap_num=100,
        v_cap_den=100,
        t_max_extra=t_max_extra,
        pinned_ids=pinned_ids,
    )
    cands.append(c1)
    c2 = optimize_factory_peak(
        fac,
        seed=seeds[0],
        sa_steps=sa_steps,
        try_compress=compress_restarts > 0,
        compress_restarts=compress_restarts,
        objective="v_min",
        pinned_ids=pinned_ids,
    )
    cands.append(c2)
    c3 = optimize_factory_peak(
        c1,
        seed=seeds[-1],
        sa_steps=sa_steps,
        try_compress=False,
        objective="v_min",
        pinned_ids=pinned_ids,
    )
    cands.append(c3)
    valid = [
        c for c in cands
        if _audit_schedule_causality_strict(c) and (not sym_guard or _passes_symbol_late_alloc_guard(c))
    ]
    best = min(valid, key=_vrun_score) if valid else copy.deepcopy(fac)
    if comp_root is not None:
        croot = find_comp_root(comp_root)
        if croot is not None:
            facs_by_id: Dict[str, Dict[str, Any]] = dict(upstream_factories or {})
            facs_by_id[str(best["id"])] = best
            if all(str(inp["source"]) == "RAW_T" or str(inp["source"]) in facs_by_id for inp in best.get("inputs", [])):
                _ensure_comp_imports(croot)
                from factory_audit import audit_one_factory  # type: ignore
                res = audit_one_factory(best["id"], facs_by_id, seed=seeds[0])
                if not res.get("ok"):
                    return copy.deepcopy(fac)
    return best
