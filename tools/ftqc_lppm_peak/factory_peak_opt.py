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
    pinned_ids: Optional[Set[str]] = None,
    comp_root: str | Path | None = None,
    upstream_factories: Optional[Dict[str, Dict[str, Any]]] = None,
) -> Dict[str, Any]:
    """Optimize one factory for minimum (W_peak * T_run, W_peak, V_run, T_run)."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac)

    best = copy.deepcopy(fac)
    best, _ = trim_leading_empty_cycles(best, pinned_ids=pinned_ids)
    sym_guard = best.get("error_model", {}).get("method") == "symbol_macwilliams"
    norm = _normalize_endpoints(best, pinned_ids=pinned_ids, sym_guard=sym_guard)
    if _audit_schedule_causality_strict(norm) and _passes_symbol_late_alloc_guard(norm):
        if _peak_score(norm) < _peak_score(best):
            best = norm
    compact = _compact_thin_boundary_cycles(best, pinned_ids=pinned_ids, sym_guard=sym_guard)
    if _peak_score(compact) < _peak_score(best):
        best = compact
    best_score = _peak_score(best)

    # Bounded-width streaming sweep targeting minimal W_peak * T_run
    out_len = len(best["schedule"].get("output_qubits", []))
    seen_caps: Set[int] = set()
    for pct in (50, 60, 70, 80, 90, 95):
        w_try = max(out_len + 2, (best_score[1] * pct) // 100)
        if w_try >= best_score[1] or w_try in seen_caps:
            continue
        seen_caps.add(w_try)
        sp_cand = stream_pack_factory(best, w_try, pinned_ids=pinned_ids)
        sp_sc = _peak_score(sp_cand)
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
            sc = _peak_score(cand_jit)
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
    if split_cand is not None and _peak_score(split_cand) < best_score:
        best = split_cand
        best_score = _peak_score(best)

    if try_compress:
        try:
            comp_cand = compress_lppm_schedule(best, restarts=compress_restarts, seed=seed)
            comp_cand = _normalize_endpoints(comp_cand, pinned_ids=pinned_ids, sym_guard=sym_guard)
            if _audit_schedule_causality_strict(comp_cand) and _passes_symbol_late_alloc_guard(comp_cand):
                if _peak_score(comp_cand) < best_score:
                    best = comp_cand
                    best_score = _peak_score(best)
        except Exception:
            pass

    final_cand = _compact_thin_boundary_cycles(
        _normalize_endpoints(best, pinned_ids=pinned_ids, sym_guard=sym_guard),
        pinned_ids=pinned_ids,
        sym_guard=sym_guard,
    )
    if _audit_schedule_causality_strict(final_cand) and _passes_symbol_late_alloc_guard(final_cand):
        if _peak_score(final_cand) < best_score:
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
