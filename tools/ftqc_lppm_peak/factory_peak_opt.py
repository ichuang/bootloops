"""Pass 1A/1B: SHA-pinned empty-cycle trimming and peak-box (W_peak * T_run) optimization."""
from __future__ import annotations

import copy
import random
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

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
    # Prune empty keys cleanly while preserving cycles structure
    for cyc in cycles:
        for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            if not cyc[k]:
                del cyc[k]
    out["schedule"]["T_run"] = t_run
    out["schedule"]["cycles"] = cycles
    return out


def _event_window(idx: int, events: Sequence[Dict[str, Any]], t_run: int, sym_guard: bool) -> Tuple[int, int]:
    ev = events[idx]
    t_min = 1
    t_max = t_run
    if ev["stage"] == "alloc" and sym_guard:
        t_max = max(1, t_run - 1)
    qs = ev["qs"]
    rbits = ev["rbits"]
    pbits = ev["pbits"]
    for j, other in enumerate(events):
        if j == idx:
            continue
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
    # Check unconditional PPM qubit disjointness at candidate cycles stays audited by caller
    return t_min, t_max


def _split_peak_cycle(fac: Dict[str, Any], *, sym_guard: bool) -> Optional[Dict[str, Any]]:
    """Try splitting the highest-occupancy cycle into two to halve PPM/alloc spikes."""
    t_run, events = _collect_schedule_events(fac)
    if t_run <= 0:
        return None
    # Identify peak cycle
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
        # Move half of non-output meas/ppms/late allocs at t_pk to t_pk+1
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
        cand = _delay_allocs_in_schedule(_rebuild_from_events(fac, t_run + 1, ev_copy))
        if _audit_schedule_causality_strict(cand) and (not sym_guard or _passes_symbol_late_alloc_guard(cand)):
            sc = _peak_score(cand)
            if sc < best_sc:
                best = cand
                best_sc = sc
    return best


def optimize_factory_peak(
    fac: Dict[str, Any],
    *,
    seed: int = 20261212,
    sa_steps: int = 128,
    try_compress: bool = False,
    compress_restarts: int = 16,
    pinned_ids: Optional[Set[str]] = None,
    comp_root: str | Path | None = None,
) -> Dict[str, Any]:
    """Optimize one factory for minimum (W_peak * T_run, W_peak, V_run, T_run)."""
    if pinned_ids is None:
        pinned_ids = set(PINNED_BUNDLE_IDS)
    if str(fac["id"]) in pinned_ids:
        return copy.deepcopy(fac)

    best, _ = trim_leading_empty_cycles(fac, pinned_ids=pinned_ids)
    sym_guard = best.get("error_model", {}).get("method") == "symbol_macwilliams"
    delayed = _delay_allocs_in_schedule(best)
    if _audit_schedule_causality_strict(delayed) and _passes_symbol_late_alloc_guard(delayed):
        if _peak_score(delayed) <= _peak_score(best):
            best = delayed
    best_score = _peak_score(best)

    rng = random.Random(seed)
    cur = copy.deepcopy(best)
    cur_score = best_score
    init_temp = max(8, cur_score[0] // 8)

    if sa_steps > 0:
        t_run, events = _collect_schedule_events(cur)
        for step in range(sa_steps):
            if not events:
                break
            idx = rng.randrange(len(events))
            lo, hi = _event_window(idx, events, t_run, sym_guard)
            if hi <= lo:
                continue
            old_t = events[idx]["t"]
            new_t = rng.randint(lo, hi)
            if new_t == old_t:
                continue
            events[idx]["t"] = new_t
            cand = _rebuild_from_events(cur, t_run, events)
            cand_jit = _delay_allocs_in_schedule(cand)
            if not (_audit_schedule_causality_strict(cand_jit) and _passes_symbol_late_alloc_guard(cand_jit)):
                events[idx]["t"] = old_t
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
            else:
                events[idx]["t"] = old_t

    split_cand = _split_peak_cycle(best, sym_guard=sym_guard)
    if split_cand is not None and _peak_score(split_cand) < best_score:
        best = split_cand
        best_score = _peak_score(best)

    if try_compress:
        try:
            comp_cand = compress_lppm_schedule(best, restarts=compress_restarts, seed=seed)
            comp_cand, _ = trim_leading_empty_cycles(comp_cand, pinned_ids=pinned_ids)
            if _audit_schedule_causality_strict(comp_cand) and _passes_symbol_late_alloc_guard(comp_cand):
                if _peak_score(comp_cand) < best_score:
                    best = comp_cand
                    best_score = _peak_score(best)
        except Exception:
            pass

    best, _ = trim_leading_empty_cycles(best, pinned_ids=pinned_ids)
    # Optional verifier spot-check when comp_root is supplied explicitly
    if comp_root is not None:
        croot = find_comp_root(comp_root)
        if croot is not None:
            _ensure_comp_imports(croot)
            from factory_audit import audit_one_factory  # type: ignore

            res = audit_one_factory(best["id"], {best["id"]: best}, seed=seed)
            if not res.get("ok"):
                return copy.deepcopy(fac)
    return best
