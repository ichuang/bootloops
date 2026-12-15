"""Pass 2B: Exact DAG longest-path retiming & G7 multi-output coordinate-pull buffer optimization."""
from __future__ import annotations

import bisect
import copy
import sys
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from ftqc_lppm_factories.champion_wiring import _extract_input_tau  # noqa: E402

from .box_audit import audit_box_decomposition  # noqa: E402


def _batch_graph(dag_doc: Dict[str, Any], compute_doc: Dict[str, Any]) -> Tuple[
    Dict[str, Dict[str, Any]],
    Dict[str, List[int]],
    Dict[str, List[Tuple[str, int]]],
    Dict[str, List[Tuple[str, int]]],
    List[Tuple[str, int, int]],
    List[Tuple[str, str, int, int, str]],
]:
    facs_by_id = {str(f["id"]): f for f in dag_doc["factories"]}
    t_run_of = {fid: int(fac["schedule"]["T_run"]) for fid, fac in facs_by_id.items()}
    tau_of = {fid: _extract_input_tau(fac) for fid, fac in facs_by_id.items()}
    batches = {str(b["batch_id"]): b for b in dag_doc.get("batches", [])}

    top_uses: Dict[str, List[int]] = {}
    top_slot_min: Dict[Tuple[str, int], int] = {}
    for cyc in compute_doc["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                sidx = int(op["state_idx"])
                top_uses.setdefault(bid, []).append(tc)
                key = (bid, sidx)
                if key not in top_slot_min or tc < top_slot_min[key]:
                    top_slot_min[key] = tc

    top_edges: List[Tuple[str, int, int]] = []
    for (bid, sidx), t_use in top_slot_min.items():
        if bid in batches:
            fid = str(batches[bid]["factory_id"])
            w_q = len(facs_by_id[fid]["outputs"]["states"][sidx]["qubits"])
            top_edges.append((bid, t_use, w_q))

    out_links: Dict[str, List[Tuple[str, int]]] = {bid: [] for bid in batches}
    in_links: Dict[str, List[Tuple[str, int]]] = {bid: [] for bid in batches}
    inter_edges: List[Tuple[str, str, int, int, str]] = []
    for lnk in dag_doc.get("inter_stage_links", []):
        fb = str(lnk["from_batch"])
        tb = str(lnk["to_batch"])
        cfid = str(batches[fb]["factory_id"])
        pfid = str(batches[tb]["factory_id"])
        tau = tau_of[pfid].get((int(lnk["to_input_port"]), int(lnk["to_input_idx"])), 1)
        w = t_run_of[pfid] - tau + 1
        out_links[fb].append((tb, w))
        in_links[tb].append((fb, w))
        out_idx = int(lnk["from_state_idx"])
        w_q = len(facs_by_id[cfid]["outputs"]["states"][out_idx]["qubits"])
        inter_edges.append((fb, tb, t_run_of[pfid] - tau, w_q, pfid))

    return batches, top_uses, out_links, in_links, top_edges, inter_edges


def _topo_batches(batches: Dict[str, Any], out_links: Dict[str, List[Tuple[str, int]]]) -> List[str]:
    indeg = {bid: 0 for bid in batches}
    for _fb, outs in out_links.items():
        for tb, _ in outs:
            indeg[tb] = indeg.get(tb, 0) + 1
    q = sorted([bid for bid, d in indeg.items() if d == 0])
    order: List[str] = []
    idx = 0
    while idx < len(q):
        cur = q[idx]
        idx += 1
        order.append(cur)
        for tb, _ in out_links.get(cur, []):
            indeg[tb] -= 1
            if indeg[tb] == 0:
                q.append(tb)
    return order


def _is_buffer_causal(
    batches: Dict[str, Dict[str, Any]],
    top_edges: List[Tuple[str, int, int]],
    inter_edges: List[Tuple[str, str, int, int, str]],
) -> bool:
    """Return True iff every top-level and inter-stage buffer edge satisfies t_use >= t_done + 1."""
    td = {bid: int(b["t_done"]) for bid, b in batches.items()}
    for bid, t_use, _w_q in top_edges:
        if t_use < td[bid] + 1:
            return False
    for fb, tb, offset, _w_q, _pfid in inter_edges:
        if td[tb] - offset < td[fb] + 1:
            return False
    return True


def _fast_buf_key(
    t_comp: int,
    batches: Dict[str, Dict[str, Any]],
    top_edges: List[Tuple[str, int, int]],
    inter_edges: List[Tuple[str, str, int, int, str]],
    scale_by_fac: Dict[str, Fraction],
    *,
    objective: str = "v_box",
) -> Tuple[Any, ...]:
    """Exact buffer key ordered by V_box (v_box) or V_buffer (v_total)."""
    td = {bid: int(b["t_done"]) for bid, b in batches.items()}
    use_arr = False
    lo = 0
    hi = 0
    if td:
        lo = min(0, min(td.values()))
        hi = max(t_comp + 2, max(td.values()) + 2)
        if hi - lo <= 8192:
            use_arr = True

    if use_arr:
        diff_arr = [0] * (hi - lo + 2)
        top_buf_int = 0
        by_pfid: Dict[str, int] = {}
        ok_arr = True
        for bid, t_use, w_q in top_edges:
            ta = td[bid] + 1
            if t_use > ta:
                if ta < lo or t_use > hi:
                    ok_arr = False
                    break
                diff_arr[ta - lo] += w_q
                diff_arr[t_use - lo] -= w_q
                top_buf_int += w_q * (t_use - ta)
        if ok_arr:
            for fb, tb, offset, w_q, pfid in inter_edges:
                ta = td[fb] + 1
                t_use = td[tb] - offset
                if t_use > ta:
                    if ta < lo or t_use > hi:
                        ok_arr = False
                        break
                    diff_arr[ta - lo] += w_q
                    diff_arr[t_use - lo] -= w_q
                    by_pfid[pfid] = by_pfid.get(pfid, 0) + w_q * (t_use - ta)
        if ok_arr:
            v_buf = Fraction(top_buf_int, 1)
            for pfid, tot_wq_dt in by_pfid.items():
                v_buf += scale_by_fac[pfid] * tot_wq_dt
            q_pk = 0
            cur = 0
            for dv in diff_arr:
                if dv:
                    cur += dv
                    if cur > q_pk:
                        q_pk = cur
            return (v_buf, q_pk * t_comp, q_pk) if objective == "v_total" else (q_pk * t_comp, q_pk, v_buf)

    diff: Dict[int, int] = {}
    top_buf_int = 0
    for bid, t_use, w_q in top_edges:
        ta = td[bid] + 1
        if t_use > ta:
            diff[ta] = diff.get(ta, 0) + w_q
            diff[t_use] = diff.get(t_use, 0) - w_q
            top_buf_int += w_q * (t_use - ta)
    by_pfid_d: Dict[str, int] = {}
    for fb, tb, offset, w_q, pfid in inter_edges:
        ta = td[fb] + 1
        t_use = td[tb] - offset
        if t_use > ta:
            diff[ta] = diff.get(ta, 0) + w_q
            diff[t_use] = diff.get(t_use, 0) - w_q
            by_pfid_d[pfid] = by_pfid_d.get(pfid, 0) + w_q * (t_use - ta)
    v_buf = Fraction(top_buf_int, 1)
    for pfid, tot_wq_dt in by_pfid_d.items():
        v_buf += scale_by_fac[pfid] * tot_wq_dt
    q_pk = 0
    cur = 0
    for tc in sorted(diff):
        cur += diff[tc]
        if cur > q_pk:
            q_pk = cur
    return (v_buf, q_pk * t_comp, q_pk) if objective == "v_total" else (q_pk * t_comp, q_pk, v_buf)


def retime_dag_buffers(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    allow_pull: bool = True,
    max_pull_passes: int = 2,
    objective: str = "v_box",
    comp_root: str | Path | None = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Theorem 3.3 + Guard G7: optimize t_done(b) for minimal Q_buf_peak & V_buffer."""
    cand_dag = copy.deepcopy(dag_doc)
    base_box = audit_box_decomposition(cand_dag, compute_doc, batch_errs=batch_errs, comp_root=comp_root)
    t_comp = int(base_box["T_comp"])
    ex = base_box["_exact"]
    scale_by_fac: Dict[str, Fraction] = {}
    for fid, ea_f in ex["E_A_frac"].items():
        b_s = ex["B_sched"].get(fid, 0)
        scale_by_fac[fid] = (ea_f // 1) if b_s == 0 else Fraction(ea_f, b_s)

    batches, top_uses, out_links, in_links, top_edges, inter_edges = _batch_graph(cand_dag, compute_doc)
    topo = _topo_batches(batches, out_links)
    orig_t = {bid: int(b["t_done"]) for bid, b in batches.items()}
    orig_causal = _is_buffer_causal(batches, top_edges, inter_edges)
    orig_key = _fast_buf_key(t_comp, batches, top_edges, inter_edges, scale_by_fac, objective=objective)

    t_star: Dict[str, int] = {}
    for bid in reversed(topo):
        bounds = [tc - 1 for tc in top_uses.get(bid, [])]
        for tb, w in out_links.get(bid, []):
            if tb in t_star:
                bounds.append(t_star[tb] - w)
        if bounds:
            t_star[bid] = min(bounds)
        else:
            t_star[bid] = int(batches[bid]["t_done"])
        batches[bid]["t_done"] = t_star[bid]

    best_key = _fast_buf_key(t_comp, batches, top_edges, inter_edges, scale_by_fac, objective=objective)
    if orig_causal and orig_key < best_key:
        for bid, ot in orig_t.items():
            batches[bid]["t_done"] = ot
        best_key = orig_key

    if allow_pull and inter_edges:
        large_dag = len(inter_edges) > 2000
        pull_evals = 0
        for _ in range(max_pull_passes):
            improved = False
            for bid in topo:
                if large_dag and pull_evals >= 120:
                    break
                if not in_links.get(bid):
                    continue
                upper = int(batches[bid]["t_done"])
                outs_b = [tc - 1 for tc in top_uses.get(bid, [])] + [
                    int(batches[tb]["t_done"]) - w for tb, w in out_links.get(bid, [])
                ]
                if outs_b:
                    upper = min(outs_b)
                old_t = int(batches[bid]["t_done"])
                if large_dag and old_t == upper and not any(
                    old_t - (w - 1) > int(batches[fb]["t_done"]) + 1 for fb, w in in_links[bid]
                ):
                    continue
                cands: Set[int] = {upper, max(0, upper - 1)}
                for fb, w in in_links[bid]:
                    cands.add(int(batches[fb]["t_done"]) + w)
                    for sib, w2 in out_links.get(fb, []):
                        if sib != bid:
                            t_match = int(batches[sib]["t_done"]) - w2 + w
                            if 0 <= t_match <= upper:
                                cands.add(t_match)
                sorted_cands = [tc for tc in sorted(cands) if tc <= upper and tc != old_t]
                if large_dag and len(sorted_cands) > 8:
                    keep_c: Set[int] = {sorted_cands[0], sorted_cands[-1]}
                    for tc_pin in (upper, max(0, upper - 1)):
                        if tc_pin <= upper and tc_pin != old_t:
                            keep_c.add(tc_pin)
                    n_sc = len(sorted_cands)
                    for i_sp in range(6):
                        keep_c.add(sorted_cands[(i_sp * (n_sc - 1)) // 5])
                    sorted_cands = sorted(keep_c)
                for t_cand in sorted_cands:
                    if large_dag and pull_evals >= 120:
                        break
                    cur_old_t = int(batches[bid]["t_done"])
                    if t_cand == cur_old_t or t_cand > upper:
                        continue
                    batches[bid]["t_done"] = t_cand
                    saved_children: List[Tuple[str, int]] = []
                    stack = [(bid, t_cand)]
                    while stack:
                        cur_b, cur_t = stack.pop()
                        for fb, w in in_links.get(cur_b, []):
                            req_ch = cur_t - w
                            old_ch = int(batches[fb]["t_done"])
                            if old_ch > req_ch:
                                saved_children.append((fb, old_ch))
                                batches[fb]["t_done"] = req_ch
                                stack.append((fb, req_ch))
                    if _is_buffer_causal(batches, top_edges, inter_edges):
                        pull_evals += 1
                        tkey = _fast_buf_key(t_comp, batches, top_edges, inter_edges, scale_by_fac, objective=objective)
                        if tkey < best_key:
                            best_key = tkey
                            improved = True
                            continue
                    batches[bid]["t_done"] = cur_old_t
                    for fb, ot in saved_children:
                        batches[fb]["t_done"] = ot
            if not improved or (large_dag and pull_evals >= 120):
                break

    if objective == "v_total":
        after_v, _, after_q = best_key
    else:
        _, after_q, after_v = best_key
    changed_t = any(int(b["t_done"]) != orig_t[bid] for bid, b in batches.items())
    from ftqc_lppm_factories.exact_math import frac_to_dec_str
    return cand_dag, {
        "changed": changed_t,
        "before_Q_buf_peak": int(base_box["Q_buf_peak"]),
        "after_Q_buf_peak": after_q,
        "before_V_buffer": base_box["V_buffer"],
        "after_V_buffer": frac_to_dec_str(after_v, 24),
    }


def _natural_batch_key(bid: str) -> Tuple[int, str, int, str]:
    i = len(bid)
    while i > 0 and bid[i - 1].isdigit():
        i -= 1
    if i < len(bid):
        return (0, bid[:i], int(bid[i:]), bid)
    return (1, bid, 0, bid)


def _check_independent_inputs(dag_doc: Dict[str, Any]) -> List[str]:
    """Verify strict factory DAG interleaving rules (parity with independent_inputs.py)."""
    facs = {str(f["id"]): f for f in dag_doc.get("factories", [])}
    deps: Dict[str, Set[str]] = {}
    for fid, fobj in facs.items():
        dset: Set[str] = set()
        for inp in fobj.get("inputs", []):
            src = str(inp["source"])
            if src != "RAW_T" and src in facs:
                dset.add(src)
        deps[fid] = dset
    depth_memo: Dict[str, int] = {}

    def _fdepth(fid: str, seen_f: Set[str]) -> int:
        if fid in depth_memo:
            return depth_memo[fid]
        if fid in seen_f:
            return 0
        ch = deps.get(fid, set())
        if not ch:
            depth_memo[fid] = 0
            return 0
        ns = set(seen_f)
        ns.add(fid)
        d = 1 + max(_fdepth(c, ns) for c in ch)
        depth_memo[fid] = d
        return d

    topo = sorted(facs.keys(), key=lambda f: (_fdepth(f, set()), f))
    rank = {fid: i for i, fid in enumerate(topo)}
    order: Dict[str, int] = {}
    for batch in dag_doc.get("batches", []):
        bid = str(batch["batch_id"])
        fid = str(batch["factory_id"])
        if bid in order:
            return [f"Duplicate batch ID {bid!r}"]
        if fid not in rank:
            return [f"Unknown factory {fid!r} for batch {bid!r}"]
        order[bid] = rank[fid]

    used: Set[Tuple[str, int]] = set()
    sources: Dict[str, List[str]] = {}
    outgoing: Dict[str, int] = {}
    for lnk in dag_doc.get("inter_stage_links", []):
        src = str(lnk["from_batch"])
        dst = str(lnk["to_batch"])
        if src not in order or dst not in order or order[src] >= order[dst]:
            return [f"Unknown or out-of-order inter-stage link {src!r} -> {dst!r}"]
        slot = (src, int(lnk["from_state_idx"]))
        if slot in used:
            return [f"Duplicate inter-stage output slot {slot!r}"]
        used.add(slot)
        sources.setdefault(dst, []).append(src)
        outgoing[src] = outgoing.get(src, 0) + 1

    for dst, inputs in sources.items():
        if len(set(inputs)) != len(inputs):
            return [f"Interleaving violation: multiple outputs of one batch feed {dst!r}"]

    if set(sources.keys()).isdisjoint(outgoing.keys()):
        return []

    ancestors: Dict[str, Set[str]] = {}
    for dst in sorted(sources, key=order.__getitem__):
        seen: Set[str] = set()
        for src in sources[dst]:
            inherited = ancestors.get(src, set())
            if src in seen or not seen.isdisjoint(inherited):
                return [f"Interleaving violation: inputs of {dst!r} share an ancestor batch"]
            if outgoing.get(src, 0) > 1:
                seen.add(src)
            seen.update(inherited)
        if dst in outgoing and seen:
            ancestors[dst] = seen
    return []


def _rewire_pass(
    dag_in: Dict[str, Any],
    comp_in: Dict[str, Any],
    errs_in: Optional[Dict[str, Dict[str, Any]]],
    *,
    allow_cross_state_idx: bool,
    comp_root: str | Path | None,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    import json
    from decimal import Decimal
    from .box_audit import _ensure_comp_imports, find_comp_root

    d_cur = copy.deepcopy(dag_in)
    c_cur = copy.deepcopy(comp_in)
    facs = {str(f["id"]): f for f in d_cur["factories"]}

    def _fac_input_tau(fobj: Dict[str, Any]) -> Dict[Tuple[int, int], int]:
        out: Dict[Tuple[int, int], int] = {}
        for cyc in fobj.get("schedule", {}).get("cycles", []):
            tc = int(cyc["t"])
            for op in cyc.get("alloc", []) or []:
                if op.get("op") in ("RAW_T", "MAGIC_IN") and "input_port" in op and "input_idx" in op:
                    key = (int(op["input_port"]), int(op["input_idx"]))
                    if key not in out or tc < out[key]:
                        out[key] = tc
        return out

    tau_map = {fid: _fac_input_tau(f) for fid, f in facs.items()}
    batches = {str(b["batch_id"]): b for b in d_cur["batches"]}

    err_sig: Dict[str, Tuple[Tuple[str, str], ...]] = {}
    if errs_in:
        for bid in batches:
            be = errs_in.get(bid, {})
            err_sig[bid] = tuple(sorted((str(k), str(v)) for k, v in be.items()))
    else:
        for bid in batches:
            err_sig[bid] = ()

    state_meta_cache: Dict[Tuple[str, int], Tuple[str, str]] = {}
    for fid, fobj in facs.items():
        em = fobj.get("error_model", {})
        mm = str(em.get("marginal_mode", ""))
        sts = fobj.get("outputs", {}).get("states", [])
        for si, st in enumerate(sts):
            if allow_cross_state_idx and mm != "explicit_routing":
                ist = json.dumps(st.get("ideal_state", {}), sort_keys=True, separators=(",", ":"))
                state_meta_cache[(fid, si)] = (str(st.get("state_type", "")), ist)
            else:
                state_meta_cache[(fid, si)] = (str(st.get("state_type", "")), f"idx:{si}")

    def _slot_cls(bid: str, sidx: int) -> Tuple[Any, ...]:
        fid = str(batches[bid]["factory_id"])
        st_sig = state_meta_cache.get((fid, int(sidx)), ("", f"idx:{sidx}"))
        return (fid, err_sig[bid], st_sig)

    # Pass 1: chronological rewiring of compute MAGIC_IN references within exact equivalence classes
    top_refs: Dict[Tuple[str, int], List[Tuple[int, Dict[str, Any]]]] = {}
    for cyc in c_cur.get("cycles", []):
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []) or []:
            if op.get("op") != "MAGIC_IN":
                continue
            bid = str(op["batch_id"])
            if bid not in batches:
                continue
            sidx = int(op.get("state_idx", 0))
            top_refs.setdefault((bid, sidx), []).append((tc, op))

    top_changed = 0
    if top_refs:
        by_cls_top: Dict[Tuple[Any, ...], List[Tuple[int, str, int, List[Dict[str, Any]]]]] = {}
        cls_slots_top: Dict[Tuple[Any, ...], List[Tuple[str, int]]] = {}
        for (bid, sidx), items in top_refs.items():
            cls = _slot_cls(bid, sidx)
            min_tc = min(x[0] for x in items)
            by_cls_top.setdefault(cls, []).append((min_tc, bid, sidx, [x[1] for x in items]))
            cls_slots_top.setdefault(cls, []).append((bid, sidx))
        for cls, evs in by_cls_top.items():
            evs.sort(key=lambda x: (x[0], _natural_batch_key(x[1]), x[2]))
            slots = sorted(cls_slots_top[cls], key=lambda x: (_natural_batch_key(x[0]), x[1]))
            for (_tc, old_b, old_si, op_list), (new_b, new_si) in zip(evs, slots):
                if new_b != old_b or new_si != old_si:
                    top_changed += 1
                    for op in op_list:
                        op["batch_id"] = new_b
                        op["state_idx"] = new_si

    if top_changed > 0:
        d_cur, _st1 = retime_dag_buffers(d_cur, c_cur, batch_errs=errs_in, allow_pull=False, comp_root=comp_root)

    # Pass 2: top-down inter-stage link chronological rewiring preserving strict interleaving
    out_edges_by_fac: Dict[str, Set[str]] = {}
    for fid, fobj in facs.items():
        for inp in fobj.get("inputs", []):
            src = str(inp["source"])
            if src != "RAW_T" and src in facs:
                out_edges_by_fac.setdefault(fid, set()).add(src)
    depth_cache: Dict[str, int] = {}

    def _depth(fid: str) -> int:
        if fid in depth_cache:
            return depth_cache[fid]
        ch = out_edges_by_fac.get(fid, ())
        res = 0 if not ch else 1 + max(_depth(c) for c in ch)
        depth_cache[fid] = res
        return res

    all_links = d_cur.get("inter_stage_links", [])
    inter_changed = 0
    if all_links:
        batches = {str(b["batch_id"]): b for b in d_cur["batches"]}
        fac_order = sorted(facs.keys(), key=lambda fid: (-_depth(fid), fid))
        nat_cache = {bid: _natural_batch_key(bid) for bid in batches}
        for child_fid in fac_order:
            child_links = [lnk for lnk in all_links if str(batches[str(lnk["from_batch"])]["factory_id"]) == child_fid]
            if not child_links:
                continue
            c_depth = _depth(child_fid)
            by_cls_links: Dict[Tuple[Any, ...], List[Tuple[int, int, str, int, int, Dict[str, Any]]]] = {}
            used_cls_slots: Dict[Tuple[Any, ...], Set[Tuple[str, int]]] = {}
            for lnk in child_links:
                fb = str(lnk["from_batch"])
                fs = int(lnk["from_state_idx"])
                cls = _slot_cls(fb, fs)
                tb = str(lnk["to_batch"])
                tp = int(lnk["to_input_port"])
                ti = int(lnk["to_input_idx"])
                pfid = str(batches[tb]["factory_id"])
                p_trun = int(facs[pfid]["schedule"]["T_run"])
                tau = tau_map.get(pfid, {}).get((tp, ti), 1)
                t_use = int(batches[tb]["t_done"]) - p_trun + tau
                by_cls_links.setdefault(cls, []).append((t_use, int(batches[tb]["t_done"]), tb, tp, ti, lnk))
                used_cls_slots.setdefault(cls, set()).add((fb, fs))

            cls_pools: Dict[Tuple[Any, ...], List[Tuple[str, int]]] = {
                cls: sorted(sl_set, key=lambda x: (nat_cache[x[0]], x[1]))
                for cls, sl_set in used_cls_slots.items()
            }

            # Precompute upward reachability above child_fid & branching ancestors below child_fid
            parents_above: Dict[str, List[str]] = {}
            outgoing_all: Dict[str, int] = {}
            below_in: Dict[str, List[str]] = {}
            for l0 in all_links:
                s0 = str(l0["from_batch"])
                d0 = str(l0["to_batch"])
                outgoing_all[s0] = outgoing_all.get(s0, 0) + 1
                sd0 = _depth(str(batches[s0]["factory_id"]))
                if sd0 > c_depth:
                    parents_above.setdefault(s0, []).append(d0)
                if sd0 < c_depth:
                    below_in.setdefault(d0, []).append(s0)

            up_reach_cache: Dict[str, Set[str]] = {}

            def _get_up_reach(b: str) -> Set[str]:
                res = up_reach_cache.get(b)
                if res is not None:
                    return res
                acc: Set[str] = {b}
                for p in parents_above.get(b, ()):
                    acc.update(_get_up_reach(p))
                up_reach_cache[b] = acc
                return acc

            down_anc: Dict[str, Set[str]] = {}
            if below_in:
                below_order = sorted(
                    below_in.keys(),
                    key=lambda b: (_depth(str(batches[b]["factory_id"])), nat_cache[b]),
                )
                for dst in below_order:
                    if _depth(str(batches[dst]["factory_id"])) > c_depth:
                        continue
                    s_set: Set[str] = set()
                    for src in below_in[dst]:
                        s_set.update(down_anc.get(src, ()))
                        if outgoing_all.get(src, 0) > 1:
                            s_set.add(src)
                    if s_set:
                        down_anc[dst] = s_set

            touched_fbs: Set[str] = set()
            for cls, lnk_evs in by_cls_links.items():
                orig_assign = [(x[5], str(x[5]["from_batch"]), int(x[5]["from_state_idx"])) for x in lnk_evs]
                cls_link_ids = {id(x[5]) for x in lnk_evs}
                avail: Dict[str, List[int]] = {}
                for p_fb, p_si in cls_pools[cls]:
                    avail.setdefault(p_fb, []).append(p_si)

                fixed_reach: Dict[str, Set[str]] = {fb: set() for fb in avail}
                for l0 in all_links:
                    if id(l0) in cls_link_ids:
                        continue
                    s0 = str(l0["from_batch"])
                    if s0 in fixed_reach:
                        fixed_reach[s0].update(_get_up_reach(str(l0["to_batch"])))

                has_down_anc = any(down_anc.get(fb) for fb in avail)
                base_u_anc: Dict[str, Set[str]] = {}
                if has_down_anc:
                    non_cls_in: Dict[str, List[str]] = {}
                    for l0 in all_links:
                        if id(l0) in cls_link_ids:
                            continue
                        s0 = str(l0["from_batch"])
                        d0 = str(l0["to_batch"])
                        if _depth(str(batches[d0]["factory_id"])) > c_depth:
                            non_cls_in.setdefault(d0, []).append(s0)
                    above_order = sorted(
                        non_cls_in.keys(),
                        key=lambda b: (_depth(str(batches[b]["factory_id"])), nat_cache[b]),
                    )
                    for dst in above_order:
                        u_set: Set[str] = set()
                        for src in non_cls_in[dst]:
                            src_d = _depth(str(batches[src]["factory_id"]))
                            if src_d <= c_depth:
                                u_set.update(down_anc.get(src, ()))
                            else:
                                u_set.update(base_u_anc.get(src, ()))
                            if src_d != c_depth and outgoing_all.get(src, 0) > 1:
                                u_set.add(src)
                        if u_set:
                            base_u_anc[dst] = u_set

                u_anc: Dict[str, Set[str]] = {k: set(v) for k, v in base_u_anc.items()} if has_down_anc else {}
                fb_reach: Dict[str, Set[str]] = {fb: set(fixed_reach[fb]) for fb in avail}
                first_t: Dict[str, Optional[int]] = {fb: None for fb in avail}
                assigned: List[Tuple[int, str, str, int, Dict[str, Any]]] = []
                assigned_by_fb: Dict[str, List[int]] = {fb: [] for fb in avail}

                def _rebuild_u_anc() -> None:
                    u_anc.clear()
                    for k, v in base_u_anc.items():
                        u_anc[k] = set(v)
                    for _tu0, a_tb, a_fb, _a_si, _a_lnk in assigned:
                        da0 = down_anc.get(a_fb)
                        if da0:
                            for u0 in _get_up_reach(a_tb):
                                u_anc.setdefault(u0, set()).update(da0)

                def _can_assign(fb: str, tb_node: str, reach_override: Optional[Set[str]] = None) -> bool:
                    ur = _get_up_reach(tb_node)
                    rset = fb_reach[fb] if reach_override is None else reach_override
                    if not rset.isdisjoint(ur):
                        return False
                    da = down_anc.get(fb)
                    if da:
                        for u0 in ur:
                            ua = u_anc.get(u0)
                            if ua and not da.isdisjoint(ua):
                                return False
                    return True

                open_list: List[Tuple[Tuple[int, int, Tuple[int, str, int, str]], str]] = []
                fresh_list: List[Tuple[Tuple[int, Tuple[int, str, int, str]], str]] = sorted(
                    (((-len(avail[fb]), nat_cache[fb]), fb) for fb in avail if avail[fb]),
                    key=lambda x: x[0],
                )

                lnk_evs.sort(key=lambda x: (x[0], x[1], nat_cache[x[2]], x[3], x[4]))
                cls_ok = True
                prev_tb_scan: Optional[str] = None
                open_exhausted_tb: Optional[str] = None
                for t_use, _td, tb, _tp, _ti, lnk in lnk_evs:
                    ur_tb = _get_up_reach(tb)
                    best_fb: Optional[str] = None
                    best_open_idx = -1
                    best_open_key: Optional[Tuple[int, int, Tuple[int, str, int, str]]] = None

                    if open_exhausted_tb != tb:
                        for oi, (okey, cand_fb) in enumerate(open_list):
                            if not avail[cand_fb]:
                                continue
                            if tb in fb_reach[cand_fb]:
                                continue
                            if _can_assign(cand_fb, tb):
                                best_fb = cand_fb
                                best_open_idx = oi
                                best_open_key = okey
                                break
                        if best_fb is None:
                            open_exhausted_tb = tb

                    if best_fb is None:
                        best_fresh_idx = -1
                        for fi, (_fkey, cand_fb) in enumerate(fresh_list):
                            if first_t[cand_fb] is not None or not avail[cand_fb]:
                                continue
                            if tb in fb_reach[cand_fb]:
                                continue
                            if _can_assign(cand_fb, tb):
                                best_fb = cand_fb
                                best_fresh_idx = fi
                                break
                        if best_fb is not None:
                            fresh_list.pop(best_fresh_idx)

                    if best_fb is not None:
                        si = avail[best_fb].pop(0)
                        was_fresh = first_t[best_fb] is None
                        if was_fresh:
                            first_t[best_fb] = t_use
                        else:
                            open_list.pop(best_open_idx)
                        if avail[best_fb]:
                            ft_val = first_t[best_fb] if first_t[best_fb] is not None else t_use
                            nkey = (ft_val, -len(avail[best_fb]), nat_cache[best_fb])
                            bisect.insort(open_list, (nkey, best_fb))
                        fb_reach[best_fb].update(ur_tb)
                        if has_down_anc:
                            da = down_anc.get(best_fb)
                            if da:
                                for u0 in ur_tb:
                                    u_anc.setdefault(u0, set()).update(da)
                        a_idx = len(assigned)
                        assigned.append((t_use, tb, best_fb, si, lnk))
                        assigned_by_fb[best_fb].append(a_idx)
                        prev_tb_scan = tb
                        continue

                    # 1-step augmenting swap rescue
                    swapped = False
                    free_cands = [fb_f for fb_f, sl_f in avail.items() if sl_f]
                    free_cands.sort(key=lambda fb_f: (0 if first_t[fb_f] is not None else 1, first_t[fb_f] or 0, -len(avail[fb_f]), nat_cache[fb_f]))
                    for idx_a in range(len(assigned) - 1, -1, -1):
                        p_tu, p_tb, p_fb, p_si, p_lnk = assigned[idx_a]
                        p_fb_reach_wo = set(fixed_reach[p_fb])
                        for aj in assigned_by_fb[p_fb]:
                            if aj != idx_a:
                                p_fb_reach_wo.update(_get_up_reach(assigned[aj][1]))
                        if not p_fb_reach_wo.isdisjoint(ur_tb):
                            continue
                        for fb_free in free_cands:
                            if fb_free == p_fb:
                                continue
                            if not _can_assign(fb_free, p_tb):
                                continue
                            if has_down_anc:
                                # Temporarily rebuild u_anc without idx_a plus fb_free -> p_tb to verify p_fb -> tb
                                saved_item = assigned[idx_a]
                                assigned[idx_a] = (p_tu, p_tb, fb_free, avail[fb_free][0], p_lnk)
                                _rebuild_u_anc()
                                ok_pfb = _can_assign(p_fb, tb, reach_override=p_fb_reach_wo)
                                assigned[idx_a] = saved_item
                                if not ok_pfb:
                                    _rebuild_u_anc()
                                    continue
                            f_si = avail[fb_free].pop(0)
                            assigned[idx_a] = (p_tu, p_tb, fb_free, f_si, p_lnk)
                            assigned_by_fb[p_fb].remove(idx_a)
                            assigned_by_fb[fb_free].append(idx_a)
                            fb_reach[fb_free].update(_get_up_reach(p_tb))
                            if first_t[fb_free] is None or p_tu < first_t[fb_free]:
                                first_t[fb_free] = p_tu
                            a_new_idx = len(assigned)
                            assigned.append((t_use, tb, p_fb, p_si, lnk))
                            assigned_by_fb[p_fb].append(a_new_idx)
                            fb_reach[p_fb] = p_fb_reach_wo | ur_tb
                            first_t[p_fb] = min(assigned[aj][0] for aj in assigned_by_fb[p_fb])
                            if has_down_anc:
                                _rebuild_u_anc()
                            # Refresh open_list & fresh_list after swap
                            open_list = sorted(
                                (((first_t[fb0], -len(avail[fb0]), nat_cache[fb0]), fb0)
                                 for fb0 in avail if avail[fb0] and first_t[fb0] is not None),
                                key=lambda x: x[0],
                            )
                            fresh_list = sorted(
                                (((-len(avail[fb0]), nat_cache[fb0]), fb0)
                                 for fb0 in avail if avail[fb0] and first_t[fb0] is None),
                                key=lambda x: x[0],
                            )
                            open_exhausted_tb = None
                            swapped = True
                            break
                        if swapped:
                            break
                    if not swapped:
                        cls_ok = False
                        break

                if cls_ok and len(assigned) == len(lnk_evs):
                    for _tu1, _tb1, new_fb, new_fs, lnk in assigned:
                        touched_fbs.add(new_fb)
                        if str(lnk["from_batch"]) != new_fb or int(lnk["from_state_idx"]) != new_fs:
                            inter_changed += 1
                            lnk["from_batch"] = new_fb
                            lnk["from_state_idx"] = new_fs
                else:
                    for lnk, old_fb, old_fs in orig_assign:
                        lnk["from_batch"] = old_fb
                        lnk["from_state_idx"] = old_fs

            # Fast O(|E|) ASAP t_done update for child_fid batches before wiring deeper stages
            if touched_fbs:
                min_tu_fb: Dict[str, int] = {}
                for lnk in all_links:
                    fb = str(lnk["from_batch"])
                    if fb in touched_fbs:
                        tb = str(lnk["to_batch"])
                        pfid = str(batches[tb]["factory_id"])
                        p_trun = int(facs[pfid]["schedule"]["T_run"])
                        tau = tau_map.get(pfid, {}).get((int(lnk["to_input_port"]), int(lnk["to_input_idx"])), 1)
                        tu = int(batches[tb]["t_done"]) - p_trun + tau
                        if fb not in min_tu_fb or tu < min_tu_fb[fb]:
                            min_tu_fb[fb] = tu
                for fb, m_tu in min_tu_fb.items():
                    batches[fb]["t_done"] = m_tu - 1

        if inter_changed > 0:
            d_cur, _ = retime_dag_buffers(d_cur, c_cur, batch_errs=errs_in, comp_root=comp_root)

    if top_changed == 0 and inter_changed == 0:
        return d_cur, c_cur, {
            "changed": False,
            "top_changed": 0,
            "inter_changed": 0,
            "cross_state_idx": allow_cross_state_idx,
            "_errs_out": errs_in,
        }

    indep_errs = _check_independent_inputs(d_cur)
    if indep_errs:
        return copy.deepcopy(dag_in), copy.deepcopy(comp_in), {
            "changed": False,
            "reason": f"interleaving_violation:{indep_errs[0]}",
        }

    used_in: Set[str] = {str(l["from_batch"]) for l in dag_in.get("inter_stage_links", [])}
    for cyc0 in comp_in.get("cycles", []):
        for op0 in cyc0.get("alloc", []) or []:
            if op0.get("op") == "MAGIC_IN":
                used_in.add(str(op0["batch_id"]))
    used_out: Set[str] = {str(l["from_batch"]) for l in all_links}
    for cyc1 in c_cur.get("cycles", []):
        for op1 in cyc1.get("alloc", []) or []:
            if op1.get("op") == "MAGIC_IN":
                used_out.add(str(op1["batch_id"]))
    if not used_in.issubset(used_out):
        return copy.deepcopy(dag_in), copy.deepcopy(comp_in), {
            "changed": False,
            "reason": "unused_batch_orphan",
        }

    errs_out = errs_in
    needs_routing_err_chk = any(
        f.get("error_model", {}).get("marginal_mode") == "explicit_routing"
        and (
            f.get("error_model", {}).get("method") == "macwilliams_exact"
            or (f.get("error_model", {}).get("method") == "symbol_macwilliams" and f.get("inputs", [{}])[0].get("source") != "RAW_T")
        )
        for f in facs.values()
    )
    croot = find_comp_root(comp_root)
    if needs_routing_err_chk and errs_in is not None and croot is not None:
        _ensure_comp_imports(croot)
        from factory_audit import eval_dag_errors_80d  # type: ignore

        trk = str(d_cur.get("track", "track1"))
        rep = eval_dag_errors_80d(d_cur, trk)
        if rep.get("errors"):
            return copy.deepcopy(dag_in), copy.deepcopy(comp_in), {"changed": False, "reason": "err_audit_failed"}
        new_errs = rep["batch_errs"]
        # Require every batch error to remain <= original (exact non-regression in both p_acc and P_block)
        for bid, old_d in errs_in.items():
            nd = new_errs.get(bid, {})
            if "P_block" in old_d and Decimal(str(nd.get("P_block", "1"))) > Decimal(str(old_d["P_block"])):
                return copy.deepcopy(dag_in), copy.deepcopy(comp_in), {"changed": False, "reason": "P_block_increased"}
            if "p_acc" in old_d and Decimal(str(nd.get("p_acc", "0"))) < Decimal(str(old_d["p_acc"])):
                return copy.deepcopy(dag_in), copy.deepcopy(comp_in), {"changed": False, "reason": "p_acc_decreased"}
        errs_out = new_errs

    return d_cur, c_cur, {
        "changed": bool(top_changed > 0 or inter_changed > 0),
        "top_changed": top_changed,
        "inter_changed": inter_changed,
        "cross_state_idx": allow_cross_state_idx,
        "_errs_out": errs_out,
    }


def rewire_dag_chronological(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    objective: str = "v_box",
    comp_root: str | Path | None = None,
    already_retimed: bool = False,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    from decimal import Decimal
    """Chronologically rewire compute MAGIC_IN & inter_stage_links within identical error classes."""
    from .box_audit import _ensure_comp_imports, find_comp_root

    resolved_errs = batch_errs
    if resolved_errs is None:
        croot = find_comp_root(comp_root)
        if croot is not None:
            _ensure_comp_imports(croot)
            from factory_audit import eval_dag_errors_80d  # type: ignore

            trk = str(dag_doc.get("track", "track1"))
            resolved_errs = eval_dag_errors_80d(dag_doc, trk)["batch_errs"]

    if already_retimed:
        d0 = copy.deepcopy(dag_doc)
    else:
        d0, _st0 = retime_dag_buffers(dag_doc, compute_doc, batch_errs=resolved_errs, objective=objective, comp_root=comp_root)
    bx0 = audit_box_decomposition(d0, compute_doc, batch_errs=resolved_errs, comp_root=comp_root)
    def _rw_key(bx: Dict[str, Any]) -> Tuple[Any, ...]:
        if objective == "v_total":
            return (Decimal(bx["V_total_80d"]), int(bx["V_box"]), int(bx["Q_buf_peak"]))
        return (int(bx["V_box"]), int(bx["Q_buf_peak"]), int(bx["Q_box"]))
    best_key = _rw_key(bx0)
    best_d, best_c = d0, copy.deepcopy(compute_doc)
    best_meta: Dict[str, Any] = {
        "changed": False,
        "top_changed": 0,
        "inter_changed": 0,
        "before_Q_buf_peak": int(bx0["Q_buf_peak"]),
        "after_Q_buf_peak": int(bx0["Q_buf_peak"]),
    }

    for allow_cross in (True, False):
        dc, cc, rmeta = _rewire_pass(
            d0, compute_doc, resolved_errs, allow_cross_state_idx=allow_cross, comp_root=comp_root
        )
        if rmeta.get("reason") or not rmeta.get("changed"):
            continue
        errs_c = rmeta.pop("_errs_out", resolved_errs)
        bg_c, _tu, _ol, _il, te_c, ie_c = _batch_graph(dc, cc)
        if not _is_buffer_causal(bg_c, te_c, ie_c):
            continue
        bxc = audit_box_decomposition(dc, cc, batch_errs=errs_c, comp_root=comp_root)
        ckey = _rw_key(bxc)
        if ckey < best_key or (ckey == best_key and int(bxc["Q_buf_peak"]) < int(bx0["Q_buf_peak"])):
            best_key = ckey
            best_d, best_c = dc, cc
            best_meta = {
                "changed": True,
                "top_changed": int(rmeta["top_changed"]),
                "inter_changed": int(rmeta["inter_changed"]),
                "cross_state_idx": allow_cross,
                "before_Q_buf_peak": int(bx0["Q_buf_peak"]),
                "after_Q_buf_peak": int(bxc["Q_buf_peak"]),
            }
        if allow_cross and ckey <= best_key:
            break

    return best_d, best_c, best_meta


def joint_optimize_buffer_and_jit(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    objective: str = "v_box",
    comp_root: str | Path | None = None,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    """Monotonically select min-(V_box, Q_box, V_total) over {orig, retime, rewire, init/all-JIT + rewire}."""
    from decimal import Decimal
    from .box_audit import _ensure_comp_imports, find_comp_root
    from .compute_peak_opt import jit_delay_allocs

    resolved_errs = batch_errs
    if resolved_errs is None:
        croot = find_comp_root(comp_root)
        if croot is not None:
            _ensure_comp_imports(croot)
            from factory_audit import eval_dag_errors_80d  # type: ignore

            trk = str(dag_doc.get("track", "track1"))
            resolved_errs = eval_dag_errors_80d(dag_doc, trk)["batch_errs"]

    c_orig = copy.deepcopy(compute_doc)
    d_orig = copy.deepcopy(dag_doc)
    box_orig = audit_box_decomposition(d_orig, c_orig, batch_errs=resolved_errs, comp_root=comp_root)

    def _score_cand(bx: Dict[str, Any]) -> Tuple[Any, ...]:
        if objective == "v_total":
            return (Decimal(bx["V_total_80d"]), int(bx["V_box"]), int(bx["Q_box"]))
        return (int(bx["V_box"]), int(bx["Q_box"]), Decimal(bx["V_total_80d"]))

    b_orig, _tu0, _ol0, _il0, te_orig, ie_orig = _batch_graph(d_orig, c_orig)
    orig_causal = _is_buffer_causal(b_orig, te_orig, ie_orig)
    best_dag = d_orig
    best_comp = c_orig
    best_score: Optional[Tuple[int, int, Decimal]] = _score_cand(box_orig) if orig_causal else None
    best_meta: Dict[str, Any] = {
        "mode": "orig",
        "jit": {"changed": False, "delayed_wires": 0, "v_compute_saved": 0},
        "buffer": {"changed": False, "before_Q_buf_peak": int(box_orig["Q_buf_peak"]), "after_Q_buf_peak": int(box_orig["Q_buf_peak"])},
        "rewire": {"changed": False},
    }

    d_r0, st_r0 = retime_dag_buffers(d_orig, c_orig, batch_errs=resolved_errs, objective=objective, comp_root=comp_root)
    bx_r0 = audit_box_decomposition(d_r0, c_orig, batch_errs=resolved_errs, comp_root=comp_root)
    sc_r0 = _score_cand(bx_r0)
    if best_score is None or sc_r0 < best_score:
        best_score = sc_r0
        best_dag = d_r0
        best_comp = c_orig
        best_meta = {"mode": "retime_only", "jit": {"changed": False, "delayed_wires": 0, "v_compute_saved": 0}, "buffer": st_r0, "rewire": {"changed": False}}

    for mode_lbl, d_magic in (("init_jit_retime", False), ("all_jit_retime", True)):
        c_j, st_j = jit_delay_allocs(c_orig, delay_magic_in=d_magic)
        if not st_j.get("changed"):
            continue
        d_rj, st_rj = retime_dag_buffers(d_orig, c_j, batch_errs=resolved_errs, objective=objective, comp_root=comp_root)
        bx_rj = audit_box_decomposition(d_rj, c_j, batch_errs=resolved_errs, comp_root=comp_root)
        sc_rj = _score_cand(bx_rj)
        if best_score is None or sc_rj < best_score:
            best_score = sc_rj
            best_dag = d_rj
            best_comp = c_j
            best_meta = {"mode": mode_lbl, "jit": st_j, "buffer": st_rj, "rewire": {"changed": False}}

    # Apply chronological rewiring to the current winning (best_dag, best_comp) and to c_orig if different
    cands_rw = [("win_rewire", best_dag, best_comp, best_meta.get("mode") != "orig")]
    if best_comp is not c_orig:
        cands_rw.append(("orig_rewire", d_orig, c_orig, False))
    for rw_lbl, d_base, c_base, is_ret in cands_rw:
        d_rw, c_rw, st_rw = rewire_dag_chronological(
            d_base, c_base, batch_errs=resolved_errs, objective=objective, comp_root=comp_root, already_retimed=is_ret
        )
        if st_rw.get("changed"):
            bx_rw = audit_box_decomposition(d_rw, c_rw, batch_errs=resolved_errs, comp_root=comp_root)
            sc_rw = _score_cand(bx_rw)
            if best_score is None or sc_rw < best_score:
                best_score = sc_rw
                best_dag = d_rw
                best_comp = c_rw
                best_meta = {"mode": rw_lbl, "jit": best_meta.get("jit", {"changed": False}), "buffer": best_meta.get("buffer", {}), "rewire": st_rw}

    return best_dag, best_comp, best_meta


def joint_optimize_vtotal(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    comp_root: str | Path | None = None,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    """Minimize exact V_total_80d over JIT + DAG buffer retiming + chronological rewiring."""
    return joint_optimize_buffer_and_jit(
        dag_doc,
        compute_doc,
        batch_errs=batch_errs,
        objective="v_total",
        comp_root=comp_root,
    )
