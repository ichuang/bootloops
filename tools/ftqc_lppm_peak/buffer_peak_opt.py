"""Pass 2B: Exact DAG longest-path retiming & G7 multi-output coordinate-pull buffer optimization."""
from __future__ import annotations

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
    for bid, t_use, _w_q in top_edges:
        if t_use < int(batches[bid]["t_done"]) + 1:
            return False
    for fb, tb, offset, _w_q, _pfid in inter_edges:
        if int(batches[tb]["t_done"]) - offset < int(batches[fb]["t_done"]) + 1:
            return False
    return True


def _fast_buf_key(
    t_comp: int,
    batches: Dict[str, Dict[str, Any]],
    top_edges: List[Tuple[str, int, int]],
    inter_edges: List[Tuple[str, str, int, int, str]],
    scale_by_fac: Dict[str, Fraction],
) -> Tuple[int, int, Fraction]:
    """O(|edges| log |edges|) exact (Q_buf_peak * T_comp, Q_buf_peak, V_buffer_frac) key."""
    diff: Dict[int, int] = {}
    v_buf = Fraction(0, 1)
    for bid, t_use, w_q in top_edges:
        ta = int(batches[bid]["t_done"]) + 1
        if t_use > ta:
            diff[ta] = diff.get(ta, 0) + w_q
            diff[t_use] = diff.get(t_use, 0) - w_q
            v_buf += Fraction(w_q * (t_use - ta), 1)
    for fb, tb, offset, w_q, pfid in inter_edges:
        ta = int(batches[fb]["t_done"]) + 1
        t_use = int(batches[tb]["t_done"]) - offset
        if t_use > ta:
            diff[ta] = diff.get(ta, 0) + w_q
            diff[t_use] = diff.get(t_use, 0) - w_q
            v_buf += scale_by_fac[pfid] * w_q * (t_use - ta)
    q_pk = 0
    cur = 0
    for tc in sorted(diff):
        cur += diff[tc]
        if cur > q_pk:
            q_pk = cur
    return (q_pk * t_comp, q_pk, v_buf)


def retime_dag_buffers(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    allow_pull: bool = True,
    max_pull_passes: int = 2,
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
    orig_key = _fast_buf_key(t_comp, batches, top_edges, inter_edges, scale_by_fac)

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

    best_key = _fast_buf_key(t_comp, batches, top_edges, inter_edges, scale_by_fac)
    if orig_causal and orig_key < best_key:
        for bid, ot in orig_t.items():
            batches[bid]["t_done"] = ot
        best_key = orig_key

    if allow_pull and inter_edges:
        for _ in range(max_pull_passes):
            improved = False
            for bid in topo:
                if not in_links.get(bid):
                    continue
                upper = int(batches[bid]["t_done"])
                outs_b = [tc - 1 for tc in top_uses.get(bid, [])] + [
                    int(batches[tb]["t_done"]) - w for tb, w in out_links.get(bid, [])
                ]
                if outs_b:
                    upper = min(outs_b)
                cands: Set[int] = {upper, max(0, upper - 1)}
                for fb, w in in_links[bid]:
                    cands.add(int(batches[fb]["t_done"]) + w)
                    for sib, w2 in out_links.get(fb, []):
                        if sib != bid:
                            t_match = int(batches[sib]["t_done"]) - w2 + w
                            if 0 <= t_match <= upper:
                                cands.add(t_match)
                for t_cand in sorted(cands):
                    if t_cand > upper:
                        continue
                    old_t = int(batches[bid]["t_done"])
                    if t_cand == old_t:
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
                    tkey = _fast_buf_key(t_comp, batches, top_edges, inter_edges, scale_by_fac)
                    if _is_buffer_causal(batches, top_edges, inter_edges) and tkey < best_key:
                        best_key = tkey
                        improved = True
                        continue
                    batches[bid]["t_done"] = old_t
                    for fb, ot in saved_children:
                        batches[fb]["t_done"] = ot
            if not improved:
                break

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


def joint_optimize_buffer_and_jit(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    comp_root: str | Path | None = None,
) -> Tuple[Dict[str, Any], Dict[str, Any], Dict[str, Any]]:
    """Monotonically select min-(V_box, Q_box, V_total) over {orig, retime(orig), init-JIT+retime, all-JIT+retime}."""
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

    def _score_cand(bx: Dict[str, Any]) -> Tuple[int, int, Decimal]:
        return (int(bx["V_box"]), int(bx["Q_box"]), Decimal(bx["V_total_80d"]))

    b_orig, _tu0, _ol0, _il0, te_orig, ie_orig = _batch_graph(d_orig, c_orig)
    orig_causal = _is_buffer_causal(b_orig, te_orig, ie_orig)
    best_dag = d_orig
    best_comp = c_orig
    best_score: Optional[Tuple[int, int, Decimal]] = _score_cand(box_orig) if orig_causal else None
    best_meta = {"mode": "orig", "jit": {"changed": False, "delayed_wires": 0, "v_compute_saved": 0}, "buffer": {"changed": False, "before_Q_buf_peak": int(box_orig["Q_buf_peak"]), "after_Q_buf_peak": int(box_orig["Q_buf_peak"])}}

    d_r0, st_r0 = retime_dag_buffers(d_orig, c_orig, batch_errs=resolved_errs, comp_root=comp_root)
    bx_r0 = audit_box_decomposition(d_r0, c_orig, batch_errs=resolved_errs, comp_root=comp_root)
    sc_r0 = _score_cand(bx_r0)
    if best_score is None or sc_r0 < best_score:
        best_score = sc_r0
        best_dag = d_r0
        best_comp = c_orig
        best_meta = {"mode": "retime_only", "jit": {"changed": False, "delayed_wires": 0, "v_compute_saved": 0}, "buffer": st_r0}

    for mode_lbl, d_magic in (("init_jit_retime", False), ("all_jit_retime", True)):
        c_j, st_j = jit_delay_allocs(c_orig, delay_magic_in=d_magic)
        if not st_j.get("changed"):
            continue
        d_rj, st_rj = retime_dag_buffers(d_orig, c_j, batch_errs=resolved_errs, comp_root=comp_root)
        bx_rj = audit_box_decomposition(d_rj, c_j, batch_errs=resolved_errs, comp_root=comp_root)
        sc_rj = _score_cand(bx_rj)
        if best_score is None or sc_rj < best_score:
            best_score = sc_rj
            best_dag = d_rj
            best_comp = c_j
            best_meta = {"mode": mode_lbl, "jit": st_j, "buffer": st_rj}

    return best_dag, best_comp, best_meta
