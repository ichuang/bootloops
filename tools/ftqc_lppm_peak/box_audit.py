"""Exact 80-digit & Fraction V_box decomposition, spike diagnostics, and verifier bridge."""
from __future__ import annotations

import os
import sys
from decimal import Context, Decimal, ROUND_CEILING, ROUND_HALF_EVEN
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

_TOOLS_ROOT = str(Path(__file__).resolve().parent.parent)
if _TOOLS_ROOT not in sys.path:
    sys.path.insert(0, _TOOLS_ROOT)

from ftqc_lppm_factories.champion_wiring import (  # noqa: E402
    _extract_input_tau,
    evaluate_on_competition_verifier,
)
from ftqc_lppm_factories.compiler import _schedule_volume  # noqa: E402
from ftqc_lppm_factories.exact_math import (  # noqa: E402
    frac_div,
    frac_to_dec_str,
    parse_exact_fraction,
)

_DEC80 = Context(prec=80, rounding=ROUND_HALF_EVEN)


def _d80(val: Any) -> Decimal:
    if isinstance(val, Decimal):
        return _DEC80.create_decimal(val)
    if isinstance(val, int):
        return _DEC80.create_decimal(val)
    if isinstance(val, Fraction):
        return _DEC80.divide(_DEC80.create_decimal(val.numerator), _DEC80.create_decimal(val.denominator))
    if isinstance(val, str) and "/" in val:
        return _d80(parse_exact_fraction(val))
    return _DEC80.create_decimal(str(val))


def _ceil_dec80(d: Decimal) -> int:
    return int(d.to_integral_value(rounding=ROUND_CEILING))


def _flatten_io_values(val: Any, out: Set[str]) -> None:
    if isinstance(val, str):
        out.add(val)
    elif isinstance(val, dict):
        for v in val.values():
            _flatten_io_values(v, out)
    elif isinstance(val, (list, tuple, set)):
        for item in val:
            _flatten_io_values(item, out)
    elif val is not None:
        out.add(str(val))


def _io_qubit_set(comp: Dict[str, Any]) -> Set[str]:
    """Return the flattened set of IO qubit names, matching nested register arrays."""
    out: Set[str] = set()
    _flatten_io_values(comp.get("io_qubits", []), out)
    return out


def find_comp_root(explicit: str | Path | None = None) -> Optional[Path]:
    """Locate custom_msd_arithmetic_competition sibling or COMP_ROOT directory."""
    candidates: List[Path] = []
    if explicit:
        candidates.append(Path(explicit))
    env = os.environ.get("COMP_ROOT")
    if env:
        candidates.append(Path(env))
    root3 = Path(__file__).resolve().parents[3]
    candidates.append(root3.joinpath("comp"))
    candidates.append(root3.joinpath("custom_msd_arithmetic_competition"))
    for cand in candidates:
        if cand.joinpath("verify.py").is_file() and cand.joinpath("verify_factory.py").is_file():
            return cand
    return None


def _ensure_comp_imports(comp_root: Path) -> None:
    for p in (str(comp_root), str(comp_root.joinpath("verifier")), str(comp_root.joinpath("verifier", "core"))):
        if p not in sys.path:
            sys.path.insert(0, p)


def compute_schedule_profile(comp: Dict[str, Any]) -> Dict[str, Any]:
    """Exact interval-overlap occupancy Q_C(t), V_compute, and Q_comp_peak on [1, T_comp]."""
    t_comp = int(comp["T_comp"])
    io_set = _io_qubit_set(comp)
    alloc_t: Dict[str, int] = {q: 1 for q in io_set}
    meas_t: Dict[str, int] = {}
    used_t: Dict[str, int] = {}
    first_op_t: Dict[str, int] = {}
    alloc_groups: List[Tuple[int, List[str]]] = []

    for cyc in comp["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            qs = list(op["qubits"]) if "qubits" in op else [str(op["q"])]
            alloc_groups.append((tc, qs))
            for q in qs:
                alloc_t[q] = tc
        for key in ("pre_clif", "post_clif"):
            for op in cyc.get(key, []):
                q = str(op["q"])
                if q not in first_op_t or tc < first_op_t[q]:
                    first_op_t[q] = tc
                if q not in used_t or tc > used_t[q]:
                    used_t[q] = tc
        for op in cyc.get("ppms", []):
            for q in list(op["pauli"]) + list((op.get("cond_pauli") or {}).keys()):
                qs = str(q)
                if qs not in first_op_t or tc < first_op_t[qs]:
                    first_op_t[qs] = tc
                if qs not in used_t or tc > used_t[qs]:
                    used_t[qs] = tc
        for op in cyc.get("meas", []):
            q = str(op["q"])
            meas_t[q] = tc
            if q not in first_op_t or tc < first_op_t[q]:
                first_op_t[q] = tc

    diff = [0] * (t_comp + 2)
    for q, t0 in alloc_t.items():
        t1 = t_comp if q in io_set else meas_t.get(q, used_t.get(q, t0))
        t0_c = max(1, min(t_comp, t0))
        t1_c = max(t0_c, min(t_comp, t1))
        diff[t0_c] += 1
        diff[t1_c + 1] -= 1

    q_t: List[int] = []
    cur = 0
    for t in range(1, t_comp + 1):
        cur += diff[t]
        q_t.append(cur)

    v_compute = sum(q_t)
    q_comp_peak = max(q_t) if q_t else 0
    peak_cycles = [t + 1 for t, val in enumerate(q_t) if val == q_comp_peak]
    jit_slack = 0
    for tc, qs in alloc_groups:
        t_first = min(first_op_t.get(q, tc) for q in qs)
        if t_first > tc:
            jit_slack += (t_first - tc) * len(qs)

    return {
        "T_comp": t_comp,
        "V_compute": v_compute,
        "Q_comp_peak": q_comp_peak,
        "CompSpk": q_comp_peak * t_comp - v_compute,
        "q_t": q_t,
        "peak_cycles": peak_cycles,
        "jit_slack": jit_slack,
    }


def leading_empty_cycles(fac: Dict[str, Any]) -> int:
    """Count L_0 leading cycles with zero alloc/pre_clif/ppms/post_clif/meas ops."""
    l0 = 0
    for cyc in fac["schedule"]["cycles"]:
        if any(cyc.get(k) for k in ("alloc", "pre_clif", "ppms", "post_clif", "meas")):
            break
        l0 += 1
    return l0


def audit_factory_peak_metrics(fac: Dict[str, Any]) -> Dict[str, Any]:
    """Return exact integer peak-box metrics of one lppm-factory-v1 object."""
    v_run, t_run, w_peak = _schedule_volume(fac)
    l0 = leading_empty_cycles(fac)
    return {
        "id": str(fac["id"]),
        "V_run": v_run,
        "T_run": t_run,
        "W_peak": w_peak,
        "W_peak_T_run": w_peak * t_run,
        "FacSpk_unit": w_peak * t_run - v_run,
        "L_0": l0,
        "m_F": int(fac["outputs"]["m_F"]),
    }


def _topo_factories(facs_list: Sequence[Dict[str, Any]]) -> List[str]:
    by_id = {f["id"]: f for f in facs_list}
    deps = {f["id"]: {inp["source"] for inp in f.get("inputs", []) if inp["source"] != "RAW_T"} for f in facs_list}
    order: List[str] = []
    seen: Set[str] = set()
    while len(order) < len(by_id):
        progressed = False
        for fid in by_id:
            if fid not in seen and deps[fid].issubset(seen):
                order.append(fid)
                seen.add(fid)
                progressed = True
        if not progressed:
            raise ValueError("Cyclic factory dependency graph")
    return order


def audit_box_decomposition(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    eps_routed_str: Optional[str] = None,
    comp_root: str | Path | None = None,
) -> Dict[str, Any]:
    """Exact Fraction & 80-digit V_box four-term decomposition matching Theorem 1.1."""
    comp_prof = compute_schedule_profile(compute_doc)
    t_comp = int(comp_prof["T_comp"])
    facs_list = list(dag_doc["factories"])
    facs_by_id = {f["id"]: f for f in facs_list}
    topo = _topo_factories(facs_list)

    if batch_errs is None:
        croot = find_comp_root(comp_root)
        if croot is None:
            raise ValueError("batch_errs is required when COMP_ROOT is unavailable")
        _ensure_comp_imports(croot)
        from factory_audit import eval_dag_errors_80d  # type: ignore

        trk = str(dag_doc.get("track", "track1"))
        err_rep = eval_dag_errors_80d(dag_doc, trk)
        if err_rep.get("errors"):
            raise ValueError(f"eval_dag_errors_80d failed: {err_rep['errors']}")
        batch_errs = err_rep["batch_errs"]

    batches = {str(b["batch_id"]): b for b in dag_doc.get("batches", [])}
    links = list(dag_doc.get("inter_stage_links", []))

    top_by_bslot: Dict[Tuple[str, int], List[int]] = {}
    top_batches_set: Set[str] = {str(x) for x in dag_doc.get("top_batches", [])}
    for cyc in compute_doc["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            if op.get("op") == "MAGIC_IN":
                bid = str(op["batch_id"])
                sidx = int(op["state_idx"])
                top_batches_set.add(bid)
                top_by_bslot.setdefault((bid, sidx), []).append(tc)

    used_batches: Set[str] = set(top_batches_set)
    for lnk in links:
        used_batches.add(str(lnk["from_batch"]))
        used_batches.add(str(lnk["to_batch"]))

    d_top: Dict[str, int] = {fid: 0 for fid in facs_by_id}
    for (bid, _), _tlist in top_by_bslot.items():
        if bid in batches:
            fid = str(batches[bid]["factory_id"])
            d_top[fid] = d_top.get(fid, 0) + 1

    used_by_fac: Dict[str, List[str]] = {fid: [] for fid in facs_by_id}
    for bid in sorted(used_batches):
        if bid in batches:
            used_by_fac[str(batches[bid]["factory_id"])].append(bid)

    if eps_routed_str is None:
        eps_acc = _d80(0)
        for bid in sorted(top_batches_set):
            if bid in batch_errs:
                eps_acc = _DEC80.add(eps_acc, _d80(batch_errs[bid]["P_block"]))
        eps_routed_str = str(eps_acc)

    b_acc: Dict[str, int] = {}
    e_a_dec: Dict[str, Decimal] = {}
    e_a_frac: Dict[str, Fraction] = {}
    k_f: Dict[str, int] = {}
    fac_metrics: Dict[str, Dict[str, Any]] = {}

    for fobj in facs_list:
        fac_metrics[fobj["id"]] = audit_factory_peak_metrics(fobj)

    for fid in reversed(topo):
        fac = facs_by_id[fid]
        m_f = int(fac["outputs"]["m_F"])
        req = _d80(d_top[fid])
        for pfid in facs_by_id:
            if e_a_dec.get(pfid, _d80(0)) == 0:
                continue
            for inp in facs_by_id[pfid].get("inputs", []):
                if inp["source"] == fid:
                    req = _DEC80.add(req, _DEC80.multiply(e_a_dec[pfid], _d80(int(inp["count"]))))
        b_cnt = _ceil_dec80(_DEC80.divide(req, _d80(m_f))) if req > 0 else 0
        b_acc[fid] = b_cnt
        if b_cnt == 0:
            e_a_dec[fid] = _d80(0)
            e_a_frac[fid] = Fraction(0, 1)
            k_f[fid] = 0
        else:
            p_vals_dec = [_d80(batch_errs[bid]["p_acc"]) for bid in used_by_fac[fid]]
            p_vals_frac = [parse_exact_fraction(v if isinstance(v, (int, str)) else str(v)) for v in (batch_errs[bid]["p_acc"] for bid in used_by_fac[fid])]
            p_avg_dec = _DEC80.divide(sum(p_vals_dec, _d80(0)), _d80(len(p_vals_dec)))
            p_avg_frac = frac_div(sum(p_vals_frac, Fraction(0, 1)), len(p_vals_frac))
            ea_d = _DEC80.divide(_d80(b_cnt), p_avg_dec)
            ea_f = frac_div(Fraction(b_cnt, 1), p_avg_frac)
            e_a_dec[fid] = ea_d
            e_a_frac[fid] = ea_f
            t_run_f = fac_metrics[fid]["T_run"]
            k_f[fid] = _ceil_dec80(_DEC80.divide(_DEC80.multiply(ea_d, _d80(t_run_f)), _d80(t_comp)))

    buf_diff: Dict[int, int] = {}
    v_buf_dec = _d80(0)
    v_buf_frac = Fraction(0, 1)
    v_buf_pre_frac = Fraction(0, 1)
    v_buf_retry_frac = Fraction(0, 1)
    v_buf_post_frac = Fraction(0, 1)
    v_buf_in_unw = 0

    def _add_edge(t_done_src: int, t_use: int, weight: int, scale_f: Fraction, scale_d: Decimal) -> None:
        nonlocal v_buf_dec, v_buf_frac, v_buf_pre_frac, v_buf_retry_frac, v_buf_post_frac, v_buf_in_unw
        ta = t_done_src + 1
        tb = t_use
        if tb <= ta:
            return
        buf_diff[ta] = buf_diff.get(ta, 0) + weight
        buf_diff[tb] = buf_diff.get(tb, 0) - weight
        w_pre = max(0, min(tb, 1) - ta)
        w_in = max(0, min(tb, t_comp + 1) - max(ta, 1))
        w_post = max(0, tb - max(ta, t_comp + 1))
        v_buf_in_unw += weight * w_in
        wait = tb - ta
        v_buf_frac += scale_f * weight * wait
        v_buf_dec = _DEC80.add(v_buf_dec, _DEC80.multiply(scale_d, _d80(weight * wait)))
        if w_pre > 0:
            v_buf_pre_frac += scale_f * weight * w_pre
        if w_post > 0:
            v_buf_post_frac += scale_f * weight * w_post
        if w_in > 0 and scale_f != 1:
            v_buf_retry_frac += (scale_f - Fraction(1, 1)) * weight * w_in

    for (bid, sidx), tlist in top_by_bslot.items():
        if bid not in batches:
            continue
        b = batches[bid]
        fid = str(b["factory_id"])
        slot_w = len(facs_by_id[fid]["outputs"]["states"][sidx]["qubits"])
        _add_edge(int(b["t_done"]), min(tlist), slot_w, Fraction(1, 1), _d80(1))

    tau_cache = {fid: _extract_input_tau(fac) for fid, fac in facs_by_id.items()}

    for lnk in links:
        fb = batches[str(lnk["from_batch"])]
        tb = batches[str(lnk["to_batch"])]
        cfid = str(fb["factory_id"])
        pfid = str(tb["factory_id"])
        n_used = len(used_by_fac[pfid])
        scale_f = frac_div(e_a_frac[pfid], n_used) if n_used > 0 else Fraction(1, 1)
        scale_d = _DEC80.divide(e_a_dec[pfid], _d80(n_used)) if n_used > 0 else _d80(1)
        out_idx = int(lnk["from_state_idx"])
        slot_w = len(facs_by_id[cfid]["outputs"]["states"][out_idx]["qubits"])
        in_port = int(lnk["to_input_port"])
        in_slot = int(lnk["to_input_idx"])
        tau = tau_cache[pfid].get((in_port, in_slot), 1)
        t_use = int(tb["t_done"]) - fac_metrics[pfid]["T_run"] + tau
        _add_edge(int(fb["t_done"]), t_use, slot_w, scale_f, scale_d)

    q_buf_peak = 0
    if buf_diff:
        cur_b = 0
        for tc in sorted(buf_diff):
            cur_b += buf_diff[tc]
            if cur_b > q_buf_peak:
                q_buf_peak = cur_b

    v_fac_frac = Fraction(0, 1)
    v_fac_dec = _d80(0)
    fac_spk_frac = Fraction(0, 1)
    fac_ceil_frac = Fraction(0, 1)
    q_fac_peak_sum = 0

    for fid in topo:
        ea_f = e_a_frac[fid]
        if ea_f == 0:
            continue
        fm = fac_metrics[fid]
        v_r = fm["V_run"]
        t_r = fm["T_run"]
        w_p = fm["W_peak"]
        kf = k_f[fid]
        v_fac_frac += ea_f * v_r
        v_fac_dec = _DEC80.add(v_fac_dec, _DEC80.multiply(e_a_dec[fid], _d80(v_r)))
        fac_spk_frac += ea_f * (w_p * t_r - v_r)
        fac_ceil_frac += (Fraction(kf * t_comp, 1) - ea_f * t_r) * w_p
        q_fac_peak_sum += kf * w_p

    q_box = int(comp_prof["Q_comp_peak"]) + q_buf_peak + q_fac_peak_sum
    v_box = q_box * t_comp
    v_total_frac = Fraction(int(comp_prof["V_compute"]), 1) + v_buf_frac + v_fac_frac
    v_total_dec = _DEC80.add(_d80(int(comp_prof["V_compute"])), _DEC80.add(v_buf_dec, v_fac_dec))

    buf_spk_in = q_buf_peak * t_comp - v_buf_in_unw
    rhs_diff = (
        Fraction(int(comp_prof["CompSpk"]), 1)
        + Fraction(buf_spk_in, 1)
        + fac_spk_frac
        + fac_ceil_frac
        - v_buf_pre_frac
        - v_buf_retry_frac
        - v_buf_post_frac
    )
    residual_frac = (Fraction(v_box, 1) - v_total_frac) - rhs_diff

    return {
        "T_comp": t_comp,
        "Q_comp_peak": int(comp_prof["Q_comp_peak"]),
        "Q_comp_avg": frac_to_dec_str(frac_div(int(comp_prof["V_compute"]), t_comp), 12),
        "Q_buf_peak": q_buf_peak,
        "Q_fac_peak_sum": q_fac_peak_sum,
        "Q_box": q_box,
        "V_compute": int(comp_prof["V_compute"]),
        "V_buffer": frac_to_dec_str(v_buf_frac, 24),
        "V_factories": frac_to_dec_str(v_fac_frac, 24),
        "V_total": frac_to_dec_str(v_total_frac, 24),
        "V_total_80d": str(v_total_dec),
        "V_box": v_box,
        "CompSpk": int(comp_prof["CompSpk"]),
        "BufSpk_in": buf_spk_in,
        "FacSpk": frac_to_dec_str(fac_spk_frac, 24),
        "FacCeil": frac_to_dec_str(fac_ceil_frac, 24),
        "V_buf_pre": frac_to_dec_str(v_buf_pre_frac, 24),
        "V_buf_retry": frac_to_dec_str(v_buf_retry_frac, 24),
        "V_buf_post": frac_to_dec_str(v_buf_post_frac, 24),
        "decomposition_residual_num": int(residual_frac.numerator),
        "eps_routed": eps_routed_str,
        "K_F": k_f,
        "factories": {fid: fac_metrics[fid] for fid in topo},
        "_exact": {
            "V_total_frac": v_total_frac,
            "V_buffer_frac": v_buf_frac,
            "V_factories_frac": v_fac_frac,
            "E_A_frac": e_a_frac,
            "D_top": d_top,
            "B_acc": b_acc,
            "B_sched": {fid: len(used_by_fac[fid]) for fid in topo},
            "jit_slack": int(comp_prof["jit_slack"]),
            "peak_cycles": comp_prof["peak_cycles"],
        },
    }


def diagnose_submission_spikes(
    dag_doc: Dict[str, Any],
    compute_doc: Dict[str, Any],
    *,
    batch_errs: Optional[Dict[str, Dict[str, Any]]] = None,
    comp_root: str | Path | None = None,
) -> Dict[str, Any]:
    """Identify actionable optimization targets across all four V_box components."""
    box = audit_box_decomposition(dag_doc, compute_doc, batch_errs=batch_errs, comp_root=comp_root)
    sig_groups: Dict[Tuple[Any, ...], List[str]] = {}
    empty_trim_targets: List[Tuple[str, int, int]] = []
    for f in dag_doc["factories"]:
        fid = str(f["id"])
        l0 = box["factories"][fid]["L_0"]
        if l0 > 0:
            empty_trim_targets.append((fid, l0, l0 * box["factories"][fid]["W_peak"]))
        sig = (
            tuple((i["source"], int(i["count"]), str(i["state_type"]), int(i["width"])) for i in f.get("inputs", [])),
            int(f["outputs"]["m_F"]),
            tuple((str(s["state_type"]), len(s["qubits"])) for s in f["outputs"]["states"]),
            repr(f["error_model"]),
            repr(f["schedule"]),
        )
        sig_groups.setdefault(sig, []).append(fid)
    dup_groups = [ids for ids in sig_groups.values() if len(ids) > 1]
    return {
        "V_box": box["V_box"],
        "V_total": box["V_total"],
        "Q_box": box["Q_box"],
        "CompSpk": box["CompSpk"],
        "BufSpk_in": box["BufSpk_in"],
        "FacSpk": box["FacSpk"],
        "FacCeil": box["FacCeil"],
        "jit_slack": box["_exact"]["jit_slack"],
        "peak_cycles": box["_exact"]["peak_cycles"],
        "empty_trim_targets": empty_trim_targets,
        "duplicate_factory_groups": dup_groups,
    }


def verify_submission_with_comp(
    dag_path: str | Path,
    compute_path: str | Path,
    benchmark_id: str,
    track: str,
    *,
    comp_root: str | Path | None = None,
    seeds: Sequence[int] = (20261212,),
    allow_single_shot_holdout: bool = False,
) -> Dict[str, Any]:
    """Verify a candidate (dag, compute) submission on untouched competition verify.py."""
    croot = find_comp_root(comp_root)
    if croot is None:
        raise FileNotFoundError("COMP_ROOT / sibling comp directory not found")
    return evaluate_on_competition_verifier(
        croot,
        benchmark_id,
        track,
        dag_path,
        compute_path,
        seeds=seeds,
        allow_single_shot_holdout=allow_single_shot_holdout,
    )
