"""5-stage placed-window AFT compiler (`aft-correlated-cert-2`).

Implements Audit Fig. 5.1:
  1. Lower: expand non-Clifford ops via declared templates (`ccz_teleport`, `jones_4t`, ...).
  2. Pull back: per-observable X/Z/Y Heisenberg pullback across lowered ops (`k_cond <= 4`).
  3. Cut: insert placed Placement-B Knill barriers (`b_rounds >= d`) whenever support > `S_max`,
     sector mixing (`Y` / mixed-sector CX) would occur, or `k_cond > 4`.
  4. Bind: partition 100% of lowered ops + placed barriers into barrier-closed / CW-seamed
     placed windows and dual-sector `surface_cw_partition` idle epochs.
  5. Schedule: list-schedule placed windows respecting wire/commutation DAG precedences,
     `1 + Delta_lat` feed-forward edges, barrier ancilla concurrency, and magic buffers.

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

import bisect
from contextlib import contextmanager
from contextvars import ContextVar
from fractions import Fraction
import hashlib
from pathlib import Path
from typing import Any

from ftqc.provenance import parse_strict_json, reject_floats

from ftqc_uncompute.qasm_dag import parse_qasm3_dag_ops

from .aft_factories import certify_aft_factory
from .circuits import build_aft_surface_circuit, build_placement_b_knill_circuit
from .correlated_cert import certify_rule_pb_cluster, certify_surface_cw_periodic_bound
from .lop_projector import extract_lop_matching_graph
from .placed_schema import (
    ENGINE_PLACED,
    LOWERING_TEMPLATES,
    MAX_COND_BITS_PER_WINDOW,
    NON_CLIFFORD_KINDS,
    expand_lowering_template,
)


def _ceil_div(num: int, den: int) -> int:
    return (num + den - 1) // den


def _rat_str(val: Fraction) -> str:
    return f"{val.numerator}/{val.denominator}"

_STAGE4A_STATE: ContextVar[dict[str, Any] | None] = ContextVar("aft_stage4a_table_state", default=None)


@contextmanager
def stage4a_table_scope(
    tables_path: str | Path | None,
    *,
    fail_closed: bool = False,
    expect_git_sha: str | None = None,
):
    """Bind precomputed Stage 4A exact tables (`stage4a_tables.json`) for fast placed compilation/audit."""
    if tables_path is None:
        yield None
        return
    raw_text = Path(tables_path).read_text(encoding="utf-8")
    tables = parse_strict_json(raw_text)
    reject_floats(tables, "stage4a_tables")
    if expect_git_sha is not None and str(tables.get("bootloops_git_sha", "")) != str(expect_git_sha):
        raise ValueError(
            f"AFT-STAGE4A-SHA-MISMATCH: expected {expect_git_sha!r}, got {tables.get('bootloops_git_sha')!r}"
        )
    from . import correlated_cert as _cc

    prev_cw = dict(_cc._CW_PERIODIC_CACHE)
    for tkey, rec in tables.get("cw", {}).items():
        parts = str(tkey).split("|")
        if len(parts) != 4:
            continue
        d_s, p_s, nm_s, sec_s = parts
        ck = (int(d_s), p_s, nm_s, sec_s)
        if bool(rec.get("certified")):
            _cc._CW_PERIODIC_CACHE[ck] = {
                "certified": True,
                "per_d_slab": Fraction(str(rec["per_d_slab"])),
                "d_circ": int(rec["d_circ"]),
                "physical_qubits_per_block": int(rec["physical_qubits_per_block"]),
                "rho_glob": Fraction(str(rec["rho_glob"])),
                "sector": sec_s,
            }
        else:
            _cc._CW_PERIODIC_CACHE[ck] = {
                "certified": False,
                "bound": Fraction(1, 1),
                "d_circ": 0,
                "physical_qubits_per_block": int(rec.get("physical_qubits_per_block", 2 * int(d_s) * int(d_s) - 1)),
                "rho_glob": Fraction(1, 1),
            }
    tok = _STAGE4A_STATE.set({"tables": tables, "fail_closed": bool(fail_closed)})
    try:
        yield tables
    finally:
        _STAGE4A_STATE.reset(tok)
        _cc._CW_PERIODIC_CACHE.clear()
        _cc._CW_PERIODIC_CACHE.update(prev_cw)


def _stage4a_active() -> dict[str, Any] | None:
    return _STAGE4A_STATE.get()


def _stage4a_norm_p(p_str: str) -> str:
    pf = Fraction(p_str)
    return f"{pf.numerator}/{pf.denominator}"


def stage4a_lookup_lop(
    *, d: int, support: int, r_se: int, p_str: str, noise_model: str, sector: str, has_h: bool
) -> dict[str, Any] | None:
    st = _STAGE4A_STATE.get()
    if st is None:
        return None
    sup = max(1, int(support))
    tkey = f"{int(d)}|{sup}|{int(r_se)}|{_stage4a_norm_p(p_str)}|{noise_model}|{sector}|{int(bool(has_h))}"
    rec = st["tables"].get("lop", {}).get(tkey)
    if rec is None:
        if st["fail_closed"]:
            raise ValueError(f"AFT-STAGE4A-CACHE-MISS: lop {tkey!r}")
        return None
    return {
        "d_circ": int(rec["d_circ"]),
        "ler_exact": Fraction(str(rec["ler_exact"])),
        "window_ticks": int(rec["window_ticks"]),
        "physical_qubits_per_block": int(rec["physical_qubits_per_block"]),
        "max_active_support": int(rec["max_active_support"]),
    }


def stage4a_lookup_knill(*, d: int, b_rounds: int, p_str: str, noise_model: str) -> dict[str, Any] | None:
    st = _STAGE4A_STATE.get()
    if st is None:
        return None
    tkey = f"{int(d)}|{int(b_rounds)}|{_stage4a_norm_p(p_str)}|{noise_model}"
    rec = st["tables"].get("knill", {}).get(tkey)
    if rec is None:
        if st["fail_closed"]:
            raise ValueError(f"AFT-STAGE4A-CACHE-MISS: knill {tkey!r}")
        return None
    return {
        "knill_err": Fraction(str(rec["knill_err"])),
        "knill_ticks": int(rec["knill_ticks"]),
        "d_circ": int(rec["d_circ"]),
        "physical_qubits_per_block": int(rec["physical_qubits_per_block"]),
    }


def stage4a_lookup_cw(*, d: int, total_rounds: int, p_str: str, noise_model: str, sector: str) -> dict[str, Any] | None:
    st = _STAGE4A_STATE.get()
    if st is None or int(total_rounds) <= 3 * int(d):
        return None
    sec_u = str(sector).upper()
    tkey = f"{int(d)}|{_stage4a_norm_p(p_str)}|{noise_model}|{sec_u}"
    rec = st["tables"].get("cw", {}).get(tkey)
    if rec is None:
        if st["fail_closed"]:
            raise ValueError(f"AFT-STAGE4A-CACHE-MISS: cw {tkey!r}")
        return None
    if not bool(rec.get("certified")):
        return {
            "certified": False,
            "bound": Fraction(1, 1),
            "d_circ": 0,
            "physical_qubits_per_block": int(rec.get("physical_qubits_per_block", 2 * int(d) * int(d) - 1)),
            "rho_glob": Fraction(1, 1),
        }
    n_slabs = (int(total_rounds) + int(d) - 1) // int(d)
    return {
        "certified": True,
        "bound": min(Fraction(1, 1), n_slabs * Fraction(str(rec["per_d_slab"]))),
        "d_circ": int(rec["d_circ"]),
        "physical_qubits_per_block": int(rec["physical_qubits_per_block"]),
        "rho_glob": Fraction(str(rec["rho_glob"])),
        "sector": sec_u,
    }


def stage4a_lookup_rule_pb(*, d: int, r_se: int, p_str: str, noise_model: str) -> dict[str, Any] | None:
    st = _STAGE4A_STATE.get()
    if st is None:
        return None
    tkey = f"{int(d)}|{int(r_se)}|{_stage4a_norm_p(p_str)}|{noise_model}"
    rec = st["tables"].get("rule_pb", {}).get(tkey)
    if rec is None:
        if st["fail_closed"]:
            raise ValueError(f"AFT-STAGE4A-CACHE-MISS: rule_pb {tkey!r}")
        return None
    return {
        "ler_hi_exact": str(rec["ler_hi_exact"]),
        "physical_qubits_per_block": int(rec["physical_qubits_per_block"]),
    }


def stage4a_lookup_factory(fcfg: dict[str, Any]) -> dict[str, Any] | None:
    st = _STAGE4A_STATE.get()
    if st is None:
        return None
    if fcfg.get("noise_rates") is not None or fcfg.get("peierls_options") is not None or fcfg.get("seed_budget") is not None:
        return None
    scheme = str(fcfg.get("scheme", ""))
    p_str = _stage4a_norm_p(str(fcfg.get("physical_p", "")))
    nm = str(fcfg.get("noise_model", "IID-Dep"))
    cand_keys: list[str] = []
    if scheme == "surface-ccz":
        d0 = int(fcfg.get("d0", 3))
        if d0 not in (3, 5, 7):
            return None
        d1 = int(fcfg.get("d1", 15))
        d2 = int(fcfg.get("d2", 19))
        cand_keys.append(f"surface-ccz|{d0}|{d1}|{d2}|{p_str}|{nm}")
        if d0 == 3:
            cand_keys.append(f"surface-ccz|{d1}|{d2}|{p_str}|{nm}")
    else:
        r_se = int(fcfg.get("r_se", 1))
        if r_se != 1 or not bool(fcfg.get("dedicated_outputs", True)):
            return None
        if "stage1_catalog" in fcfg or "stage2_catalog" in fcfg:
            return None
        pl = int(bool(fcfg.get("placed_internal_support", True)))
        sm = fcfg.get("factory_barrier_s_max")
        sm_s = "none" if sm is None else str(sm)
        if scheme in ("aft-8-to-ccz", "aft-15-to-1"):
            df = int(fcfg.get("d_fac", 5))
            cand_keys.append(f"{scheme}|{df}|{r_se}|{p_str}|{pl}|{sm_s}|{nm}")
        elif scheme in ("aft-two-stage-ccz", "aft-two-stage-t", "aft-15-to-1-to-ccz", "aft-15-to-1->8-to-ccz", "aft-two-stage"):
            d1 = int(fcfg.get("d1", fcfg.get("d_fac", 5)))
            d2 = int(fcfg.get("d2", d1 + 2))
            k_s1 = int(fcfg.get("stage1_retry_cap", 4))
            cand_keys.append(f"{scheme}|{d1}|{d2}|{r_se}|{p_str}|{pl}|{sm_s}|k{k_s1}|{nm}")
            if k_s1 == 4:
                cand_keys.append(f"{scheme}|{d1}|{d2}|{r_se}|{p_str}|{pl}|{sm_s}|{nm}")
        else:
            return None
    fac_tbl = st["tables"].get("factory", {})
    tkey = cand_keys[0]
    rec = None
    for ck_f in cand_keys:
        if ck_f in fac_tbl:
            tkey = ck_f
            rec = fac_tbl[ck_f]
            break
    if rec is None:
        if st["fail_closed"]:
            raise ValueError(f"AFT-STAGE4A-CACHE-MISS: factory {cand_keys[0]!r}")
        return None
    if not bool(rec.get("certified")):
        raise ValueError(str(rec.get("error") or f"Factory {tkey!r} failed certification"))
    return {"certified": True, "result": dict(rec["result"])}



_LOWER_CACHE: dict[tuple[str, str], tuple[int, int, list[dict[str, Any]], dict[int, list[int]], int]] = {}
_BARRIER_CACHE: dict[tuple[str, str, int, bool], tuple[dict[int, set[int]], set[int]]] = {}
_REQ_SUP_CACHE: dict[tuple[Any, ...], dict[str, int]] = {}


def _lower_qasm3(
    qasm3: str,
    template_name: str,
) -> tuple[int, int, list[dict[str, Any]], dict[int, list[int]], int]:
    """Lower QASM3 ops into explicit Clifford + measurement + conditional fix-up sequence."""
    ck = (hashlib.sha256(qasm3.encode("utf-8")).hexdigest(), template_name)
    cached = _LOWER_CACHE.get(ck)
    if cached is not None:
        return cached
    parsed = parse_qasm3_dag_ops(qasm3)
    width = int(parsed["width"])
    qops = parsed["ops"]
    lowered: list[dict[str, Any]] = []
    parent_to_lowered: dict[int, list[int]] = {}
    next_patch = width
    nc_count = 0

    for qidx, qop in enumerate(qops):
        kind = str(qop["kind"])
        qs = tuple(int(x) for x in qop["qubits"])
        if kind in NON_CLIFFORD_KINDS:
            nc_count += 1
            eff_tmpl = template_name
            if kind in ("t", "tdg") and template_name in ("ccz_teleport", "jones_4t"):
                eff_tmpl = "t_teleport"
            elif kind == "cswap" and template_name in ("ccz_teleport", "jones_4t"):
                eff_tmpl = "cswap_gadget"
            sub_ops, n_p = expand_lowering_template(qidx, kind, qs, eff_tmpl, next_patch)
            next_patch += n_p
            idxs: list[int] = []
            for sop in sub_ops:
                g_idx = len(lowered)
                sop["idx"] = g_idx
                lowered.append(sop)
                idxs.append(g_idx)
            parent_to_lowered[qidx] = idxs
        else:
            conds = list(qop.get("conds", []))
            cond_bit = conds[0] if conds else None
            cond_neg = bool(qop.get("cond_neg", False))
            bits = list(qop.get("bits", []))
            meas_bit = bits[0] if bits else None
            g_idx = len(lowered)
            parent_to_lowered[qidx] = [g_idx]
            lowered.append({
                "idx": g_idx,
                "lowered_id": f"q_{qidx}",
                "parent_qasm_idx": qidx,
                "parent_nc_kind": None,
                "kind": kind,
                "qubits": qs,
                "cond_bit": cond_bit,
                "cond_neg": cond_neg,
                "meas_bit": meas_bit,
                "is_nc_part": False,
                "is_magic_state_wire": tuple(False for _ in qs),
            })

    res = (width, next_patch, lowered, parent_to_lowered, nc_count)
    if len(_LOWER_CACHE) >= 64:
        _LOWER_CACHE.pop(next(iter(_LOWER_CACHE)))
    _LOWER_CACHE[ck] = res
    return res


def _conj_back(state: dict[int, str], kind: str, qs: tuple[int, ...]) -> tuple[dict[int, str], bool, bool]:
    n_qs = len(qs)
    if n_qs == 1:
        if qs[0] not in state:
            return dict(state), False, False
    elif n_qs == 2:
        if qs[0] not in state and qs[1] not in state:
            return dict(state), False, False
    elif not any(q in state for q in qs):
        return dict(state), False, False
    st = dict(state)

    def _xor(w: int, ax: str) -> None:
        cur = st.get(w)
        if cur is None:
            st[w] = ax
        elif cur == ax:
            del st[w]
        elif cur == "Y":
            st[w] = "Z" if ax == "X" else "X"
        else:
            st[w] = "Y"

    non_css = "Y" in st.values()
    mixed_cx = False
    if kind in ("x", "z", "y", "id"):
        return st, non_css, False
    if kind == "h":
        q = qs[0]
        if st.get(q) == "X":
            st[q] = "Z"
        elif st.get(q) == "Z":
            st[q] = "X"
        return st, non_css, False
    if kind in ("s", "sdg"):
        q = qs[0]
        if st.get(q) in ("X", "Y"):
            st[q] = "Y" if st[q] == "X" else "X"
            non_css = True
        return st, non_css, False
    if kind == "swap":
        a, b = qs
        pa, pb = st.pop(a, None), st.pop(b, None)
        if pa is not None:
            st[b] = pa
        if pb is not None:
            st[a] = pb
        return st, non_css, False
    if kind == "cx":
        c, t = qs
        pc, pt = st.get(c), st.get(t)
        ap = {v for v in (pc, pt) if v is not None}
        if len(ap) > 1 or "Y" in ap:
            mixed_cx = True
        if pc in ("X", "Y"):
            _xor(t, "X")
        if pt in ("Z", "Y"):
            _xor(c, "Z")
        non_css = non_css or any(v == "Y" for v in st.values())
        return st, non_css, mixed_cx
    if kind == "cz":
        a, b = qs
        pa, pb = st.get(a), st.get(b)
        if pa in ("X", "Y"):
            _xor(b, "Z")
        if pb in ("X", "Y"):
            _xor(a, "Z")
        non_css = non_css or any(v == "Y" for v in st.values())
        return st, non_css, False
    raise ValueError(f"Unsupported op {kind!r} in pullback")


def _find_barrier_cuts(
    width: int,
    lowered: list[dict[str, Any]],
    s_max: int,
    *,
    per_gate_barriers: bool = False,
) -> tuple[dict[int, set[int]], set[int]]:
    """Insert Knill barrier cuts after lowered ops so every segment has |S| <= s_max, pure CSS, and k_cond <= 4.

    Returns `(barriers_after_op: {op_idx: set(wires)}, rule_pb_ops: set(op_idx))`.
    """
    n_low = len(lowered)
    barriers_after: dict[int, set[int]] = {}
    rule_pb_ops: set[int] = set()

    if per_gate_barriers:
        # Baseline mode: place barriers after every 2q Clifford or H/S/CZ gate on its data wires (|S| <= 2)
        for i, lop in enumerate(lowered):
            k = lop["kind"]
            if k in ("cx", "cz", "h", "s", "sdg"):
                data_ws = {q for q, ism in zip(lop["qubits"], lop["is_magic_state_wire"]) if not ism and q < width}
                if data_ws:
                    barriers_after.setdefault(i, set()).update(data_ws)
                if k in ("s", "sdg"):
                    rule_pb_ops.add(i)
        return barriers_after, rule_pb_ops

    wire_ops: dict[int, list[int]] = {}
    for i, lop in enumerate(lowered):
        for q in lop["qubits"]:
            wire_ops.setdefault(int(q), []).append(i)

    # Iteratively trace observables backward and place cuts greedily until zero violations remain
    starts: list[tuple[int, int, str]] = [(n_low, q, "Z") for q in range(width)]
    for i, lop in enumerate(lowered):
        if lop["kind"] == "measure":
            starts.append((i, int(lop["qubits"][0]), "Z"))

    for _pass in range(64):
        changed = False
        # Precompute last barrier op index on each wire <= idx
        # Map wire -> sorted list of barrier_after_op indices
        bar_list: dict[int, list[int]] = {}
        for b_op, ws in barriers_after.items():
            for w in ws:
                bar_list.setdefault(w, []).append(b_op)
        for w in bar_list:
            bar_list[w].sort()

        for st_idx, st_w, st_ax in starts:
            # Each frontier state: (cur_idx, state_dict, last_touched_idx_per_wire, cond_map)
            stack: list[tuple[int, dict[int, str], dict[int, int], dict[str, int]]] = [
                (st_idx, {st_w: st_ax}, {st_w: st_idx}, {})
            ]
            while stack:
                cur_idx, st, ltouch, cmap = stack.pop()
                if not st:
                    continue
                nxt_idx = -1
                for qw in st:
                    lst = wire_ops.get(qw)
                    if not lst:
                        continue
                    pos = bisect.bisect_left(lst, cur_idx) - 1
                    if pos >= 0 and lst[pos] > nxt_idx:
                        nxt_idx = lst[pos]
                if nxt_idx < 0:
                    continue

                # Cut any wire in `st` that has a barrier strictly in [nxt_idx, ltouch[qw])
                new_st: dict[int, str] = {}
                new_lt: dict[int, int] = {}
                for qw, axw in st.items():
                    bl = bar_list.get(qw)
                    if bl:
                        pos_b = bisect.bisect_left(bl, nxt_idx)
                        if pos_b < len(bl) and bl[pos_b] < ltouch[qw]:
                            continue
                    new_st[qw] = axw
                    new_lt[qw] = ltouch[qw]
                if not new_st:
                    continue

                lop = lowered[nxt_idx]
                qs = lop["qubits"]
                n_qs = len(qs)
                if n_qs == 1:
                    if qs[0] not in new_st:
                        stack.append((nxt_idx, new_st, new_lt, cmap))
                        continue
                elif n_qs == 2:
                    if qs[0] not in new_st and qs[1] not in new_st:
                        stack.append((nxt_idx, new_st, new_lt, cmap))
                        continue
                elif not any(q in new_st for q in qs):
                    stack.append((nxt_idx, new_st, new_lt, cmap))
                    continue

                k = lop["kind"]
                if k in ("measure", "reset"):
                    q0 = int(qs[0])
                    new_st.pop(q0, None)
                    new_lt.pop(q0, None)
                    if new_st:
                        stack.append((nxt_idx, new_st, new_lt, cmap))
                    continue

                if k in ("s", "sdg"):
                    # S/SDG cannot be pure CSS on X; wrap in Rule P-B and barrier before/after
                    rule_pb_ops.add(nxt_idx)
                    q0 = int(qs[0])
                    if q0 < width and q0 not in barriers_after.get(nxt_idx, ()):
                        barriers_after.setdefault(nxt_idx, set()).add(q0)
                        bar_list.setdefault(q0, [])
                        bisect.insort(bar_list[q0], nxt_idx)
                        changed = True
                    continue

                cb = lop["cond_bit"]
                if cb is not None and cb not in cmap and len(cmap) >= MAX_COND_BITS_PER_WINDOW:
                    cut_ws = {q for q in new_st if q < width}
                    if not cut_ws:
                        cut_ws = {q for q in qs if q < width}
                    existing_cuts = barriers_after.get(nxt_idx, ())
                    new_cuts = {cw for cw in cut_ws if cw not in existing_cuts}
                    if new_cuts:
                        barriers_after.setdefault(nxt_idx, set()).update(new_cuts)
                        for cw in new_cuts:
                            bar_list.setdefault(cw, [])
                            bisect.insort(bar_list[cw], nxt_idx)
                        changed = True
                    continue

                # Evaluate pullback across op nxt_idx
                branches = [False, True] if (cb is not None and cb not in cmap) else (
                    [(cmap[cb] == 0) if lop["cond_neg"] else (cmap[cb] == 1)] if cb is not None else [True]
                )
                need_cut = False
                for bval in branches:
                    ncmap = dict(cmap)
                    if cb is not None and cb not in ncmap:
                        ncmap[cb] = (0 if bval else 1) if lop["cond_neg"] else (1 if bval else 0)
                    if not bval:
                        stack.append((nxt_idx, dict(new_st), dict(new_lt), ncmap))
                        continue
                    aft_st, non_css_y, mixed_cx = _conj_back(new_st, k, qs)
                    if non_css_y or mixed_cx or len(aft_st) > s_max or len(new_st) > s_max:
                        need_cut = True
                        break
                    nlt = dict(new_lt)
                    for qw in aft_st:
                        if qw not in nlt or qw in qs:
                            nlt[qw] = nxt_idx
                    stack.append((nxt_idx, aft_st, nlt, ncmap))

                if need_cut:
                    # Cut active data wire(s) at `nxt_idx` so support drops or sector conflict breaks
                    cut_ws = {q for q in qs if q in new_st and q < width}
                    if not cut_ws:
                        cut_ws = {q for q in new_st if q < width}
                    if not cut_ws:
                        cut_ws = {q for q in qs if q < width}
                    existing_cuts = barriers_after.get(nxt_idx, ())
                    new_cuts = {cw for cw in cut_ws if cw not in existing_cuts}
                    if new_cuts:
                        barriers_after.setdefault(nxt_idx, set()).update(new_cuts)
                        for cw in new_cuts:
                            bar_list.setdefault(cw, [])
                            bisect.insort(bar_list[cw], nxt_idx)
                        changed = True
        if not changed:
            break
    else:
        raise RuntimeError(f"AFT-BARRIER-CONVERGENCE: _find_barrier_cuts failed to converge in 64 passes (s_max={s_max})")

    return barriers_after, rule_pb_ops


def _certify_lop_window_cached(
    cache: dict[tuple[Any, ...], dict[str, Any]],
    *,
    d: int,
    support: int,
    r_se: int,
    p_str: str,
    noise_model: str,
    sector: str,
    has_h: bool = False,
) -> dict[str, Any]:
    """Certify a canonical `support`-block LOP window (`1` or `2` blocks -> `cx2`/`h_cx2`/`mem1`; `>2` -> balanced tree)."""
    sup = max(1, support)
    ck = (d, sup, r_se, p_str, noise_model, sector, has_h)
    if ck in cache:
        return cache[ck]
    s4a_lop = stage4a_lookup_lop(
        d=d, support=sup, r_se=r_se, p_str=p_str, noise_model=noise_model, sector=sector, has_h=has_h
    )
    if s4a_lop is not None:
        cache[ck] = s4a_lop
        return s4a_lop

    p_frac = Fraction(p_str)
    ax = "X" if sector == "X" else "Z"
    if sup == 1:
        ops: list[tuple[Any, ...]] = [("H", 0), ("SE", r_se)] if has_h else [("SE", r_se)]
        preps = ["Z" if (has_h and ax == "X") else ("X" if has_h else ax)]
        sp = build_aft_surface_circuit(d, 1, preps, ops, [ax], [(0, ax)], name=f"placed_s1_d{d}_r{r_se}_{ax.lower()}")
    elif sup == 2:
        cx_pair = ("CX", 1, 0) if ax == "X" else ("CX", 0, 1)
        ops = [("SE", r_se), ("H", 0), ("SE", r_se), cx_pair, ("SE", r_se)] if has_h else [("SE", r_se), cx_pair, ("SE", r_se)]
        preps = ["X" if (has_h and ax == "Z") else ("Z" if has_h else ax), ax]
        sp = build_aft_surface_circuit(d, 2, preps, ops, [ax, ax], [(1, ax)], name=f"placed_s2_d{d}_r{r_se}_{ax.lower()}")
    else:
        ops = [("SE", r_se)]
        if has_h:
            ops.extend([("H", 0), ("SE", r_se)])
        active = list(range(sup))
        while len(active) > 1:
            nxt = []
            for i in range(0, len(active) - 1, 2):
                if ax == "X":
                    ops.append(("CX", active[i + 1], active[i]))
                else:
                    ops.append(("CX", active[i], active[i + 1]))
                nxt.append(active[i + 1])
            if len(active) % 2 == 1:
                nxt.append(active[-1])
            ops.append(("SE", r_se))
            active = nxt
        preps = [ax] * sup
        if has_h:
            preps[0] = "X" if ax == "Z" else "Z"
        sp = build_aft_surface_circuit(d, sup, preps, ops, [ax] * sup, [(sup - 1, ax)], name=f"placed_s{sup}_d{d}_r{r_se}_{ax.lower()}")

    res = extract_lop_matching_graph(sp, p_frac, noise_model=noise_model)
    max_sup = int(res["max_active_support"])
    if max_sup != sup:
        raise ValueError(f"AFT-LOP-SUPPORT-UNDERCOUNT: expected support {sup} on sector={ax}, got {max_sup}")
    out = {
        "d_circ": int(res["d_circ"]),
        "ler_exact": Fraction(res["ler_hi"]),
        "window_ticks": int(res["ticks"]),
        "physical_qubits_per_block": int(sp["stride"]),
        "max_active_support": max_sup,
    }
    cache[ck] = out
    return out


def compile_placed_aft_spec(
    bench_data: dict[str, Any],
    *,
    track: str = "aft_placed_direct_ccz",
    d: int = 7,
    r_se: int = 1,
    s_max: int = 4,
    p_str: str = "1/10000",
    noise_model: str = "IID-Dep",
    delta_lat: int = 0,
    tau_op: int = 7,
    target_eps: str = "1/1000000",
    b_rounds: int | None = None,
    factory_cfg: dict[str, Any] | None = None,
    knill_conc_cap: int = 4,
    retry_cap: int | None = None,
    per_gate_barriers: bool = False,
    cert_cache: dict[tuple[Any, ...], dict[str, Any]] | None = None,
) -> dict[str, Any]:
    """Compile and list-schedule a QASM3 benchmark into a strictly verified `aft-correlated-cert-2` spec."""
    qasm3 = str(bench_data["qasm3"])
    bid = str(bench_data.get("benchmark_id", bench_data.get("name", "bench")))
    p_frac = Fraction(p_str)
    br = d if b_rounds is None else int(b_rounds)
    if br < d:
        raise ValueError(f"AFT-UNPAID-WINDOW-CUT: b_rounds={br} < d={d}")

    if track in ("aft_placed_direct_ccz", "all2all_dround_ccz"):
        tmpl_name = "ccz_teleport"
        fac_default = {"scheme": "aft-8-to-ccz", "d_fac": max(5, d), "r_se": 1, "placed_internal_support": True, "factory_barrier_s_max": 4}
        res_kind = "ccz"
        magic_mult = 1
        ws_blocks = 0
    elif track in ("aft_placed_jones_4t", "all2all_dround_jones_4t"):
        tmpl_name = "jones_4t"
        fac_default = {"scheme": "aft-15-to-1", "d_fac": max(5, d), "r_se": 1, "placed_internal_support": True, "factory_barrier_s_max": 4}
        res_kind = "t"
        magic_mult = 4
        ws_blocks = 4
    elif track == "aft_placed_surface_ccz":
        tmpl_name = "ccz_teleport"
        fac_default = {"scheme": "surface-ccz", "d0": 3, "d1": max(5, d), "d2": max(5, d)}
        res_kind = "ccz"
        magic_mult = 1
        ws_blocks = 0
    else:
        raise ValueError(f"Unknown placed track {track!r}")

    qasm_sha = hashlib.sha256(qasm3.encode("utf-8")).hexdigest()
    width, total_wires, lowered, parent_to_lowered, nc_count = _lower_qasm3(qasm3, tmpl_name)
    bck = (qasm_sha, tmpl_name, int(s_max), bool(per_gate_barriers))
    b_cached = _BARRIER_CACHE.get(bck)
    if b_cached is not None:
        barriers_after, rule_pb_ops = b_cached
    else:
        barriers_after, rule_pb_ops = _find_barrier_cuts(width, lowered, s_max, per_gate_barriers=per_gate_barriers)
        if len(_BARRIER_CACHE) >= 64:
            _BARRIER_CACHE.pop(next(iter(_BARRIER_CACHE)))
        _BARRIER_CACHE[bck] = (barriers_after, rule_pb_ops)

    cache = {} if cert_cache is None else cert_cache
    blk_phys = 2 * d * d - 1

    # Certify Knill barrier unit (Z + X)
    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    mgf = "bernoulli" if noise_model == "IID-Dep" else "legacy"
    knill_ck = ("knill_barrier", d, br, p_str, noise_model)
    if knill_ck in cache:
        knill_err = Fraction(cache[knill_ck]["knill_err"])
        knill_ticks = int(cache[knill_ck]["knill_ticks"])
    elif (s4a_kn := stage4a_lookup_knill(d=d, b_rounds=br, p_str=p_str, noise_model=noise_model)) is not None:
        knill_err = Fraction(s4a_kn["knill_err"])
        knill_ticks = int(s4a_kn["knill_ticks"])
        cache[knill_ck] = {"knill_err": knill_err, "knill_ticks": knill_ticks}
    else:
        knill_err = Fraction(0, 1)
        knill_ticks = 0
        for sk in ("Z", "X"):
            kc, km = build_placement_b_knill_circuit(d, sector=sk, b_rounds=br, split_detectors=True, with_spectator_idles=True)
            knill_ticks = max(knill_ticks, int(km["ticks"]))
            if p_frac > 0:
                mgk = extract_matching_graph_from_circuit(kc, p_str, sector=sk, noise=dec_noise)
                mpk = certify_matching_peierls(mgk, mgf_mode=mgf)
                knill_err += Fraction(mpk["ler_hi_exact"])
        cache[knill_ck] = {"knill_err": knill_err, "knill_ticks": knill_ticks}

    # Factory certification
    fcfg = dict(fac_default if factory_cfg is None else factory_cfg)
    fcfg["physical_p"] = p_str
    fcfg["noise_model"] = noise_model
    is_surf_fac = str(fcfg.get("scheme", "")).startswith("surface")
    if is_surf_fac:
        from ftqc_compose.surface_magic_factory import certify_surface_ccz_factory

        fac_ck = ("surface_factory", tuple(sorted((k, repr(v)) for k, v in fcfg.items())), dec_noise)
        if fac_ck not in cache:
            s4a_f = stage4a_lookup_factory(fcfg)
            if s4a_f is not None:
                cache[fac_ck] = dict(s4a_f["result"])
            else:
                cache[fac_ck] = certify_surface_ccz_factory({**fcfg, "physical_p": p_str, "noise": dec_noise})
        sres = cache[fac_ck]
        u_q = int(sres["unit_qubits"])
        u_rounds = int(sres["unit_ticks"])
        u_t = 6 * u_rounds
        out_per = int(sres.get("outputs_per_batch", 1))
        p_acc_fac = Fraction(str(sres["accept_prob_lower_exact"]))
        batch_corr = False
    else:
        fcfg["placed_internal_support"] = True
        fac_ck = ("aft_factory", tuple(sorted((k, repr(v)) for k, v in fcfg.items())))
        if fac_ck not in cache:
            s4a_f = stage4a_lookup_factory(fcfg)
            cache[fac_ck] = s4a_f if s4a_f is not None else certify_aft_factory(fcfg)
        frec = cache[fac_ck]["result"]
        u_q = int(frec["unit_qubits"])
        u_t = int(frec["unit_ticks"])
        out_per = int(frec["outputs_per_batch"])
        p_acc_fac = Fraction(frec["accept_prob_lower_exact"])
        batch_corr = True

    magic_need = max(1, magic_mult * nc_count)
    n_batches = _ceil_div(magic_need, out_per)
    if retry_cap is None:
        tgt_f = Fraction(target_eps)
        p_rej = Fraction(1, 1) - p_acc_fac
        r_chosen = 4
        if p_rej > 0:
            while r_chosen < 24 and n_batches * (p_rej ** r_chosen) * 10 >= tgt_f:
                r_chosen += 1
        retry_cap = r_chosen
    else:
        retry_cap = max(1, int(retry_cap))
    # Keep <= 16 sequential waves of parallel factory banks so each wave satisfies q_span >= d_w * retry_cap * u_q
    n_fac_banks = max(1, min(n_batches, max(4, _ceil_div(n_batches, 16))))
    n_waves = _ceil_div(n_batches, n_fac_banks)
    fac_q = n_fac_banks * retry_cap * u_q
    t_warmup = n_waves * u_t

    # List-schedule every lowered op + placed barrier starting at t_warmup
    # Track wire availability time, measurement completion times, and barrier concurrency slots
    wire_avail: dict[int, int] = {w: t_warmup for w in range(total_wires)}
    meas_done_t: dict[str, int] = {}
    placed_windows: list[dict[str, Any]] = []
    bar_starts: list[int] = []
    bar_ends: list[int] = []
    knill_anc_res = max(1, knill_conc_cap) * 2 * blk_phys

    def _schedule_barrier(wire: int, earliest_t: int, b_id: str) -> int:
        # Respect barrier concurrency cap `knill_conc_cap` (exact O(log B) via fixed knill_ticks)
        t_cand = max(earliest_t, wire_avail.get(wire, t_warmup))
        while True:
            idx_e = bisect.bisect_right(bar_ends, t_cand)
            conc = bisect.bisect_left(bar_starts, t_cand + knill_ticks) - idx_e
            if conc < knill_conc_cap:
                break
            t_cand = bar_ends[idx_e]
        t_end = t_cand + knill_ticks
        bisect.insort(bar_starts, t_cand)
        bisect.insort(bar_ends, t_end)
        wire_avail[wire] = t_end
        placed_windows.append({
            "id": b_id,
            "kind": "surface_knill_barrier",
            "is_barrier": True,
            "blocks": [wire],
            "t_start": t_cand,
            "t_end": t_end,
            "window_ticks": knill_ticks,
            "b_rounds": br,
            "distance": d,
            "ancilla_qubits": 2 * blk_phys,
            "unit_upper": _rat_str(knill_err),
        })
        return t_end

    # Track active op windows (1 window per lowered op or small NC gadget group) and compute true local support
    # Note: to bind each op cleanly and avoid overlapping windows on shared blocks, schedule op-by-op on the DAG,
    # assigning `window_ticks` = 6*r_se + 1 (Clifford SE step, >= 7 ticks, or 15 if r_se=1 standalone; 1 for meas;
    # 0-tick Pauli/reset promoted to 1 tick if standalone; and Rule P-B for S/SDG).
    # Furthermore, group consecutive sub-ops of an NC gadget or assign individual gate windows whose durations respect
    # `tau_op` floor across the NC gadget!
    nc_first_t: dict[int, int] = {}
    nc_last_t: dict[int, int] = {}
    parent_data_qubits: dict[int, set[int]] = {
        pq: {
            int(q)
            for idx in idxs
            for q in lowered[idx]["qubits"]
            if int(q) < width
        }
        for pq, idxs in parent_to_lowered.items()
        if idxs and lowered[idxs[0]]["is_nc_part"]
    }
    qasm_meas_order: list[str] = []
    qasm_cond_fix: dict[str, int] = {}
    magic_buffers: list[dict[str, Any]] = []
    # Magic patches delivered at `t_warmup` (if magic_need > 0); buffer interval = [t_warmup, t_use)
    patch_first_use: dict[int, int] = {}

    step_cliff_ticks = 6 * r_se + 1
    win_seq = 0
    bar_seq = 0

    for i, lop in enumerate(lowered):
        k = lop["kind"]
        qs = [int(q) for q in lop["qubits"]]
        t0 = max((wire_avail.get(q, t_warmup) for q in qs), default=t_warmup)
        if lop["is_nc_part"]:
            pq = int(lop["parent_qasm_idx"])
            if i == parent_to_lowered[pq][0]:
                pdqs = parent_data_qubits.get(pq, ())
                nc_start = max([t0] + [wire_avail.get(q, t_warmup) for q in pdqs])
                t0 = nc_start
                nc_first_t[pq] = nc_start
                for dq in pdqs:
                    if wire_avail.get(dq, t_warmup) < nc_start:
                        wire_avail[dq] = nc_start
        cb = lop["cond_bit"]
        if cb is not None and str(cb) in meas_done_t:
            cb_s = str(cb)
            tm = meas_done_t[cb_s]
            tf_min = tm + 1 + delta_lat
            if tf_min > t0:
                t0 = tf_min
            if not lop["is_nc_part"]:
                t_fix_val = max(t0, tf_min)
                if cb_s not in qasm_cond_fix or t_fix_val < qasm_cond_fix[cb_s]:
                    qasm_cond_fix[cb_s] = t_fix_val

        if k in ("x", "y", "z", "id", "reset"):
            wtk = 1
            wkind = "surface_lop"
            has_h = False
        elif k == "measure":
            wtk = 1
            wkind = "surface_lop"
            has_h = False
        elif k in ("s", "sdg"):
            wtk = 6 * r_se + 1
            wkind = "qldpc_cluster"
            has_h = False
        elif k == "h":
            wtk = step_cliff_ticks
            wkind = "surface_lop"
            has_h = True
        else:
            wtk = step_cliff_ticks
            wkind = "surface_lop"
            has_h = False

        # Ensure NC gadget spans at least tau_op across all its data wires
        if lop["is_nc_part"]:
            pq = int(lop["parent_qasm_idx"])
            if pq not in nc_first_t:
                nc_first_t[pq] = t0
            if i == parent_to_lowered[pq][-1]:
                pdqs = parent_data_qubits.get(pq, ())
                nc_end = max([t0 + wtk, nc_first_t[pq] + tau_op] + [wire_avail.get(q, t_warmup) for q in pdqs])
                wtk = nc_end - t0

        t1 = t0 + wtk
        for q in qs:
            wire_avail[q] = t1
            if q >= width and q not in patch_first_use:
                patch_first_use[q] = t0
        if k == "measure" and lop["meas_bit"] is not None:
            mb_s = str(lop["meas_bit"])
            meas_done_t[mb_s] = t1
            if not lop["is_nc_part"] and mb_s not in qasm_meas_order:
                qasm_meas_order.append(mb_s)
        if lop["is_nc_part"]:
            pq = int(lop["parent_qasm_idx"])
            nc_last_t[pq] = t1
            if i == parent_to_lowered[pq][-1]:
                for dq in parent_data_qubits.get(pq, ()):
                    if wire_avail.get(dq, t_warmup) < t1:
                        wire_avail[dq] = t1

        placed_windows.append({
            "id": f"w_{win_seq}",
            "kind": wkind,
            "is_barrier": False,
            "op_indices": [i],
            "blocks": qs,
            "t_start": t0,
            "t_end": t1,
            "window_ticks": wtk,
            "distance": d,
            "r_se": r_se,
            "has_h": has_h,
            "max_support_certified": 1,  # filled cleanly after exact pullback below
            "sector": "ALL" if wkind == "qldpc_cluster" else "XZ",
        })
        win_seq += 1

        if i in barriers_after:
            for bw in sorted(barriers_after[i]):
                _schedule_barrier(bw, t1, f"b_{bar_seq}")
                bar_seq += 1

    # Compute exact pullback support per window via independent trace (or direct segment evaluation)
    # Wait: assign each active window's `max_support_certified` to the exact required support + certify it!
    from . import placed_verify as _pv_ref  # only for exact per-window support assignment helper? NO! Keep compiler self-contained!

    cond_deps: list[dict[str, int]] = [
        {"t_meas": meas_done_t[b], "t_fix": qasm_cond_fix[b]}
        for b in qasm_meas_order
        if b in meas_done_t and b in qasm_cond_fix
    ]

    # Self-contained exact pullback to determine required `max_support_certified` per window
    req_ck = (
        qasm_sha,
        tmpl_name,
        int(s_max),
        bool(per_gate_barriers),
        int(r_se),
        int(knill_ticks),
        int(delta_lat),
        int(tau_op),
        int(knill_conc_cap),
    )
    req_cached = _REQ_SUP_CACHE.get(req_ck)
    if req_cached is not None:
        req_sup_by_id = req_cached
    else:
        wire_ops_c: dict[int, list[int]] = {}
        for i, lop in enumerate(lowered):
            for q in lop["qubits"]:
                wire_ops_c.setdefault(int(q), []).append(i)
        op_win_c = [None] * len(lowered)
        bars_on_w: dict[int, list[tuple[int, int]]] = {}
        for w in placed_windows:
            if w.get("is_barrier"):
                for bw in w["blocks"]:
                    bars_on_w.setdefault(int(bw), []).append((int(w["t_start"]), int(w["t_end"])))
            else:
                for oi in w["op_indices"]:
                    op_win_c[oi] = w
        bars_end_on_w: dict[int, list[int]] = {
            bw: sorted(bte for _, bte in lst) for bw, lst in bars_on_w.items()
        }

        act_end_init = max((int(w["t_end"]) for w in placed_windows), default=t_warmup)
        starts_c: list[tuple[int, int, str, int]] = [(len(lowered), q, "Z", act_end_init + 1) for q in range(width)]
        for i, lop in enumerate(lowered):
            if lop["kind"] == "measure":
                starts_c.append((i, int(lop["qubits"][0]), "Z", int(op_win_c[i]["t_start"])))

        req_sup_by_id = {str(w["id"]): 1 for w in placed_windows if not w.get("is_barrier")}
        bisect_left = bisect.bisect_left
        bisect_right = bisect.bisect_right
        for st_idx, st_w, st_ax, st_t in starts_c:
            stack_c: list[tuple[int, dict[int, str], dict[int, int], dict[str, int]]] = [
                (st_idx, {st_w: st_ax}, {st_w: st_t}, {})
            ]
            while stack_c:
                cur_idx, st, wt, cmap = stack_c.pop()
                if not st:
                    continue
                nxt_idx = -1
                for qw in st:
                    lst = wire_ops_c.get(qw)
                    if not lst:
                        continue
                    pos = bisect_left(lst, cur_idx) - 1
                    if pos >= 0 and lst[pos] > nxt_idx:
                        nxt_idx = lst[pos]
                if nxt_idx < 0:
                    continue
                w_nxt = op_win_c[nxt_idx]
                wid = str(w_nxt["id"])
                w_ts, w_te = int(w_nxt["t_start"]), int(w_nxt["t_end"])
                new_st: dict[int, str] = {}
                new_wt: dict[int, int] = {}
                for qw, axw in st.items():
                    ends = bars_end_on_w.get(qw)
                    if ends:
                        ep_idx = bisect_right(ends, wt[qw]) - 1
                        if ep_idx >= 0 and w_te <= ends[ep_idx]:
                            continue
                    new_st[qw] = axw
                    new_wt[qw] = wt[qw]
                if not new_st:
                    continue
                lop = lowered[nxt_idx]
                qs = lop["qubits"]
                n_qs = len(qs)
                if n_qs == 1:
                    if qs[0] not in new_st:
                        stack_c.append((nxt_idx, new_st, new_wt, cmap))
                        continue
                elif n_qs == 2:
                    if qs[0] not in new_st and qs[1] not in new_st:
                        stack_c.append((nxt_idx, new_st, new_wt, cmap))
                        continue
                elif not any(q in new_st for q in qs):
                    stack_c.append((nxt_idx, new_st, new_wt, cmap))
                    continue
                cur_len = len(new_st)
                if cur_len > req_sup_by_id[wid]:
                    req_sup_by_id[wid] = cur_len
                k = lop["kind"]
                if k in ("measure", "reset"):
                    q0 = int(qs[0])
                    new_st.pop(q0, None)
                    new_wt.pop(q0, None)
                    if new_st:
                        stack_c.append((nxt_idx, new_st, new_wt, cmap))
                    continue
                cb = lop["cond_bit"]
                if cb is not None and cb not in cmap:
                    assert len(cmap) < MAX_COND_BITS_PER_WINDOW, (
                        f"AFT-BARRIER-CONVERGENCE: > {MAX_COND_BITS_PER_WINDOW} unbarriered conditional bits in compiler trace"
                    )
                branches = [False, True] if (cb is not None and cb not in cmap) else (
                    [(cmap[cb] == 0) if lop["cond_neg"] else (cmap[cb] == 1)] if cb is not None else [True]
                )
                for bval in branches:
                    ncmap = dict(cmap)
                    if cb is not None and cb not in ncmap:
                        ncmap[cb] = (0 if bval else 1) if lop["cond_neg"] else (1 if bval else 0)
                    if not bval:
                        stack_c.append((nxt_idx, dict(new_st), dict(new_wt), ncmap))
                        continue
                    aft_st, _ny, _mcx = _conj_back(new_st, k, qs)
                    nwt = dict(new_wt)
                    for qw in aft_st:
                        if qw not in nwt or qw in qs:
                            nwt[qw] = w_ts
                    if len(aft_st) > req_sup_by_id[wid]:
                        req_sup_by_id[wid] = len(aft_st)
                    stack_c.append((nxt_idx, aft_st, nwt, ncmap))
        if len(_REQ_SUP_CACHE) >= 64:
            _REQ_SUP_CACHE.pop(next(iter(_REQ_SUP_CACHE)))
        _REQ_SUP_CACHE[req_ck] = req_sup_by_id

    # Certify each active window at its exact computed support (Z + X)
    for w in placed_windows:
        if w.get("is_barrier"):
            continue
        wid = str(w["id"])
        rsup = req_sup_by_id[wid]
        w["max_support_certified"] = rsup
        if w["kind"] == "qldpc_cluster":
            s4a_pb = stage4a_lookup_rule_pb(d=d, r_se=r_se, p_str=p_str, noise_model=noise_model)
            pb_res = (
                s4a_pb
                if s4a_pb is not None
                else certify_rule_pb_cluster(
                    {"gadget": "surface_cz_mix", "distance": d, "r_se": r_se, "max_cluster_size": 2},
                    physical_p=p_str,
                    noise_model=noise_model,
                    decoder_cfg={"algorithm": "cluster_grow", "detector_range": max(1, (d - 1) // 2)},
                )
            )
            w["unit_upper"] = pb_res["ler_hi_exact"]
        else:
            cz = _certify_lop_window_cached(cache, d=d, support=rsup, r_se=r_se, p_str=p_str, noise_model=noise_model, sector="Z", has_h=bool(w.get("has_h", False)))
            cx = _certify_lop_window_cached(cache, d=d, support=rsup, r_se=r_se, p_str=p_str, noise_model=noise_model, sector="X", has_h=bool(w.get("has_h", False)))
            w["unit_upper"] = _rat_str(cz["ler_exact"] + cx["ler_exact"])

    # Dual-sector CW idle memory window covering data blocks over total duration
    t_end_all = max((int(w["t_end"]) for w in placed_windows), default=t_warmup + 1)
    d_act = max(1, t_end_all - t_warmup)
    total_rounds = max(2, _ceil_div(t_end_all, 6))
    s4a_cw = stage4a_lookup_cw(d=d, total_rounds=total_rounds, p_str=p_str, noise_model=noise_model, sector="XZ")
    cw_idle = (
        s4a_cw
        if s4a_cw is not None
        else certify_surface_cw_periodic_bound(
            d=d,
            total_rounds=total_rounds,
            p=p_str,
            noise_model=noise_model,
            sector="XZ",
        )
    )
    cw_bound_per_blk = Fraction(cw_idle["bound"])
    for b_idx in range(width):
        placed_windows.append({
            "id": f"idle_cw_{b_idx}",
            "kind": "surface_cw_partition",
            "is_idle": True,
            "blocks": [b_idx],
            "t_start": 0,
            "t_end": t_end_all,
            "window_ticks": t_end_all,
            "sector": "XZ",
            "distance": d,
            "unit_upper": _rat_str(cw_bound_per_blk),
        })

    # Magic buffer accounting over [t_warmup, t_use) for patches delivered at t_warmup
    peak_buf_q = 0
    buf_events: list[tuple[int, int]] = []
    for pw in sorted(patch_first_use):
        tu = patch_first_use[pw]
        if tu > t_warmup:
            magic_buffers.append({"wire": pw, "t_start": t_warmup, "t_end": tu, "qubits": blk_phys})
            buf_events.append((t_warmup, blk_phys))
            buf_events.append((tu, -blk_phys))
    buf_events.sort(key=lambda x: (x[0], x[1]))
    cur_b = 0
    for _t, dv in buf_events:
        cur_b += dv
        if cur_b > peak_buf_q:
            peak_buf_q = cur_b

    # Also compute active magic patch concurrency [t_use, t_meas) + buffer + barrier ancillas + factory
    # Simply sweep over all extras across [0, t_end_all)
    n_data_blocks = width + ws_blocks
    data_q = n_data_blocks * blk_phys
    # Factor out `q_non_fac` cleanly: data + reserved knill ancillas + peak magic buffers
    q_non_fac = data_q + knill_anc_res + peak_buf_q
    q_peak = q_non_fac + fac_q


    div_name = f"Algorithmic FTQC (All-to-All, {track}, p={p_str}, Delta_lat={delta_lat}, tau_op={tau_op})"

    return {
        "kind": "algorithm-cert",
        "schema_version": 4,
        "strict_competition": True,
        "algorithm": bid,
        "division_name": div_name,
        "division_id": track,
        "interface": "Track-II-S",
        "calls": 1,
        "closed_box": True,
        "noise_model": noise_model,
        "p": p_str,
        "hardware": "Clifford+T",
        "connectivity": "All-to-All",
        "target_eps": target_eps,
        "strict_less": True,
        "intrinsic": {"mode": "exact-zero"},
        "logical_checks": [
            {
                "kind": "qasm3-arith",
                "name": bid,
                "qasm3": qasm3,
                "problem_spec": dict(bench_data.get("problem_spec", {})),
            }
        ],
        "lowering_map": {
            "nonclifford_op_ticks": tau_op,
            "reaction_latency_ticks": delta_lat,
            "pipeline_depth": 1,
            "pipeline_buffer_qubits": 0,
            "contended_buffer_qubits_per_stage": 1,
            "min_logical_depth_ticks": t_end_all,
            "live_duration_ticks": t_end_all,
            "conditional_dependencies": cond_deps,
            "magic_resource_weights": {"AND": magic_mult, "CCX": magic_mult, "CCZ": magic_mult, "CSWAP": magic_mult, "T": 1, "TDG": 1},
            "resource_to_magic_units": {res_kind: 1},
            "block_packing": {
                "required_logical_qubits": width,
                "k_block": 1,
                "n_blocks": n_data_blocks,
            },
        },
        "schedule": {
            "mode": "macro-boxes",
            "clock_unit": "physical_ticks",
            "Q_peak": q_peak,
            "D_ticks": t_end_all,
            "live_intervals": [[0, q_non_fac, 0, t_end_all, "data"]],
            "boxes": [
                {
                    "name": "data_warmup",
                    "kind": "idle",
                    "q_start": 0,
                    "q_end": q_non_fac,
                    "t_start": 0,
                    "t_end": t_warmup,
                    "locations": q_non_fac * t_warmup,
                },
                *[
                    {
                        "name": f"aft_magic_fac_w{wv}",
                        "kind": "factory",
                        "q_start": q_non_fac,
                        "q_end": q_peak,
                        "t_start": wv * u_t,
                        "t_end": (wv + 1) * u_t,
                        "locations": fac_q * u_t,
                        "produces": {
                            "kind": res_kind,
                            "deliveries": min(n_fac_banks, n_batches - wv * n_fac_banks),
                            "outputs_per_delivery": out_per,
                            "accept_prob_lower": _rat_str(p_acc_fac),
                            "retry_cap": retry_cap,
                            "retry_mode": "parallel",
                            "unit_qubits": u_q,
                            "unit_ticks": u_t,
                            "batch_correlated": batch_corr,
                            "account_rejection": True,
                        },
                    }
                    for wv in range(n_waves)
                ],
                {
                    "name": "active_compute",
                    "kind": "active",
                    "q_start": 0,
                    "q_end": q_non_fac,
                    "t_start": t_warmup,
                    "t_end": t_end_all,
                    "locations": q_non_fac * d_act,
                    "consumes": [{"kind": res_kind, "count": magic_need, "batch_mode": "batch" if batch_corr else "single"}],
                },
            ],
        },
        "ft_bound": {
            "engine": ENGINE_PLACED,
            "qasm_sha256": qasm_sha,
            "default_lowering_template": tmpl_name,
            "physical_qubits_per_block": blk_phys,
            "knill_ancilla_qubits": knill_anc_res,
            "pipeline_buffer_qubits": 0,
            "placed_windows": placed_windows,
            "magic_buffers": magic_buffers,
            "consumed_resources": {res_kind: magic_need},
            **({"surface_factories": {res_kind: fcfg}} if is_surf_fac else {"aft_factories": {res_kind: fcfg}}),
        },
    }
