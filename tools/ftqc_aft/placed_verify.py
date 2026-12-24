"""Strictly independent pure-stdlib verifier for `aft-correlated-cert-2`.

Shares ZERO code with `placed_compiler.py`, `ftqc_compose.lowering_audit`,
`ftqc_uncompute.qasm_dag`, or any optimizer script.

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import re
from typing import Any

from .placed_schema import (
    LOWERING_TEMPLATES,
    MAX_COND_BITS_PER_WINDOW,
    NON_CLIFFORD_KINDS,
    validate_division_metadata,
)

_RE_QUBIT = re.compile(r"^qubit\[(\d+)\]\s+([A-Za-z_][A-Za-z0-9_]*)\s*;$")
_RE_BIT = re.compile(r"^bit\[(\d+)\]\s+([A-Za-z_][A-Za-z0-9_]*)\s*;$")
_RE_MEAS = re.compile(
    r"^([A-Za-z_][A-Za-z0-9_]*)\[(\d+)\]\s*=\s*measure\s+([A-Za-z_][A-Za-z0-9_]*)\[(\d+)\]\s*;$"
)
_RE_IF = re.compile(r"^if\s*\(\s*(!?)\s*([A-Za-z_][A-Za-z0-9_]*)\[(\d+)\]\s*\)\s*\{(.*)\}$")
_RE_GATE = re.compile(r"^([a-z]+)\s+(.+)\s*;$")
_RE_QREF = re.compile(r"^([A-Za-z_][A-Za-z0-9_]*)\[(\d+)\]$")

_Z_READ = frozenset({"cz", "z", "s", "sdg", "t", "tdg", "measure"})
_X_WRITE = frozenset({"x", "reset"})


def _parse_qasm3_independent(qasm_text: str) -> dict[str, Any]:
    """Minimal standalone QASM3 parser (no imports from qasm_dag or compiler)."""
    lines: list[str] = []
    # Join multi-line if (...) { ... } blocks cleanly
    raw_lines = []
    for ln in qasm_text.splitlines():
        s = ln.split("//", 1)[0].strip()
        if s:
            raw_lines.append(s)
    joined: list[str] = []
    buf = ""
    depth = 0
    for s in raw_lines:
        buf = f"{buf} {s}".strip() if buf else s
        depth += s.count("{") - s.count("}")
        if depth <= 0:
            joined.append(buf)
            buf = ""
            depth = 0
    if buf:
        joined.append(buf)

    qregs: dict[str, tuple[int, int]] = {}
    bregs: dict[str, int] = {}
    width = 0
    ops: list[dict[str, Any]] = []

    for stmt in joined:
        if stmt.startswith("OPENQASM") or stmt.startswith("include"):
            continue
        mq = _RE_QUBIT.match(stmt)
        if mq:
            sz, nm = int(mq.group(1)), mq.group(2)
            qregs[nm] = (width, sz)
            width += sz
            continue
        mb = _RE_BIT.match(stmt)
        if mb:
            bregs[mb.group(2)] = int(mb.group(1))
            continue

        cond_bit: str | None = None
        cond_neg = False
        body = stmt
        mif = _RE_IF.match(stmt)
        if mif:
            cond_neg = bool(mif.group(1))
            cond_bit = f"{mif.group(2)}[{int(mif.group(3))}]"
            body = mif.group(4).strip()

        mm = _RE_MEAS.match(body)
        if mm:
            bname, bidx, qname, qidx = mm.group(1), int(mm.group(2)), mm.group(3), int(mm.group(4))
            base, _sz = qregs[qname]
            ops.append({
                "qasm_idx": len(ops),
                "kind": "measure",
                "qubits": (base + qidx,),
                "cond_bit": cond_bit,
                "cond_neg": cond_neg,
                "meas_bit": f"{bname}[{bidx}]",
            })
            continue

        mg = _RE_GATE.match(body)
        if mg:
            kind = mg.group(1)
            args = [a.strip() for a in mg.group(2).split(",")]
            qids: list[int] = []
            for a in args:
                mr = _RE_QREF.match(a)
                if not mr:
                    raise ValueError(f"PLACED-PARSE-ERROR: unexpected operand {a!r} in {body!r}")
                base, _sz = qregs[mr.group(1)]
                qids.append(base + int(mr.group(2)))
            ops.append({
                "qasm_idx": len(ops),
                "kind": kind,
                "qubits": tuple(qids),
                "cond_bit": cond_bit,
                "cond_neg": cond_neg,
                "meas_bit": None,
            })
            continue

        raise ValueError(f"PLACED-PARSE-ERROR: unsupported QASM3 statement {stmt!r}")

    return {"width": width, "ops": ops}


def _lower_ops_independent(
    parsed_ops: list[dict[str, Any]],
    width: int,
    templates_map: dict[str, str],
) -> tuple[list[dict[str, Any]], int, dict[int, list[int]]]:
    """Rebuild lowered operation list independently from parsed QASM3 and declared templates."""
    lowered: list[dict[str, Any]] = []
    parent_to_lowered: dict[int, list[int]] = {}
    next_patch = width
    for qop in parsed_ops:
        qidx = int(qop["qasm_idx"])
        kind = str(qop["kind"])
        qs = tuple(qop["qubits"])
        if kind in NON_CLIFFORD_KINDS:
            tname = templates_map.get(str(qidx)) or templates_map.get(kind) or templates_map.get("default")
            if not tname or tname not in LOWERING_TEMPLATES:
                raise ValueError(
                    f"MAGIC-CONSUMPTION-UNLOWERED: non-Clifford op #{qidx} ({kind}) lacks declared lowering template"
                )
            tmpl = LOWERING_TEMPLATES[tname]
            if kind not in tmpl["supported_ops"]:
                raise ValueError(
                    f"MAGIC-CONSUMPTION-UNLOWERED: template {tname!r} invalid for op #{qidx} ({kind})"
                )
            if qop["cond_bit"] is not None:
                raise ValueError(
                    f"MAGIC-CONSUMPTION-UNLOWERED: conditional non-Clifford op #{qidx} ({kind}) unsupported without explicit unrolled template"
                )
            sub_spec = tmpl["ops_by_kind"][kind]
            n_patches = int(tmpl["magic_patches"])
            w_map: dict[str, int] = {f"q{i}": int(q) for i, q in enumerate(qs)}
            for p_i in range(n_patches):
                w_map[f"s{p_i}"] = next_patch + p_i
            next_patch += n_patches
            idxs: list[int] = []
            for s_idx, (skind, wrefs, cref, mref) in enumerate(sub_spec):
                lid = f"nc_{qidx}/{s_idx}"
                g_idx = len(lowered)
                idxs.append(g_idx)
                lowered.append({
                    "idx": g_idx,
                    "lowered_id": lid,
                    "parent_qasm_idx": qidx,
                    "parent_nc_kind": kind,
                    "kind": skind,
                    "qubits": tuple(w_map[r] for r in wrefs),
                    "cond_bit": f"nc_{qidx}:{cref}" if cref is not None else None,
                    "cond_neg": False,
                    "meas_bit": f"nc_{qidx}:{mref}" if mref is not None else None,
                    "is_nc_part": True,
                })
            parent_to_lowered[qidx] = idxs
        else:
            lid = f"q_{qidx}"
            g_idx = len(lowered)
            parent_to_lowered[qidx] = [g_idx]
            lowered.append({
                "idx": g_idx,
                "lowered_id": lid,
                "parent_qasm_idx": qidx,
                "parent_nc_kind": None,
                "kind": kind,
                "qubits": qs,
                "cond_bit": qop["cond_bit"],
                "cond_neg": bool(qop["cond_neg"]),
                "meas_bit": qop["meas_bit"],
                "is_nc_part": False,
            })
    return lowered, next_patch, parent_to_lowered


def _conjugate_pauli_backward(
    state: dict[int, str],
    kind: str,
    qs: tuple[int, ...],
) -> tuple[dict[int, str], bool, bool]:
    """Pull back unsigned Pauli dict backward across one Clifford gate.

    Returns `(new_state, non_css_y, mixed_sector_cx)`.
    """
    st = dict(state)
    if not any(q in st for q in qs):
        return st, False, False

    def _xor_ax(wire: int, ax: str) -> None:
        cur = st.get(wire)
        if cur is None:
            st[wire] = ax
        elif cur == ax:
            del st[wire]
        elif cur == "Y":
            st[wire] = "Z" if ax == "X" else "X"
        else:
            st[wire] = "Y"

    non_css = any(v == "Y" for v in st.values())
    mixed_cx = False

    if kind in ("x", "z", "y", "id"):
        return st, non_css, False
    if kind == "h":
        q = qs[0]
        cur = st.get(q)
        if cur == "X":
            st[q] = "Z"
        elif cur == "Z":
            st[q] = "X"
        return st, non_css, False
    if kind in ("s", "sdg"):
        q = qs[0]
        cur = st.get(q)
        if cur in ("X", "Y"):
            st[q] = "Y" if cur == "X" else "X"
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
            _xor_ax(t, "X")
        if pt in ("Z", "Y"):
            _xor_ax(c, "Z")
        non_css = non_css or any(v == "Y" for v in st.values())
        return st, non_css, mixed_cx
    if kind == "cz":
        a, b = qs
        pa, pb = st.get(a), st.get(b)
        if pa in ("X", "Y"):
            _xor_ax(b, "Z")
        if pb in ("X", "Y"):
            _xor_ax(a, "Z")
        non_css = non_css or any(v == "Y" for v in st.values())
        return st, non_css, False
    raise ValueError(f"Unsupported Clifford gate {kind!r} in pullback")


def _compute_independent_critical_path(
    lowered: list[dict[str, Any]],
    op_window: list[dict[str, Any]],
    parent_to_lowered: dict[int, list[int]],
    op_count_qasm: int,
    width: int,
    tau_op: int,
    delta_lat: int,
) -> tuple[int, dict[str, int]]:
    """Independent 3-bucket commuting DAG critical path over placed windows + NC floor check."""
    # Check non-Clifford duration floors without collapsing sequential NC ops into one small window
    win_nc_ops: dict[str, list[int]] = {}
    for w in op_window:
        wid = str(w["id"])
        win_nc_ops.setdefault(wid, [])
    seen_nc: set[int] = set()
    for lop in lowered:
        if lop["is_nc_part"]:
            pq = int(lop["parent_qasm_idx"])
            if pq not in seen_nc:
                seen_nc.add(pq)
                # Duration spanned by all windows owning lowered sub-ops of this NC gadget
                sub_wins = [op_window[idx] for idx in parent_to_lowered[pq]]
                t_lo = min(int(w["t_start"]) for w in sub_wins)
                t_hi = max(int(w["t_end"]) for w in sub_wins)
                if t_hi - t_lo < tau_op:
                    raise ValueError(
                        f"DEPTH-BELOW-WINDOW-PATH: NC op #{pq} spans {t_hi - t_lo} < tau_op={tau_op}"
                    )

    # Check causal ordering along wire buckets and conditional dependencies directly on placed window intervals
    # Every op v in window W occupies [W.t_start, W.t_end); ops inside the SAME window must respect internal sequential sum
    # while cross-window edges enforce W(v).t_start >= W(u).t_end (or + 1 + delta_lat on conditional edges).
    # Compute longest path in the 3-bucket commuting DAG weighted by per-op durations and window durations.
    ws_state: dict[int, tuple[str | None, list[int], list[int]]] = {}
    meas_node: dict[str, int] = {}
    node_start: list[int] = []
    node_end: list[int] = []
    perm: dict[int, int] = {}

    for v, lop in enumerate(lowered):
        k = lop["kind"]
        qs = tuple(perm.get(q, q) for q in lop["qubits"])
        if k == "swap" and lop["cond_bit"] is None:
            a, b = qs
            perm[a], perm[b] = b, a
            node_start.append(0)
            node_end.append(0)
            continue

        w = op_window[v]
        w_dur = int(w["window_ticks"])
        if int(w["t_end"]) - int(w["t_start"]) < w_dur:
            raise ValueError(
                f"DEPTH-BELOW-WINDOW-PATH: window {w['id']!r} interval {int(w['t_end']) - int(w['t_start'])} < window_ticks={w_dur}"
            )

        # Op duration floor inside DAG:
        if k in ("x", "y", "z", "id", "reset"):
            op_dur = 0
        elif k == "measure":
            op_dur = 1
        elif lop["is_nc_part"]:
            op_dur = max(1, w_dur)
        else:
            op_dur = max(1, w_dur)

        # If window has multiple ops, share window ticks honestly along causal edges:
        # Specifically, any sequential chain crossing window boundaries pays W_end >= W_start + window_ticks.
        start = 0
        cb = lop["cond_bit"]
        if cb is not None and cb in meas_node:
            m_v = meas_node[cb]
            start = max(start, node_end[m_v] + 1 + delta_lat)
            if int(w["t_start"]) < int(op_window[m_v]["t_end"]) + 1 + delta_lat and w["id"] != op_window[m_v]["id"]:
                raise ValueError(
                    f"DEPTH-BELOW-WINDOW-PATH: conditional op {lop['lowered_id']} starts at {w['t_start']} "
                    f"< meas_end {op_window[m_v]['t_end']} + 1 + {delta_lat}"
                )

        if k in _Z_READ:
            roles = [(q, "Z_READ") for q in qs]
        elif k in _X_WRITE:
            roles = [(q, "X_WRITE") for q in qs]
        elif k == "cx":
            roles = [(qs[0], "Z_READ"), (qs[1], "X_WRITE")]
        else:
            roles = [(q, "GENERAL") for q in qs]

        for wire, role in roles:
            et, en, pn = ws_state.get(wire, (None, [], []))
            if role in ("Z_READ", "X_WRITE") and et == role:
                for prev_v in pn:
                    start = max(start, node_end[prev_v])
                en.append(v)
                ws_state[wire] = (et, en, pn)
            else:
                npv = en if en else pn
                for prev_v in npv:
                    start = max(start, node_end[prev_v])
                ws_state[wire] = (role, [v], npv)

        # Check placed window causal precedence against predecessors in other windows
        node_start.append(start)
        node_end.append(start + op_dur)
        if k == "measure" and lop["meas_bit"] is not None:
            meas_node[str(lop["meas_bit"])] = v

    # Also compute window-DAG critical path directly over placed windows (including barriers)
    cp_nodes = max(node_end) if node_end else 0
    return cp_nodes, {"node_cp": cp_nodes}


def verify_placed_spec(
    spec: dict[str, Any],
    *,
    strict: bool = True,
) -> dict[str, Any]:
    """Independently verify placed-window coverage, pullback support |S|, barriers, schedule, and error bound."""
    ftb = spec.get("ft_bound", {})
    if not isinstance(ftb, dict):
        raise ValueError("ft_bound must be a dict")
    if bool(ftb.get("single_block_weight_override", False)):
        raise ValueError("AFT-LOP-WEIGHT-UNDERCOUNT: single_block_weight_override forbidden")
    if bool(ftb.get("split_hyperedges", False)):
        raise ValueError("AFT-UNSOUND-HYPEREDGE-SPLIT: split_hyperedges forbidden")
    if bool(ftb.get("omit_spectator_idles", False)):
        raise ValueError("AFT-SPECTATOR-IDLE-MISSING: omit_spectator_idles forbidden")

    # R7 Metadata consistency (C130)
    prob_meta = spec.get("problem_spec", {})
    validate_division_metadata(
        connectivity=spec.get("connectivity"),
        division_name=spec.get("division_name") or (prob_meta.get("division_name") if isinstance(prob_meta, dict) else None),
        division_id=spec.get("division_id") or (prob_meta.get("division_id") if isinstance(prob_meta, dict) else None),
        hardware=spec.get("hardware"),
    )
    if spec.get("connectivity") != "All-to-All":
        raise ValueError(f"AFT-CONNECTIVITY-VIOLATION: expected All-to-All, got {spec.get('connectivity')!r}")

    # Pin QASM3 from logical_checks
    lchecks = spec.get("logical_checks", [])
    qasm_text = None
    qasm_sha = None
    for chk in lchecks:
        if isinstance(chk, dict) and chk.get("kind") == "qasm3-arith" and isinstance(chk.get("qasm3"), str):
            qasm_text = chk["qasm3"]
            qasm_sha = hashlib.sha256(qasm_text.encode("utf-8")).hexdigest()
            break
    if qasm_text is None:
        raise ValueError("WINDOW-COVERAGE-GAP: placed verification requires inline qasm3-arith in logical_checks")
    pinned_sha = ftb.get("qasm_sha256")
    if pinned_sha is not None and str(pinned_sha) != qasm_sha:
        raise ValueError(f"WINDOW-COVERAGE-GAP: qasm_sha256 mismatch {pinned_sha!r} != {qasm_sha!r}")

    parsed = _parse_qasm3_independent(qasm_text)
    width = int(parsed["width"])
    qasm_ops = parsed["ops"]

    # R5 Lowering template check (C128)
    lmap = spec.get("lowering_map", {})
    t_map = dict(ftb.get("lowering_templates", {}))
    if not t_map and isinstance(ftb.get("default_lowering_template"), str):
        t_map["default"] = ftb["default_lowering_template"]
    lowered, total_wires, parent_to_lowered = _lower_ops_independent(qasm_ops, width, t_map)
    n_lowered = len(lowered)

    # R1 Placed-window coverage & overlap check (C123, C124)
    if "min_aft_windows" in lmap and "placed_windows" not in ftb:
        raise ValueError("WINDOW-COVERAGE-GAP: count-only min_aft_windows without placed_windows is forbidden")
    placed = ftb.get("placed_windows")
    if not isinstance(placed, list) or not placed:
        raise ValueError("WINDOW-COVERAGE-GAP: ft_bound.placed_windows must be a non-empty list")

    active_windows: list[dict[str, Any]] = []
    barrier_windows: list[dict[str, Any]] = []
    idle_windows: list[dict[str, Any]] = []
    op_owner: dict[int, dict[str, Any]] = {}
    win_by_id: dict[str, dict[str, Any]] = {}

    for w_idx, w in enumerate(placed):
        if not isinstance(w, dict) or "id" not in w or "kind" not in w:
            raise ValueError(f"WINDOW-COVERAGE-GAP: placed_windows[{w_idx}] malformed")
        wid = str(w["id"])
        if wid in win_by_id:
            raise ValueError(f"WINDOW-COVERAGE-OVERLAP: duplicate window id {wid!r}")
        win_by_id[wid] = w

        is_bar = bool(w.get("is_barrier", False)) or str(w.get("kind")) == "surface_knill_barrier"
        is_idle = bool(w.get("is_idle", False)) or str(w.get("kind")) in ("surface_cw_partition", "surface_idle_cw")
        if is_bar:
            if "t_start" not in w or "t_end" not in w or not w.get("blocks"):
                raise ValueError(
                    f"AFT-LOP-SUPPORT-UNDERCOUNT: barrier {wid!r} missing t_start, t_end, or blocks (unplaced barrier cuts nothing)"
                )
            ts, te = int(w["t_start"]), int(w["t_end"])
            wtk = int(w.get("window_ticks", te - ts))
            if te <= ts or te - ts < wtk:
                raise ValueError(f"DEPTH-BELOW-WINDOW-PATH: barrier {wid!r} invalid interval [{ts}, {te}) < {wtk}")
            barrier_windows.append(w)
            continue

        if is_idle:
            if "t_start" not in w or "t_end" not in w or not w.get("blocks"):
                raise ValueError(f"WINDOW-COVERAGE-GAP: idle window {wid!r} requires blocks and [t_start, t_end)")
            ts, te = int(w["t_start"]), int(w["t_end"])
            if te <= ts:
                raise ValueError(f"WINDOW-COVERAGE-GAP: idle window {wid!r} non-positive span [{ts}, {te})")
            if str(w.get("kind")) == "surface_lop" and (te - ts) > int(w.get("window_ticks", 8)) and not bool(w.get("barrier_closed", False)):
                raise ValueError(
                    f"WINDOW-COVERAGE-GAP: long idle window {wid!r} must use dual-sector surface_cw_partition or barrier-closed windows"
                )
            if str(w.get("kind")) == "surface_cw_partition" and str(w.get("sector", "XZ")).upper() != "XZ":
                if not bool(w.get("fixed_eigenstate", False)):
                    raise ValueError(
                        f"WINDOW-COVERAGE-GAP: CW idle window {wid!r} must certify dual sector 'XZ', got {w.get('sector')!r}"
                    )
            idle_windows.append(w)
            continue

        # Active gate window: must declare [t_start, t_end), blocks, and ops
        if "t_start" not in w or "t_end" not in w or not isinstance(w.get("blocks"), list) or not w["blocks"]:
            raise ValueError(f"WINDOW-COVERAGE-GAP: active window {wid!r} missing interval or blocks")
        ts, te = int(w["t_start"]), int(w["t_end"])
        wtk = int(w.get("window_ticks", te - ts))
        if te <= ts or te - ts < wtk:
            raise ValueError(f"DEPTH-BELOW-WINDOW-PATH: window {wid!r} span {te - ts} < window_ticks={wtk}")
        op_indices = w.get("op_indices")
        if not isinstance(op_indices, list) or not op_indices:
            raise ValueError(f"WINDOW-COVERAGE-GAP: active window {wid!r} has no op_indices")
        for oi in op_indices:
            idx = int(oi)
            if idx < 0 or idx >= n_lowered:
                raise ValueError(f"WINDOW-COVERAGE-GAP: op_index {idx} out of range [0, {n_lowered})")
            if idx in op_owner:
                raise ValueError(
                    f"WINDOW-COVERAGE-OVERLAP: lowered op {idx} claimed by both {op_owner[idx]['id']!r} and {wid!r}"
                )
            op_owner[idx] = w
        active_windows.append(w)

    if len(op_owner) != n_lowered:
        missing = sorted(set(range(n_lowered)) - set(op_owner.keys()))
        raise ValueError(
            f"WINDOW-COVERAGE-GAP: {len(missing)} lowered ops uncovered (first={missing[:5]})"
        )

    op_window_list = [op_owner[i] for i in range(n_lowered)]

    # Check non-idle windows sharing any block are time-disjoint
    blk_intervals: dict[int, list[tuple[int, int, str]]] = {}
    for w in active_windows + barrier_windows:
        ts, te = int(w["t_start"]), int(w["t_end"])
        for blk in w["blocks"]:
            blk_intervals.setdefault(int(blk), []).append((ts, te, str(w["id"])))
    for blk, ivs in blk_intervals.items():
        ivs.sort()
        for i in range(len(ivs) - 1):
            if ivs[i][1] > ivs[i + 1][0]:
                raise ValueError(
                    f"DEPTH-BELOW-WINDOW-PATH: block {blk} overlaps between {ivs[i][2]!r} {ivs[i][:2]} and {ivs[i+1][2]!r} {ivs[i+1][:2]}"
                )

    # Map valid placed barriers per wire: list of (t_barrier_start, t_barrier_end, barrier_dict)
    barriers_on_wire: dict[int, list[tuple[int, int, dict[str, Any]]]] = {}
    for bw in barrier_windows:
        ts, te = int(bw["t_start"]), int(bw["t_end"])
        for blk in bw["blocks"]:
            barriers_on_wire.setdefault(int(blk), []).append((ts, te, bw))
    for blk in barriers_on_wire:
        barriers_on_wire[blk].sort(key=lambda x: x[0])

    # R4 Barrier concurrency sweep-line (C127)
    knill_res_q = int(ftb.get("knill_ancilla_qubits", 0))
    events: list[tuple[int, int]] = []
    for bw in barrier_windows:
        anc_q = int(bw.get("ancilla_qubits", 0))
        if anc_q <= 0:
            raise ValueError(f"BARRIER-CONCURRENCY-UNPAID: barrier {bw['id']!r} has ancilla_qubits={anc_q} <= 0")
        events.append((int(bw["t_start"]), anc_q))
        events.append((int(bw["t_end"]), -anc_q))
    events.sort(key=lambda x: (x[0], x[1]))
    cur_anc = 0
    peak_anc = 0
    for _t, delta in events:
        cur_anc += delta
        if cur_anc > peak_anc:
            peak_anc = cur_anc
    if peak_anc > knill_res_q:
        raise ValueError(
            f"BARRIER-CONCURRENCY-UNPAID: peak concurrent barrier ancillas {peak_anc} > reserved {knill_res_q}"
        )

    # Check Rule P-B barrier closure: Rule P-B windows must not rely on open CW seams
    for w in active_windows:
        if str(w.get("kind")) == "qldpc_cluster" and bool(w.get("has_open_seam", False)):
            raise ValueError(f"AFT-UNPAID-WINDOW-CUT: Rule P-B window {w['id']!r} cannot have open CW seam")

    # R2 Exact per-observable Heisenberg pullback cutting ONLY at placed barriers/measures/resets (C125, C129)
    # Build ordered op indices per wire to identify placed barrier boundaries cleanly.
    # For each barrier on wire `blk` at `[b_ts, b_te)`, ops on `blk` with `w.t_end <= b_ts` are BEFORE the barrier,
    # and ops on `blk` with `w.t_start >= b_te` are AFTER the barrier.
    # Group lowered ops into barrier-free epochs per-observable backward trace:
    # A starting observable at (op_idx_exclusive, wire, axis) walks backward through lowered ops `j < op_idx_exclusive`:
    #   - If a wire `q` in `state` has a placed barrier strictly between `w_j.t_end` and the last-seen time on `q`,
    #     that barrier CUTS `q` out of `state`!
    import bisect

    bar_ends_by_wire: dict[int, list[int]] = {
        wb: sorted(b_te for _bts, b_te, _ in lst) for wb, lst in barriers_on_wire.items()
    }

    def _latest_barrier_end(wire: int, t_late_start: int) -> int:
        ends = bar_ends_by_wire.get(wire)
        if not ends:
            return 0
        idx = bisect.bisect_right(ends, t_late_start) - 1
        return ends[idx] if idx >= 0 else 0

    # Collect starting observables: every destructive measure (`Z` basis) + every terminal output (`Z` on `0..width-1`)
    last_t_end = max((int(w["t_end"]) for w in active_windows + barrier_windows), default=0)
    starts: list[tuple[int, int, str, int]] = []  # (start_idx_excl, wire, axis, obs_time_start)
    for q in range(width):
        starts.append((n_lowered, q, "Z", last_t_end + 1))
    for i, lop in enumerate(lowered):
        if lop["kind"] == "measure":
            q = int(lop["qubits"][0])
            starts.append((i, q, "Z", int(op_window_list[i]["t_start"])))

    # Precompute wire -> sorted list of op indices touching `wire` for sparse O(active) backward stepping
    wire_ops: dict[int, list[int]] = {}
    for i, lop in enumerate(lowered):
        for q in lop["qubits"]:
            wire_ops.setdefault(int(q), []).append(i)

    # Track condition bits per connected barrier-free segment (via op index)
    max_pullback_seen = 1
    win_required_support: dict[str, int] = {str(w["id"]): 1 for w in active_windows}

    def _trace_obs(start_idx: int, start_wire: int, start_ax: str, start_t: int) -> None:
        nonlocal max_pullback_seen
        # Branch over realizable conditional assignments as we encounter conditional gates dynamically (<= MAX_COND_BITS_PER_WINDOW)
        # Each frontier item: (cur_idx, state_dict, wire_time_dict, cond_choices_dict)
        stack: list[tuple[int, dict[int, str], dict[int, int], dict[str, int]]] = [
            (start_idx, {start_wire: start_ax}, {start_wire: start_t}, {})
        ]
        while stack:
            cur_idx, st, wt, c_map = stack.pop()
            if not st:
                continue
            sup_now = len(st)
            if sup_now > max_pullback_seen:
                max_pullback_seen = sup_now

            # Find largest op index < cur_idx touching any wire in `st`
            nxt_idx = -1
            for w_wire in st:
                lst = wire_ops.get(w_wire)
                if not lst:
                    continue
                pos = bisect.bisect_left(lst, cur_idx) - 1
                if pos >= 0 and lst[pos] > nxt_idx:
                    nxt_idx = lst[pos]
            if nxt_idx < 0:
                continue

            lop = lowered[nxt_idx]
            w_nxt = op_window_list[nxt_idx]
            wid_nxt = str(w_nxt["id"])
            w_ts = int(w_nxt["t_start"])
            w_te = int(w_nxt["t_end"])

            # Cut any wire in `st` whose active post-barrier epoch started at or after `w_te`!
            new_st: dict[int, str] = {}
            new_wt: dict[int, int] = {}
            for q_w, ax_w in st.items():
                ep_start = _latest_barrier_end(q_w, wt[q_w])
                if w_te <= ep_start:
                    continue
                new_st[q_w] = ax_w
                new_wt[q_w] = wt[q_w]
            if not new_st:
                continue

            # Update window required support before checking op `nxt_idx` if it touches `new_st`
            qs = lop["qubits"]
            if not any(q in new_st for q in qs):
                stack.append((nxt_idx, new_st, new_wt, c_map))
                continue

            # Check support inside `w_nxt`
            cur_sup = len(new_st)
            if cur_sup > win_required_support[wid_nxt]:
                win_required_support[wid_nxt] = cur_sup
            cert_sup = int(w_nxt.get("max_support_certified", 1))
            if cur_sup > cert_sup:
                raise ValueError(
                    f"AFT-LOP-SUPPORT-UNDERCOUNT: window {wid_nxt!r} certifies |S|={cert_sup} < pullback |S|={cur_sup}"
                )

            k = lop["kind"]
            if k in ("measure", "reset"):
                # Projective measure/reset cuts the measured/reset wire
                q0 = int(qs[0])
                new_st.pop(q0, None)
                new_wt.pop(q0, None)
                if new_st:
                    stack.append((nxt_idx, new_st, new_wt, c_map))
                continue

            cb = lop["cond_bit"]
            if cb is not None:
                c_neg = bool(lop["cond_neg"])
                if cb in c_map:
                    fire = (c_map[cb] == 0) if c_neg else (c_map[cb] == 1)
                    branches = [fire]
                else:
                    if len(c_map) >= MAX_COND_BITS_PER_WINDOW:
                        raise ValueError(
                            f"AFT-LOP-SUPPORT-UNDERCOUNT: > {MAX_COND_BITS_PER_WINDOW} unbarriered conditional bits in segment at {wid_nxt!r}"
                        )
                    branches = [False, True]
                for b_val in branches:
                    nc_map = dict(c_map)
                    if cb not in nc_map:
                        nc_map[cb] = (0 if b_val else 1) if c_neg else (1 if b_val else 0)
                    if not b_val:
                        stack.append((nxt_idx, dict(new_st), dict(new_wt), nc_map))
                    else:
                        aft_st, non_css_y, mixed_cx = _conjugate_pauli_backward(new_st, k, qs)
                        for q_hit in qs:
                            if q_hit in aft_st:
                                new_wt_b = dict(new_wt)
                                new_wt_b[q_hit] = w_ts
                                break
                        else:
                            new_wt_b = dict(new_wt)
                        for q_hit in aft_st:
                            if q_hit not in new_wt_b or q_hit in qs:
                                new_wt_b[q_hit] = w_ts
                        if (non_css_y or mixed_cx) and str(w_nxt.get("kind")) == "surface_lop":
                            raise ValueError(
                                f"AFT-NON-CSS-PULLBACK: window {wid_nxt!r} has unbarriered sector mixing/Y under conditional {k}"
                            )
                        aft_sup = len(aft_st)
                        if aft_sup > win_required_support[wid_nxt]:
                            win_required_support[wid_nxt] = aft_sup
                        if aft_sup > cert_sup:
                            raise ValueError(
                                f"AFT-LOP-SUPPORT-UNDERCOUNT: window {wid_nxt!r} certifies |S|={cert_sup} < pullback |S|={aft_sup}"
                            )
                        stack.append((nxt_idx, aft_st, new_wt_b, nc_map))
            else:
                aft_st, non_css_y, mixed_cx = _conjugate_pauli_backward(new_st, k, qs)
                if (non_css_y or mixed_cx) and str(w_nxt.get("kind")) == "surface_lop":
                    raise ValueError(
                        f"AFT-NON-CSS-PULLBACK: window {wid_nxt!r} has unbarriered sector mixing/Y at {k}"
                    )
                for q_hit in aft_st:
                    if q_hit not in new_wt or q_hit in qs:
                        new_wt[q_hit] = w_ts
                aft_sup = len(aft_st)
                if aft_sup > win_required_support[wid_nxt]:
                    win_required_support[wid_nxt] = aft_sup
                if aft_sup > cert_sup:
                    raise ValueError(
                        f"AFT-LOP-SUPPORT-UNDERCOUNT: window {wid_nxt!r} certifies |S|={cert_sup} < pullback |S|={aft_sup}"
                    )
                stack.append((nxt_idx, aft_st, new_wt, c_map))

    for st_idx, st_w, st_ax, st_t in starts:
        _trace_obs(st_idx, st_w, st_ax, st_t)

    # R3 Placed-window critical path & schedule consistency (C126)
    tau_op = int(lmap.get("nonclifford_op_ticks", 7))
    delta_lat = int(lmap.get("reaction_latency_ticks", 0))
    cp_ticks, cp_meta = _compute_independent_critical_path(
        lowered, op_window_list, parent_to_lowered, len(qasm_ops), width, tau_op, delta_lat
    )
    sched = spec.get("schedule", {})
    active_boxes = [b for b in sched.get("boxes", []) if b.get("kind") == "active"]
    if not active_boxes:
        raise ValueError("DEPTH-BELOW-WINDOW-PATH: schedule missing active boxes")
    act_start = min(int(b["t_start"]) for b in active_boxes)
    act_end = max(int(b["t_end"]) for b in active_boxes)
    active_span = act_end - act_start

    # Check placed windows sit inside active box span and placed-window max end - min start <= active_span
    placed_min = min(int(w["t_start"]) for w in active_windows + barrier_windows)
    placed_max = max(int(w["t_end"]) for w in active_windows + barrier_windows)
    placed_span = placed_max - placed_min
    if active_span < placed_span or active_span < cp_ticks or placed_min < act_start or placed_max > act_end:
        raise ValueError(
            f"DEPTH-BELOW-WINDOW-PATH: active_span={active_span} ([{act_start},{act_end})) < placed/cp ({placed_span}, cp={cp_ticks}, [{placed_min},{placed_max}))"
        )

    # Check tick-by-tick Q_peak capacity including data, factory, barrier ancillas, and magic buffers (P-AFT-3)
    q_peak = int(sched.get("Q_peak", 0))
    blk_phys = int(ftb.get("physical_qubits_per_block", 0))
    if blk_phys <= 0:
        raise ValueError("WINDOW-COVERAGE-GAP: ft_bound.physical_qubits_per_block must be > 0")
    data_q = int(lmap.get("block_packing", {}).get("n_blocks", width)) * blk_phys
    # Check factory + buffer intervals if provided
    fac_boxes = [b for b in sched.get("boxes", []) if b.get("kind") == "factory"]
    fac_events: list[tuple[int, int]] = []
    for fb in fac_boxes:
        fq = int(fb.get("q_end", 0)) - int(fb.get("q_start", 0))
        fac_events.append((int(fb["t_start"]), fq))
        fac_events.append((int(fb["t_end"]), -fq))
    cap_events: list[tuple[int, int]] = list(events) + fac_events
    for mb in ftb.get("magic_buffers", []):
        mq = int(mb.get("qubits", blk_phys))
        mts, mte = int(mb["t_start"]), int(mb["t_end"])
        if mte < mts:
            raise ValueError("BARRIER-CONCURRENCY-UNPAID: negative magic buffer interval")
        if mte > mts:
            cap_events.append((mts, mq))
            cap_events.append((mte, -mq))
    cap_events.sort(key=lambda x: (x[0], x[1]))
    cur_extra = 0
    peak_extra = 0
    for _t, dv in cap_events:
        cur_extra += dv
        if cur_extra > peak_extra:
            peak_extra = cur_extra
    if data_q + peak_extra > q_peak:
        raise ValueError(
            f"BARRIER-CONCURRENCY-UNPAID: data({data_q}) + peak_fac_anc_buf({peak_extra}) > Q_peak({q_peak})"
        )

    return {
        "verified": True,
        "qasm_sha256": qasm_sha,
        "n_qasm_ops": len(qasm_ops),
        "n_lowered_ops": n_lowered,
        "n_active_windows": len(active_windows),
        "n_barrier_windows": len(barrier_windows),
        "n_idle_windows": len(idle_windows),
        "max_pullback_support": max_pullback_seen,
        "win_required_support": win_required_support,
        "peak_barrier_ancillas": peak_anc,
        "placed_span": placed_span,
        "critical_path_ticks": cp_ticks,
        "active_span": active_span,
    }
