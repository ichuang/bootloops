"""Stim circuit builder and 3-zone TickCircuit exporter for cyclic HGP memory & full extractors.

Implements arXiv:2606.03507v2 Section 4 & Appendix G:
  - Standard circuit-level depolarizing noise: gates/prep/meas at `p`, idle at `p_idle`
    (`p/10` for paper noise, `p` for contract noise).
  - Base memory circuit with exact commutation-preserving 3-phase 9-CNOT-tick HGP schedule
    (`BX_L` -> `BZ_L || BX_R` -> `BZ_R`).
  - Merged full-extractor surgery circuit for arbitrary canonical logical Pauli P (including
    non-CSS P1 of eq. 89), Bell-check splitting for degree > 10 checks, exact commutation-
    preserving parallel schedule (`V_data || V_edge`, `BX_L -> BZ_L||BX_R -> BZ_R`, and
    `BX_ext+BZ_ext+Cycle`), noiseless state prep & final readout, and exact dressing of
    surviving logicals P2..Pk.
  - Every generated circuit is checked via `detector_error_model(allow_gauge_detectors=False)`.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

import stim

from ftqc_cards.uhr.schedules import bipartite_edge_color
from .codes import CyclicHGPCode, bits, full_symplectic_basis_for_p, logical_pauli_masks
from .extractor_builder import (
    FullExtractor,
    MergedCheck,
    build_merged_checks_for_pauli,
    dress_surviving_logical,
)


def _append_idle_noise(
    circ: stim.Circuit,
    all_live_qubits: list[int],
    busy_qubits: set[int],
    p_idle: float,
) -> None:
    if p_idle <= 0.0:
        return
    idle = [q for q in all_live_qubits if q not in busy_qubits]
    if idle:
        circ.append("DEPOLARIZE1", idle, p_idle)


def _pauli_char_at(xm: int, zm: int, q: int) -> str:
    bx = (xm >> q) & 1
    bz = (zm >> q) & 1
    if bx and bz:
        return "Y"
    if bx:
        return "X"
    if bz:
        return "Z"
    return "I"


def _emit_pauli_mpp(circ: stim.Circuit, xm: int, zm: int) -> None:
    """Append a noiseless `MPP` measuring the Pauli product `(xm, zm)`."""
    targets = []
    for q in bits(xm | zm):
        p = _pauli_char_at(xm, zm, q)
        if p == "X":
            targets.append(stim.target_x(q))
        elif p == "Y":
            targets.append(stim.target_y(q))
        else:
            targets.append(stim.target_z(q))
        targets.append(stim.target_combiner())
    if not targets:
        raise ValueError("Empty Pauli in MPP")
    targets.pop()
    circ.append("MPP", targets)


def _restrict_check_mask(ch: MergedCheck, lo: int, hi: int) -> tuple[int, int]:
    """Restrict `(x_mask, z_mask)` to qubits `[lo, hi)`."""
    full = ((1 << (hi - lo)) - 1) << lo
    return ch.x_mask & full, ch.z_mask & full


def _schedule_check_group(
    checks: list[tuple[int, MergedCheck, int, int | None]],
    n_qubits: int,
    *,
    q_lo: int = 0,
    q_hi: int | None = None,
    split_mode: str = "full",
) -> list[list[tuple[str, int, int]]]:
    """Schedule `(check_pos, check_obj, anc_a, anc_b_or_none)` using exact Konig edge coloring.

    If `q_hi` is given, only gates touching qubits in `[q_lo, q_hi)` are emitted.
    For Bell-split checks (`anc_b is not None`), `supp` of the FULL check is split once in half
    (first half -> `anc_a`, second half -> `anc_b`) so the split is identical across sub-phases!
    """
    hi = n_qubits if q_hi is None else q_hi
    rows: list[int] = []
    meta: list[tuple[int, MergedCheck]] = []
    for _c_pos, ch, anc_a, anc_b in checks:
        full_supp = bits(ch.x_mask | ch.z_mask)
        if anc_b is None:
            m = sum(1 << q for q in full_supp if q_lo <= q < hi)
            if m:
                rows.append(m)
                meta.append((anc_a, ch))
        else:
            mid = len(full_supp) // 2
            s1 = [q for q in full_supp[:mid] if q_lo <= q < hi]
            s2 = [q for q in full_supp[mid:] if q_lo <= q < hi]
            if s1:
                rows.append(sum(1 << q for q in s1))
                meta.append((anc_a, ch))
            if s2:
                rows.append(sum(1 << q for q in s2))
                meta.append((anc_b, ch))

    if not rows:
        return []
    raw_layers = bipartite_edge_color(rows, n_qubits)
    layers: list[list[tuple[str, int, int]]] = []
    for raw in raw_layers:
        lay: list[tuple[str, int, int]] = []
        for row_idx, q in raw:
            anc, ch = meta[row_idx]
            p = _pauli_char_at(ch.x_mask, ch.z_mask, q)
            lay.append((p, anc, q))
        layers.append(lay)
    return layers


def _pack_disjoint_gates_into_ticks(
    timeline: list[list[tuple[str, int, int]]],
    busy_per_tick: list[set[int]],
    gates: list[tuple[str, int, int]],
    min_start: int,
    *,
    last_used_on_q: dict[int, int] | None = None,
) -> int:
    """Pack `gates` greedily into `timeline` at ticks >= min_start without qubit collisions.

    If `last_used_on_q` is provided, each gate `(p, anc, q)` is placed at tick
    `>= max(min_start, last_used_on_q.get(q, -1) + 1)`.
    Returns `1 + max tick written` (or `min_start` if `gates` is empty).
    """
    if not gates:
        return min_start
    end_t = min_start
    for g in gates:
        _p, anc, q = g
        t0 = min_start
        if last_used_on_q is not None and q in last_used_on_q:
            t0 = max(t0, last_used_on_q[q] + 1)
        t = t0
        while True:
            while t >= len(timeline):
                timeline.append([])
                busy_per_tick.append(set())
            if anc not in busy_per_tick[t] and q not in busy_per_tick[t]:
                timeline[t].append(g)
                busy_per_tick[t].add(anc)
                busy_per_tick[t].add(q)
                if t + 1 > end_t:
                    end_t = t + 1
                break
            t += 1
    return end_t


def _emit_scheduled_phase(
    circ: stim.Circuit,
    layers: list[list[tuple[str, int, int]]],
    all_live: list[int],
    p: float,
    p_idle: float,
) -> None:
    """Emit CX/CY/CZ layers with exact depolarizing noise and per-tick idles."""
    for lay in layers:
        cx_pair: list[int] = []
        cy_pair: list[int] = []
        cz_pair: list[int] = []
        busy: set[int] = set()
        for ptype, anc, q in lay:
            busy.add(anc)
            busy.add(q)
            if ptype == "X":
                cx_pair.extend((anc, q))
            elif ptype == "Y":
                cy_pair.extend((anc, q))
            else:
                cz_pair.extend((anc, q))
        if cx_pair:
            circ.append("CX", cx_pair)
            if p > 0.0:
                circ.append("DEPOLARIZE2", cx_pair, p)
        if cy_pair:
            circ.append("CY", cy_pair)
            if p > 0.0:
                circ.append("DEPOLARIZE2", cy_pair, p)
        if cz_pair:
            circ.append("CZ", cz_pair)
            if p > 0.0:
                circ.append("DEPOLARIZE2", cz_pair, p)
        _append_idle_noise(circ, all_live, busy, p_idle)
        circ.append("TICK")


def _build_hgp_9tick_layers(
    code: CyclicHGPCode,
    x_items: list[tuple[int, MergedCheck, int, int | None]],
    z_items: list[tuple[int, MergedCheck, int, int | None]],
    n_qubits: int,
) -> list[list[tuple[str, int, int]]]:
    """Exact 9-CNOT-tick HGP base schedule: BX_L (0..2) | BZ_L||BX_R (3..5) | BZ_R (6..8)."""
    left_end = code.n_c * code.n_c
    right_end = code.n_data
    bx_l = _schedule_check_group(x_items, n_qubits, q_lo=0, q_hi=left_end)
    bz_l = _schedule_check_group(z_items, n_qubits, q_lo=0, q_hi=left_end)
    bx_r = _schedule_check_group(x_items, n_qubits, q_lo=left_end, q_hi=right_end)
    bz_r = _schedule_check_group(z_items, n_qubits, q_lo=left_end, q_hi=right_end)
    # Merge BZ_L and BX_R (disjoint data qubits AND disjoint ancillas!)
    mid_len = max(len(bz_l), len(bx_r))
    mid_layers: list[list[tuple[str, int, int]]] = []
    for t in range(mid_len):
        lay: list[tuple[str, int, int]] = []
        if t < len(bz_l):
            lay.extend(bz_l[t])
        if t < len(bx_r):
            lay.extend(bx_r[t])
        mid_layers.append(lay)
    return bx_l + mid_layers + bz_r


def _build_merged_parallel_layers(
    code: CyclicHGPCode,
    grp_v: list[tuple[int, MergedCheck, int, int | None]],
    grp_bx: list[tuple[int, MergedCheck, int, int | None]],
    grp_cyc: list[tuple[int, MergedCheck, int, int | None]],
    grp_bz: list[tuple[int, MergedCheck, int, int | None]],
    n_tot_data: int,
    bell_pairs: list[tuple[int, int]] | None = None,
) -> list[list[tuple[str, int, int]]]:
    """Build exact commutation-preserving parallel schedule (~12-13 CNOT ticks) for merged Q'.

    Guarantees:
      1. Pre-Bell `CX(a, b)` (if any) executes at tick 0 BEFORE any gate on `a` or `b`.
      2. V acts BEFORE BX, BZ, Cycle on EVERY shared qubit (data or edge).
      3. BX acts BEFORE BZ on EVERY shared base data qubit (L and R blocks separately).
      4. After V finishes on edges, all gates on edges are pure X (commute qubit-by-qubit).
      5. Post-Bell `CX(a, b)` (if any) executes strictly AFTER every gate on `a` and `b`.
    """
    n_data = code.n_data
    left_end = code.n_c * code.n_c
    bpairs = bell_pairs or []
    bell_anc_set = {a for a, _ in bpairs} | {b for _, b in bpairs}

    timeline: list[list[tuple[str, int, int]]] = []
    busy: list[set[int]] = []
    last_used_on_q: dict[int, int] = {}
    last_used_on_anc: dict[int, int] = {}

    def _record_gate(t: int, g: tuple[str, int, int]) -> None:
        while t >= len(timeline):
            timeline.append([])
            busy.append(set())
        timeline[t].append(g)
        busy[t].add(g[1])
        busy[t].add(g[2])
        if g[1] > -1:
            last_used_on_anc[g[1]] = max(last_used_on_anc.get(g[1], -1), t)
        if g[2] < n_tot_data:
            last_used_on_q[g[2]] = max(last_used_on_q.get(g[2], -1), t)

    def place_layers(layers: list[list[tuple[str, int, int]]], start_t: int) -> int:
        cur = start_t
        for lay in layers:
            # Ensure no collision on ancillas/qubits with already-placed gates at tick `cur`
            if any(
                a in (busy[cur] if cur < len(busy) else ())
                or q in (busy[cur] if cur < len(busy) else ())
                for _p, a, q in lay
            ):
                cur_max = cur
                for g in lay:
                    t = cur
                    while True:
                        while t >= len(timeline):
                            timeline.append([])
                            busy.append(set())
                        if g[1] not in busy[t] and g[2] not in busy[t]:
                            _record_gate(t, g)
                            cur_max = max(cur_max, t + 1)
                            break
                        t += 1
                cur = cur_max
            else:
                for g in lay:
                    _record_gate(cur, g)
                cur += 1
        return cur

    # 0. Place pre-Bell CX(a, b) at tick 0 (free alongside V_data and V_edge!)
    if bpairs:
        for a, b in bpairs:
            while 0 >= len(timeline):
                timeline.append([])
                busy.append(set())
            timeline[0].append(("X", a, b))
            busy[0].add(a)
            busy[0].add(b)
            last_used_on_anc[a] = 0
            last_used_on_anc[b] = 0

    # 1. Place V_data first (ticks 0..d_vd-1; ancillas disjoint from Bell ancillas!)
    v_data_layers = _schedule_check_group(grp_v, n_tot_data, q_lo=0, q_hi=n_data)
    end_v_data = place_layers(v_data_layers, 0)

    # 2. Place V_edge cleanly layer-by-layer starting at tick 0 (4 ticks max for 4-regular G)
    v_edge_layers = _schedule_check_group(grp_v, n_tot_data, q_lo=n_data, q_hi=n_tot_data)
    for lay in v_edge_layers:
        for g in lay:
            t = 0
            while True:
                while t >= len(timeline):
                    timeline.append([])
                    busy.append(set())
                if g[1] not in busy[t] and g[2] not in busy[t]:
                    _record_gate(t, g)
                    break
                t += 1

    # 3. On base data (disjoint from V_edge!), run 9-tick HGP schedule starting after V_data & pre-Bell CX
    bx_start = max(1 if bpairs else 0, end_v_data)
    bx_l = _schedule_check_group(grp_bx, n_tot_data, q_lo=0, q_hi=left_end)
    bz_l = _schedule_check_group(grp_bz, n_tot_data, q_lo=0, q_hi=left_end)
    bx_r = _schedule_check_group(grp_bx, n_tot_data, q_lo=left_end, q_hi=n_data)
    bz_r = _schedule_check_group(grp_bz, n_tot_data, q_lo=left_end, q_hi=n_data)
    mid_len = max(len(bz_l), len(bx_r))
    mid_layers = [
        (bz_l[t] if t < len(bz_l) else []) + (bx_r[t] if t < len(bx_r) else [])
        for t in range(mid_len)
    ]
    place_layers(bx_l + mid_layers + bz_r, bx_start)

    # 4. On extractor edges, all BX_ext + BZ_ext + Cycle checks are pure X -> commute qubit-by-qubit!
    #    Start each edge gate immediately after V finishes on that specific edge qubit (and after tick 0 if Bell ancilla)!
    ext_items = grp_bx + grp_bz + grp_cyc
    ext_layers = _schedule_check_group(ext_items, n_tot_data, q_lo=n_data, q_hi=n_tot_data)
    # Sort Bell-ancilla gates earlier so post-Bell CX finishes sooner inside the schedule
    ext_gates = sorted(
        (g for lay in ext_layers for g in lay),
        key=lambda g: (0 if g[1] in bell_anc_set else 1, last_used_on_q.get(g[2], -1)),
    )
    for g in ext_gates:
        _p, anc, q = g
        t0 = last_used_on_q.get(q, -1) + 1
        if anc in bell_anc_set:
            t0 = max(t0, 1)
        t = t0
        while True:
            while t >= len(timeline):
                timeline.append([])
                busy.append(set())
            if anc not in busy[t] and q not in busy[t]:
                timeline[t].append(g)
                busy[t].add(anc)
                busy[t].add(q)
                last_used_on_anc[anc] = max(last_used_on_anc.get(anc, -1), t)
                break
            t += 1

    # 5. Place post-Bell CX(a, b) at earliest tick strictly after all gates touching a or b
    if bpairs:
        for a, b in bpairs:
            t = max(last_used_on_anc.get(a, 0), last_used_on_anc.get(b, 0)) + 1
            while True:
                while t >= len(timeline):
                    timeline.append([])
                    busy.append(set())
                if a not in busy[t] and b not in busy[t]:
                    timeline[t].append(("X", a, b))
                    busy[t].add(a)
                    busy[t].add(b)
                    break
                t += 1

    return [lay for lay in timeline if lay]


def build_memory_circuit(
    code: CyclicHGPCode,
    *,
    n_rounds: int = 16,
    basis: str = "Z",
    p: float = 1e-3,
    idle_mode: str = "paper",  # "paper" (p/10) or "contract" (p)
    verify_dem: bool = True,
) -> stim.Circuit:
    """Build noisy CSS memory Stim circuit with 9-CNOT-tick schedule (arXiv:2606.03507v2 App. G)."""
    if basis not in ("Z", "X"):
        raise ValueError(f"Expected basis 'Z' or 'X', got {basis!r}")
    if idle_mode == "paper":
        p_idle = p / 10.0
    elif idle_mode == "contract":
        p_idle = p
    else:
        raise ValueError(f"Unknown idle_mode {idle_mode!r}")

    n = code.n_data
    mx = len(code.hx)
    mz = len(code.hz)
    x_anc = list(range(n, n + mx))
    z_anc = list(range(n + mx, n + mx + mz))
    all_live = list(range(n + mx + mz))

    x_items = [(i, MergedCheck(f"BX_{i}", "BX", r, 0), x_anc[i], None) for i, r in enumerate(code.hx)]
    z_items = [(i, MergedCheck(f"BZ_{i}", "BZ", 0, r), z_anc[i], None) for i, r in enumerate(code.hz)]
    round_layers = _build_hgp_9tick_layers(code, x_items, z_items, n)

    circ = stim.Circuit()
    if basis == "Z":
        circ.append("R", list(range(n)))
        if p > 0.0:
            circ.append("X_ERROR", list(range(n)), p)
    else:
        circ.append("RX", list(range(n)))
        if p > 0.0:
            circ.append("Z_ERROR", list(range(n)), p)
    circ.append("TICK")

    rec_idx = 0
    prev_x_rec: list[int] | None = None
    prev_z_rec: list[int] | None = None
    all_anc = x_anc + z_anc

    for r_i in range(n_rounds):
        circ.append("RX", all_anc)
        if p > 0.0:
            circ.append("Z_ERROR", all_anc, p)
        _append_idle_noise(circ, all_live, set(all_anc), p_idle)
        circ.append("TICK")

        _emit_scheduled_phase(circ, round_layers, all_live, p, p_idle)

        if p > 0.0:
            circ.append("Z_ERROR", all_anc, p)
        circ.append("MX", all_anc)
        _append_idle_noise(circ, all_live, set(all_anc), p_idle)
        cur_x_rec = list(range(rec_idx, rec_idx + mx))
        rec_idx += mx
        cur_z_rec = list(range(rec_idx, rec_idx + mz))
        rec_idx += mz
        circ.append("TICK")

        if r_i == 0:
            if basis == "Z":
                for i in range(mz):
                    circ.append("DETECTOR", [stim.target_rec(cur_z_rec[i] - rec_idx)], [i, 0, r_i])
            else:
                for i in range(mx):
                    circ.append("DETECTOR", [stim.target_rec(cur_x_rec[i] - rec_idx)], [i, 1, r_i])
        else:
            assert prev_x_rec is not None and prev_z_rec is not None
            for i in range(mx):
                circ.append(
                    "DETECTOR",
                    [stim.target_rec(cur_x_rec[i] - rec_idx), stim.target_rec(prev_x_rec[i] - rec_idx)],
                    [i, 1, r_i],
                )
            for i in range(mz):
                circ.append(
                    "DETECTOR",
                    [stim.target_rec(cur_z_rec[i] - rec_idx), stim.target_rec(prev_z_rec[i] - rec_idx)],
                    [i, 0, r_i],
                )
        prev_x_rec = cur_x_rec
        prev_z_rec = cur_z_rec

    data_qs = list(range(n))
    if p > 0.0:
        if basis == "Z":
            circ.append("X_ERROR", data_qs, p)
        else:
            circ.append("Z_ERROR", data_qs, p)
    circ.append("M" if basis == "Z" else "MX", data_qs)
    final_rec = list(range(rec_idx, rec_idx + n))
    rec_idx += n

    if basis == "Z":
        assert prev_z_rec is not None
        for i, row in enumerate(code.hz):
            tgts = [stim.target_rec(final_rec[q] - rec_idx) for q in bits(row)]
            tgts.append(stim.target_rec(prev_z_rec[i] - rec_idx))
            circ.append("DETECTOR", tgts, [i, 0, n_rounds])
        for li, lz in enumerate(code.z_bars):
            tgts = [stim.target_rec(final_rec[q] - rec_idx) for q in bits(lz)]
            circ.append("OBSERVABLE_INCLUDE", tgts, li)
    else:
        assert prev_x_rec is not None
        for i, row in enumerate(code.hx):
            tgts = [stim.target_rec(final_rec[q] - rec_idx) for q in bits(row)]
            tgts.append(stim.target_rec(prev_x_rec[i] - rec_idx))
            circ.append("DETECTOR", tgts, [i, 1, n_rounds])
        for li, lx in enumerate(code.x_bars):
            tgts = [stim.target_rec(final_rec[q] - rec_idx) for q in bits(lx)]
            circ.append("OBSERVABLE_INCLUDE", tgts, li)

    if verify_dem:
        _ = circ.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)
    return circ


def build_surgery_circuit(
    ext: FullExtractor,
    terms: dict[int, str],
    *,
    n_rounds: int = 15,
    p: float = 1e-3,
    idle_mode: str = "paper",
    use_bell_checks: bool = True,
    verify_dem: bool = True,
) -> tuple[stim.Circuit, dict[str, Any]]:
    """Build full-extractor merged-code surgery Stim circuit (arXiv:2606.03507v2 App. G).

    CRITICAL: Round-0 product of vertex checks IS Observable 0 (NOT a detector!).
    Only r >= 1 temporal differences of vertex checks are detectors!
    """
    if idle_mode == "paper":
        p_idle = p / 10.0
    elif idle_mode == "contract":
        p_idle = p
    else:
        raise ValueError(f"Unknown idle_mode {idle_mode!r}")

    code = ext.code
    n_data = code.n_data
    n_ext = ext.n_ext_data
    n_tot_data = n_data + n_ext

    p_x, p_z = logical_pauli_masks(code, terms)
    symp_ps = full_symplectic_basis_for_p(code, terms)
    checks, vertex_indices, ext_qubits = build_merged_checks_for_pauli(ext, p_x, p_z, verify=True)

    dressed_surviving = [
        dress_surviving_logical(ext, checks, vertex_indices, p_x, p_z, lx, lz)
        for lx, lz in symp_ps[1:]
    ]

    next_q = n_tot_data
    check_anc: list[tuple[int, int | None]] = []
    bell_pairs: list[tuple[int, int]] = []
    all_anc_a: list[int] = []
    all_anc_b: list[int] = []
    for ch in checks:
        a = next_q
        next_q += 1
        all_anc_a.append(a)
        if use_bell_checks and ch.bell_split:
            b = next_q
            next_q += 1
            bell_pairs.append((a, b))
            all_anc_b.append(b)
            check_anc.append((a, b))
        else:
            check_anc.append((a, None))

    mx, mz = len(code.hx), len(code.hz)
    bx_anc = list(range(next_q, next_q + mx))
    next_q += mx
    bz_anc = list(range(next_q, next_q + mz))
    next_q += mz

    merged_live = list(range(n_tot_data)) + all_anc_a + all_anc_b
    base_live = list(range(n_data)) + bx_anc + bz_anc

    grp_v = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind in ("VZ", "VX")]
    grp_bx = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind == "BX"]
    grp_bz = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind == "BZ"]
    grp_cyc = [(i, ch, check_anc[i][0], check_anc[i][1]) for i, ch in enumerate(checks) if ch.kind not in ("VZ", "VX", "BX", "BZ")]

    v_anc_set = {a for _i, _ch, a, _b in grp_v} | {b for _i, _ch, _a, b in grp_v if b is not None}
    assert all(a not in v_anc_set and b not in v_anc_set for a, b in bell_pairs), (
        "Bell-split vertex checks are not supported in inline tick-0 Bell schedule"
    )
    merged_layers = _build_merged_parallel_layers(
        code, grp_v, grp_bx, grp_cyc, grp_bz, n_tot_data, bell_pairs=bell_pairs
    )

    base_x_items = [(i, MergedCheck(f"FX_{i}", "BX", r, 0), bx_anc[i], None) for i, r in enumerate(code.hx)]
    base_z_items = [(i, MergedCheck(f"FZ_{i}", "BZ", 0, r), bz_anc[i], None) for i, r in enumerate(code.hz)]
    base_layers = _build_hgp_9tick_layers(code, base_x_items, base_z_items, n_data)

    circ = stim.Circuit()
    rec_idx = 0

    # Step 1: Noiselessly prepare base code in joint eigenstate of HX, HZ, P1..Pk
    for r in code.hx:
        _emit_pauli_mpp(circ, r, 0)
        rec_idx += 1
    for r in code.hz:
        _emit_pauli_mpp(circ, 0, r)
        rec_idx += 1
    for lx, lz in symp_ps:
        _emit_pauli_mpp(circ, lx, lz)
        rec_idx += 1
    init_hx_rec = list(range(0, mx))
    init_hz_rec = list(range(mx, mx + mz))
    init_p_rec = list(range(mx + mz, mx + mz + len(symp_ps)))
    circ.append("TICK")

    # Step 2: Initialize extractor data qubits in |+> (noisy)
    circ.append("RX", ext_qubits)
    if p > 0.0:
        circ.append("Z_ERROR", ext_qubits, p)
    _append_idle_noise(circ, list(range(n_tot_data)), set(ext_qubits), p_idle)
    circ.append("TICK")

    # Step 3: Measure merged checks for n_rounds noisy rounds
    m_checks = len(checks)
    bx_idx_list = [i for i, ch in enumerate(checks) if ch.kind == "BX"]
    bz_idx_list = [i for i, ch in enumerate(checks) if ch.kind == "BZ"]
    cyc_idx_list = [i for i, ch in enumerate(checks) if ch.kind not in ("VZ", "VX", "BX", "BZ")]

    bell_a_qs = [a for a, _ in bell_pairs]
    bell_b_qs = [b for _, b in bell_pairs]
    bell_cx_flat = [q for a, b in bell_pairs for q in (a, b)]
    non_bell_a = [a for a, b in check_anc if b is None]
    all_check_anc = all_anc_a + all_anc_b

    prev_round_rec: list[int] | None = None
    round0_v_recs: list[int] = []

    for r_i in range(n_rounds):
        if non_bell_a:
            circ.append("RX", non_bell_a)
            if p > 0.0:
                circ.append("Z_ERROR", non_bell_a, p)
        if bell_a_qs:
            circ.append("RX", bell_a_qs)
            circ.append("R", bell_b_qs)
            if p > 0.0:
                circ.append("Z_ERROR", bell_a_qs, p)
                circ.append("X_ERROR", bell_b_qs, p)
        _append_idle_noise(circ, merged_live, set(all_check_anc), p_idle)
        circ.append("TICK")

        _emit_scheduled_phase(circ, merged_layers, merged_live, p, p_idle)

        if p > 0.0:
            circ.append("Z_ERROR", all_anc_a, p)
            if bell_b_qs:
                circ.append("X_ERROR", bell_b_qs, p)
        circ.append("MX", all_anc_a)
        cur_round_rec = list(range(rec_idx, rec_idx + m_checks))
        rec_idx += m_checks
        cur_bell_rec: list[int] = []
        if bell_b_qs:
            circ.append("M", bell_b_qs)
            cur_bell_rec = list(range(rec_idx, rec_idx + len(bell_b_qs)))
            rec_idx += len(bell_b_qs)
        _append_idle_noise(circ, merged_live, set(all_check_anc), p_idle)
        circ.append("TICK")

        # Bell flag detectors (deterministic 0 every round)
        for bi, brec in enumerate(cur_bell_rec):
            circ.append("DETECTOR", [stim.target_rec(brec - rec_idx)], [bi, 9, r_i])

        if r_i == 0:
            round0_v_recs = [cur_round_rec[vi] for vi in vertex_indices]
            # CRITICAL: DO NOT add round0 vertex-product as a DETECTOR!
            # It IS Observable 0 (the logical measurement outcome of P1)!
            for ci in cyc_idx_list:
                circ.append("DETECTOR", [stim.target_rec(cur_round_rec[ci] - rec_idx)], [ci, 2, 0])
            for pos_b, ci in enumerate(bx_idx_list):
                circ.append(
                    "DETECTOR",
                    [
                        stim.target_rec(cur_round_rec[ci] - rec_idx),
                        stim.target_rec(init_hx_rec[pos_b] - rec_idx),
                    ],
                    [ci, 1, 0],
                )
            for pos_b, ci in enumerate(bz_idx_list):
                circ.append(
                    "DETECTOR",
                    [
                        stim.target_rec(cur_round_rec[ci] - rec_idx),
                        stim.target_rec(init_hz_rec[pos_b] - rec_idx),
                    ],
                    [ci, 0, 0],
                )
        else:
            assert prev_round_rec is not None
            for ci in range(m_checks):
                circ.append(
                    "DETECTOR",
                    [
                        stim.target_rec(cur_round_rec[ci] - rec_idx),
                        stim.target_rec(prev_round_rec[ci] - rec_idx),
                    ],
                    [ci, 3, r_i],
                )
        prev_round_rec = cur_round_rec

    assert prev_round_rec is not None

    # Step 4: Measure extractor data qubits in X basis (noisy)
    if p > 0.0:
        circ.append("Z_ERROR", ext_qubits, p)
    circ.append("MX", ext_qubits)
    ext_mx_rec = {ext_qubits[i]: rec_idx + i for i in range(n_ext)}
    rec_idx += n_ext
    _append_idle_noise(circ, list(range(n_tot_data)), set(ext_qubits), p_idle)
    circ.append("TICK")

    for ci in cyc_idx_list:
        ch = checks[ci]
        tgts = [stim.target_rec(prev_round_rec[ci] - rec_idx)]
        for q in bits(ch.x_mask):
            tgts.append(stim.target_rec(ext_mx_rec[q] - rec_idx))
        circ.append("DETECTOR", tgts, [ci, 2, n_rounds])

    # Step 5: Measure base code syndromes for 1 noisy round (9 CNOT ticks)
    base_anc = bx_anc + bz_anc
    circ.append("RX", base_anc)
    if p > 0.0:
        circ.append("Z_ERROR", base_anc, p)
    _append_idle_noise(circ, base_live, set(base_anc), p_idle)
    circ.append("TICK")

    _emit_scheduled_phase(circ, base_layers, base_live, p, p_idle)

    if p > 0.0:
        circ.append("Z_ERROR", base_anc, p)
    circ.append("MX", base_anc)
    noisy_bx_rec = list(range(rec_idx, rec_idx + mx))
    rec_idx += mx
    noisy_bz_rec = list(range(rec_idx, rec_idx + mz))
    rec_idx += mz
    circ.append("TICK")

    for pos_b, ci in enumerate(bx_idx_list):
        ch = checks[ci]
        ext_supp = bits(ch.x_mask >> n_data)
        tgts = [
            stim.target_rec(noisy_bx_rec[pos_b] - rec_idx),
            stim.target_rec(prev_round_rec[ci] - rec_idx),
        ] + [stim.target_rec(ext_mx_rec[n_data + e] - rec_idx) for e in ext_supp]
        circ.append("DETECTOR", tgts, [pos_b, 1, n_rounds])
    for pos_b, ci in enumerate(bz_idx_list):
        ch = checks[ci]
        ext_supp = bits(ch.x_mask >> n_data)
        tgts = [
            stim.target_rec(noisy_bz_rec[pos_b] - rec_idx),
            stim.target_rec(prev_round_rec[ci] - rec_idx),
        ] + [stim.target_rec(ext_mx_rec[n_data + e] - rec_idx) for e in ext_supp]
        circ.append("DETECTOR", tgts, [pos_b, 0, n_rounds])

    # Step 6: Noiseless final syndrome readout + noiseless surviving logicals P2..Pk
    final_hx_rec: list[int] = []
    for r in code.hx:
        _emit_pauli_mpp(circ, r, 0)
        final_hx_rec.append(rec_idx)
        rec_idx += 1
    final_hz_rec: list[int] = []
    for r in code.hz:
        _emit_pauli_mpp(circ, 0, r)
        final_hz_rec.append(rec_idx)
        rec_idx += 1
    for i in range(mx):
        circ.append(
            "DETECTOR",
            [
                stim.target_rec(final_hx_rec[i] - rec_idx),
                stim.target_rec(noisy_bx_rec[i] - rec_idx),
            ],
            [i, 1, n_rounds + 1],
        )
    for i in range(mz):
        circ.append(
            "DETECTOR",
            [
                stim.target_rec(final_hz_rec[i] - rec_idx),
                stim.target_rec(noisy_bz_rec[i] - rec_idx),
            ],
            [i, 0, n_rounds + 1],
        )

    final_surv_rec: list[int] = []
    for lx, lz in symp_ps[1:]:
        _emit_pauli_mpp(circ, lx, lz)
        final_surv_rec.append(rec_idx)
        rec_idx += 1

    # Observable 0: logical measurement P1 (product of vertex checks in round 0 vs init P1)
    obs0_tgts = [stim.target_rec(rr - rec_idx) for rr in round0_v_recs]
    obs0_tgts.append(stim.target_rec(init_p_rec[0] - rec_idx))
    circ.append("OBSERVABLE_INCLUDE", obs0_tgts, 0)

    # Observables 1..k-1: surviving logicals dressed with split MX on extractor edges
    for idx_s, (dl_x, _dl_z) in enumerate(dressed_surviving):
        ext_supp = bits(dl_x >> n_data)
        tgts = [
            stim.target_rec(final_surv_rec[idx_s] - rec_idx),
            stim.target_rec(init_p_rec[1 + idx_s] - rec_idx),
        ] + [stim.target_rec(ext_mx_rec[n_data + e] - rec_idx) for e in ext_supp]
        circ.append("OBSERVABLE_INCLUDE", tgts, 1 + idx_s)

    if verify_dem:
        _ = circ.detector_error_model(decompose_errors=False, allow_gauge_detectors=False)

    meta = {
        "key": code.key,
        "n_data": n_data,
        "n_ext_data": n_ext,
        "n_merged_checks": m_checks,
        "n_bell_pairs": len(bell_pairs),
        "n_rounds": n_rounds,
        "idle_mode": idle_mode,
        "p_str": str(Fraction(str(p))) if p >= 0 else "0",
        "num_qubits": circ.num_qubits,
        "num_detectors": circ.num_detectors,
        "num_observables": circ.num_observables,
        "merged_cnot_ticks": len(merged_layers),
        "base_cnot_ticks": len(base_layers),
        "p_phys_weight": (p_x | p_z).bit_count(),
    }
    return circ, meta


def export_three_zone_memory_context(
    code: CyclicHGPCode,
    *,
    r_in: int = 3,
    r_inst: int = 10,
    r_out: int = 3,
) -> dict[str, Any]:
    """Export a zero-float 3-zone TickCircuit dict matching `ftqc_cards/uhr/circuit_ir.py`."""
    n = code.n_data
    mx, mz = len(code.hx), len(code.hz)
    x_anc = list(range(n, n + mx))
    z_anc = list(range(n + mx, n + mx + mz))
    x_items = [(i, MergedCheck(f"BX_{i}", "BX", r, 0), x_anc[i], None) for i, r in enumerate(code.hx)]
    z_items = [(i, MergedCheck(f"BZ_{i}", "BZ", 0, r), z_anc[i], None) for i, r in enumerate(code.hz)]
    round_layers = _build_hgp_9tick_layers(code, x_items, z_items, n)
    ticks: list[list[Any]] = []
    total_rounds = r_in + r_inst + r_out
    for _r in range(total_rounds):
        ticks.append(["BODY", [["RX", x_anc + z_anc]]])
        for lay in round_layers:
            cx_flat = [q for _p, a, d in lay for q in (a, d)]
            ticks.append(["BODY", [["CX", cx_flat]]])
        ticks.append(["BODY", [["MX", x_anc + z_anc]]])
    return {
        "schema": "hgp1-three-zone-memory-v1",
        "code_name": code.name,
        "n_data": n,
        "k_log": code.k_log,
        "d": code.d_c,
        "nq": n + mx + mz,
        "r_in": r_in,
        "r_inst": r_inst,
        "r_out": r_out,
        "cnot_ticks_per_round": len(round_layers),
        "ticks_per_round": 2 + len(round_layers),
        "total_body_ticks": len(ticks),
        "ticks": ticks,
    }
