"""Flagged 2-round non-CSS extraction SyncCircuit & noisy-boundary FaultBundleModel."""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Sequence

from .ancilla_factory import NOISE_RATE_KEYS, color_disjoint_checks
from .bundle_dem import FaultBundleModel, SyncCircuit, _to_fraction
from .symplectic import SymplecticCode


def _bits_to_list(mask: int) -> list[int]:
    out: list[int] = []
    u = int(mask)
    while u:
        lsb = u & -u
        out.append(lsb.bit_length() - 1)
        u ^= lsb
    return out


def default_brackets_for_weight(
    w: int,
    *,
    k_flag: int | None = None,
) -> tuple[tuple[int, int], ...]:
    """Return balanced hook-catching flag brackets `(start_idx, end_idx)` for check weight `w`."""
    wi = int(w)
    if wi <= 3:
        return ()
    kf = (1 if wi <= 8 else 2) if k_flag is None else int(k_flag)
    if kf <= 0:
        return ()
    if kf == 1:
        if wi == 4:
            return ((1, 3),)
        return ((2, wi - 2),)
    if kf == 2:
        preset = {
            4: ((1, 2), (2, 3)),
            5: ((1, 3), (2, 4)),
            6: ((1, 4), (3, 5)),
            7: ((2, 4), (3, 5)),
            8: ((2, 5), (3, 6)),
            9: ((2, 5), (4, 7)),
            10: ((2, 6), (4, 8)),
            11: ((2, 7), (4, 9)),
            12: ((2, 7), (5, 10)),
        }
        if wi in preset:
            return preset[wi]
    # General kf >= 2 construction partitioning 0..wi into balanced segments <= 3
    brks: list[tuple[int, int]] = []
    step = max(2, (wi + kf) // (kf + 1))
    for j in range(kf):
        s = min(wi - 2, max(1, (j + 1) * step - 1))
        e = min(wi - 1, max(s + 1, wi - (kf - j) * max(1, step - 1)))
        if e <= s:
            e = min(wi, s + 1)
        if s < e:
            brks.append((s, e))
    return tuple(brks)


def _normalize_5rates(noise_rates: dict[str, Any] | Fraction | int | str | None) -> dict[str, Fraction]:
    if noise_rates is None:
        val = Fraction(1, 200000)
        return {k: val for k in NOISE_RATE_KEYS}
    if isinstance(noise_rates, dict):
        missing = [k for k in NOISE_RATE_KEYS if k not in noise_rates]
        if missing:
            raise ValueError(f"NOISE-RATE-MISMATCH: missing keys {missing}")
        rates = {k: _to_fraction(noise_rates[k], f"noise_rates.{k}") for k in NOISE_RATE_KEYS}
    else:
        val = _to_fraction(noise_rates, "noise_rates")
        rates = {k: val for k in NOISE_RATE_KEYS}
    for k, v in rates.items():
        if v <= 0 or v > Fraction(1, 2):
            raise ValueError(f"UNCOSTED-NOISE: noise_rates.{k}={v} must lie in (0, 1/2]")
    return rates


def build_two_round_symplectic_circuit(
    code: SymplecticCode,
    *,
    k_flag: int | None = None,
    brackets: dict[int, tuple[tuple[int, int], ...]] | None = None,
    check_order: Sequence[Sequence[int]] | None = None,
    noise_rates: dict[str, Any] | Fraction | int | str | None = None,
    rounds: int = 2,
    include_terminal_boundary: bool = True,
    include_observables: bool = True,
) -> dict[str, Any]:
    """Build flagged `rounds`-round extraction SyncCircuit + noisy-boundary FaultBundleModel."""
    rnds = int(rounds)
    if rnds < 1:
        raise ValueError("INVALID-ROUNDS: two_round_symplectic requires rounds >= 1")
    rates = _normalize_5rates(noise_rates)
    p2q = rates["p_2q"]
    ppr = rates["p_prep"]
    pms = rates["p_meas"]
    pid = rates["p_idle"]

    n = code.n
    m_chks = len(code.checks)
    layers = color_disjoint_checks(code.checks)

    brackets_by_chk: list[tuple[tuple[int, int], ...]] = []
    ordered_supps: list[list[int]] = []
    for ci, (ax, az) in enumerate(code.checks):
        base_supp = _bits_to_list(ax | az)
        if check_order is not None and ci < len(check_order):
            ord_s = [int(q) for q in check_order[ci]]
            if sorted(ord_s) != base_supp:
                raise ValueError(f"INVALID-CHECK-ORDER: check {ci} order {ord_s} != support {base_supp}")
            ordered_supps.append(ord_s)
        else:
            ordered_supps.append(base_supp)
        w = len(base_supp)
        if brackets is not None and ci in brackets:
            brks = tuple((int(a), int(b)) for a, b in brackets[ci])
        elif brackets is not None and w in brackets:
            brks = tuple((int(a), int(b)) for a, b in brackets[w])
        else:
            brks = default_brackets_for_weight(w, k_flag=k_flag)
        brackets_by_chk.append(brks)

    max_par_anc = 0
    for lay in layers:
        cnt = sum(1 + len(brackets_by_chk[ci]) for ci in lay)
        if cnt > max_par_anc:
            max_par_anc = cnt

    circ = SyncCircuit(n + max_par_anc, name=f"flag{rnds}r_{code.name}", strict_pricing=True)
    # Placeholder tick 0 PREP_0 (modeled explicitly as initial stabilizer-prepared entry errors below)
    circ.add_tick([("PREP_0", q, ppr) for q in range(n)])

    for _rnd in range(rnds):
        for lay in layers:
            chk_items: list[tuple[int, int, list[int], tuple[tuple[int, int], ...], list[tuple[int, str]]]] = []
            next_q = n
            max_w = 0
            for ci in lay:
                ax, az = code.checks[ci]
                supp = ordered_supps[ci]
                if len(supp) > max_w:
                    max_w = len(supp)
                brks = brackets_by_chk[ci]
                a_q = next_q
                f_qs = [next_q + 1 + j for j in range(len(brks))]
                next_q += 1 + len(brks)
                paulis = [
                    (
                        dq,
                        "CY"
                        if (((ax >> dq) & 1) and ((az >> dq) & 1))
                        else ("CX" if ((ax >> dq) & 1) else "CZ"),
                    )
                    for dq in supp
                ]
                chk_items.append((ci, a_q, f_qs, brks, paulis))

            ops_prep: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(n)]
            live_anc: set[int] = set()
            for _, a_q, f_qs, _, _ in chk_items:
                ops_prep.append(("PREP_PLUS", a_q, ppr))
                live_anc.add(a_q)
                for fq in f_qs:
                    ops_prep.append(("PREP_0", fq, ppr))
                    live_anc.add(fq)
            circ.add_tick(ops_prep)

            data_and_anc = set(range(n)) | live_anc
            for pos in range(max_w):
                start_ops: list[tuple[Any, ...]] = []
                for _, a_q, f_qs, brks, paulis in chk_items:
                    if pos >= len(paulis):
                        continue
                    for j, (s, _e) in enumerate(brks):
                        if s == pos:
                            start_ops.append(("CX", (a_q, f_qs[j]), p2q))
                if start_ops:
                    touched = {q for _, qs, _ in start_ops for q in qs}
                    for q in sorted(data_and_anc - touched):
                        start_ops.append(("IDLE", q, pid))
                    circ.add_tick(start_ops)

                data_ops: list[tuple[Any, ...]] = []
                for _, a_q, _f_qs, _brks, paulis in chk_items:
                    if pos < len(paulis):
                        dq, gate = paulis[pos]
                        data_ops.append((gate, (a_q, dq), p2q))
                touched = {q for _, qs, _ in data_ops for q in qs}
                for q in sorted(data_and_anc - touched):
                    data_ops.append(("IDLE", q, pid))
                circ.add_tick(data_ops)

                end_ops: list[tuple[Any, ...]] = []
                for _, a_q, f_qs, brks, paulis in chk_items:
                    if pos >= len(paulis):
                        continue
                    for j, (_s, e) in enumerate(brks):
                        if e == pos + 1:
                            end_ops.append(("CX", (a_q, f_qs[j]), p2q))
                if end_ops:
                    touched = {q for _, qs, _ in end_ops for q in qs}
                    for q in sorted(data_and_anc - touched):
                        end_ops.append(("IDLE", q, pid))
                    circ.add_tick(end_ops)

            ops_meas: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(n)]
            for _, a_q, f_qs, _, _ in chk_items:
                ops_meas.append(("MEAS_X", a_q, pms))
                for fq in f_qs:
                    ops_meas.append(("MEAS_Z", fq, pms))
            circ.add_tick(ops_meas)

    # Compile backward transposed Heisenberg trace matching stabilizer entry & boundary readout
    all_mx = [m["m_idx"] for m in circ.measurements if m["op"] == "MEAS_X"]
    all_mz = [m["m_idx"] for m in circ.measurements if m["op"] == "MEAS_Z"]
    chk_order_flat = [ci for lay in layers for ci in lay]
    if len(all_mx) != rnds * m_chks:
        raise AssertionError("internal check measurement count mismatch")
    round_m = [
        {chk_order_flat[i]: all_mx[r_idx * m_chks + i] for i in range(m_chks)}
        for r_idx in range(rnds)
    ]

    pairs = code.logical_pairs(reduce_weight=False) if include_observables else ()
    n_obs = 2 * len(pairs)
    n_flags = len(all_mz)
    n_term = m_chks if include_terminal_boundary else 0
    n_det_full = rnds * m_chks + n_term + n_flags

    q_det_x = [0] * circ.n_qubits
    q_det_z = [0] * circ.n_qubits
    if include_terminal_boundary:
        for r, (ax, az) in enumerate(code.checks):
            dbit = 1 << (rnds * m_chks + r)
            for q in _bits_to_list(ax):
                q_det_x[q] |= dbit
            for q in _bits_to_list(az):
                q_det_z[q] |= dbit

    q_obs_x = [0] * circ.n_qubits
    q_obs_z = [0] * circ.n_qubits
    for j, (xl, zl) in enumerate(pairs):
        for oidx, (ox, oz) in ((2 * j, zl), (2 * j + 1, xl)):
            obit = 1 << oidx
            for q in _bits_to_list(ox):
                q_obs_x[q] |= obit
            for q in _bits_to_list(oz):
                q_obs_z[q] |= obit

    meas_det_map = [0] * len(circ.measurements)
    for r in range(m_chks):
        meas_det_map[round_m[0][r]] ^= 1 << r
        for r_idx in range(1, rnds):
            meas_det_map[round_m[r_idx - 1][r]] ^= 1 << (r_idx * m_chks + r)
            meas_det_map[round_m[r_idx][r]] ^= 1 << (r_idx * m_chks + r)
        if include_terminal_boundary:
            meas_det_map[round_m[rnds - 1][r]] ^= 1 << (rnds * m_chks + r)
    flag_base = rnds * m_chks + n_term
    for fi, mf in enumerate(all_mz):
        meas_det_map[mf] ^= 1 << (flag_base + fi)

    # Record terminal boundary readout errors cleanly after round ticks (chronological tail)
    term_records: list[tuple[int, list[int], list[int], Fraction, str]] = []
    if include_terminal_boundary:
        for q in range(n):
            term_records.append((2, [q_det_z[q], q_det_x[q]], [q_obs_z[q], q_obs_x[q]], pms, "p_meas"))

    m_lookup = {(m["tick"], m["q"]): m["m_idx"] for m in circ.measurements}
    loc_records: list[tuple[int, list[int], list[int], Fraction, str]] = []

    for t_idx in range(len(circ.ticks) - 1, 0, -1):
        tick_ops = circ.ticks[t_idx]
        for op_rec in tick_ops:
            op = op_rec["op"]
            if op.startswith("MEAS_"):
                q = op_rec["qubits"][0]
                dm = meas_det_map[m_lookup[(t_idx, q)]]
                if op in ("MEAS_X", "MEAS_Y"):
                    q_det_x[q] ^= dm
                if op in ("MEAS_Z", "MEAS_Y"):
                    q_det_z[q] ^= dm

        for op_rec in tick_ops:
            op = op_rec["op"]
            qs = op_rec["qubits"]
            if op in ("PREP_0", "PREP_Y", "MEAS_Z", "MEAS_Y"):
                q0 = qs[0]
                ch = "p_prep" if op.startswith("PREP_") else "p_meas"
                loc_records.append((1, [q_det_z[q0]], [q_obs_z[q0]], op_rec["cost"], ch))
            elif op in ("PREP_PLUS", "MEAS_X"):
                q0 = qs[0]
                ch = "p_prep" if op.startswith("PREP_") else "p_meas"
                loc_records.append((1, [q_det_x[q0]], [q_obs_x[q0]], op_rec["cost"], ch))
            elif op == "IDLE":
                q0 = qs[0]
                loc_records.append((2, [q_det_z[q0], q_det_x[q0]], [q_obs_z[q0], q_obs_x[q0]], op_rec["cost"], "p_idle"))
            elif op in ("CX", "CY", "CZ"):
                q0, q1 = qs
                gs = [q_det_z[q0], q_det_x[q0], q_det_z[q1], q_det_x[q1]]
                go = [q_obs_z[q0], q_obs_x[q0], q_obs_z[q1], q_obs_x[q1]]
                loc_records.append((4, gs, go, op_rec["cost"], "p_2q"))
            else:
                raise AssertionError(f"unsupported op {op!r}")

        for op_rec in tick_ops:
            op = op_rec["op"]
            qs = op_rec["qubits"]
            if op.startswith("PREP_"):
                q = qs[0]
                if op in ("PREP_0", "PREP_Y") and q_det_x[q] != 0:
                    raise ValueError(f"NON-DETERMINISTIC-DETECTOR: {op}({q}) at tick {t_idx}")
                if op in ("PREP_PLUS", "PREP_Y") and q_det_z[q] != 0:
                    raise ValueError(f"NON-DETERMINISTIC-DETECTOR: {op}({q}) at tick {t_idx}")
                q_det_x[q] = 0
                q_det_z[q] = 0
                q_obs_x[q] = 0
                q_obs_z[q] = 0
            elif op == "CX":
                q0, q1 = qs
                q_det_x[q1] ^= q_det_x[q0]
                q_det_z[q0] ^= q_det_z[q1]
                q_obs_x[q1] ^= q_obs_x[q0]
                q_obs_z[q0] ^= q_obs_z[q1]
            elif op == "CZ":
                q0, q1 = qs
                q_det_z[q0] ^= q_det_x[q1]
                q_det_z[q1] ^= q_det_x[q0]
                q_obs_z[q0] ^= q_obs_x[q1]
                q_obs_z[q1] ^= q_obs_x[q0]
            elif op == "CY":
                q0, q1 = qs
                ox0, ox1, oz1 = q_det_x[q0], q_det_x[q1], q_det_z[q1]
                q_det_z[q0] ^= ox1 ^ oz1
                q_det_x[q1] = ox1 ^ ox0
                q_det_z[q1] = oz1 ^ ox0
                bx0, bx1, bz1 = q_obs_x[q0], q_obs_x[q1], q_obs_z[q1]
                q_obs_z[q0] ^= bx1 ^ bz1
                q_obs_x[q1] = bx1 ^ bx0
                q_obs_z[q1] = bz1 ^ bx0

    loc_records.reverse()

    # Check initial stabilizer-state compatibility at entry (tick 0)
    det_px = [0] * n_det_full
    det_pz = [0] * n_det_full
    for q in range(n):
        for di in _bits_to_list(q_det_x[q]):
            det_px[di] |= 1 << q
        for di in _bits_to_list(q_det_z[q]):
            det_pz[di] |= 1 << q
    for di in range(n_det_full):
        if not code.in_stabilizer_group(det_px[di], det_pz[di]):
            raise AssertionError(f"Detector {di} not in stabilizer group at t=0")

    full_records: list[tuple[int, list[int], list[int], Fraction, str]] = []
    for q in range(n):
        full_records.append((2, [q_det_z[q], q_det_x[q]], [q_obs_z[q], q_obs_x[q]], ppr, "p_prep"))
    full_records.extend(loc_records)
    full_records.extend(term_records)

    m_bits: list[int] = []
    s_table: list[list[int]] = []
    o_table: list[list[int]] = []
    probs: list[Fraction] = []
    loc_channels: list[str] = []
    for ml, gs, go, cost, ch in full_records:
        m_bits.append(ml)
        probs.append(cost)
        loc_channels.append(ch)
        n_br = 1 << ml
        st_row = [0] * n_br
        ot_row = [0] * n_br
        for b in range(1, n_br):
            lsb = b & -b
            j = lsb.bit_length() - 1
            prev = b ^ lsb
            st_row[b] = st_row[prev] ^ gs[j]
            ot_row[b] = ot_row[prev] ^ go[j]
        s_table.append(st_row)
        o_table.append(ot_row)

    tot_ticks = len(circ.ticks) + (1 if include_terminal_boundary else 0)
    phys_per_blk = circ.n_qubits
    dem = FaultBundleModel(
        f"two_round_flagged_{code.name}_dem",
        len(full_records),
        n_det_full,
        n_obs,
        m_bits,
        s_table,
        o_table,
        probs,
        exhaustion_budget=Fraction(0, 1),
        meta={
            "schedule": "two_round_flagged",
            "code": code.name,
            "rounds": rnds,
            "k_flag": (1 if max((len(x) for x in brackets_by_chk), default=0) <= 1 else max(len(x) for x in brackets_by_chk)),
            "include_terminal_boundary": bool(include_terminal_boundary),
            "n_qubits": phys_per_blk,
            "n_ticks": tot_ticks,
            "loc_channels": loc_channels,
        },
    )
    return {
        "schedule": "two_round_flagged",
        "code": code.name,
        "circuit": circ,
        "dem": dem,
        "physical_qubits_per_block": phys_per_blk,
        "circuit_ticks": tot_ticks,
        "n_flags": n_flags,
        "brackets_by_check": brackets_by_chk,
        "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in rates.items()},
    }


def audit_two_round_hooks(model: FaultBundleModel) -> dict[str, Any]:
    """Exact O(n_locs) audit counting weight-1 and weight-2 undetectable logical faults."""
    w1_log = 0
    w2_log = 0
    by_syn: dict[int, list[tuple[int, int]]] = {}
    for loc in range(model.n_locs):
        st = model.s_table[loc]
        ot = model.o_table[loc]
        for b in range(1, 1 << model.m_bits[loc]):
            s = st[b]
            o = ot[b]
            if s == 0:
                if o != 0:
                    w1_log += 1
            else:
                prev_list = by_syn.get(s)
                if prev_list is not None:
                    for ploc, po in prev_list:
                        if ploc != loc and (po ^ o) != 0:
                            w2_log += 1
                    prev_list.append((loc, o))
                else:
                    by_syn[s] = [(loc, o)]
    # Weight-2 pair of two s==0 non-logicals cannot flip o; only s==0 + (s==0 & o!=0) counts at w=1, and same-nonzero-s pairs at w=2
    # Wait: what if loc1 and loc2 BOTH have s==0 and o!=0? That has w1_log > 0 already! Still check if two s==0, o==0 vs s==0, o!=0? No, two o==0 give o==0.
    return {
        "n_locs": model.n_locs,
        "n_det": model.n_det,
        "n_obs": model.n_obs,
        "w1_log": w1_log,
        "w2_log": w2_log,
        "d_circ_ge3": (w1_log == 0 and w2_log == 0),
    }
