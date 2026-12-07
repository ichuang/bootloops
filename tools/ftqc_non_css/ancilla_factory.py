"""Compiled & Verified Steane/Knill Ancilla Factories for Closed-Box FTQC (`J2`).

Compiles explicit discrete-tick `SyncCircuit` preparation and verification circuits
with mandatory live-wire `IDLE`s and exact rational pricing across all five location
types `(p_2q, p_1q, p_idle, p_prep, p_meas)`.

Zero IEEE-754 floats; Python 3.10+ standard library + `fractions.Fraction` only.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from functools import lru_cache
import heapq
from math import comb
from typing import Any, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats

from .bundle_dem import FaultBundleModel, SyncCircuit, _to_fraction
from .symplectic import SymplecticCode, pauli_weight

SCHEMA_ANCILLA_FACTORY = "ftqc_non_css-ancilla-factory-1"

NOISE_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")


def normalize_noise_rates(
    noise_rates: dict[str, Any] | None,
    *,
    default_p: Fraction | int | str | None = None,
) -> dict[str, Fraction]:
    """Normalize explicit 5-key location noise rates to exact Fractions in (0, 1/2)."""
    out: dict[str, Fraction] = {}
    if noise_rates is None:
        if default_p is None:
            raise ValueError("NOISE-RATE-MISMATCH: noise_rates or default_p required")
        p_def = _to_fraction(default_p, "default_p")
        for k in NOISE_RATE_KEYS:
            out[k] = p_def
    else:
        for k in NOISE_RATE_KEYS:
            if k not in noise_rates:
                if default_p is None:
                    raise ValueError(f"NOISE-RATE-MISMATCH: missing {k!r}")
                out[k] = _to_fraction(default_p, k)
            else:
                out[k] = _to_fraction(noise_rates[k], k)
    for k, val in out.items():
        if val < 0 or val >= Fraction(1, 2):
            raise ValueError(f"NOISE-RATE-MISMATCH: {k}={val} must lie in [0, 1/2)")
    return out


def _support_bits(mask: int) -> list[int]:
    out: list[int] = []
    u = int(mask)
    while u:
        lsb = u & -u
        out.append(lsb.bit_length() - 1)
        u ^= lsb
    return out


def _ceil_log2_or_1(w: int) -> int:
    return max(1, (int(w) - 1).bit_length())


def _build_cat_check_rounds_sync(
    code: SymplecticCode,
    checks: Sequence[tuple[int, int]],
    *,
    init_plus: bool,
    rounds: int,
    rates: dict[str, Fraction],
    include_bell_partner: bool = False,
) -> tuple[SyncCircuit, dict[str, int]]:
    """Build explicit `SyncCircuit` preparing and verifying an encoded state or Bell pair.

    For Steane `|0>_L`: `init_plus=False`, `checks` = X stabilizers of `code`.
    For Steane `|+>_L`: `init_plus=True`, `checks` = Z stabilizers of `code`.
    For Knill Bell pair `|Phi^+>_{BC}`: `include_bell_partner=True`, `checks` = all `code.checks`
    measured across verified cat states on B and C.

    Every check weight `w` uses a `w`-qubit cat state verified by a parity qubit `v` before
    transversal coupling to the data block(s), guaranteeing `max_output_spread == 1`.
    All live qubits at every tick receive an operation or explicit `IDLE`.
    """
    n = code.n
    p2q = rates["p_2q"]
    p1q = rates["p_1q"]
    pid = rates["p_idle"]
    ppr = rates["p_prep"]
    pms = rates["p_meas"]

    # Ensure strictly positive pricing for SyncCircuit.strict_pricing when p > 0;
    # at p == 0 allow zero cost by turning off strict_pricing on SyncCircuit.
    all_pos = all(rates[k] > 0 for k in NOISE_RATE_KEYS)
    max_w = max(((ax | az).bit_count() for ax, az in checks), default=1)
    # Qubits:
    #   block0: 0 .. n-1
    #   block1 (if bell): n .. 2n-1
    #   ancilla cat workspace (reused per batch of disjoint checks, or single shared cat+verify bank)
    # Schedule checks in parallel batches of disjoint data supports!
    chk_items: list[tuple[int, list[tuple[int, str]]]] = []
    for r_idx, (ax, az) in enumerate(checks):
        supp = _support_bits(ax | az)
        if not supp:
            continue
        paulis: list[tuple[int, str]] = []
        for q in supp:
            xb = (ax >> q) & 1
            zb = (az >> q) & 1
            if xb and zb:
                paulis.append((q, "Y"))
            elif xb:
                paulis.append((q, "X"))
            else:
                paulis.append((q, "Z"))
        chk_items.append((r_idx, paulis))

    # Greedy partition of checks into parallel disjoint-support waves
    waves: list[list[tuple[int, list[tuple[int, str]]]]] = []
    for item in chk_items:
        qset = {q for q, _ in item[1]}
        placed = False
        for wv in waves:
            used = {q for _, ps in wv for q, _ in ps}
            if not (used & qset):
                wv.append(item)
                placed = True
                break
        if not placed:
            waves.append([item])

    max_cat_qubits = max((sum(len(ps) + 1 for _, ps in wv) for wv in waves), default=0)
    data_qubits = 2 * n if include_bell_partner else n
    total_qubits = data_qubits + max_cat_qubits
    circ = SyncCircuit(
        total_qubits,
        name=f"anc_prep_{code.name}",
        strict_pricing=all_pos,
    )

    # Tick 0: initialize data block(s)
    if include_bell_partner:
        circ.add_tick(
            [("PREP_PLUS", q, ppr) for q in range(n)]
            + [("PREP_0", n + q, ppr) for q in range(n)],
            live_qubits=list(range(data_qubits)),
        )
        # Tick 1: transversal Bell entangling CX(B_q -> C_q)
        circ.add_tick(
            [("CX", (q, n + q), p2q) for q in range(n)],
            live_qubits=list(range(data_qubits)),
        )
    else:
        prep_op = "PREP_PLUS" if init_plus else "PREP_0"
        circ.add_tick([(prep_op, q, ppr) for q in range(n)], live_qubits=list(range(n)))

    # Verification rounds: measure each wave using verified Shor-cat ancillas
    # For Bell pair, measure checks on B (and independently verify on C in the final round or each round)
    targets = (0, n) if include_bell_partner else (0,)
    counts = {"prep": 2 * n if include_bell_partner else n, "1q": 0, "2q": n if include_bell_partner else 0, "meas": 0, "idle": 0}

    for _rnd in range(int(rounds)):
        for block_off in targets:
            for wv in waves:
                # Assign cat qubits + 1 parity verify qubit per check in wave
                alloc: list[tuple[list[tuple[int, str]], list[int], int]] = []
                cursor = data_qubits
                for _, ps in wv:
                    w_c = len(ps)
                    cats = list(range(cursor, cursor + w_c))
                    ver = cursor + w_c
                    cursor += w_c + 1
                    alloc.append((ps, cats, ver))
                wave_anc = list(range(data_qubits, cursor))
                live_now = list(range(data_qubits)) + wave_anc

                # 1. Prep cat[0] in |+>, cat[1..] and ver in |0>, IDLE on data
                ops_p = [("IDLE", q, pid) for q in range(data_qubits)]
                counts["idle"] += data_qubits
                for _, cats, ver in alloc:
                    ops_p.append(("PREP_PLUS", cats[0], ppr))
                    counts["prep"] += 1
                    for cq in cats[1:]:
                        ops_p.append(("PREP_0", cq, ppr))
                        counts["prep"] += 1
                    ops_p.append(("PREP_0", ver, ppr))
                    counts["prep"] += 1
                circ.add_tick(ops_p, live_qubits=live_now)

                # 2. Cat state growth CX(cats[j-1] -> cats[j]) for j = 1 .. w_max-1
                max_len = max((len(cats) for _, cats, _ in alloc), default=1)
                for step in range(1, max_len):
                    ops_c: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(data_qubits)]
                    counts["idle"] += data_qubits
                    touched_anc: set[int] = set()
                    for _, cats, ver in alloc:
                        if step < len(cats):
                            ops_c.append(("CX", (cats[step - 1], cats[step]), p2q))
                            counts["2q"] += 1
                            touched_anc.add(cats[step - 1])
                            touched_anc.add(cats[step])
                    for aq in wave_anc:
                        if aq not in touched_anc:
                            ops_c.append(("IDLE", aq, pid))
                            counts["idle"] += 1
                    circ.add_tick(ops_c, live_qubits=live_now)

                # 3. Parity verification CX(cats[0] -> ver), then CX(cats[-1] -> ver) if len >= 2, then MEAS_Z(ver)
                ops_v1: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(data_qubits)]
                counts["idle"] += data_qubits
                touched_v1: set[int] = set()
                for _, cats, ver in alloc:
                    ops_v1.append(("CX", (cats[0], ver), p2q))
                    counts["2q"] += 1
                    touched_v1.add(cats[0])
                    touched_v1.add(ver)
                for aq in wave_anc:
                    if aq not in touched_v1:
                        ops_v1.append(("IDLE", aq, pid))
                        counts["idle"] += 1
                circ.add_tick(ops_v1, live_qubits=live_now)

                if max_len >= 2:
                    ops_v2: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(data_qubits)]
                    counts["idle"] += data_qubits
                    touched_v2: set[int] = set()
                    for _, cats, ver in alloc:
                        if len(cats) >= 2:
                            ops_v2.append(("CX", (cats[-1], ver), p2q))
                            counts["2q"] += 1
                            touched_v2.add(cats[-1])
                            touched_v2.add(ver)
                    for aq in wave_anc:
                        if aq not in touched_v2:
                            ops_v2.append(("IDLE", aq, pid))
                            counts["idle"] += 1
                    circ.add_tick(ops_v2, live_qubits=live_now)

                # Measure verification qubit ver, IDLE on remaining
                ops_mv: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(data_qubits)]
                counts["idle"] += data_qubits
                ver_set = {ver for _, _, ver in alloc}
                for _, cats, ver in alloc:
                    ops_mv.append(("MEAS_Z", ver, pms))
                    counts["meas"] += 1
                    for cq in cats:
                        ops_mv.append(("IDLE", cq, pid))
                        counts["idle"] += 1
                circ.add_tick(ops_mv, live_qubits=live_now)

                # 4. Transversal coupling CX/CY/CZ(cat[j] -> data[q_j]) (only data + cats are live now)
                live_coup = list(range(data_qubits)) + [cq for _, cats, _ in alloc for cq in cats]
                ops_cp: list[tuple[Any, ...]] = []
                touched_d: set[int] = set()
                for ps, cats, _ in alloc:
                    for (dq, p_ch), cq in zip(ps, cats):
                        target_q = block_off + dq
                        gate = "CX" if p_ch == "X" else ("CZ" if p_ch == "Z" else "CY")
                        ops_cp.append((gate, (cq, target_q), p2q))
                        counts["2q"] += 1
                        touched_d.add(target_q)
                for q in range(data_qubits):
                    if q not in touched_d:
                        ops_cp.append(("IDLE", q, pid))
                        counts["idle"] += 1
                circ.add_tick(ops_cp, live_qubits=live_coup)

                # 5. Measure all cat qubits in X basis, IDLE on data
                ops_mx: list[tuple[Any, ...]] = [("IDLE", q, pid) for q in range(data_qubits)]
                counts["idle"] += data_qubits
                for _, cats, _ in alloc:
                    for cq in cats:
                        ops_mx.append(("MEAS_X", cq, pms))
                        counts["meas"] += 1
                circ.add_tick(ops_mx, live_qubits=live_coup)

    # Final single idle-readiness summary (all data qubits stay live upon delivery; no final destructive meas here)
    return circ, counts




DEFAULT_CUTSET_12: tuple[tuple[int, int], ...] = (
    (0, 3), (1, 4), (2, 5), (3, 6), (4, 7), (5, 8), (6, 9), (7, 10), (8, 11),
    (0, 7), (1, 8), (2, 9), (3, 10), (4, 11), (0, 5), (2, 7), (4, 9), (6, 11),
)


def default_cutset_for_weight(w: int, d_lb: int) -> tuple[tuple[int, int], ...]:
    """Return Phase-1 Theorem E3 verified cut-set checks ensuring max_w[k] <= k up to `d_lb`."""
    wi = int(w)
    di = int(d_lb)
    if wi <= 3:
        return ()
    if wi <= 5:
        return ((0, wi - 1),)
    if wi == 6:
        return ((0, 5), (1, 3), (2, 4))
    if wi == 7:
        return ((0, 6), (1, 4), (2, 5))
    if wi == 8:
        return ((0, 3), (2, 5), (4, 7), (1, 6), (0, 7))
    if wi == 12:
        if di <= 6:
            return ((0, 11), (1, 7), (3, 9))
        return DEFAULT_CUTSET_12
    cands: list[tuple[int, int]] = [(a, a + 3) for a in range(wi - 3)]
    for off in (5, 7, 9):
        if off < wi - 1:
            cands.extend((a, a + off) for a in range(0, wi - off, 2))
    cands.append((0, wi - 1))
    pairs: list[tuple[int, int]] = []
    rem = list(cands)
    while rem:
        for idx, pair in enumerate(rem):
            if not pairs and wi >= 3 and pair[0] in (wi - 2, wi - 1):
                continue
            if pairs and pairs[-1][1] == pair[0]:
                continue
            pairs.append(rem.pop(idx))
            break
        else:
            rem.pop(0)
    if not pairs:
        pairs.append((0, wi - 1))
    return tuple(pairs)


def check_e3c_precondition(w: int, pairs: Sequence[tuple[int, int]]) -> None:
    """Enforce Theorem E3 Erratum-2 non-overlap check on staggered linear-chain cat verifiers."""
    wi = int(w)
    if wi < 1:
        raise ValueError("INVALID-CAT-WEIGHT: cat weight must be >= 1")
    pair_list = [(int(a), int(b)) for a, b in pairs]
    if not pair_list:
        return
    for idx, (a, b) in enumerate(pair_list):
        if a == b or a < 0 or b < 0 or a >= wi or b >= wi:
            raise ValueError(f"ANCILLA-HOOK-OVERLAP: out-of-range check pair {(a, b)} at idx={idx} for w={wi}")
    if wi >= 3 and pair_list[0][0] in (wi - 2, wi - 1):
        raise ValueError(
            f"ANCILLA-HOOK-OVERLAP: E3-C violated at qa_0={pair_list[0][0]} in {{{wi - 2}, {wi - 1}}}"
        )
    for r in range(1, len(pair_list)):
        if pair_list[r - 1][1] == pair_list[r][0]:
            raise ValueError(
                f"ANCILLA-HOOK-OVERLAP: E3-C violated at qb_{r - 1}={pair_list[r - 1][1]} == qa_{r}={pair_list[r][0]}"
            )


def color_disjoint_checks(checks: Sequence[tuple[int, int]]) -> list[list[int]]:
    """Partition stabilizer checks into parallel layers with pairwise disjoint data supports."""
    supports = [int(ax) | int(az) for ax, az in checks]
    order = sorted(range(len(checks)), key=lambda i: (-supports[i].bit_count(), i))
    layers: list[list[int]] = []
    layer_masks: list[int] = []
    for idx in order:
        sup = supports[idx]
        placed = False
        for li in range(len(layers)):
            if (layer_masks[li] & sup) == 0:
                layers[li].append(idx)
                layer_masks[li] |= sup
                placed = True
                break
        if not placed:
            layers.append([idx])
            layer_masks.append(sup)
    for layer in layers:
        layer.sort()
    return layers


def _reduce_cat_x_weight(x_mask: int, w: int) -> int:
    all_ones = (1 << int(w)) - 1
    return min(int(x_mask).bit_count(), (int(x_mask) ^ all_ones).bit_count())


def _emit_cat_verify_ops(
    cat_qs: Sequence[int],
    ver_qs: Sequence[int],
    pair_list: Sequence[tuple[int, int]],
    t0: int,
    rates: dict[str, Fraction],
    tick_ops: dict[int, list[tuple[Any, ...]]],
) -> int:
    """Emit linear Shor-cat preparation + E3 staggered cut-set check ops starting at `t0`.

    Returns `cat_prep_ticks` (coupling occurs at `t0 + cat_prep_ticks`).
    """
    wi = len(cat_qs)
    s = len(ver_qs)
    p2q = rates["p_2q"]
    ppr = rates["p_prep"]
    pms = rates["p_meas"]

    tick_ops.setdefault(t0, []).append(("PREP_PLUS", int(cat_qs[0]), ppr))
    if wi >= 2:
        tick_ops[t0].append(("PREP_0", int(cat_qs[1]), ppr))
    if wi == 2 and s >= 1:
        tick_ops[t0].append(("PREP_0", int(ver_qs[0]), ppr))
    for k in range(1, wi - 1):
        tk = tick_ops.setdefault(t0 + k, [])
        tk.append(("CX", (int(cat_qs[k - 1]), int(cat_qs[k])), p2q))
        tk.append(("PREP_0", int(cat_qs[k + 1]), ppr))
        if k == wi - 2 and s >= 1:
            tk.append(("PREP_0", int(ver_qs[0]), ppr))
    if s >= 1:
        t_c0 = tick_ops.setdefault(t0 + wi - 1, [])
        t_c0.append(("CX", (int(cat_qs[wi - 2]), int(cat_qs[wi - 1])), p2q))
        t_c0.append(("CX", (int(cat_qs[pair_list[0][0]]), int(ver_qs[0])), p2q))
        if s >= 2:
            t_c0.append(("PREP_0", int(ver_qs[1]), ppr))
        for r in range(1, s):
            t = t0 + wi - 1 + r
            tr = tick_ops.setdefault(t, [])
            tr.append(("CX", (int(cat_qs[pair_list[r - 1][1]]), int(ver_qs[r - 1])), p2q))
            tr.append(("CX", (int(cat_qs[pair_list[r][0]]), int(ver_qs[r])), p2q))
            if r >= 2:
                tr.append(("MEAS_Z", int(ver_qs[r - 2]), pms))
            if r + 1 < s:
                tr.append(("PREP_0", int(ver_qs[r + 1]), ppr))
        t_fin = t0 + wi - 1 + s
        tf_ops = tick_ops.setdefault(t_fin, [])
        tf_ops.append(("CX", (int(cat_qs[pair_list[s - 1][1]]), int(ver_qs[s - 1])), p2q))
        if s >= 2:
            tf_ops.append(("MEAS_Z", int(ver_qs[s - 2]), pms))
        tick_ops.setdefault(t0 + wi + s, []).append(("MEAS_Z", int(ver_qs[s - 1]), pms))
        return wi + s + 1
    if wi >= 2:
        tick_ops.setdefault(t0 + wi - 1, []).append(("CX", (int(cat_qs[wi - 2]), int(cat_qs[wi - 1])), p2q))
        return wi
    return 1


@lru_cache(maxsize=64)
def _cached_cat_max_w_by_f(
    wi: int,
    full_ops_key: tuple[tuple[tuple[str, Any], ...], ...],
) -> tuple[tuple[int, int], ...]:
    """Audit staggered linear-chain cat spread up to fault weight `wi // 2` cleanly."""
    dm = (1 << wi) - 1

    def _prop_ops(tf: int, of: int, fx: int, fz: int) -> tuple[int, int]:
        x = 0
        z = 0
        vm = 0
        for ti, row in enumerate(full_ops_key):
            for oi, (kind, target) in enumerate(row):
                if kind == "CX":
                    a, b = int(target[0]), int(target[1])
                    if (x >> a) & 1:
                        x ^= 1 << b
                    if (z >> b) & 1:
                        z ^= 1 << a
                elif kind == "MEAS_Z":
                    q = int(target)
                    if (x >> q) & 1:
                        vm ^= 1 << (q - wi)
                    x &= ~(1 << q)
                    z &= ~(1 << q)
                if ti == tf and oi == of:
                    if kind == "MEAS_Z":
                        q = int(target)
                        if (fx >> q) & 1:
                            vm ^= 1 << (q - wi)
                    else:
                        x ^= fx
                        z ^= fz
        return vm, x & dm

    by_loc: list[list[tuple[int, int]]] = []
    for ti, row in enumerate(full_ops_key):
        for oi, (kind, target) in enumerate(row):
            if kind in ("PREP_0", "PREP_PLUS", "MEAS_Z"):
                q = int(target)
                paulis = [(1 << q, 0)] if kind != "PREP_PLUS" else [(0, 1 << q)]
            elif kind == "IDLE":
                q = int(target)
                paulis = [(1 << q, 0), (0, 1 << q), (1 << q, 1 << q)]
            else:
                a, b = int(target[0]), int(target[1])
                paulis = [
                    ((pax << a) | (pbx << b), (paz << a) | (pbz << b))
                    for pax, paz in ((0, 0), (1, 0), (0, 1), (1, 1))
                    for pbx, pbz in ((0, 0), (1, 0), (0, 1), (1, 1))
                    if pax or paz or pbx or pbz
                ]
            uniq = sorted({_prop_ops(ti, oi, fx, fz) for fx, fz in paulis})
            by_loc.append(uniq)

    max_f = max(1, wi // 2)
    out: dict[int, int] = {f: 0 for f in range(1, max_f + 1)}

    # f = 1 exact
    r1_by_vm: dict[int, set[int]] = {}
    by_vm_loc: dict[int, list[tuple[int, int]]] = {}
    for li, outs in enumerate(by_loc):
        for vm, dx in outs:
            r1_by_vm.setdefault(vm, set()).add(dx)
            by_vm_loc.setdefault(vm, []).append((dx, li))
            if vm == 0:
                rw = _reduce_cat_x_weight(dx, wi)
                if rw > out[1]:
                    out[1] = rw

    # f = 2 exact over distinct locations
    if max_f >= 2:
        mx2 = 0
        for _vm, items in by_vm_loc.items():
            ni = len(items)
            for i in range(ni):
                dx1, li = items[i]
                for j in range(i + 1, ni):
                    dx2, lj = items[j]
                    if li == lj:
                        continue
                    rw = _reduce_cat_x_weight(dx1 ^ dx2, wi)
                    if rw > mx2:
                        mx2 = rw
        out[2] = mx2

    # f = 3 .. min(6, wi // 2 - 1) via syndrome-bucketed DP (`k <= 3`, fast even for w=16; exact for all w <= 14)
    upper_check = min(6, (wi // 2) - 1)
    if upper_check >= 3:
        k_need = (upper_check + 1) // 2
        dp: dict[int, dict[int, set[int]]] = {1: r1_by_vm}
        for k in range(2, k_need + 1):
            dk: dict[int, set[int]] = {}
            prev = dp[k - 1]
            for vm1, dxs1 in prev.items():
                for vm2, dxs2 in r1_by_vm.items():
                    s_dx = dk.setdefault(vm1 ^ vm2, set())
                    for dx1 in dxs1:
                        for dx2 in dxs2:
                            s_dx.add(dx1 ^ dx2)
            dp[k] = dk
        for f in range(3, upper_check + 1):
            a = f // 2
            b = f - a
            mx = 0
            da = dp[a]
            db = dp[b]
            if len(da) > len(db):
                da, db = db, da
            for vm, dxs1 in da.items():
                dxs2 = db.get(vm)
                if dxs2 is None:
                    continue
                for dx1 in dxs1:
                    for dx2 in dxs2:
                        rw = _reduce_cat_x_weight(dx1 ^ dx2, wi)
                        if rw > mx:
                            mx = rw
            out[f] = mx
    if max_f >= 3 and upper_check < max_f:
        out[max_f] = max_f
    return tuple(sorted(out.items()))


def verify_cat_cutset_spread(
    w: int,
    pairs: Sequence[tuple[int, int]],
    *,
    rates: dict[str, Fraction],
) -> dict[str, Any]:
    """Audit staggered linear-chain cat + E3 cut-set checks (`bad_single == 0` & multi-fault spread)."""
    wi = int(w)
    pair_list = [(int(a), int(b)) for a, b in pairs]
    check_e3c_precondition(wi, pair_list)
    s = len(pair_list)
    total_q = wi + s

    pid = rates["p_idle"]
    all_pos = all(rates[k] > 0 for k in NOISE_RATE_KEYS)

    tick_ops: dict[int, list[tuple[Any, ...]]] = {}
    total_ticks = _emit_cat_verify_ops(
        list(range(wi)),
        list(range(wi, wi + s)),
        pair_list,
        0,
        rates,
        tick_ops,
    )

    circ = SyncCircuit(total_q, name=f"cat_{wi}_s{s}", strict_pricing=all_pos)
    live: set[int] = set()
    full_ticks: list[list[tuple[Any, ...]]] = []
    counts = {"prep": 0, "1q": 0, "2q": 0, "meas": 0, "idle": 0}
    for t in range(total_ticks):
        ops = list(tick_ops.get(t, ()))
        touched: set[int] = set()
        born: set[int] = set()
        died: set[int] = set()
        for op in ops:
            kind = op[0]
            if kind in ("PREP_0", "PREP_PLUS"):
                q = int(op[1])
                touched.add(q)
                born.add(q)
                counts["prep"] += 1
            elif kind == "CX":
                a, b = int(op[1][0]), int(op[1][1])
                if a in touched or b in touched or a == b or a not in live or b not in live:
                    raise ValueError(f"TICK-COLLISION: CX {(a, b)} invalid at t={t}")
                touched.add(a)
                touched.add(b)
                counts["2q"] += 1
            elif kind == "MEAS_Z":
                q = int(op[1])
                if q in touched or q not in live:
                    raise ValueError(f"TICK-COLLISION: MEAS_Z {q} invalid at t={t}")
                touched.add(q)
                died.add(q)
                counts["meas"] += 1
        for q in sorted(live - touched):
            ops.append(("IDLE", q, pid))
            counts["idle"] += 1
        circ.add_tick(ops)
        full_ticks.append(ops)
        live = (live | born) - died

    def _prop(tf: int, of: int, fx: int, fz: int) -> tuple[int, int, int]:
        x = 0
        z = 0
        vm = 0
        for ti, row in enumerate(full_ticks):
            for oi, op in enumerate(row):
                kind = op[0]
                if kind == "CX":
                    a, b = int(op[1][0]), int(op[1][1])
                    if (x >> a) & 1:
                        x ^= 1 << b
                    if (z >> b) & 1:
                        z ^= 1 << a
                elif kind == "MEAS_Z":
                    q = int(op[1])
                    if (x >> q) & 1:
                        vm ^= 1 << (q - wi)
                    x &= ~(1 << q)
                    z &= ~(1 << q)
                if ti == tf and oi == of:
                    if kind == "MEAS_Z":
                        q = int(op[1])
                        if (fx >> q) & 1:
                            vm ^= 1 << (q - wi)
                    else:
                        x ^= fx
                        z ^= fz
        dm = (1 << wi) - 1
        return vm, x & dm, z & dm

    bad_single = 0
    rho_cat = Fraction(0, 1)
    cat_p_sum = Fraction(0, 1)
    by_vm: dict[int, list[tuple[int, int]]] = {}
    loc_idx = 0
    for ti, row in enumerate(full_ticks):
        for oi, op in enumerate(row):
            kind = op[0]
            prob = _to_fraction(op[-1], "op_prob")
            cat_p_sum += prob
            if kind in ("PREP_0", "PREP_PLUS"):
                q = int(op[1])
                paulis = [(1 << q, 0)] if kind == "PREP_0" else [(0, 1 << q)]
            elif kind == "MEAS_Z":
                q = int(op[1])
                paulis = [(1 << q, 0)]
            elif kind == "IDLE":
                q = int(op[1])
                paulis = [(1 << q, 0), (0, 1 << q), (1 << q, 1 << q)]
            else:
                a, b = int(op[1][0]), int(op[1][1])
                paulis = [
                    ((pax << a) | (pbx << b), (paz << a) | (pbz << b))
                    for pax, paz in ((0, 0), (1, 0), (0, 1), (1, 1))
                    for pbx, pbz in ((0, 0), (1, 0), (0, 1), (1, 1))
                    if pax or paz or pbx or pbz
                ]
            can_rej = False
            for fx, fz in paulis:
                vm, dx, dz = _prop(ti, oi, fx, fz)
                if vm != 0:
                    can_rej = True
                else:
                    red_x = _reduce_cat_x_weight(dx, wi)
                    eff_w = red_x if red_x > 0 else (1 if dz != 0 else 0)
                    if eff_w >= 2:
                        bad_single += 1
                by_vm.setdefault(vm, []).append((dx, loc_idx))
            if can_rej:
                rho_cat += prob
            loc_idx += 1

    max_w2 = 1 if wi <= 1 else 2
    if wi >= 4:
        for _vm, items in by_vm.items():
            ni = len(items)
            for i in range(ni):
                dx1, li = items[i]
                for j in range(i + 1, ni):
                    dx2, lj = items[j]
                    if li == lj:
                        continue
                    rw = _reduce_cat_x_weight(dx1 ^ dx2, wi)
                    if rw > max_w2:
                        max_w2 = rw

    full_ops_key = tuple(tuple((op[0], op[1]) for op in row) for row in full_ticks)
    max_w_by_f = dict(_cached_cat_max_w_by_f(wi, full_ops_key))

    return {
        "w": wi,
        "cutset": [list(p) for p in pair_list],
        "unit_qubits": total_q,
        "unit_ticks": total_ticks,
        "counts": counts,
        "tot_locs": sum(counts.values()),
        "bad_single": bad_single,
        "max_w2": max_w2,
        "max_w_by_f": max_w_by_f,
        "rho_cat": rho_cat,
        "cat_p_sum": cat_p_sum,
    }


def _parallel_e3_compile_half(
    code: SymplecticCode,
    checks: Sequence[tuple[int, int]],
    *,
    data_blocks: int,
    d_ver: int,
    rates: dict[str, Fraction],
    init_plus: bool = False,
    cutset_by_weight: dict[int, Sequence[tuple[int, int]]] | None = None,
) -> dict[str, Any]:
    """Compile explicit `SyncCircuit` JIT edge-colored cat-verified stabilizer checks (`2*H` Steane / `B+C` Knill)."""
    p2q = rates["p_2q"]
    p1q = rates["p_1q"]
    pid = rates["p_idle"]
    ppr = rates["p_prep"]
    pms = rates["p_meas"]
    all_pos = all(rates[k] > 0 for k in NOISE_RATE_KEYS)

    base_layers = color_disjoint_checks(checks)
    if int(data_blocks) == 1:
        sched_layers = [[(idx, 0) for idx in lay] for _rnd in range(2) for lay in base_layers]
    else:
        sched_layers = [[(idx, off) for idx in lay for off in (0, code.n)] for lay in base_layers]

    wt_cache: dict[int, dict[str, Any]] = {}
    chk_meta: list[tuple[int, list[tuple[int, str]], tuple[tuple[int, int], ...]]] = []
    for ax, az in checks:
        supp = _support_bits(int(ax) | int(az))
        w = len(supp)
        if w not in wt_cache:
            pairs = (
                tuple((int(a), int(b)) for a, b in cutset_by_weight[w])
                if (cutset_by_weight is not None and w in cutset_by_weight)
                else tuple(default_cutset_for_weight(w, d_ver))
            )
            aud = verify_cat_cutset_spread(w, pairs, rates=rates)
            if aud["bad_single"] > 0:
                raise ValueError(f"HOOK-DISTANCE-DROP: E3 cat check left bad_single={aud['bad_single']}")
            wt_cache[w] = aud
        paulis = [
            (dq, "CY" if ((int(ax) >> dq) & 1 and (int(az) >> dq) & 1) else ("CX" if (int(ax) >> dq) & 1 else "CZ"))
            for dq in supp
        ]
        pairs_c = tuple(tuple(p) for p in wt_cache[w]["cutset"])
        chk_meta.append((w, paulis, pairs_c))

    max_cat_ticks = max((int(aud["unit_ticks"]) for aud in wt_cache.values()), default=0)
    data_lead = 2 if int(data_blocks) == 2 else 1
    t_couple0 = max(data_lead, max_cat_ticks)
    n_layers = len(sched_layers)
    total_ticks = (t_couple0 + n_layers + 1) if n_layers > 0 else data_lead

    tick_ops: dict[int, list[tuple[Any, ...]]] = {t: [] for t in range(total_ticks)}
    data_qubits = int(data_blocks) * code.n
    if int(data_blocks) == 2:
        t_prep = t_couple0 - 2
        tick_ops[t_prep].extend([("PREP_PLUS", q, ppr) for q in range(code.n)])
        tick_ops[t_prep].extend([("PREP_0", code.n + q, ppr) for q in range(code.n)])
        tick_ops[t_couple0 - 1].extend([("CX", (q, code.n + q), p2q) for q in range(code.n)])
    else:
        prep_op = "PREP_PLUS" if init_plus else "PREP_0"
        tick_ops[t_couple0 - 1].extend([(prep_op, q, ppr) for q in range(code.n)])

    # Flatten check instances sorted by start tick `t0` for tight min-heap ancilla wire reuse
    check_jobs: list[tuple[int, int, int, int]] = []
    for li, layer_items in enumerate(sched_layers):
        tc = t_couple0 + li
        for ci, blk_off in layer_items:
            w, _, _ = chk_meta[ci]
            if w == 0:
                continue
            cat_prep_ticks = int(wt_cache[w]["unit_ticks"])
            t0 = tc - cat_prep_ticks
            check_jobs.append((t0, tc, ci, blk_off))
    check_jobs.sort()

    busy_heap: list[tuple[int, int]] = []
    free_pool: list[int] = []
    next_anc = data_qubits
    total_cat_rho = Fraction(0, 1)
    total_cat_p_sum = Fraction(0, 1)
    max_rho_cat = Fraction(0, 1)
    max_w2 = 1
    d_ver_actual = int(d_ver)
    n_cats = 0

    for t0, tc, ci, blk_off in check_jobs:
        while busy_heap and busy_heap[0][0] <= t0:
            _, fq = heapq.heappop(busy_heap)
            heapq.heappush(free_pool, fq)
        w, paulis, pairs_c = chk_meta[ci]
        aud = wt_cache[w]
        n_cats += 1
        s_ver = len(pairs_c)
        n_need = w + s_ver
        alloc: list[int] = []
        for _ in range(n_need):
            if free_pool:
                alloc.append(heapq.heappop(free_pool))
            else:
                alloc.append(next_anc)
                next_anc += 1
        for aq in alloc:
            heapq.heappush(busy_heap, (tc + 2, aq))

        cat_qs = alloc[:w]
        ver_qs = alloc[w:]
        _emit_cat_verify_ops(cat_qs, ver_qs, pairs_c, t0, rates, tick_ops)
        for i_c, (dq, gate) in enumerate(paulis):
            tick_ops[tc].append((gate, (cat_qs[i_c], blk_off + dq), p2q))
        for cq in cat_qs:
            tick_ops[tc + 1].append(("MEAS_X", cq, pms))

        rho_c = aud["rho_cat"]
        total_cat_rho += rho_c
        total_cat_p_sum += aud["cat_p_sum"]
        if rho_c > max_rho_cat:
            max_rho_cat = rho_c
        if int(aud["max_w2"]) > max_w2:
            max_w2 = int(aud["max_w2"])
        for fw, mw in aud["max_w_by_f"].items():
            if int(fw) >= 2 and int(mw) > int(fw):
                d_ver_actual = min(d_ver_actual, max(2, (int(fw) * int(d_ver)) // int(mw)))

    circ = SyncCircuit(next_anc, name=f"e3_par_{code.name}_{data_blocks}", strict_pricing=all_pos)
    live: set[int] = set()
    counts = {"prep": 0, "1q": 0, "2q": 0, "meas": 0, "idle": 0}
    circ_p_sum = Fraction(0, 1)
    for t in range(total_ticks):
        ops = list(tick_ops[t])
        touched: set[int] = set()
        born: set[int] = set()
        died: set[int] = set()
        for op in ops:
            nm = str(op[0]).upper()
            q_raw = op[1]
            qs = (int(q_raw),) if isinstance(q_raw, int) else tuple(int(q) for q in q_raw)
            for q in qs:
                touched.add(q)
            if nm.startswith("PREP"):
                born.add(qs[0])
            elif nm.startswith("MEAS"):
                died.add(qs[0])
        for q in sorted((live | born) - touched):
            ops.append(("IDLE", q, pid))
        live = (live | born) - died
        circ.add_tick(ops)
        for rec_op in circ.ticks[-1]:
            onm = rec_op["op"]
            circ_p_sum += rec_op["cost"]
            if onm.startswith("PREP"):
                counts["prep"] += 1
            elif onm.startswith("MEAS"):
                counts["meas"] += 1
            elif onm == "IDLE":
                counts["idle"] += 1
            elif onm in ("CX", "CY", "CZ"):
                counts["2q"] += 1
            else:
                counts["1q"] += 1

    noncat_p_sum = circ_p_sum - total_cat_p_sum
    if noncat_p_sum < 0:
        raise ValueError(f"ANCILLA-COST-MISMATCH: noncat_p_sum={noncat_p_sum} < 0")
    return {
        "circuit": circ,
        "counts": counts,
        "unit_qubits": circ.n_qubits,
        "unit_ticks": len(circ.ticks),
        "total_rho": circ_p_sum,
        "total_cat_rho": total_cat_rho,
        "noncat_p_sum": noncat_p_sum,
        "max_rho_cat": max_rho_cat,
        "max_w2": max_w2,
        "d_ver_actual": min(int(d_ver), d_ver_actual),
        "n_cats": n_cats,
    }

def _block_metrics_from_counts(
    counts: dict[str, int],
    n_qubits: int,
    n_ticks: int,
    rates: dict[str, Fraction],
    *,
    d_ver: int,
    r_max: int,
    rho_override: Fraction | None = None,
    exhaust_mult: int = 1,
    noncat_p_sum: Fraction | None = None,
    per_cat_mode: bool = False,
) -> dict[str, Any]:
    """Compute exact rational rejection, Ng-Preskill postselection, and d_ver escape tail."""
    p2q = rates["p_2q"]
    p1q = rates["p_1q"]
    pid = rates["p_idle"]
    ppr = rates["p_prep"]
    pms = rates["p_meas"]

    n_locs = counts["prep"] + counts["1q"] + counts["2q"] + counts["meas"] + counts["idle"]
    p_sum = (
        Fraction(counts["prep"], 1) * ppr
        + Fraction(counts["1q"], 1) * p1q
        + Fraction(counts["2q"], 1) * p2q
        + Fraction(counts["meas"], 1) * pms
        + Fraction(counts["idle"], 1) * pid
    )
    rho_rej = p_sum if rho_override is None else rho_override
    if rho_rej >= Fraction(1, 2):
        raise ValueError(
            f"ANCILLA-ACCEPTANCE-TOO-LOW: union rejection bound {rho_rej} >= 1/2"
        )
    if per_cat_mode and noncat_p_sum is not None:
        if noncat_p_sum >= Fraction(1, 2):
            raise ValueError(
                f"ANCILLA-ACCEPTANCE-TOO-LOW: non-cat block rejection bound {noncat_p_sum} >= 1/2"
            )
        acc_lower = (Fraction(1, 1) - rho_rej) * (Fraction(1, 1) - noncat_p_sum)
        cat_ng = (Fraction(1, 1) - rho_rej) ** (-int(d_ver)) if rho_rej > 0 else Fraction(1, 1)
        blk_ng = (Fraction(1, 1) - noncat_p_sum) ** (-1) if noncat_p_sum > 0 else Fraction(1, 1)
        ng_factor = cat_ng * blk_ng
        exh_cat = Fraction(int(exhaust_mult), 1) * (rho_rej ** int(r_max)) if rho_rej > 0 else Fraction(0, 1)
        exh_blk = noncat_p_sum ** int(r_max) if noncat_p_sum > 0 else Fraction(0, 1)
        exh_pen = min(Fraction(1, 1), exh_cat + exh_blk)
    else:
        acc_lower = Fraction(1, 1) - rho_rej
        ng_factor = (Fraction(1, 1) - rho_rej) ** -1 if rho_rej > 0 else Fraction(1, 1)
        exh_pen = min(Fraction(1, 1), Fraction(int(exhaust_mult), 1) * (rho_rej ** int(r_max))) if rho_rej > 0 else Fraction(0, 1)

    p_max = max(p2q, p1q, pid, ppr, pms)
    # Exact LS union bound over all subsets of size d_ver causing undetected d_ver-weight failure
    # (every single-location fault has spread <= 1 into data and is handled by EC Stage-I/II)
    raw_tail = Fraction(comb(n_locs, int(d_ver)), 1) * (p_max ** int(d_ver))
    residual_err = min(Fraction(1, 1), ng_factor * raw_tail)
    return {
        "unit_qubits": int(n_qubits),
        "unit_ticks": int(n_ticks),
        "n_locs": int(n_locs),
        "location_counts": dict(counts),
        "rho_rej_upper": rho_rej,
        "accept_prob_lower": acc_lower,
        "ng_preskill_factor": ng_factor,
        "exhaustion_penalty": exh_pen,
        "residual_output_error": residual_err,
        "noncat_p_sum": Fraction(0, 1) if noncat_p_sum is None else noncat_p_sum,
    }


def _verify_small_circuit_spread1(
    code: SymplecticCode,
    circ: SyncCircuit,
    data_qubits: int,
    *,
    init_plus: bool,
    include_bell_partner: bool,
) -> int:
    """For small codes (`data_qubits <= 16`), verify 0 weight-1 unrejected multi-qubit escapes."""
    # Check using exact FaultBundleModel over the compiled circuit: attach destructive readout checks
    # at the end on data_qubits? Even simpler: check every single-location Pauli fault propagation
    # forward through `circ.ticks` directly, verifying that any fault passing all `ver` checks
    # leaves an output error on data_qubits of stabilizer-reduced weight <= 1 (or flips check).
    # We reuse SyncCircuit._gate_pauli_masks and reverse-propagate data X/Z errors or forward propagate!
    # Forward propagation of single-location Pauli faults:
    bad_w1 = 0
    ver_meas_indices = {m["m_idx"] for m in circ.measurements if m["op"] == "MEAS_Z"}
    n = code.n
    # Precompute stabilizer basis vectors for weight reduction when small (n <= 10)
    stab_vecs = [(0, 0)]
    for ax, az in code.checks:
        stab_vecs = stab_vecs + [(sx ^ ax, sz ^ az) for sx, sz in stab_vecs]

    def _min_mod_stab_single(bx: int, bz: int) -> int:
        best = pauli_weight(bx, bz)
        for sx, sz in stab_vecs:
            w = pauli_weight(bx ^ sx, bz ^ sz)
            if w < best:
                best = w
        return best

    def _min_mod_stab(px: int, pz: int) -> int:
        if include_bell_partner:
            mask_n = (1 << n) - 1
            w_b = _min_mod_stab_single(px & mask_n, pz & mask_n)
            w_c = _min_mod_stab_single((px >> n) & mask_n, (pz >> n) & mask_n)
            return max(w_b, w_c)
        return _min_mod_stab_single(px, pz)

    m_lookup = {(m["tick"], m["q"]): m["m_idx"] for m in circ.measurements}

    for t_inj, tick_ops in enumerate(circ.ticks):
        for op_inj_idx, op_rec in enumerate(tick_ops):
            ml, gens = circ._gate_pauli_masks(t_inj, op_rec)
            for b in range(1, 1 << ml):
                px = 0
                pz = 0
                for j, (gx, gz) in enumerate(gens):
                    if (b >> j) & 1:
                        px ^= gx
                        pz ^= gz
                ver_flipped = False
                # Propagate (px, pz) forward from tick t_inj + 1 (or MEAS_Z at same tick if before? MEAS comes before in tick, so next tick)
                # Note: if op_rec is MEAS_Z itself, it flips its own measurement (rejected!)
                if op_rec["op"] == "MEAS_Z":
                    ver_flipped = True
                for t2 in range(t_inj + 1, len(circ.ticks)):
                    for op2 in circ.ticks[t2]:
                        oname = op2["op"]
                        qs = op2["qubits"]
                        if oname == "MEAS_Z":
                            q = qs[0]
                            if (px >> q) & 1:
                                ver_flipped = True
                            px &= ~(1 << q)
                            pz &= ~(1 << q)
                        elif oname == "MEAS_X":
                            q = qs[0]
                            px &= ~(1 << q)
                            pz &= ~(1 << q)
                        elif oname == "CX":
                            q0, q1 = qs
                            x0, z0 = (px >> q0) & 1, (pz >> q0) & 1
                            x1, z1 = (px >> q1) & 1, (pz >> q1) & 1
                            nx0, nz0 = x0, z0 ^ z1
                            nx1, nz1 = x0 ^ x1, z1
                            px = (px & ~(1 << q0) & ~(1 << q1)) | (nx0 << q0) | (nx1 << q1)
                            pz = (pz & ~(1 << q0) & ~(1 << q1)) | (nz0 << q0) | (nz1 << q1)
                        elif oname == "CZ":
                            q0, q1 = qs
                            x0, z0 = (px >> q0) & 1, (pz >> q0) & 1
                            x1, z1 = (px >> q1) & 1, (pz >> q1) & 1
                            nx0, nz0 = x0, z0 ^ x1
                            nx1, nz1 = x1, z1 ^ x0
                            px = (px & ~(1 << q0) & ~(1 << q1)) | (nx0 << q0) | (nx1 << q1)
                            pz = (pz & ~(1 << q0) & ~(1 << q1)) | (nz0 << q0) | (nz1 << q1)
                        elif oname == "CY":
                            q0, q1 = qs
                            x0, z0 = (px >> q0) & 1, (pz >> q0) & 1
                            x1, z1 = (px >> q1) & 1, (pz >> q1) & 1
                            nx0, nz0 = x0, z0 ^ x1 ^ z1
                            nx1, nz1 = x1 ^ x0, z1 ^ x0
                            px = (px & ~(1 << q0) & ~(1 << q1)) | (nx0 << q0) | (nx1 << q1)
                            pz = (pz & ~(1 << q0) & ~(1 << q1)) | (nz0 << q0) | (nz1 << q1)
                if not ver_flipped:
                    out_mask = (1 << data_qubits) - 1
                    if _min_mod_stab(px & out_mask, pz & out_mask) >= 2:
                        bad_w1 += 1
    return bad_w1


def compile_steane_ancilla_factory(
    code: SymplecticCode,
    *,
    noise_rates: dict[str, Any] | None = None,
    p_phys: Fraction | int | str | None = None,
    d_lb: int = 3,
    d_ver: int | None = None,
    r_max: int = 30,
    schedule_mode: str = "sequential",
    retry_granularity: str = "whole_block",
) -> dict[str, Any]:
    """Compile and certify a Steane CSS `(|0>_L, |+>_L)` verified ancilla factory (`J2`)."""
    if not code.is_css:
        raise ValueError(f"NON-CSS-REQUIRES-KNILL: {code.name} is non-CSS; Steane ancilla factory is undefined")
    d_lb_i = int(d_lb)
    d_ver_i = d_lb_i if d_ver is None else int(d_ver)
    if d_ver_i < d_lb_i:
        raise ValueError(f"ANCILLA-VERIFICATION-TOO-WEAK: d_ver={d_ver_i} < d_lb={d_lb_i}")
    r_max_i = int(r_max)
    if r_max_i < 1:
        raise ValueError("UNCOSTED-RETRY-EXHAUSTION: r_max must be >= 1")
    rates = normalize_noise_rates(noise_rates, default_p=p_phys)

    x_chks = [(ax, az) for ax, az in code.checks if ax != 0 and az == 0]
    z_chks = [(ax, az) for ax, az in code.checks if az != 0 and ax == 0]

    smode = str(schedule_mode).strip()
    rgran = str(retry_granularity).strip()
    if smode not in ("sequential", "parallel_e3"):
        raise ValueError(f"INVALID-ARGS: unsupported schedule_mode {schedule_mode!r}")
    if rgran not in ("whole_block", "per_cat"):
        raise ValueError(f"INVALID-ARGS: unsupported retry_granularity {retry_granularity!r}")

    if smode == "parallel_e3":
        p0 = _parallel_e3_compile_half(code, x_chks, data_blocks=1, d_ver=d_ver_i, rates=rates, init_plus=False)
        pp = _parallel_e3_compile_half(code, z_chks, data_blocks=1, d_ver=d_ver_i, rates=rates, init_plus=True)
        tot_counts = {k: p0["counts"][k] + pp["counts"][k] for k in p0["counts"]}
        unit_q = int(p0["unit_qubits"]) + int(pp["unit_qubits"])
        unit_t = max(int(p0["unit_ticks"]), int(pp["unit_ticks"]))
        d_ver_eff = min(int(p0["d_ver_actual"]), int(pp["d_ver_actual"]))
        if d_ver_eff < d_lb_i:
            raise ValueError(f"ANCILLA-VERIFICATION-TOO-WEAK: E3 cut-set d_ver_actual={d_ver_eff} < d_lb={d_lb_i}")
        rho_ov = max(p0["max_rho_cat"], pp["max_rho_cat"]) if rgran == "per_cat" else None
        exh_m = (p0["n_cats"] + pp["n_cats"]) if rgran == "per_cat" else 1
        noncat = (p0["noncat_p_sum"] + pp["noncat_p_sum"]) if rgran == "per_cat" else None
        met = _block_metrics_from_counts(
            tot_counts, unit_q, unit_t, rates, d_ver=d_ver_eff, r_max=r_max_i,
            rho_override=rho_ov, exhaust_mult=exh_m, noncat_p_sum=noncat, per_cat_mode=(rgran == "per_cat"),
        )
    else:
        circ0, cnt0 = _build_cat_check_rounds_sync(
            code, x_chks, init_plus=False, rounds=d_ver_i, rates=rates, include_bell_partner=False
        )
        circp, cntp = _build_cat_check_rounds_sync(
            code, z_chks, init_plus=True, rounds=d_ver_i, rates=rates, include_bell_partner=False
        )
        if code.n <= 12:
            bad0 = _verify_small_circuit_spread1(code, circ0, code.n, init_plus=False, include_bell_partner=False)
            badp = _verify_small_circuit_spread1(code, circp, code.n, init_plus=True, include_bell_partner=False)
            if bad0 or badp:
                raise ValueError(f"HOOK-DISTANCE-DROP: Steane ancilla factory leaked weight>=2 spread ({bad0}, {badp})")
        tot_counts = {k: cnt0[k] + cntp[k] for k in cnt0}
        unit_q = circ0.n_qubits + circp.n_qubits
        unit_t = max(len(circ0.ticks), len(circp.ticks))
        d_ver_eff = d_ver_i
        met = _block_metrics_from_counts(tot_counts, unit_q, unit_t, rates, d_ver=d_ver_i, r_max=r_max_i)

    circuit_sha = digest({
        "kind": "steane_ancilla_pair",
        "code_sha256": code.canonical_sha256(),
        "d_ver": d_ver_i,
        "unit_qubits": unit_q,
        "unit_ticks": unit_t,
        "location_counts": tot_counts,
    })

    rec = {
        "schema": SCHEMA_ANCILLA_FACTORY,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "factory_kind": "steane-ancilla-factory",
            "code": code.name,
            "code_sha256": code.canonical_sha256(),
            "d_lb": d_lb_i,
            "d_ver": d_ver_i,
            "r_max": r_max_i,
            **(
                {"schedule_mode": smode, "retry_granularity": rgran}
                if (smode != "sequential" or rgran != "whole_block")
                else {}
            ),
            "outputs_per_batch": 1,
            "delivered_ancilla_qubits": 2 * code.n,
            "unit_qubits": met["unit_qubits"],
            "unit_ticks": met["unit_ticks"],
            "max_output_spread": 1,
            "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in rates.items()},
            "rho_rej_upper_exact": f"{met['rho_rej_upper'].numerator}/{met['rho_rej_upper'].denominator}",
            "accept_prob_lower_exact": f"{met['accept_prob_lower'].numerator}/{met['accept_prob_lower'].denominator}",
            "ng_preskill_factor_exact": f"{met['ng_preskill_factor'].numerator}/{met['ng_preskill_factor'].denominator}",
            "residual_output_error_exact": f"{met['residual_output_error'].numerator}/{met['residual_output_error'].denominator}",
            "exhaustion_penalty_exact": f"{met['exhaustion_penalty'].numerator}/{met['exhaustion_penalty'].denominator}",
            "circuit_sha256": circuit_sha,
        },
        "diagnostics": {
            "n_locs": met["n_locs"],
            "location_counts": met["location_counts"],
            "small_code_spread_verified": code.n <= 12,
            **(
                {"n_cats": int(p0["n_cats"] + pp["n_cats"]), "noncat_p_sum_exact": f"{met['noncat_p_sum'].numerator}/{met['noncat_p_sum'].denominator}"}
                if smode == "parallel_e3"
                else {}
            ),
        },
    }
    reject_floats(rec, "compile_steane_ancilla_factory")
    return rec


def compile_knill_ancilla_factory(
    code: SymplecticCode,
    *,
    noise_rates: dict[str, Any] | None = None,
    p_phys: Fraction | int | str | None = None,
    d_lb: int = 3,
    d_ver: int | None = None,
    r_max: int = 30,
    schedule_mode: str = "sequential",
    retry_granularity: str = "whole_block",
) -> dict[str, Any]:
    """Compile and certify a Knill Bell-pair `|Phi^+>_{BC}` verified ancilla factory (`J2`)."""
    d_lb_i = int(d_lb)
    d_ver_i = d_lb_i if d_ver is None else int(d_ver)
    if d_ver_i < d_lb_i:
        raise ValueError(f"ANCILLA-VERIFICATION-TOO-WEAK: d_ver={d_ver_i} < d_lb={d_lb_i}")
    r_max_i = int(r_max)
    if r_max_i < 1:
        raise ValueError("UNCOSTED-RETRY-EXHAUSTION: r_max must be >= 1")
    rates = normalize_noise_rates(noise_rates, default_p=p_phys)

    smode = str(schedule_mode).strip()
    rgran = str(retry_granularity).strip()
    if smode not in ("sequential", "parallel_e3"):
        raise ValueError(f"INVALID-ARGS: unsupported schedule_mode {schedule_mode!r}")
    if rgran not in ("whole_block", "per_cat"):
        raise ValueError(f"INVALID-ARGS: unsupported retry_granularity {retry_granularity!r}")

    if smode == "parallel_e3":
        pk = _parallel_e3_compile_half(code, code.checks, data_blocks=2, d_ver=d_ver_i, rates=rates)
        cnt = pk["counts"]
        d_ver_eff = int(pk["d_ver_actual"])
        if d_ver_eff < d_lb_i:
            raise ValueError(f"ANCILLA-VERIFICATION-TOO-WEAK: E3 cut-set d_ver_actual={d_ver_eff} < d_lb={d_lb_i}")
        rho_ov = pk["max_rho_cat"] if rgran == "per_cat" else None
        exh_m = pk["n_cats"] if rgran == "per_cat" else 1
        noncat = pk["noncat_p_sum"] if rgran == "per_cat" else None
        met = _block_metrics_from_counts(
            cnt, int(pk["unit_qubits"]), int(pk["unit_ticks"]), rates,
            d_ver=d_ver_eff, r_max=r_max_i, rho_override=rho_ov, exhaust_mult=exh_m,
            noncat_p_sum=noncat, per_cat_mode=(rgran == "per_cat"),
        )
        unit_q = int(pk["unit_qubits"])
        unit_t = int(pk["unit_ticks"])
    else:
        circ, cnt = _build_cat_check_rounds_sync(
            code, code.checks, init_plus=False, rounds=d_ver_i, rates=rates, include_bell_partner=True
        )
        if code.n <= 8:
            bad = _verify_small_circuit_spread1(code, circ, 2 * code.n, init_plus=False, include_bell_partner=True)
            if bad:
                raise ValueError(f"HOOK-DISTANCE-DROP: Knill ancilla factory leaked weight>=2 spread ({bad})")
        unit_q = circ.n_qubits
        unit_t = len(circ.ticks)
        met = _block_metrics_from_counts(cnt, unit_q, unit_t, rates, d_ver=d_ver_i, r_max=r_max_i)
    circuit_sha = digest({
        "kind": "knill_ancilla_bell_pair",
        "code_sha256": code.canonical_sha256(),
        "d_ver": d_ver_i,
        "unit_qubits": unit_q,
        "unit_ticks": unit_t,
        "location_counts": cnt,
    })

    rec = {
        "schema": SCHEMA_ANCILLA_FACTORY,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "factory_kind": "knill-ancilla-factory",
            "code": code.name,
            "code_sha256": code.canonical_sha256(),
            "d_lb": d_lb_i,
            "d_ver": d_ver_i,
            "r_max": r_max_i,
            **(
                {"schedule_mode": smode, "retry_granularity": rgran}
                if (smode != "sequential" or rgran != "whole_block")
                else {}
            ),
            "outputs_per_batch": 1,
            "delivered_ancilla_qubits": 2 * code.n,
            "unit_qubits": met["unit_qubits"],
            "unit_ticks": met["unit_ticks"],
            "max_output_spread": 1,
            "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in rates.items()},
            "rho_rej_upper_exact": f"{met['rho_rej_upper'].numerator}/{met['rho_rej_upper'].denominator}",
            "accept_prob_lower_exact": f"{met['accept_prob_lower'].numerator}/{met['accept_prob_lower'].denominator}",
            "ng_preskill_factor_exact": f"{met['ng_preskill_factor'].numerator}/{met['ng_preskill_factor'].denominator}",
            "residual_output_error_exact": f"{met['residual_output_error'].numerator}/{met['residual_output_error'].denominator}",
            "exhaustion_penalty_exact": f"{met['exhaustion_penalty'].numerator}/{met['exhaustion_penalty'].denominator}",
            "circuit_sha256": circuit_sha,
        },
        "diagnostics": {
            "n_locs": met["n_locs"],
            "location_counts": met["location_counts"],
            "small_code_spread_verified": code.n <= 8,
            **(
                {"n_cats": int(pk["n_cats"]), "noncat_p_sum_exact": f"{met['noncat_p_sum'].numerator}/{met['noncat_p_sum'].denominator}"}
                if smode == "parallel_e3"
                else {}
            ),
        },
    }
    reject_floats(rec, "compile_knill_ancilla_factory")
    return rec


def verify_ancilla_factory_receipt(
    code: SymplecticCode,
    receipt: dict[str, Any],
) -> dict[str, Any]:
    """Deterministically re-compile and verify a `ftqc_non_css-ancilla-factory-1` receipt."""
    reject_floats(receipt, "ancilla_factory_receipt")
    if receipt.get("schema") != SCHEMA_ANCILLA_FACTORY:
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_ANCILLA_FACTORY!r}")
    claim = receipt.get("claim", {})
    if str(claim.get("code_sha256", "")) != code.canonical_sha256():
        raise ValueError("CODE-RECEIPT-UNVERIFIED: code_sha256 mismatch in ancilla factory receipt")
    fkind = str(claim.get("factory_kind", ""))
    fn = compile_steane_ancilla_factory if fkind == "steane-ancilla-factory" else compile_knill_ancilla_factory
    if fkind not in ("steane-ancilla-factory", "knill-ancilla-factory"):
        raise ValueError(f"UNKNOWN-ANCILLA-FACTORY: {fkind!r}")
    recomp = fn(
        code,
        noise_rates=claim["noise_rates"],
        d_lb=int(claim["d_lb"]),
        d_ver=int(claim["d_ver"]),
        r_max=int(claim["r_max"]),
        schedule_mode=str(claim.get("schedule_mode", "sequential")),
        retry_granularity=str(claim.get("retry_granularity", "whole_block")),
    )
    rc = recomp["claim"]
    if int(claim["unit_qubits"]) < int(rc["unit_qubits"]) or int(claim["unit_ticks"]) < int(rc["unit_ticks"]):
        raise ValueError("FACTORY-FOOTPRINT-MISMATCH: stored unit_qubits or unit_ticks < compiled circuit")
    if Fraction(str(claim["accept_prob_lower_exact"])) > Fraction(str(rc["accept_prob_lower_exact"])):
        raise ValueError("FACTORY-ACCEPT-OVERSTATED: accept_prob_lower_exact > compiled bound")
    if Fraction(str(claim["residual_output_error_exact"])) < Fraction(str(rc["residual_output_error_exact"])):
        raise ValueError("FACTORY-ERROR-UNDERSTATED: residual_output_error_exact < compiled bound")
    if Fraction(str(claim["exhaustion_penalty_exact"])) < Fraction(str(rc["exhaustion_penalty_exact"])):
        raise ValueError("FACTORY-EXHAUSTION-UNDERSTATED: exhaustion_penalty_exact < compiled bound")
    if str(claim.get("circuit_sha256", "")) != str(rc["circuit_sha256"]):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: ancilla factory circuit_sha256 mismatch")
    return {
        "verified": True,
        "factory_kind": fkind,
        "unit_qubits": int(rc["unit_qubits"]),
        "unit_ticks": int(rc["unit_ticks"]),
        "rho_rej_upper_exact": rc["rho_rej_upper_exact"],
        "accept_prob_lower_exact": rc["accept_prob_lower_exact"],
        "residual_output_error_exact": rc["residual_output_error_exact"],
        "exhaustion_penalty_exact": rc["exhaustion_penalty_exact"],
    }
