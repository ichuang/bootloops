"""Compiled & Verified Steane/Knill Ancilla Factories for Closed-Box FTQC (`J2`).

Compiles explicit discrete-tick `SyncCircuit` preparation and verification circuits
with mandatory live-wire `IDLE`s and exact rational pricing across all five location
types `(p_2q, p_1q, p_idle, p_prep, p_meas)`.

Zero IEEE-754 floats; Python 3.10+ standard library + `fractions.Fraction` only.
"""

from __future__ import annotations

from fractions import Fraction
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


def _block_metrics_from_counts(
    counts: dict[str, int],
    n_qubits: int,
    n_ticks: int,
    rates: dict[str, Fraction],
    *,
    d_ver: int,
    r_max: int,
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
    if p_sum >= Fraction(1, 2):
        raise ValueError(
            f"ANCILLA-ACCEPTANCE-TOO-LOW: union rejection bound {p_sum} >= 1/2"
        )
    rho_rej = p_sum
    acc_lower = Fraction(1, 1) - rho_rej
    ng_factor = (Fraction(1, 1) - rho_rej) ** -1 if rho_rej > 0 else Fraction(1, 1)
    exh_pen = (rho_rej ** int(r_max)) if rho_rej > 0 else Fraction(0, 1)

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

    # Parallel preparation of |0>_L and |+>_L in one factory box
    tot_counts = {k: cnt0[k] + cntp[k] for k in cnt0}
    unit_q = circ0.n_qubits + circp.n_qubits
    unit_t = max(len(circ0.ticks), len(circp.ticks))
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

    circ, cnt = _build_cat_check_rounds_sync(
        code, code.checks, init_plus=False, rounds=d_ver_i, rates=rates, include_bell_partner=True
    )
    if code.n <= 8:
        bad = _verify_small_circuit_spread1(code, circ, 2 * code.n, init_plus=False, include_bell_partner=True)
        if bad:
            raise ValueError(f"HOOK-DISTANCE-DROP: Knill ancilla factory leaked weight>=2 spread ({bad})")

    met = _block_metrics_from_counts(cnt, circ.n_qubits, len(circ.ticks), rates, d_ver=d_ver_i, r_max=r_max_i)
    circuit_sha = digest({
        "kind": "knill_ancilla_bell_pair",
        "code_sha256": code.canonical_sha256(),
        "d_ver": d_ver_i,
        "unit_qubits": circ.n_qubits,
        "unit_ticks": len(circ.ticks),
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
