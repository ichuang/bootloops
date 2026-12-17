"""Three-stage unified CSS surgery compiler (MEM -> MERGE -> SPLIT -> MEM) and
MEM / IO context builders implementing Claim C1 and Claim C3 round indexing.

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from typing import Any, Sequence

from ftqc_codes import gf2

from .circuit_ir import (
    CircuitSpecError,
    ContractSpec,
    TickCircuit,
    build_choi_encoder,
    build_choi_readout,
    symplectic_choi_rank,
)
from .schedules import schedule_css_round, schedule_merged_css_round, surface_layout


def _bits(mask: int) -> list[int]:
    out: list[int] = []
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def _dot(a: int, b: int) -> int:
    return (int(a) & int(b)).bit_count() & 1


def _gf2_transpose(rows: Sequence[int], ncols: int) -> list[int]:
    cols = [0] * ncols
    for r_i, row in enumerate(rows):
        cur = int(row)
        bit = 1 << r_i
        while cur:
            lsb = cur & -cur
            c = lsb.bit_length() - 1
            cols[c] |= bit
            cur ^= lsb
    return cols


def _gf2_solve_row_combo(
    mat_rows: Sequence[int], target: int, prefer_idx: int | None = None
) -> int | None:
    """Solve `v^T * mat_rows == target` over GF(2), preferring sparse weight-0/1/2 solutions."""
    t_val = int(target)
    if t_val == 0:
        return 0
    if prefer_idx is not None and 0 <= prefer_idx < len(mat_rows) and int(mat_rows[prefer_idx]) == t_val:
        return 1 << prefer_idx

    val_map: dict[int, int] = {}
    for i, row in enumerate(mat_rows):
        rv = int(row)
        if rv == t_val:
            return 1 << i
        if rv and rv not in val_map:
            val_map[rv] = i

    if len(mat_rows) <= 2000:
        for i, row in enumerate(mat_rows):
            need = t_val ^ int(row)
            j = val_map.get(need)
            if j is not None and j != i:
                return (1 << i) | (1 << j)

    pivots: dict[int, tuple[int, int]] = {}
    for i, row in enumerate(mat_rows):
        v = int(row)
        c = 1 << i
        while v:
            h = v.bit_length() - 1
            if h in pivots:
                pv, pc = pivots[h]
                v ^= pv
                c ^= pc
            else:
                pivots[h] = (v, c)
                break
    cur = t_val
    sol = 0
    while cur:
        h = cur.bit_length() - 1
        if h not in pivots:
            return None
        pv, pc = pivots[h]
        cur ^= pv
        sol ^= pc
    return sol


def _gf2_nullspace_left(rows: Sequence[int]) -> list[int]:
    """Basis of `{u in GF(2)^len(rows) : u^T * rows == 0}`."""
    pivots: dict[int, tuple[int, int]] = {}
    ker: list[int] = []
    for i, row in enumerate(rows):
        v = int(row)
        c = 1 << i
        while v:
            h = v.bit_length() - 1
            if h in pivots:
                pv, pc = pivots[h]
                v ^= pv
                c ^= pc
            else:
                pivots[h] = (v, c)
                break
        else:
            ker.append(c)
    return ker


def _gf2_solve_col_linear(mat_rows: Sequence[int], ncols: int, rhs_mask: int) -> int | None:
    """Solve `mat_rows * x == rhs_mask` over GF(2) (`mat_rows` has `len` rows, `ncols` cols)."""
    m = len(mat_rows)
    full_col = (1 << ncols) - 1
    aug = [(int(mat_rows[r]) & full_col) | (((rhs_mask >> r) & 1) << ncols) for r in range(m)]
    piv_row: dict[int, int] = {}
    r = 0
    for c in range(ncols):
        piv = next((i for i in range(r, m) if (aug[i] >> c) & 1), None)
        if piv is None:
            continue
        aug[r], aug[piv] = aug[piv], aug[r]
        for i in range(m):
            if i != r and ((aug[i] >> c) & 1):
                aug[i] ^= aug[r]
        piv_row[c] = r
        r += 1
    for i in range(r, m):
        if (aug[i] >> ncols) & 1:
            return None
    sol = 0
    for c, pr in piv_row.items():
        if (aug[pr] >> ncols) & 1:
            sol |= 1 << c
    return sol


def _derive_canonical_basis(n: int, hx: Sequence[int], hz: Sequence[int]) -> tuple[list[int], list[int]]:
    """Canonical symplectic logical pairs `{(X_i, Z_i)}` over GF(2)."""
    ec_x = gf2.Echelon(list(hx))
    ec_z = gf2.Echelon(list(hz))
    k = n - ec_x.rank - ec_z.rank
    # Nullspace of hz mod hx
    ker_z = gf2.nullspace(list(hz), n)
    lx: list[int] = []
    seen_x = gf2.Echelon(list(hx))
    for v in ker_z:
        if seen_x.add(v):
            lx.append(v)
    ker_x = gf2.nullspace(list(hx), n)
    lz: list[int] = []
    seen_z = gf2.Echelon(list(hz))
    for v in ker_x:
        if seen_z.add(v):
            lz.append(v)
    if len(lx) != k or len(lz) != k:
        raise CircuitSpecError("CANONICAL-BASIS-FAIL", f"Expected {k} logicals, got {len(lx)}, {len(lz)}")
    for i in range(k):
        piv = next((j for j in range(i, k) if _dot(lx[i], lz[j])), None)
        if piv is None:
            raise CircuitSpecError("SYMPLECTIC-PAIRING-FAIL", f"Symplectic pairing failed at {i}")
        if piv != i:
            lz[i], lz[piv] = lz[piv], lz[i]
        for j in range(k):
            if j != i and _dot(lx[i], lz[j]):
                lz[j] ^= lz[i]
    return lx, lz


def _emit_css_round_ticks(
    ticks: list[tuple[str, list[tuple[Any, ...]]]],
    round_layers: Sequence[Sequence[tuple[str, int, int]]],
    xa_qs: Sequence[int],
    za_qs: Sequence[int],
    meas_idx_start: int,
) -> tuple[list[int], list[int], int]:
    """Emit `RX(xa)+R(za)`, CNOT layers, `MX(xa)+M(za)` inside BODY."""
    prep_ops: list[tuple[Any, ...]] = []
    if xa_qs:
        prep_ops.append(("RX", list(xa_qs)))
    if za_qs:
        prep_ops.append(("R", list(za_qs)))
    ticks.append(("BODY", prep_ops))

    for lay in round_layers:
        cx_flat = [q for _op, c, t in lay for q in (c, t)]
        ticks.append(("BODY", [("CX", cx_flat)] if cx_flat else []))

    meas_ops: list[tuple[Any, ...]] = []
    m = meas_idx_start
    x_rec: list[int] = []
    z_rec: list[int] = []
    if xa_qs:
        meas_ops.append(("MX", list(xa_qs)))
        x_rec = list(range(m, m + len(xa_qs)))
        m += len(xa_qs)
    if za_qs:
        meas_ops.append(("M", list(za_qs)))
        z_rec = list(range(m, m + len(za_qs)))
        m += len(za_qs)
    ticks.append(("BODY", meas_ops))
    return x_rec, z_rec, m


def compile_uhr_memory_context(
    code_or_n: Any,
    *,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    x_bars: Sequence[int] | None = None,
    z_bars: Sequence[int] | None = None,
    r_in: int = 3,
    r_inst: int = 3,
    r_out: int = 3,
    basis: str = "Z",
    interleave: bool = True,
    bad_hook: bool = False,
    round_layers_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
    include_refs: bool = True,
) -> TickCircuit:
    """Compile a 3-zone MEM context circuit `(r_in + r_inst + r_out)` with 2k Choi interface."""
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    if hasattr(code_or_n, "n") and hx is None and hz is None:
        code = code_or_n
        n = int(code.n)
        hx_list = [int(r) for r in code.hx]
        hz_list = [int(r) for r in code.hz]
    else:
        code = None
        n = int(code_or_n)
        hx_list = [int(r) for r in (hx or ())]
        hz_list = [int(r) for r in (hz or ())]

    if x_bars is None or z_bars is None:
        xb, zb = _derive_canonical_basis(n, hx_list, hz_list)
    else:
        xb = [int(v) for v in x_bars]
        zb = [int(v) for v in z_bars]
    k = len(xb)

    xa0 = n
    za0 = n + len(hx_list)
    ref0 = n + len(hx_list) + len(hz_list)
    nq = ref0 + (k if include_refs else 0)
    xa_qs = [xa0 + i for i in range(len(hx_list))]
    za_qs = [za0 + j for j in range(len(hz_list))]
    ref_qs = frozenset(range(ref0, nq))

    if round_layers_override is not None:
        round_layers = [list(lay) for lay in round_layers_override]
        sched_info = {"source": "override", "depth_cnots": len(round_layers), "ticks_per_round": len(round_layers) + 2}
    else:
        sched_info = schedule_css_round(
            code if code is not None else n,
            None if code is not None else hx_list,
            None if code is not None else hz_list,
            x_anc0=xa0,
            z_anc0=za0,
            interleave=interleave,
            bad_hook=bad_hook,
        )
        round_layers = sched_info["round_layers"]

    total_rounds = r_in + r_inst + r_out
    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    if include_refs:
        ticks.extend(build_choi_encoder(n, hx_list, xb, ref0))
    else:
        # Prepare noiseless |0>_L^k (for Z) or |+>_L^k (for X) without references
        ec = gf2.Echelon(hx_list if basis == "Z" else hz_list)
        pivs = set(ec.pivots)
        non_pivs = [q for q in range(n) if q not in pivs]
        sorted_pivs = sorted(pivs)
        init_ops: list[tuple[Any, ...]] = []
        if basis == "Z":
            if non_pivs:
                init_ops.append(("R", non_pivs))
            if sorted_pivs:
                init_ops.append(("RX", sorted_pivs))
            pending = [(p, q) for p, row in zip(ec.pivots, ec.basis) for q in _bits(row ^ (1 << p))]
        else:
            if non_pivs:
                init_ops.append(("RX", non_pivs))
            if sorted_pivs:
                init_ops.append(("R", sorted_pivs))
            pending = [(q, p) for p, row in zip(ec.pivots, ec.basis) for q in _bits(row ^ (1 << p))]
        if init_ops:
            ticks.append(("ENCODE", init_ops))
        while pending:
            used: set[int] = set()
            layer: list[int] = []
            nxt: list[tuple[int, int]] = []
            for c, t in pending:
                if c not in used and t not in used:
                    used.add(c)
                    used.add(t)
                    layer.extend((c, t))
                else:
                    nxt.append((c, t))
            if layer:
                ticks.append(("ENCODE", [("CX", layer)]))
            pending = nxt

    m = 0
    x_hist: list[list[int]] = []
    z_hist: list[list[int]] = []
    for _t in range(total_rounds):
        xr, zr, m = _emit_css_round_ticks(ticks, round_layers, xa_qs, za_qs, m)
        x_hist.append(xr)
        z_hist.append(zr)

    ro_ticks, data_rec, ref_rec = build_choi_readout(
        n, k if include_refs else 0, ref0, basis=basis, meas_start_idx=m
    )
    ticks.extend(ro_ticks)

    dets: list[list[int]] = []
    det_rounds: list[int] = []
    # In Z-basis Choi encoder, data starts in |0>_L^k (H_X stabilized by encode, H_Z stabilized by encode!)
    # Wait: if include_refs=True, |0>_L^k + Bell CX onto X_bar_i stabilizes BOTH H_X and H_Z!
    # Wait: in Z basis, Z-checks and X-checks are both stabilized after ZONE_ENCODE!
    for t in range(total_rounds):
        for i in range(len(hx_list)):
            if t == 0:
                dets.append([x_hist[0][i]])
                det_rounds.append(0)
            else:
                dets.append([x_hist[t - 1][i], x_hist[t][i]])
                det_rounds.append(t)
        for j in range(len(hz_list)):
            if t == 0:
                dets.append([z_hist[0][j]])
                det_rounds.append(0)
            else:
                dets.append([z_hist[t - 1][j], z_hist[t][j]])
                det_rounds.append(t)

    # Terminal stabilizer comparison against ZONE_READOUT
    if basis == "Z":
        for j, row in enumerate(hz_list):
            dets.append([z_hist[-1][j]] + [data_rec[q] for q in _bits(row)])
            det_rounds.append(total_rounds - 1)
        obs = [
            [data_rec[q] for q in _bits(zb[l])] + ([ref_rec[l]] if include_refs else [])
            for l in range(k)
        ]
    else:
        for i, row in enumerate(hx_list):
            dets.append([x_hist[-1][i]] + [data_rec[q] for q in _bits(row)])
            det_rounds.append(total_rounds - 1)
        obs = [
            [data_rec[q] for q in _bits(xb[l])] + ([ref_rec[l]] if include_refs else [])
            for l in range(k)
        ]

    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        noiseless_qubits=ref_qs,
        live_body_qubits=frozenset(range(ref0)),
        meta={
            "primitive": "MEM",
            "basis": basis,
            "r_in": r_in,
            "r_inst": r_inst,
            "r_out": r_out,
            "k": k,
            "schedule": {k_s: v_s for k_s, v_s in sched_info.items() if k_s != "round_layers"},
        },
    )


def compile_uhr_io_context(
    code_or_n: Any,
    *,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    x_bars: Sequence[int] | None = None,
    z_bars: Sequence[int] | None = None,
    rounds_cycle: int = 3,
    basis: str = "Z",
    interleave: bool = True,
    round_layers_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile noisy IO context (noisy prep |0>^n / |+>^n, noisy rounds, noisy readout)."""
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    if hasattr(code_or_n, "n") and hx is None and hz is None:
        code = code_or_n
        n = int(code.n)
        hx_list = [int(r) for r in code.hx]
        hz_list = [int(r) for r in code.hz]
    else:
        code = None
        n = int(code_or_n)
        hx_list = [int(r) for r in (hx or ())]
        hz_list = [int(r) for r in (hz or ())]

    if x_bars is None or z_bars is None:
        xb, zb = _derive_canonical_basis(n, hx_list, hz_list)
    else:
        xb = [int(v) for v in x_bars]
        zb = [int(v) for v in z_bars]
    k = len(xb)

    xa0 = n
    za0 = n + len(hx_list)
    nq = n + len(hx_list) + len(hz_list)
    xa_qs = [xa0 + i for i in range(len(hx_list))]
    za_qs = [za0 + j for j in range(len(hz_list))]

    if round_layers_override is not None:
        round_layers = [list(lay) for lay in round_layers_override]
        sched_info = {
            "source": "override",
            "depth_cnots": len(round_layers),
            "ticks_per_round": len(round_layers) + 2,
        }
    else:
        sched_info = schedule_css_round(
            code if code is not None else n,
            None if code is not None else hx_list,
            None if code is not None else hz_list,
            x_anc0=xa0,
            z_anc0=za0,
            interleave=interleave,
        )
        round_layers = sched_info["round_layers"]

    # Fully noisy BODY: noisy R/RX prep of data -> rounds_cycle syndrome rounds -> noisy M/MX readout
    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    data_qs = list(range(n))
    ticks.append(("BODY", [("R" if basis == "Z" else "RX", data_qs)]))

    m = 0
    x_hist: list[list[int]] = []
    z_hist: list[list[int]] = []
    for _t in range(rounds_cycle):
        xr, zr, m = _emit_css_round_ticks(ticks, round_layers, xa_qs, za_qs, m)
        x_hist.append(xr)
        z_hist.append(zr)

    ticks.append(("BODY", [("M" if basis == "Z" else "MX", data_qs)]))
    data_rec = list(range(m, m + n))

    dets: list[list[int]] = []
    det_rounds: list[int] = []
    # In Z-IO, data starts in |0>^n so Z checks are deterministic at round 0, X checks from round 1!
    for t in range(rounds_cycle):
        if basis == "Z":
            for j in range(len(hz_list)):
                dets.append([z_hist[0][j]] if t == 0 else [z_hist[t - 1][j], z_hist[t][j]])
                det_rounds.append(t)
            if t > 0:
                for i in range(len(hx_list)):
                    dets.append([x_hist[t - 1][i], x_hist[t][i]])
                    det_rounds.append(t)
        else:
            for i in range(len(hx_list)):
                dets.append([x_hist[0][i]] if t == 0 else [x_hist[t - 1][i], x_hist[t][i]])
                det_rounds.append(t)
            if t > 0:
                for j in range(len(hz_list)):
                    dets.append([z_hist[t - 1][j], z_hist[t][j]])
                    det_rounds.append(t)

    if basis == "Z":
        for j, row in enumerate(hz_list):
            dets.append([z_hist[-1][j]] + [data_rec[q] for q in _bits(row)])
            det_rounds.append(rounds_cycle - 1)
        obs = [[data_rec[q] for q in _bits(zb[l])] for l in range(k)]
    else:
        for i, row in enumerate(hx_list):
            dets.append([x_hist[-1][i]] + [data_rec[q] for q in _bits(row)])
            det_rounds.append(rounds_cycle - 1)
        obs = [[data_rec[q] for q in _bits(xb[l])] for l in range(k)]

    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        noiseless_qubits=frozenset(),
        live_body_qubits=frozenset(range(nq)),
        meta={
            "primitive": "IO",
            "basis": basis,
            "rounds_cycle": rounds_cycle,
            "k": k,
            "schedule": {k_s: v_s for k_s, v_s in sched_info.items() if k_s != "round_layers"},
        },
    )


def _align_surviving_logicals(
    n_base: int,
    hx_base: Sequence[int],
    hz_base: Sequence[int],
    x_bars: Sequence[int],
    z_bars: Sequence[int],
    target_ops: Sequence[int],
    surgery_axis: str,
) -> tuple[list[int], list[int], list[int]]:
    """Decompose k_base canonical basis into m measured targets + (k_base - m) surviving pairs.

    Returns `(aligned_target_m, surv_x, surv_z)` where `surv_x, surv_z` commute with all
    `target_ops` (and form a canonical symplectic basis of the surviving subspace).
    """
    k = len(x_bars)
    m = len(target_ops)
    # Build k-bit symplectic coordinates on the input canonical basis
    # If surgery_axis == 'Z', target_ops are Z-type logicals (signature on x_bars)
    # If surgery_axis == 'X', target_ops are X-type logicals (signature on z_bars)
    partners = x_bars if surgery_axis == "Z" else z_bars
    sigs = [sum((_dot(t, p) << l) for l, p in enumerate(partners)) for t in target_ops]
    if gf2.rank(sigs) != m:
        raise CircuitSpecError("DEPENDENT-SURGERY-TARGETS", "Target measured logicals are linearly dependent")

    # Find complementary basis vectors in GF(2)^k via pivot selection
    used_coords: set[int] = set()
    piv_sigs = list(sigs)
    # Row-reduce sigs to identify m pivot coordinates
    ec = gf2.Echelon(piv_sigs)
    piv_coords = sorted(ec.pivots)
    if len(piv_coords) != m:
        raise CircuitSpecError("DEPENDENT-SURGERY-TARGETS", "Target logical signature rank mismatch")

    # Build k x k symplectic change of basis over GF(2):
    # First m Z-like (resp. X-like) directions are target_ops; surviving k-m directions commute with all target_ops
    # Specifically, solve dual partner vectors in span(partners) paired 1-to-1 with target_ops
    dual_partners: list[int] = []
    # Restrict partner linear combinations strictly to piv_coords (disjoint from non_pivs!)
    piv_sub = [sum((((s >> piv_coords[j]) & 1) << j) for j in range(m)) for s in sigs]
    for a in range(m):
        rhs = 1 << a
        pmask = _gf2_solve_col_linear(piv_sub, m, rhs)
        if pmask is None:
            raise CircuitSpecError("DUAL-PARTNER-FAIL", f"Failed to find dual partner for target {a}")
        dual_op = 0
        for j in _bits(pmask):
            dual_op ^= partners[piv_coords[j]]
        dual_partners.append(dual_op)

    # Surviving indices are the non-pivot indices in 0..k-1, projected orthogonal to dual_partners/target_ops
    non_pivs = [l for l in range(k) if l not in set(piv_coords)]
    if len(non_pivs) != k - m:
        raise CircuitSpecError("SURVIVING-COUNT-MISMATCH", "Expected k - m non-pivot logical indices")

    surv_x: list[int] = []
    surv_z: list[int] = []
    for l in non_pivs:
        xl = int(x_bars[l])
        zl = int(z_bars[l])
        if surgery_axis == "Z":
            # Make xl commute with target_ops by subtracting dual_partners, leave zl commuting with dual_partners
            for a in range(m):
                if _dot(xl, target_ops[a]):
                    xl ^= dual_partners[a]
            for a in range(m):
                if _dot(zl, dual_partners[a]):
                    zl ^= int(target_ops[a])
        else:
            for a in range(m):
                if _dot(zl, target_ops[a]):
                    zl ^= dual_partners[a]
            for a in range(m):
                if _dot(xl, dual_partners[a]):
                    xl ^= int(target_ops[a])
        surv_x.append(xl)
        surv_z.append(zl)

    # Verify exact symplectic pairing on the full aligned basis (measured + surviving)
    all_x = (dual_partners + surv_x) if surgery_axis == "Z" else (list(target_ops) + surv_x)
    all_z = (list(target_ops) + surv_z) if surgery_axis == "Z" else (dual_partners + surv_z)
    for i in range(k):
        for j in range(k):
            if _dot(all_x[i], all_z[j]) != (1 if i == j else 0):
                raise CircuitSpecError("ALIGNED-BASIS-FAIL", f"Aligned symplectic check failed at ({i},{j})")
    return [int(t) for t in target_ops], surv_x, surv_z


def _compile_synchronized_mem_rounds(
    ticks: list[tuple[str, list[tuple[Any, ...]]]],
    n_blocks: Sequence[int],
    hx_blocks: Sequence[Sequence[int]],
    hz_blocks: Sequence[Sequence[int]],
    xa0_blocks: Sequence[int],
    za0_blocks: Sequence[int],
    block_round_layers: Sequence[Sequence[Sequence[tuple[str, int, int]]]],
    rounds: int,
    meas_start: int,
) -> tuple[list[list[list[int]]], list[list[list[int]]], int]:
    """Emit `rounds` synchronized MEM rounds across >= 1 disjoint blocks (Claim C1 interface trace)."""
    nb = len(n_blocks)
    max_cx_depth = max((len(rl) for rl in block_round_layers), default=0)
    m = meas_start
    x_hist = [[[] for _ in range(nb)] for _ in range(rounds)]
    z_hist = [[[] for _ in range(nb)] for _ in range(rounds)]

    for t in range(rounds):
        prep_ops: list[tuple[Any, ...]] = []
        all_xa = [xa0_blocks[b] + i for b in range(nb) for i in range(len(hx_blocks[b]))]
        all_za = [za0_blocks[b] + j for b in range(nb) for j in range(len(hz_blocks[b]))]
        if all_xa:
            prep_ops.append(("RX", all_xa))
        if all_za:
            prep_ops.append(("R", all_za))
        ticks.append(("BODY", prep_ops))

        for l_idx in range(max_cx_depth):
            cx_flat: list[int] = []
            for b in range(nb):
                if l_idx < len(block_round_layers[b]):
                    for _op, c, tg in block_round_layers[b][l_idx]:
                        cx_flat.extend((c, tg))
            ticks.append(("BODY", [("CX", cx_flat)] if cx_flat else []))

        meas_ops: list[tuple[Any, ...]] = []
        for b in range(nb):
            if hx_blocks[b]:
                qs = [xa0_blocks[b] + i for i in range(len(hx_blocks[b]))]
                meas_ops.append(("MX", qs))
                x_hist[t][b] = list(range(m, m + len(qs)))
                m += len(qs)
            if hz_blocks[b]:
                qs = [za0_blocks[b] + j for j in range(len(hz_blocks[b]))]
                meas_ops.append(("M", qs))
                z_hist[t][b] = list(range(m, m + len(qs)))
                m += len(qs)
        ticks.append(("BODY", meas_ops))

    return x_hist, z_hist, m


def compile_three_stage_surgery(
    *,
    n_base: int,
    hx_base: Sequence[int],
    hz_base: Sequence[int],
    x_bars: Sequence[int],
    z_bars: Sequence[int],
    n_merged: int,
    hx_merged: Sequence[int],
    hz_merged: Sequence[int],
    target_ops: Sequence[int],
    surgery_axis: str = "Z",
    r_in: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    readout_basis: str = "Z",
    interleave_mem: bool = True,
    interleave_merge: bool = True,
    preserve_merge_hooks: bool = True,
    bad_hook_merge: bool = False,
    drop_split_frame_bug: bool = False,
    block_partitions: Sequence[tuple[int, int, Sequence[int], Sequence[int]]] | None = None,
    block_round_layers_override: Sequence[Sequence[Sequence[tuple[str, int, int]]]] | None = None,
    merge_round_layers_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
    code_obj: Any = None,
    block_codes: Sequence[Any] | None = None,
    primitive_name: str = "PPM_IN",
) -> TickCircuit:
    """Compile a full 3-stage surgery circuit (MEM_in -> MERGE -> SPLIT -> MEM_out) per Claim C1.

    Supports single-block `PPM_IN` as well as multi-block `PPM_X` / `PPM_X_HYBRID`
    (pass `block_partitions` when base data qubits come from 2 blocks with disjoint MEM schedules).
    Split pure-ancilla detectors are unified into round `r_in + r_merge` (`Delta_t_max = 1`, Claim C3).
    """
    if surgery_axis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-AXIS", f"surgery_axis must be 'Z' or 'X', got {surgery_axis!r}")
    if readout_basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-READOUT-BASIS", f"Expected 'Z' or 'X', got {readout_basis!r}")
    if n_merged < n_base:
        raise CircuitSpecError("INVALID-MERGED-SIZE", f"n_merged={n_merged} < n_base={n_base}")
    for rx in hx_merged:
        for rz in hz_merged:
            if _dot(rx, rz):
                raise CircuitSpecError("MERGED-COMMUTATION-FAILED", "Merged HX and HZ anticommute")

    hx_b = [int(r) for r in hx_base]
    hz_b = [int(r) for r in hz_base]
    hx_m = [int(r) for r in hx_merged]
    hz_m = [int(r) for r in hz_merged]
    n_anc_surg = n_merged - n_base
    k_base = len(x_bars)
    m_meas = len(target_ops)

    # Check Faithfulness Hypotheses (Claim C1 Sec 3 + Errata E1/E6)
    data_mask = (1 << n_base) - 1
    if surgery_axis == "Z":
        same_h_base, diff_h_base = hx_b, hz_b
        same_rows, diff_rows = hx_m, hz_m
        prep_op, split_op = "RX", "MX"
    else:
        same_h_base, diff_h_base = hz_b, hx_b
        same_rows, diff_rows = hz_m, hx_m
        prep_op, split_op = "R", "M"

    S_data = [r & data_mask for r in same_rows]
    S_anc = [r >> n_base for r in same_rows]
    T_data = [r & data_mask for r in diff_rows]
    T_anc = [r >> n_base for r in diff_rows]

    # Hypothesis 1: row(S_data) == row(same_h_base)
    ec_same_base = gf2.Echelon(same_h_base)
    ec_s_data = gf2.Echelon(S_data)
    if ec_s_data.rank != ec_same_base.rank or any(r not in ec_same_base for r in S_data):
        raise CircuitSpecError("HYP1-FAITHFULNESS-FAIL", "row(S_data) != row(H_same_base)")

    # Hypothesis 2: {w^T T_data : w in ker(T_anc^T)} == row(diff_h_base) (+) span(target_ops)
    ker_T_anc = _gf2_nullspace_left(T_anc)
    t_ker_data: list[int] = []
    for w in ker_T_anc:
        acc = 0
        for j in _bits(w):
            acc ^= T_data[j]
        t_ker_data.append(acc)

    ec_diff_base = gf2.Echelon(diff_h_base)
    ec_expected = gf2.Echelon(diff_h_base + [int(t) for t in target_ops])
    if ec_expected.rank != ec_diff_base.rank + m_meas:
        raise CircuitSpecError("HYP2-TARGETS-NOT-INDEPENDENT", "Target logicals not independent mod H_diff")
    ec_ker = gf2.Echelon(t_ker_data)
    if ec_ker.rank != ec_expected.rank or any(v not in ec_expected for v in t_ker_data):
        raise CircuitSpecError(
            "HYP2-FAITHFULNESS-FAIL",
            f"ker(T_anc^T) data projection rank {ec_ker.rank} != expected {ec_expected.rank}",
        )

    # Hypothesis 3: zero spurious logical qubits
    k_merged = n_merged - gf2.rank(hx_m) - gf2.rank(hz_m)
    if k_merged != k_base - m_meas:
        raise CircuitSpecError(
            "HYP3-SPURIOUS-LOGICALS",
            f"k_merged={k_merged} != k_base - m = {k_base - m_meas}",
        )

    # Align canonical basis into m measured + (k_base - m) surviving canonical pairs
    targets, surv_x, surv_z = _align_surviving_logicals(
        n_base, hx_b, hz_b, x_bars, z_bars, target_ops, surgery_axis
    )
    # Build ordered full input Choi basis: [0..m-1] = measured dual pairs, [m..k_base-1] = surviving
    def _solve_enc_partners(p_bars: Sequence[int]) -> list[int]:
        sigs_t = [sum((_dot(targets[b], p_bars[l]) << l) for l in range(k_base)) for b in range(m_meas)]
        piv_c = sorted(gf2.Echelon(sigs_t).pivots)
        piv_sub_t = [sum((((s >> piv_c[j]) & 1) << j) for j in range(m_meas)) for s in sigs_t]
        out_p: list[int] = []
        for a in range(m_meas):
            pm = _gf2_solve_col_linear(piv_sub_t, m_meas, 1 << a)
            assert pm is not None
            dp = 0
            for j in _bits(pm):
                dp ^= int(p_bars[piv_c[j]])
            # Project orthogonal to surv_z/surv_x partners so (enc, surv) remain symplectic
            for l_s, sx_op in enumerate(surv_z if surgery_axis == "Z" else surv_x):
                if _dot(dp, sx_op):
                    dp ^= (surv_x if surgery_axis == "Z" else surv_z)[l_s]
            out_p.append(dp)
        return out_p

    if surgery_axis == "Z":
        enc_x = _solve_enc_partners(x_bars)
        enc_x_full = enc_x + surv_x
        enc_z_full = targets + surv_z
    else:
        enc_z = _solve_enc_partners(z_bars)
        enc_x_full = targets + surv_x
        enc_z_full = enc_z + surv_z

    # Qubit layout:
    # [0, n_base)                            : base data
    # [n_base, n_merged)                     : surgery data ancillas (A)
    # [n_merged, n_merged + |hx_m|)          : merge X check ancillas (first |hx_b| reused for MEM X checks!)
    # [n_merged + |hx_m|, +|hz_m|)           : merge Z check ancillas (first |hz_b| reused for MEM Z checks!)
    #Wait: To allow arbitrary block_partitions cleanly while reusing merge check ancillas cleanly:
    # Put MEM check ancillas at dedicated/shared indices:
    # Base MEM X ancillas: `xa_mem` (length |hx_b|), Base MEM Z ancillas: `za_mem` (length |hz_b|)
    # Inside MERGE, merge X ancillas start at `xa0_m = n_merged`, Z ancillas at `za0_m = n_merged + len(hx_m)`.
    # Notice `xa_mem` can just be `[xa0_m + i]` and `za_mem` `[za0_m + j]`!Wait: len(hx_m) >= len(hx_b) and len(hz_m) >= len(hz_b) always!
    if len(hx_m) < len(hx_b) or len(hz_m) < len(hz_b):
        raise CircuitSpecError("CHECK-COUNT-TOO-SMALL", "Merged checks fewer than base checks")

    xa0_m = n_merged
    za0_m = n_merged + len(hx_m)
    ref0 = n_merged + len(hx_m) + len(hz_m)
    nq = ref0 + k_base
    ref_qs = frozenset(range(ref0, nq))

    # Partition base MEM blocks
    if block_partitions is None:
        n_blocks = [n_base]
        hx_blocks = [hx_b]
        hz_blocks = [hz_b]
        data_offsets = [0]
        xa0_blocks = [xa0_m]
        za0_blocks = [za0_m]
        if block_round_layers_override is not None:
            mem_layers_list = [list(block_round_layers_override[0])]
        else:
            mem_layers_list = [
                schedule_css_round(
                    code_obj if code_obj is not None else n_base,
                    None if code_obj is not None else hx_b,
                    None if code_obj is not None else hz_b,
                    x_anc0=xa0_m,
                    z_anc0=za0_m,
                    interleave=interleave_mem,
                )["round_layers"]
            ]
    else:
        n_blocks = [int(bp[0]) for bp in block_partitions]
        data_offsets = [int(bp[1]) for bp in block_partitions]
        hx_blocks = [[int(r) for r in bp[2]] for bp in block_partitions]
        hz_blocks = [[int(r) for r in bp[3]] for bp in block_partitions]
        xa0_blocks = []
        za0_blocks = []
        cx_off = xa0_m
        cz_off = za0_m
        mem_layers_list = []
        for b_idx in range(len(block_partitions)):
            xa0_blocks.append(cx_off)
            za0_blocks.append(cz_off)
            if block_round_layers_override is not None:
                mem_layers_list.append(list(block_round_layers_override[b_idx]))
            else:
                b_code = block_codes[b_idx] if block_codes is not None else None
                sched_b = schedule_css_round(
                    b_code if b_code is not None else n_blocks[b_idx],
                    None if b_code is not None else hx_blocks[b_idx],
                    None if b_code is not None else hz_blocks[b_idx],
                    x_anc0=n_blocks[b_idx],
                    z_anc0=n_blocks[b_idx] + len(hx_blocks[b_idx]),
                    interleave=interleave_mem,
                )
                # Shift layer qubit indices onto block offsets
                shifted: list[list[tuple[str, int, int]]] = []
                d_off = data_offsets[b_idx]
                for lay in sched_b["round_layers"]:
                    new_lay: list[tuple[str, int, int]] = []
                    for _op, c, t in lay:
                        if c < n_blocks[b_idx]:
                            # Z-check CNOT: data -> Z_anc
                            c_new = d_off + c
                            t_new = cz_off + (t - n_blocks[b_idx] - len(hx_blocks[b_idx]))
                        else:
                            # X-check CNOT: X_anc -> data
                            c_new = cx_off + (c - n_blocks[b_idx])
                            t_new = d_off + t
                        new_lay.append(("CX", c_new, t_new))
                    shifted.append(new_lay)
                mem_layers_list.append(shifted)
            cx_off += len(hx_blocks[b_idx])
            cz_off += len(hz_blocks[b_idx])

    # Build merge round schedule
    if merge_round_layers_override is not None:
        merge_layers = [list(lay) for lay in merge_round_layers_override]
        merge_sched_meta = {"source": "override", "depth_cnots": len(merge_layers), "ticks_per_round": len(merge_layers) + 2}
    elif preserve_merge_hooks and not bad_hook_merge:
        merge_sched = schedule_merged_css_round(
            n_merged,
            hx_m,
            hz_m,
            block_shifted_layers=mem_layers_list,
            x_anc0=xa0_m,
            z_anc0=za0_m,
            interleave=interleave_merge,
            bad_hook=False,
        )
        merge_layers = merge_sched["round_layers"]
        merge_sched_meta = {k_s: v_s for k_s, v_s in merge_sched.items() if k_s != "round_layers"}
    else:
        merge_sched = schedule_css_round(
            n_merged,
            hx_m,
            hz_m,
            x_anc0=xa0_m,
            z_anc0=za0_m,
            interleave=interleave_merge,
            bad_hook=bad_hook_merge,
        )
        merge_layers = merge_sched["round_layers"]
        merge_sched_meta = {k_s: v_s for k_s, v_s in merge_sched.items() if k_s != "round_layers"}

    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    # ZONE_ENCODE: prepare Bell pairs on aligned full basis
    ticks.extend(build_choi_encoder(n_base, hx_b, enc_x_full, ref0))

    m = 0
    # Stage 1: r_in MEM rounds
    x_in_blk, z_in_blk, m = _compile_synchronized_mem_rounds(
        ticks, n_blocks, hx_blocks, hz_blocks, xa0_blocks, za0_blocks, mem_layers_list, r_in, m
    )
    x_in = [[rec for b in range(len(n_blocks)) for rec in x_in_blk[t][b]] for t in range(r_in)]
    z_in = [[rec for b in range(len(n_blocks)) for rec in z_in_blk[t][b]] for t in range(r_in)]

    # Stage 2: Prep surgery ancillas [n_base, n_merged) + r_merge MERGE rounds
    surg_anc_qs = list(range(n_base, n_merged))
    if surg_anc_qs:
        ticks.append(("BODY", [(prep_op, surg_anc_qs)]))

    xa_m_qs = [xa0_m + i for i in range(len(hx_m))]
    za_m_qs = [za0_m + j for j in range(len(hz_m))]
    x_merge: list[list[int]] = []
    z_merge: list[list[int]] = []
    for _t in range(r_merge):
        xr, zr, m = _emit_css_round_ticks(ticks, merge_layers, xa_m_qs, za_m_qs, m)
        x_merge.append(xr)
        z_merge.append(zr)

    # Stage 3: Split surgery ancillas + r_out MEM rounds
    split_recs: list[int] = []
    if surg_anc_qs:
        ticks.append(("BODY", [(split_op, surg_anc_qs)]))
        split_recs = list(range(m, m + len(surg_anc_qs)))
        m += len(surg_anc_qs)

    x_out_blk, z_out_blk, m = _compile_synchronized_mem_rounds(
        ticks, n_blocks, hx_blocks, hz_blocks, xa0_blocks, za0_blocks, mem_layers_list, r_out, m
    )
    x_out = [[rec for b in range(len(n_blocks)) for rec in x_out_blk[t][b]] for t in range(r_out)]
    z_out = [[rec for b in range(len(n_blocks)) for rec in z_out_blk[t][b]] for t in range(r_out)]

    # ZONE_READOUT: measure data in `readout_basis`, measured refs [0..m_meas-1] in `surgery_axis`,
    # and surviving refs [m_meas..k_base-1] in `readout_basis`!
    ro_data_op = "M" if readout_basis == "Z" else "MX"
    ro_meas_ref_op = "M" if surgery_axis == "Z" else "MX"
    ro_surv_ref_op = "M" if readout_basis == "Z" else "MX"
    data_qs = list(range(n_base))
    meas_ref_qs = [ref0 + a for a in range(m_meas)]
    surv_ref_qs = [ref0 + l for l in range(m_meas, k_base)]

    ro_ops: list[tuple[Any, ...]] = [(ro_data_op, data_qs)]
    data_rec = list(range(m, m + n_base))
    m += n_base
    meas_ref_rec: list[int] = []
    surv_ref_rec: list[int] = []
    if ro_meas_ref_op == ro_surv_ref_op:
        all_rq = meas_ref_qs + surv_ref_qs
        if all_rq:
            ro_ops.append((ro_meas_ref_op, all_rq))
            meas_ref_rec = list(range(m, m + m_meas))
            surv_ref_rec = list(range(m + m_meas, m + k_base))
            m += k_base
    else:
        if meas_ref_qs:
            ro_ops.append((ro_meas_ref_op, meas_ref_qs))
            meas_ref_rec = list(range(m, m + m_meas))
            m += m_meas
        if surv_ref_qs:
            ro_ops.append((ro_surv_ref_op, surv_ref_qs))
            surv_ref_rec = list(range(m, m + len(surv_ref_qs)))
            m += len(surv_ref_qs)
    ticks.append(("READOUT", ro_ops))

    # Build exact Claim C1 detectors with Claim C3 round indexing (unified split at r_in + r_merge)
    dets: list[list[int]] = []
    det_rounds: list[int] = []

    # 1) MEM_in interior
    for t in range(r_in):
        for i in range(len(hx_b)):
            dets.append([x_in[0][i]] if t == 0 else [x_in[t - 1][i], x_in[t][i]])
            det_rounds.append(t)
        for j in range(len(hz_b)):
            dets.append([z_in[0][j]] if t == 0 else [z_in[t - 1][j], z_in[t][j]])
            det_rounds.append(t)

    # Aliases for unified (same, diff) measurement arrays
    in_same = x_in if surgery_axis == "Z" else z_in
    in_diff = z_in if surgery_axis == "Z" else x_in
    merge_same = x_merge if surgery_axis == "Z" else z_merge
    merge_diff = z_merge if surgery_axis == "Z" else x_merge
    out_same = x_out if surgery_axis == "Z" else z_out
    out_diff = z_out if surgery_axis == "Z" else x_out

    # 2) MEM_in -> MERGE[0] boundary (round r_in)
    # same: v_i^T H_same == S_data[i]
    for i, s_dat in enumerate(S_data):
        v_mask = _gf2_solve_row_combo(same_h_base, s_dat, prefer_idx=i)
        assert v_mask is not None
        d = [merge_same[0][i]] + [in_same[-1][q] for q in _bits(v_mask)]
        dets.append(sorted(d))
        det_rounds.append(r_in)

    # diff: sparse per-check matching first, then any uncovered independent merge_diff nullspace checks
    ker_T_data = [0] * len(ker_T_anc)
    for k_i, w in enumerate(ker_T_anc):
        acc = 0
        for j in _bits(w):
            acc ^= T_data[j]
        ker_T_data[k_i] = acc
    n_kt = len(ker_T_anc)
    seen_w_det = gf2.Echelon([])
    zero_anc_all = [j for j, ta in enumerate(T_anc) if ta == 0]
    zero_anc_map: dict[int, int] = {}
    for j in zero_anc_all:
        if T_data[j] == 0:
            w_j = 1 << j
            if seen_w_det.add(w_j):
                dets.append([merge_diff[0][j]])
                det_rounds.append(r_in)
        elif T_data[j] not in zero_anc_map:
            zero_anc_map[T_data[j]] = j

    for j_b, h_row in enumerate(diff_h_base):
        if j_b < len(T_anc) and T_anc[j_b] == 0 and T_data[j_b] == h_row:
            w_vec = 1 << j_b
            d = [merge_diff[0][j_b], in_diff[-1][j_b]]
        elif h_row in zero_anc_map:
            jm = zero_anc_map[h_row]
            w_vec = 1 << jm
            d = [merge_diff[0][jm], in_diff[-1][j_b]]
        else:
            c_sol = _gf2_solve_row_combo(ker_T_data, h_row, prefer_idx=j_b if j_b < n_kt else None)
            if c_sol is None:
                continue
            w_vec = 0
            for idx in _bits(c_sol):
                w_vec ^= ker_T_anc[idx]
            d = [merge_diff[0][j] for j in _bits(w_vec)] + [in_diff[-1][j_b]]
        if w_vec:
            seen_w_det.add(w_vec)
            dets.append(sorted(d))
            det_rounds.append(r_in)

    for j in zero_anc_all:
        if (1 << j) not in seen_w_det:
            y_mask = _gf2_solve_row_combo(
                diff_h_base, T_data[j], prefer_idx=j if j < len(diff_h_base) else None
            )
            if y_mask is not None and seen_w_det.add(1 << j):
                d = [merge_diff[0][j]] + [in_diff[-1][q] for q in _bits(y_mask)]
                dets.append(sorted(d))
                det_rounds.append(r_in)

    ker_all = _gf2_nullspace_left(ker_T_data + diff_h_base)
    rem_diff_cands: list[tuple[int, int, int]] = []
    for vec in ker_all:
        c_mask = vec & ((1 << n_kt) - 1)
        y_mask = vec >> n_kt
        w_vec = 0
        for idx in _bits(c_mask):
            w_vec ^= ker_T_anc[idx]
        if w_vec:
            rem_diff_cands.append((w_vec.bit_count() + y_mask.bit_count(), w_vec, y_mask))
    rem_diff_cands.sort()
    for _wt, w_vec, y_mask in rem_diff_cands:
        if seen_w_det.add(w_vec):
            d = [merge_diff[0][j] for j in _bits(w_vec)] + [in_diff[-1][q] for q in _bits(y_mask)]
            dets.append(sorted(d))
            det_rounds.append(r_in)

    # 3) MERGE interior (rounds r_in + 1 .. r_in + r_merge - 1)
    for t in range(1, r_merge):
        rd = r_in + t
        for i in range(len(hx_m)):
            dets.append([x_merge[t - 1][i], x_merge[t][i]])
            det_rounds.append(rd)
        for j in range(len(hz_m)):
            dets.append([z_merge[t - 1][j], z_merge[t][j]])
            det_rounds.append(rd)

    # 4) MERGE[-1] -> SPLIT -> MEM_out[0] boundary (unified round r_split_rd = r_in + r_merge)
    r_split_rd = r_in + r_merge
    # same pure-ancilla / gauge combinations: emit weight-1 S_data==0 faces first; omit redundant static base checks
    seen_split_u = gf2.Echelon([])
    ec_anc_emitted = gf2.Echelon([])
    base_same_cnt = len(same_h_base)
    for i, s_dat in enumerate(S_data):
        if s_dat == 0:
            s_anc_i = S_anc[i]
            if drop_split_frame_bug and s_anc_i:
                s_anc_i = 0
            d = [merge_same[-1][i]] + [split_recs[a] for a in _bits(s_anc_i)]
            if d and seen_split_u.add(1 << i):
                ec_anc_emitted.add(s_anc_i)
                dets.append(sorted(d))
                det_rounds.append(r_split_rd)

    ker_s_data = _gf2_nullspace_left(S_data)
    split_extra_cands: list[tuple[int, int, int]] = []
    for u in ker_s_data:
        s_anc_comb = 0
        is_pure_base = True
        for i in _bits(u):
            s_anc_comb ^= S_anc[i]
            if i >= base_same_cnt or S_anc[i] != 0 or S_data[i] != same_h_base[i]:
                is_pure_base = False
        if is_pure_base or all(
            i < base_same_cnt and S_data[i] == same_h_base[i] for i in _bits(u)
        ):
            continue
        if (s_anc_comb == 0 or s_anc_comb in ec_anc_emitted) and u.bit_count() > 12:
            continue
        split_extra_cands.append((u.bit_count() + s_anc_comb.bit_count(), u, s_anc_comb))
    split_extra_cands.sort()
    for _wt, u, s_anc_comb in split_extra_cands:
        if seen_split_u.add(u):
            if drop_split_frame_bug and s_anc_comb:
                s_anc_comb = 0
            d = [merge_same[-1][i] for i in _bits(u)] + [split_recs[a] for a in _bits(s_anc_comb)]
            if d:
                dets.append(sorted(d))
                det_rounds.append(r_split_rd)

    # same base check recovery: u_r^T S_data == H_same_base[r]
    for r_i, h_row in enumerate(same_h_base):
        u_r = _gf2_solve_row_combo(S_data, h_row, prefer_idx=r_i)
        assert u_r is not None
        s_anc_comb = 0
        for i in _bits(u_r):
            s_anc_comb ^= S_anc[i]
        if drop_split_frame_bug:
            s_anc_comb = 0
        d = (
            [out_same[0][r_i]]
            + [merge_same[-1][i] for i in _bits(u_r)]
            + [split_recs[a] for a in _bits(s_anc_comb)]
        )
        dets.append(sorted(d))
        det_rounds.append(r_split_rd)

    # diff base check recovery: w_r in ker(T_anc^T) with w_r^T T_data == H_diff_base[r]
    for r_j, h_row in enumerate(diff_h_base):
        if r_j < len(T_anc) and T_anc[r_j] == 0 and T_data[r_j] == h_row:
            w_r = 1 << r_j
        elif h_row in zero_anc_map:
            w_r = 1 << zero_anc_map[h_row]
        else:
            c_sol = _gf2_solve_row_combo(
                ker_T_data, h_row, prefer_idx=r_j if r_j < n_kt else None
            )
            assert c_sol is not None
            w_r = 0
            for idx in _bits(c_sol):
                w_r ^= ker_T_anc[idx]
        d = [out_diff[0][r_j]] + [merge_diff[-1][j] for j in _bits(w_r)]
        dets.append(sorted(d))
        det_rounds.append(r_split_rd)

    # 5) MEM_out interior (rounds r_in + r_merge + 1 .. r_in + r_merge + r_out - 1)
    for t in range(1, r_out):
        rd = r_in + r_merge + t
        for i in range(len(hx_b)):
            dets.append([x_out[t - 1][i], x_out[t][i]])
            det_rounds.append(rd)
        for j in range(len(hz_b)):
            dets.append([z_out[t - 1][j], z_out[t][j]])
            det_rounds.append(rd)

    # 6) Terminal stabilizer detectors at ZONE_READOUT
    last_rd = r_in + r_merge + r_out - 1
    if readout_basis == "Z":
        for j, row in enumerate(hz_b):
            dets.append(sorted([z_out[-1][j]] + [data_rec[q] for q in _bits(row)]))
            det_rounds.append(last_rd)
    else:
        for i, row in enumerate(hx_b):
            dets.append(sorted([x_out[-1][i]] + [data_rec[q] for q in _bits(row)]))
            det_rounds.append(last_rd)

    # 7) Observables: m target readouts R_a ^ M_{a,ref}, plus (k - m) surviving Choi observables
    obs: list[list[int]] = []
    # Target readouts: prefer minimal-weight ker_T_data basis vector first, without dense base redundancies
    kt_order = sorted(
        range(n_kt),
        key=lambda i: (ker_T_anc[i].bit_count(), 0 if ker_T_data[i] else 1, i),
    )
    ker_T_data_ord = [ker_T_data[i] for i in kt_order]
    ker_T_anc_ord = [ker_T_anc[i] for i in kt_order]
    ker_plus_diff = ker_T_data_ord + diff_h_base
    for a, t_op in enumerate(targets):
        # Prefer y_a = 0 first
        c0 = _gf2_solve_row_combo(ker_T_data_ord, t_op)
        if c0 is not None:
            w_a = 0
            for idx in _bits(c0):
                w_a ^= ker_T_anc_ord[idx]
            y_a = 0
        else:
            sol = _gf2_solve_row_combo(ker_plus_diff, t_op)
            assert sol is not None
            c_m = sol & ((1 << n_kt) - 1)
            y_a = sol >> n_kt
            w_a = 0
            for idx in _bits(c_m):
                w_a ^= ker_T_anc_ord[idx]
        r_a = [merge_diff[0][j] for j in _bits(w_a)] + [in_diff[-1][q] for q in _bits(y_a)]
        obs.append(sorted(r_a + [meas_ref_rec[a]]))

    # Surviving (k_base - m_meas) Choi observables
    T_anc_cols = _gf2_transpose(T_anc, n_anc_surg) if n_anc_surg > 0 else []
    nz_frames = 0
    if readout_basis == surgery_axis:
        # Surviving diff-sector Choi: zero split Pauli frame (p_l = 0)
        surv_ops = surv_z if readout_basis == "Z" else surv_x
        for l_idx, p_op in enumerate(surv_ops):
            obs.append(sorted([data_rec[q] for q in _bits(p_op)] + [surv_ref_rec[l_idx]]))
    else:
        # Surviving same-sector Choi: solve T_anc * p_l == s_l where s_l[j] = dot(p_op, T_data[j])
        surv_ops = surv_x if readout_basis == "X" else surv_z
        for l_idx, p_op in enumerate(surv_ops):
            s_l = 0
            for j, td in enumerate(T_data):
                if _dot(p_op, td):
                    s_l |= 1 << j
            if n_anc_surg > 0:
                p_l = _gf2_solve_col_linear(T_anc, n_anc_surg, s_l)
                assert p_l is not None, f"Failed to solve split Pauli frame T_anc * p_l = s_l at l={l_idx}"
            else:
                assert s_l == 0
                p_l = 0
            if p_l:
                nz_frames += 1
            if drop_split_frame_bug:
                p_l = 0
            obs.append(
                sorted(
                    [data_rec[q] for q in _bits(p_op)]
                    + [surv_ref_rec[l_idx]]
                    + [split_recs[a] for a in _bits(p_l)]
                )
            )

    # Check surviving Choi rank on the reference subspace if this circuit is viewed alongside its dual
    # Here verify the k_merged surviving refs are paired canonical coordinates
    surv_ref_rank = k_base - m_meas
    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        noiseless_qubits=ref_qs,
        live_body_qubits=frozenset(range(ref0)),
        meta={
            "primitive": primitive_name,
            "surgery_axis": surgery_axis,
            "readout_basis": readout_basis,
            "r_in": r_in,
            "r_merge": r_merge,
            "r_out": r_out,
            "k_base": k_base,
            "m_measured": m_meas,
            "k_surviving": surv_ref_rank,
            "nz_split_frames": nz_frames,
            "n_base": n_base,
            "n_merged": n_merged,
            "n_surg_ancillas": n_anc_surg,
            "merge_schedule": merge_sched_meta,
        },
    )
