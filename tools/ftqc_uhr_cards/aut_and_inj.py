"""Certified 3-zone AUT (`AUT_SHIFT`, `AUT_TCX`) and INJ (`HYBRID`, `NATIVE`) circuits.

Zero IEEE-754 float literals, zero `float()`, zero `ast.Div` (`/`).
Every physical permutation or injection circuit compiles to canonical 3-zone
`TickCircuit` (`ENCODE`, `BODY`, `READOUT`) checked by `backward_sweep` and
`SignedTableau` (`nondet == 0`, exact `+1` Choi / stabilizer eigenvalues).
"""

from __future__ import annotations

from typing import Any, Sequence

from ftqc_codes import gf2
from ftqc_extractors import injection as ext_inj

from .circuit_ir import (
    CircuitSpecError,
    TickCircuit,
    backward_sweep,
    build_choi_encoder,
    compile_contract_circuit,
)
from .hybrid_bridge import (
    build_tanner_chord_ladder_bridge,
    make_rotated_surface_css,
)
from .schedules import schedule_css_round, schedule_merged_css_round
from .surgery_compiler import (
    _align_surviving_logicals,
    _bits,
    _compile_synchronized_mem_rounds,
    _derive_canonical_basis,
    _dot,
    _emit_css_round_ticks,
    _gf2_nullspace_left,
    _gf2_solve_col_linear,
    _gf2_solve_row_combo,
)


def _code_fields(
    code_or_n: Any,
    hx: Sequence[int] | None,
    hz: Sequence[int] | None,
    x_bars: Sequence[int] | None,
    z_bars: Sequence[int] | None,
) -> tuple[Any | None, int, list[int], list[int], list[int], list[int]]:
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
    return code, n, hx_list, hz_list, xb, zb


def _permute_mask(mask: int, perm: Sequence[int]) -> int:
    """Push bitmask `mask` forward under qubit permutation `q -> perm[q]`."""
    out = 0
    m = int(mask)
    while m:
        lsb = m & -m
        q = lsb.bit_length() - 1
        out |= 1 << perm[q]
        m ^= lsb
    return out


def _inverse_perm(perm: Sequence[int]) -> list[int]:
    inv = [0] * len(perm)
    for q, p in enumerate(perm):
        inv[p] = q
    return inv


def _decompose_perm_to_swap_involutions(perm: Sequence[int]) -> list[list[tuple[int, int]]]:
    """Decompose any permutation into <= 2 disjoint-pair SWAP involutions.

    For every cycle `(v_0, v_1, ..., v_{m-1})` with `perm[v_i] = v_{(i+1)%m}`,
    let involution alpha reverse the cycle `(v_i <-> v_{m-1-i})` and
    `beta = perm o alpha` reverse shifted positions; wait check `alpha` first
    then `beta`: `(beta o alpha)(v_i) = perm[v_i]`. Returns non-empty SWAP layers.
    """
    n = len(perm)
    if sorted(perm) != list(range(n)):
        raise CircuitSpecError("INVALID-PERM", "Permutation is not a bijection on [0, n)")
    seen = [False] * n
    alpha_pairs: list[tuple[int, int]] = []
    beta_pairs: list[tuple[int, int]] = []

    for start in range(n):
        if seen[start] or perm[start] == start:
            seen[start] = True
            continue
        cyc: list[int] = []
        cur = start
        while not seen[cur]:
            seen[cur] = True
            cyc.append(cur)
            cur = perm[cur]
        m = len(cyc)
        if m == 2:
            alpha_pairs.append((cyc[0], cyc[1]))
            continue
        # alpha: v_i <-> v_{m - 1 - i}
        for i in range(m // 2):
            alpha_pairs.append((cyc[i], cyc[m - 1 - i]))
        # beta: (perm o alpha)(v_i) = cyc[(m - i) % m] swaps v_i <-> v_{m - i} for i=1..(m-1)//2
        for i in range(1, (m + 1) // 2):
            j = m - i
            if i < j:
                beta_pairs.append((cyc[i], cyc[j]))

    layers: list[list[tuple[int, int]]] = []
    if alpha_pairs:
        layers.append(alpha_pairs)
    if beta_pairs:
        layers.append(beta_pairs)
    return layers


def _default_aut_shift_perm(code: Any, n: int, shift: int) -> list[int]:
    if code is not None and isinstance(getattr(code, "meta", None), dict):
        if "cpm_pp" in code.meta:
            p_lift = int(code.meta["cpm_pp"]["lift"])
            l_blocks = int(code.meta["cpm_pp"]["L"])
            s = shift % p_lift
            perm = [0] * n
            for b in range(l_blocks):
                for j in range(p_lift):
                    perm[b * p_lift + j] = b * p_lift + ((j + s) % p_lift)
            return perm
        if "mitten" in code.meta:
            # Find any valid non-identity CSS automorphism permutation from group regular action
            from ftqc_extractors import mitten_ports

            info = mitten_ports.canonical_group_logical_basis(code)
            if "perm_gens" in info and info["perm_gens"]:
                return list(info["perm_gens"][0])
            con = code.meta.get("construction") or {}
            si = con.get("seed_inputs") or {}
            g_size = int(si.get("group_size", info["group_size"]))
            n_blocks = n // g_size
            for kind in ("right_perms", "left_perms"):
                for perm_g in (si.get(kind) or [])[1:]:
                    cand = [b * g_size + int(perm_g[j]) for b in range(n_blocks) for j in range(g_size)]
                    if (
                        all(_gf2_solve_row_combo(code.hx, _permute_mask(r, cand)) is not None for r in code.hx)
                        and all(_gf2_solve_row_combo(code.hz, _permute_mask(r, cand)) is not None for r in code.hz)
                    ):
                        return cand
    raise CircuitSpecError(
        "NO-DEFAULT-SHIFT-PERM",
        f"Cannot infer default automorphism shift permutation for n={n}; pass explicit perm=...",
    )


def _pack_disjoint_cx(pairs: Sequence[tuple[int, int]]) -> list[list[int]]:
    """Greedily pack ordered CNOT pairs `(c, t)` into collision-free flat layers."""
    pending = [(int(c), int(t)) for c, t in pairs]
    layers: list[list[int]] = []
    while pending:
        used: set[int] = set()
        cur: list[int] = []
        nxt: list[tuple[int, int]] = []
        for c, t in pending:
            if c not in used and t not in used and c != t:
                used.add(c)
                used.add(t)
                cur.extend((c, t))
            else:
                nxt.append((c, t))
        layers.append(cur)
        pending = nxt
    return layers


def compile_aut_shift_context(
    code_or_n: Any,
    *,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    x_bars: Sequence[int] | None = None,
    z_bars: Sequence[int] | None = None,
    shift: int = 1,
    perm: Sequence[int] | None = None,
    r_in: int = 3,
    r_out: int = 3,
    basis: str = "Z",
    interleave: bool = True,
    round_layers_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile a 3-zone `AUT_SHIFT` circuit implementing physical automorphism `perm`.

    Verifies that `perm` preserves row(H_X) and row(H_Z), compiles `perm` into
    <= 2 SWAP involutions (<= 6 CX ticks inside BODY), emits exact crossing
    detectors at round `r_in` (`Delta_t_max = 1`), and pairs `k` Choi observables
    `(pi(P_l^{in}) ^ ref_l)`.
    """
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    code, n, hx_list, hz_list, xb, zb = _code_fields(code_or_n, hx, hz, x_bars, z_bars)
    k = len(xb)

    if perm is None:
        perm_list = _default_aut_shift_perm(code, n, shift)
    else:
        perm_list = [int(p) for p in perm]
    inv_perm = _inverse_perm(perm_list)

    # Exact CSS stabilizer pullback across perm: pi^{-1}(check_out) in row(checks_in)
    x_pull_masks: list[int] = []
    for i, r in enumerate(hx_list):
        c_mask = _gf2_solve_row_combo(hx_list, _permute_mask(r, inv_perm))
        if c_mask is None:
            raise CircuitSpecError("PERM-NOT-CSS-AUT", f"perm breaks H_X row {i}")
        x_pull_masks.append(c_mask)

    z_pull_masks: list[int] = []
    for j, r in enumerate(hz_list):
        c_mask = _gf2_solve_row_combo(hz_list, _permute_mask(r, inv_perm))
        if c_mask is None:
            raise CircuitSpecError("PERM-NOT-CSS-AUT", f"perm breaks H_Z row {j}")
        z_pull_masks.append(c_mask)

    swap_involutions = _decompose_perm_to_swap_involutions(perm_list)

    xa0 = n
    za0 = n + len(hx_list)
    ref0 = n + len(hx_list) + len(hz_list)
    nq = ref0 + k
    xa_qs = [xa0 + i for i in range(len(hx_list))]
    za_qs = [za0 + j for j in range(len(hz_list))]
    ref_qs = frozenset(range(ref0, nq))

    if round_layers_override is not None:
        round_layers = [list(lay) for lay in round_layers_override]
        sched_meta = {"source": "override", "depth_cnots": len(round_layers), "ticks_per_round": len(round_layers) + 2}
    else:
        sched = schedule_css_round(
            code if code is not None else n,
            None if code is not None else hx_list,
            None if code is not None else hz_list,
            x_anc0=xa0,
            z_anc0=za0,
            interleave=interleave,
        )
        round_layers = sched["round_layers"]
        sched_meta = {k_s: v_s for k_s, v_s in sched.items() if k_s != "round_layers"}

    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    ticks.extend(build_choi_encoder(n, hx_list, xb, ref0))

    m = 0
    x_in: list[list[int]] = []
    z_in: list[list[int]] = []
    for _t in range(r_in):
        xr, zr, m = _emit_css_round_ticks(ticks, round_layers, xa_qs, za_qs, m)
        x_in.append(xr)
        z_in.append(zr)

    # Apply physical SWAP layers (3 CX ticks per involution) in BODY
    for sw_lay in swap_involutions:
        ab = [q for a, b in sw_lay for q in (a, b)]
        ba = [q for a, b in sw_lay for q in (b, a)]
        ticks.append(("BODY", [("CX", ab)]))
        ticks.append(("BODY", [("CX", ba)]))
        ticks.append(("BODY", [("CX", ab)]))

    x_out: list[list[int]] = []
    z_out: list[list[int]] = []
    for _t in range(r_out):
        xr, zr, m = _emit_css_round_ticks(ticks, round_layers, xa_qs, za_qs, m)
        x_out.append(xr)
        z_out.append(zr)

    ro_op = "M" if basis == "Z" else "MX"
    ticks.append(("READOUT", [(ro_op, list(range(n)) + list(range(ref0, nq)))]))
    data_rec = list(range(m, m + n))
    ref_rec = list(range(m + n, m + n + k))
    m += n + k

    dets: list[list[int]] = []
    det_rounds: list[int] = []
    for t in range(r_in):
        for i in range(len(hx_list)):
            dets.append([x_in[0][i]] if t == 0 else [x_in[t - 1][i], x_in[t][i]])
            det_rounds.append(t)
        for j in range(len(hz_list)):
            dets.append([z_in[0][j]] if t == 0 else [z_in[t - 1][j], z_in[t][j]])
            det_rounds.append(t)

    # Crossing round r_in -> r_in + r_out - 1
    for t in range(r_out):
        rnd = r_in + t
        if t == 0:
            for i in range(len(hx_list)):
                d_recs = [x_out[0][i]]
                cm = x_pull_masks[i]
                while cm:
                    lsb = cm & -cm
                    u = lsb.bit_length() - 1
                    d_recs.append(x_in[-1][u])
                    cm ^= lsb
                dets.append(d_recs)
                det_rounds.append(rnd)
            for j in range(len(hz_list)):
                d_recs = [z_out[0][j]]
                cm = z_pull_masks[j]
                while cm:
                    lsb = cm & -cm
                    u = lsb.bit_length() - 1
                    d_recs.append(z_in[-1][u])
                    cm ^= lsb
                dets.append(d_recs)
                det_rounds.append(rnd)
        else:
            for i in range(len(hx_list)):
                dets.append([x_out[t - 1][i], x_out[t][i]])
                det_rounds.append(rnd)
            for j in range(len(hz_list)):
                dets.append([z_out[t - 1][j], z_out[t][j]])
                det_rounds.append(rnd)

    # Readout boundary checks
    if basis == "Z":
        for j, r in enumerate(hz_list):
            d_recs = [z_out[-1][j]]
            mm = r
            while mm:
                lsb = mm & -mm
                q = lsb.bit_length() - 1
                d_recs.append(data_rec[q])
                mm ^= lsb
            dets.append(d_recs)
            det_rounds.append(r_in + r_out - 1)
    else:
        for i, r in enumerate(hx_list):
            d_recs = [x_out[-1][i]]
            mm = r
            while mm:
                lsb = mm & -mm
                q = lsb.bit_length() - 1
                d_recs.append(data_rec[q])
                mm ^= lsb
            dets.append(d_recs)
            det_rounds.append(r_in + r_out - 1)

    obs: list[list[int]] = []
    bars_in = zb if basis == "Z" else xb
    for l in range(k):
        img = _permute_mask(bars_in[l], perm_list)
        o_recs = [ref_rec[l]]
        mm = img
        while mm:
            lsb = mm & -mm
            q = lsb.bit_length() - 1
            o_recs.append(data_rec[q])
            mm ^= lsb
        obs.append(o_recs)

    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        noiseless_qubits=ref_qs,
        meta={
            "primitive": "AUT_SHIFT",
            "basis": basis,
            "n_data": n,
            "k": k,
            "shift": shift,
            "swap_involutions": len(swap_involutions),
            "swap_cx_ticks": 3 * len(swap_involutions),
            "r_in": r_in,
            "r_out": r_out,
            "num_rounds": r_in + r_out,
            "schedule": sched_meta,
            "x_bars": xb,
            "z_bars": zb,
            "perm": perm_list,
        },
    )


def compile_aut_tcx_context(
    code_or_n: Any,
    *,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    x_bars: Sequence[int] | None = None,
    z_bars: Sequence[int] | None = None,
    r_in: int = 3,
    r_out: int = 3,
    basis: str = "Z",
    interleave: bool = True,
    round_layers_unit_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile a 3-zone 2-block Transversal CNOT `AUT_TCX` context (`A -> B`).

    Carries `2k` Choi pairs (`refA`, `refB`), executes parallel transversal `CX(A_q -> B_q)`
    in 1 BODY tick between `r_in` and `r_out` synchronized MEM rounds, emits exact
    weight-2/3 crossing detectors (`Delta_t_max = 1`), and verifies all `2k` Choi pairs.
    """
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    code, n, hx_list, hz_list, xb, zb = _code_fields(code_or_n, hx, hz, x_bars, z_bars)
    k = len(xb)
    n_hx = len(hx_list)
    n_hz = len(hz_list)

    n_tot_data = 2 * n
    xa0 = n_tot_data
    za0 = n_tot_data + 2 * n_hx
    ref0_a = za0 + 2 * n_hz
    ref0_b = ref0_a + k
    nq = ref0_b + k
    ref_qs = frozenset(range(ref0_a, nq))

    if round_layers_unit_override is not None:
        unit_layers = [list(lay) for lay in round_layers_unit_override]
        sched_meta = {"source": "override", "depth_cnots": len(unit_layers), "ticks_per_round": len(unit_layers) + 2}
    else:
        sched = schedule_css_round(
            code if code is not None else n,
            None if code is not None else hx_list,
            None if code is not None else hz_list,
            x_anc0=n,
            z_anc0=n + n_hx,
            interleave=interleave,
        )
        unit_layers = sched["round_layers"]
        sched_meta = {k_s: v_s for k_s, v_s in sched.items() if k_s != "round_layers"}

    def _shift_layers(d_off: int, xa_off: int, za_off: int) -> list[list[tuple[str, int, int]]]:
        out: list[list[tuple[str, int, int]]] = []
        for lay in unit_layers:
            new_lay: list[tuple[str, int, int]] = []
            for _op, c, t in lay:
                if c < n:
                    new_lay.append(("CX", d_off + c, za_off + (t - n - n_hx)))
                else:
                    new_lay.append(("CX", xa_off + (c - n), d_off + t))
            out.append(new_lay)
        return out

    layers_a = _shift_layers(0, xa0, za0)
    layers_b = _shift_layers(n, xa0 + n_hx, za0 + n_hz)

    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    # Merge disjoint ENCODE ticks for Bell pairs on Block A and Block B
    enc_a = build_choi_encoder(n, hx_list, xb, ref0_a, data_offset=0)
    enc_b = build_choi_encoder(n, hx_list, xb, ref0_b, data_offset=n)
    for t_idx in range(max(len(enc_a), len(enc_b))):
        ops: list[tuple[Any, ...]] = []
        if t_idx < len(enc_a):
            ops.extend(enc_a[t_idx][1])
        if t_idx < len(enc_b):
            ops.extend(enc_b[t_idx][1])
        # Coalesce matching op kinds in the same ENCODE tick
        merged_ops: list[tuple[Any, ...]] = []
        by_kind: dict[str, list[int]] = {}
        for ok, oq in ops:
            by_kind.setdefault(ok, []).extend(oq)
        for ok, oq in by_kind.items():
            merged_ops.append((ok, oq))
        ticks.append(("ENCODE", merged_ops))

    n_blocks = [n, n]
    hx_blocks = [hx_list, hx_list]
    hz_blocks = [hz_list, hz_list]
    xa0_blocks = [xa0, xa0 + n_hx]
    za0_blocks = [za0, za0 + n_hz]
    mem_layers_list = [layers_a, layers_b]

    m = 0
    x_in_blk, z_in_blk, m = _compile_synchronized_mem_rounds(
        ticks, n_blocks, hx_blocks, hz_blocks, xa0_blocks, za0_blocks, mem_layers_list, r_in, m
    )

    # 1 BODY tick: Transversal CNOT A_q -> B_q across all n data qubits
    tcx_flat = [v for q in range(n) for v in (q, n + q)]
    ticks.append(("BODY", [("CX", tcx_flat)]))

    x_out_blk, z_out_blk, m = _compile_synchronized_mem_rounds(
        ticks, n_blocks, hx_blocks, hz_blocks, xa0_blocks, za0_blocks, mem_layers_list, r_out, m
    )

    ro_op = "M" if basis == "Z" else "MX"
    ticks.append(("READOUT", [(ro_op, list(range(n_tot_data)) + list(range(ref0_a, nq)))]))
    data_a_rec = list(range(m, m + n))
    data_b_rec = list(range(m + n, m + 2 * n))
    ref_a_rec = list(range(m + 2 * n, m + 2 * n + k))
    ref_b_rec = list(range(m + 2 * n + k, m + 2 * n + 2 * k))
    m += 2 * n + 2 * k

    dets: list[list[int]] = []
    det_rounds: list[int] = []
    for t in range(r_in):
        for b_idx in (0, 1):
            for i in range(n_hx):
                recs = [x_in_blk[0][b_idx][i]] if t == 0 else [x_in_blk[t - 1][b_idx][i], x_in_blk[t][b_idx][i]]
                dets.append(recs)
                det_rounds.append(t)
            for j in range(n_hz):
                recs = [z_in_blk[0][b_idx][j]] if t == 0 else [z_in_blk[t - 1][b_idx][j], z_in_blk[t][b_idx][j]]
                dets.append(recs)
                det_rounds.append(t)

    # Transversal CX Heisenberg crossing detectors at round r_in (`Delta_t_max = 1`):
    # X_A -> X_A X_B  => xA_in[-1][i] ^ xA_out[0][i] ^ xB_out[0][i] == 0
    # X_B -> X_B      => xB_in[-1][i] ^ xB_out[0][i] == 0
    # Z_A -> Z_A      => zA_in[-1][j] ^ zA_out[0][j] == 0
    # Z_B -> Z_A Z_B  => zB_in[-1][j] ^ zA_out[0][j] ^ zB_out[0][j] == 0
    for t in range(r_out):
        rnd = r_in + t
        if t == 0:
            for i in range(n_hx):
                dets.append([x_in_blk[-1][0][i], x_out_blk[0][0][i], x_out_blk[0][1][i]])
                det_rounds.append(rnd)
                dets.append([x_in_blk[-1][1][i], x_out_blk[0][1][i]])
                det_rounds.append(rnd)
            for j in range(n_hz):
                dets.append([z_in_blk[-1][0][j], z_out_blk[0][0][j]])
                det_rounds.append(rnd)
                dets.append([z_in_blk[-1][1][j], z_out_blk[0][1][j], z_out_blk[0][0][j]])
                det_rounds.append(rnd)
        else:
            for b_idx in (0, 1):
                for i in range(n_hx):
                    dets.append([x_out_blk[t - 1][b_idx][i], x_out_blk[t][b_idx][i]])
                    det_rounds.append(rnd)
                for j in range(n_hz):
                    dets.append([z_out_blk[t - 1][b_idx][j], z_out_blk[t][b_idx][j]])
                    det_rounds.append(rnd)

    if basis == "Z":
        for j, r in enumerate(hz_list):
            for b_idx, d_rec in ((0, data_a_rec), (1, data_b_rec)):
                d_list = [z_out_blk[-1][b_idx][j]]
                mm = r
                while mm:
                    lsb = mm & -mm
                    q = lsb.bit_length() - 1
                    d_list.append(d_rec[q])
                    mm ^= lsb
                dets.append(d_list)
                det_rounds.append(r_in + r_out - 1)
    else:
        for i, r in enumerate(hx_list):
            for b_idx, d_rec in ((0, data_a_rec), (1, data_b_rec)):
                d_list = [x_out_blk[-1][b_idx][i]]
                mm = r
                while mm:
                    lsb = mm & -mm
                    q = lsb.bit_length() - 1
                    d_list.append(d_rec[q])
                    mm ^= lsb
                dets.append(d_list)
                det_rounds.append(r_in + r_out - 1)

    # 2k Choi observables:
    # basis=="Z": Z_A[l] ^ refA[l], Z_A[l] ^ Z_B[l] ^ refB[l]
    # basis=="X": X_A[l] ^ X_B[l] ^ refA[l], X_B[l] ^ refB[l]
    obs: list[list[int]] = []
    if basis == "Z":
        for l in range(k):
            zm = zb[l]
            obs_a = [ref_a_rec[l]]
            obs_b = [ref_b_rec[l]]
            mm = zm
            while mm:
                lsb = mm & -mm
                q = lsb.bit_length() - 1
                obs_a.append(data_a_rec[q])
                obs_b.append(data_a_rec[q])
                obs_b.append(data_b_rec[q])
                mm ^= lsb
            obs.append(obs_a)
            obs.append(obs_b)
    else:
        for l in range(k):
            xm = xb[l]
            obs_a = [ref_a_rec[l]]
            obs_b = [ref_b_rec[l]]
            mm = xm
            while mm:
                lsb = mm & -mm
                q = lsb.bit_length() - 1
                obs_a.append(data_a_rec[q])
                obs_a.append(data_b_rec[q])
                obs_b.append(data_b_rec[q])
                mm ^= lsb
            obs.append(obs_a)
            obs.append(obs_b)

    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        noiseless_qubits=ref_qs,
        meta={
            "primitive": "AUT_TCX",
            "basis": basis,
            "n_data": n_tot_data,
            "n_per_block": n,
            "k_per_block": k,
            "r_in": r_in,
            "r_out": r_out,
            "num_rounds": r_in + r_out,
            "schedule": sched_meta,
            "x_bars": xb,
            "z_bars": zb,
        },
    )


def _li_surface_prep_masks(d: int, basis: str) -> tuple[int, int]:
    """Li (2015) checkerboard surface initialization `(rx_mask, r_mask)`.

    In `surface_layout(d)`, `q = x * d + y`: `x_log` lies on column `x=0` (`y=0..d-1`)
    and `z_log` lies on row `y=0` (`x=0..d-1`).
    - For `basis == "X"`: `RX` on `y >= x` (contains all `x_log`), `R` on `y < x`.
    - For `basis == "Z"`: `R` on `x >= y` (contains all `z_log`), `RX` on `x < y`.
    """
    rx_mask = 0
    r_mask = 0
    for x in range(d):
        for y in range(d):
            q = x * d + y
            if basis == "X":
                if y >= x:
                    rx_mask |= 1 << q
                else:
                    r_mask |= 1 << q
            else:
                if x >= y:
                    r_mask |= 1 << q
                else:
                    rx_mask |= 1 << q
    return rx_mask, r_mask


def compile_hybrid_inj_context(
    code_or_n: Any,
    *,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    x_bars: Sequence[int] | None = None,
    z_bars: Sequence[int] | None = None,
    d_surface: int = 3,
    slot_idx: int = 0,
    basis: str = "X",
    r_ps: int = 3,
    r_merge: int = 3,
    r_out: int = 3,
    m_layers: int | None = None,
    c_links: int = 1,
    hybrid_teleport: bool = True,
    interleave: bool = True,
    preserve_merge_hooks: bool = True,
    ps_radius: int | None = 6,
    uhr_round_layers_unit: Sequence[Sequence[tuple[str, int, int]]] | None = None,
    bad_postselect_bug: bool = False,
) -> TickCircuit:
    """Compile Hybrid Surface-Corner Injection + `PPM_X_HYBRID` loading into UHR slot `slot_idx`.

    Surface patch (`[0, n_s)`) is prepared INSIDE `BODY` tick 0 via Li initialization
    (noisy preparation of corner carrier + deterministic X/Z quadrant regions) and
    post-selected over `r_ps` rounds (`D_ps = tc.postselect_detectors`). When `ps_radius` is
    set, only local surface checks within `max(x + y) <= ps_radius` from corner `(0, 0)` enter
    `D_ps`, while remaining `D_rem` checks stay active inside `tc.detectors`.
    When `hybrid_teleport=True`, bridges surface logical into UHR slot `slot_idx` via
    Tanner chord ladder (`Z_surf Z_uhr` for `basis="X"`, `X_surf X_uhr` for `basis="Z"`),
    preserving injected observable `(log_surf ^ log_uhr[slot_idx] ^ ref[slot_idx])` plus
    `k_u - 1` spectator Choi pairs.
    """
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    if r_ps < 2:
        raise CircuitSpecError("INVALID-RPS", f"r_ps must be >= 2 for round-diff checks, got {r_ps}")
    if ps_radius is not None:
        min_rad = 4 if basis == "Z" else 3
        if int(ps_radius) < min_rad:
            raise CircuitSpecError(
                "INVALID-PS-RADIUS",
                f"ps_radius must be >= {min_rad} for basis={basis!r}, got {ps_radius}",
            )

    def _in_ps_radius(row_mask: int) -> bool:
        if ps_radius is None:
            return True
        qs = _bits(row_mask)
        if not qs:
            return False
        return max((q // d_surface) + (q % d_surface) for q in qs) <= int(ps_radius)

    surf = make_rotated_surface_css(d_surface)
    n_s = int(surf["n"])
    hx_s = [int(r) for r in surf["hx"]]
    hz_s = [int(r) for r in surf["hz"]]
    rx_mask_s, r_mask_s = _li_surface_prep_masks(d_surface, basis)
    r_qs_s = [q for q in range(n_s) if (r_mask_s >> q) & 1]
    rx_qs_s = [q for q in range(n_s) if (rx_mask_s >> q) & 1]

    # Deterministic round-0 stabilizer checks inside compatible quadrants:
    # H_X check deterministic iff support subset of RX qubits; H_Z iff subset of R qubits.
    det_x0_s = [i for i, row in enumerate(hx_s) if (row & ~rx_mask_s) == 0]
    det_z0_s = [j for j, row in enumerate(hz_s) if (row & ~r_mask_s) == 0]

    if not hybrid_teleport:
        # Standalone surface Li injection context (useful baseline & unit check)
        xa0 = n_s
        za0 = n_s + len(hx_s)
        nq = za0 + len(hz_s)
        xa_qs = [xa0 + i for i in range(len(hx_s))]
        za_qs = [za0 + j for j in range(len(hz_s))]
        layers = surf["round_layers"]

        ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
        prep_ops: list[tuple[Any, ...]] = []
        if r_qs_s:
            prep_ops.append(("R", r_qs_s))
        if rx_qs_s:
            prep_ops.append(("RX", rx_qs_s))
        ticks.append(("BODY", prep_ops))

        m = 0
        x_recs: list[list[int]] = []
        z_recs: list[list[int]] = []
        for _t in range(r_ps + r_out):
            xr, zr, m = _emit_css_round_ticks(ticks, layers, xa_qs, za_qs, m)
            x_recs.append(xr)
            z_recs.append(zr)

        ro_op = "MX" if basis == "X" else "M"
        ticks.append(("READOUT", [(ro_op, list(range(n_s)))]))
        data_rec = list(range(m, m + n_s))
        m += n_s

        dets: list[list[int]] = []
        det_rounds: list[int] = []
        ps_dets: list[int] = []
        if not bad_postselect_bug:
            for i in det_x0_s:
                if _in_ps_radius(hx_s[i]):
                    ps_dets.append(len(dets))
                dets.append([x_recs[0][i]])
                det_rounds.append(0)
            for j in det_z0_s:
                if _in_ps_radius(hz_s[j]):
                    ps_dets.append(len(dets))
                dets.append([z_recs[0][j]])
                det_rounds.append(0)
        else:
            # Planted-truth defect: add an incompatible round-0 check that anticommutes with prep
            bad_i = next(i for i in range(len(hx_s)) if i not in det_x0_s)
            ps_dets.append(len(dets))
            dets.append([x_recs[0][bad_i]])
            det_rounds.append(0)

        for t in range(1, r_ps + r_out):
            for i in range(len(hx_s)):
                if t < r_ps and not bad_postselect_bug and _in_ps_radius(hx_s[i]):
                    ps_dets.append(len(dets))
                dets.append([x_recs[t - 1][i], x_recs[t][i]])
                det_rounds.append(t)
            for j in range(len(hz_s)):
                if t < r_ps and not bad_postselect_bug and _in_ps_radius(hz_s[j]):
                    ps_dets.append(len(dets))
                dets.append([z_recs[t - 1][j], z_recs[t][j]])
                det_rounds.append(t)

        ro_checks = hx_s if basis == "X" else hz_s
        ro_prev = x_recs[-1] if basis == "X" else z_recs[-1]
        for idx, row in enumerate(ro_checks):
            d_list = [ro_prev[idx]]
            mm = row
            while mm:
                lsb = mm & -mm
                q = lsb.bit_length() - 1
                d_list.append(data_rec[q])
                mm ^= lsb
            dets.append(d_list)
            det_rounds.append(r_ps + r_out - 1)

        log_mask = int(surf["x_log"] if basis == "X" else surf["z_log"])
        o_list: list[int] = []
        mm = log_mask
        while mm:
            lsb = mm & -mm
            q = lsb.bit_length() - 1
            o_list.append(data_rec[q])
            mm ^= lsb

        return TickCircuit(
            nq=nq,
            ticks=ticks,
            detectors=dets,
            observables=[o_list],
            det_rounds=det_rounds,
            postselect_detectors=ps_dets,
            meta={
                "primitive": "INJ_HYBRID_PATCH",
                "basis": basis,
                "d_surface": d_surface,
                "r_ps": r_ps,
                "r_out": r_out,
                "num_rounds": r_ps + r_out,
                "ps_radius": ps_radius,
                "n_postselect_detectors": len(ps_dets),
            },
        )

    # Full Hybrid INJ: Surface Li prep + r_ps -> PPM_X_HYBRID into UHR slot -> surface readout + r_out UHR MEM -> UHR readout
    code, n_u, hx_u, hz_u, xb_u, zb_u = _code_fields(code_or_n, hx, hz, x_bars, z_bars)
    k_u = len(xb_u)
    if not (0 <= slot_idx < k_u):
        raise CircuitSpecError("INVALID-SLOT", f"slot_idx={slot_idx} out of [0, {k_u})")

    # Surgery axis orthogonal to state basis: basis="X" teleports via ZZ ("Z"), basis="Z" via XX ("X")
    surg_axis = "Z" if basis == "X" else "X"
    op_s = int(surf["z_log"] if surg_axis == "Z" else surf["x_log"])
    op_u = int(zb_u[slot_idx] if surg_axis == "Z" else xb_u[slot_idx])
    ladder_m = d_surface if m_layers is None else int(m_layers)

    bridge = build_tanner_chord_ladder_bridge(
        n_a=n_s,
        hx_a=hx_s,
        hz_a=hz_s,
        op_a=op_s,
        n_b=n_u,
        hx_b=hx_u,
        hz_b=hz_u,
        op_b=op_u,
        axis=surg_axis,
        m_layers=ladder_m,
        c_links=c_links,
    )
    n_base = bridge["n_base"]  # n_s + n_u
    n_merged = bridge["n_merged"]
    hx_b = list(bridge["hx_base"])
    hz_b = list(bridge["hz_base"])
    hx_m = list(bridge["hx_merged"])
    hz_m = list(bridge["hz_merged"])
    n_hx_m = len(hx_m)
    n_hz_m = len(hz_m)

    xa0_m = n_merged
    za0_m = n_merged + n_hx_m
    ref0 = za0_m + n_hz_m
    nq = ref0 + k_u
    ref_qs = frozenset(range(ref0, nq))

    surf_xa_off = xa0_m
    surf_za_off = za0_m
    uhr_xa_off = xa0_m + len(hx_s)
    uhr_za_off = za0_m + len(hz_s)

    surf_layers_shifted: list[list[tuple[str, int, int]]] = []
    for lay in surf["round_layers"]:
        n_lay: list[tuple[str, int, int]] = []
        for _op, c, t in lay:
            if c < n_s:
                n_lay.append(("CX", c, surf_za_off + (t - n_s - len(hx_s))))
            else:
                n_lay.append(("CX", surf_xa_off + (c - n_s), t))
        surf_layers_shifted.append(n_lay)

    if uhr_round_layers_unit is not None:
        uhr_lay_raw = uhr_round_layers_unit
    else:
        uhr_lay_raw = schedule_css_round(
            code if code is not None else n_u,
            None if code is not None else hx_u,
            None if code is not None else hz_u,
            x_anc0=n_u,
            z_anc0=n_u + len(hx_u),
            interleave=interleave,
        )["round_layers"]
    uhr_layers_shifted: list[list[tuple[str, int, int]]] = []
    for lay in uhr_lay_raw:
        n_lay = []
        for _op, c, t in lay:
            if c < n_u:
                n_lay.append(("CX", n_s + c, uhr_za_off + (t - n_u - len(hx_u))))
            else:
                n_lay.append(("CX", uhr_xa_off + (c - n_u), n_s + t))
        uhr_layers_shifted.append(n_lay)

    if preserve_merge_hooks:
        merge_sched = schedule_merged_css_round(
            n_merged,
            hx_m,
            hz_m,
            block_shifted_layers=[surf_layers_shifted, uhr_layers_shifted],
            x_anc0=xa0_m,
            z_anc0=za0_m,
            interleave=interleave,
        )
    else:
        merge_sched = schedule_css_round(
            n_merged, hx_m, hz_m, x_anc0=xa0_m, z_anc0=za0_m, interleave=interleave
        )
    merge_layers = merge_sched["round_layers"]

    # Claim-C1 exact merge/split boundary algebra & split Pauli frames for base = surface (+) UHR
    n_hx_b = len(hx_b)
    n_hz_b = len(hz_b)
    n_anc_surg = n_merged - n_base
    data_mask = (1 << n_base) - 1
    if surg_axis == "Z":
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

    ker_T_anc = _gf2_nullspace_left(T_anc)
    n_kt = len(ker_T_anc)
    ker_T_data = []
    for w_k in ker_T_anc:
        acc_k = 0
        for j in _bits(w_k):
            acc_k ^= T_data[j]
        ker_T_data.append(acc_k)
    ker_S_data = _gf2_nullspace_left(S_data)

    # Build ticks:
    # ENCODE: Choi Bell pairs on UHR data [n_s, n_s + n_u) + ref [ref0, ref0 + k_u)
    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    ticks.extend(build_choi_encoder(n_u, hx_u, xb_u, ref0, data_offset=n_s))

    # Stage 1: Decoupled native-rate Stage-1 execution
    # UHR runs r_u_in rounds across D_u = r_u_in * T_u ticks;
    # Surface runs Li prep + r_ps rounds at native T_s=6 cadence in the LAST D_s = 1 + r_ps * T_s ticks!
    m = 0
    t_s_ticks = len(surf_layers_shifted) + 2
    t_u_ticks = len(uhr_layers_shifted) + 2
    d_s_ticks = 1 + r_ps * t_s_ticks
    r_u_in = max(r_ps, (d_s_ticks + t_u_ticks - 1) // t_u_ticks)
    d_u_ticks = r_u_in * t_u_ticks
    start_s_tick = d_u_ticks - d_s_ticks

    surf_xa_qs = [surf_xa_off + i for i in range(len(hx_s))]
    surf_za_qs = [surf_za_off + j for j in range(len(hz_s))]
    uhr_xa_qs = [uhr_xa_off + i for i in range(len(hx_u))]
    uhr_za_qs = [uhr_za_off + j for j in range(len(hz_u))]

    st_rx: list[list[int]] = [[] for _ in range(d_u_ticks)]
    st_r: list[list[int]] = [[] for _ in range(d_u_ticks)]
    st_cx: list[list[int]] = [[] for _ in range(d_u_ticks)]
    st_mx: list[list[tuple[int, int, list[int]]]] = [[] for _ in range(d_u_ticks)]
    st_m: list[list[tuple[int, int, list[int]]]] = [[] for _ in range(d_u_ticks)]

    for t in range(r_u_in):
        b_tk = t * t_u_ticks
        if uhr_xa_qs:
            st_rx[b_tk].extend(uhr_xa_qs)
        if uhr_za_qs:
            st_r[b_tk].extend(uhr_za_qs)
        for l_i, lay in enumerate(uhr_layers_shifted):
            cx_tk = b_tk + 1 + l_i
            for _op, c, tg in lay:
                st_cx[cx_tk].extend((c, tg))
        m_tk = b_tk + 1 + len(uhr_layers_shifted)
        if uhr_xa_qs:
            st_mx[m_tk].append((1, t, uhr_xa_qs))
        if uhr_za_qs:
            st_m[m_tk].append((1, t, uhr_za_qs))

    # Overlay Surface Li prep + r_ps native rounds into [start_s_tick, d_u_ticks)
    if r_qs_s:
        st_r[start_s_tick].extend(r_qs_s)
    if rx_qs_s:
        st_rx[start_s_tick].extend(rx_qs_s)
    for ts in range(r_ps):
        b_tk = start_s_tick + 1 + ts * t_s_ticks
        if surf_xa_qs:
            st_rx[b_tk].extend(surf_xa_qs)
        if surf_za_qs:
            st_r[b_tk].extend(surf_za_qs)
        for l_i, lay in enumerate(surf_layers_shifted):
            cx_tk = b_tk + 1 + l_i
            for _op, c, tg in lay:
                st_cx[cx_tk].extend((c, tg))
        m_tk = b_tk + 1 + len(surf_layers_shifted)
        if surf_xa_qs:
            st_mx[m_tk].append((0, ts, surf_xa_qs))
        if surf_za_qs:
            st_m[m_tk].append((0, ts, surf_za_qs))

    x_in_s: list[list[int]] = [[] for _ in range(r_ps)]
    z_in_s: list[list[int]] = [[] for _ in range(r_ps)]
    x_in_u: list[list[int]] = [[] for _ in range(r_u_in)]
    z_in_u: list[list[int]] = [[] for _ in range(r_u_in)]

    for tk in range(d_u_ticks):
        t_ops: list[tuple[Any, ...]] = []
        if st_rx[tk]:
            t_ops.append(("RX", st_rx[tk]))
        if st_r[tk]:
            t_ops.append(("R", st_r[tk]))
        if st_cx[tk]:
            t_ops.append(("CX", st_cx[tk]))
        if st_mx[tk]:
            mx_all: list[int] = []
            for blk_id, rnd_i, qs in st_mx[tk]:
                recs = list(range(m, m + len(qs)))
                m += len(qs)
                mx_all.extend(qs)
                if blk_id == 0:
                    x_in_s[rnd_i] = recs
                else:
                    x_in_u[rnd_i] = recs
            t_ops.append(("MX", mx_all))
        if st_m[tk]:
            m_all: list[int] = []
            for blk_id, rnd_i, qs in st_m[tk]:
                recs = list(range(m, m + len(qs)))
                m += len(qs)
                m_all.extend(qs)
                if blk_id == 0:
                    z_in_s[rnd_i] = recs
                else:
                    z_in_u[rnd_i] = recs
            t_ops.append(("M", m_all))
        ticks.append(("BODY", t_ops))

    # Stage 2: Bridge ancillas prep + r_merge rounds
    surg_anc_qs = list(range(n_base, n_merged))
    if surg_anc_qs:
        ticks.append(("BODY", [(prep_op, surg_anc_qs)]))
    xa_m_qs = [xa0_m + i for i in range(n_hx_m)]
    za_m_qs = [za0_m + j for j in range(n_hz_m)]
    x_merge: list[list[int]] = []
    z_merge: list[list[int]] = []
    for _t in range(r_merge):
        xr, zr, m = _emit_css_round_ticks(ticks, merge_layers, xa_m_qs, za_m_qs, m)
        x_merge.append(xr)
        z_merge.append(zr)

    # Stage 3: Split bridge ancillas + immediate surface teleportation readout -> r_out UHR MEM -> UHR readout
    ro_op = "MX" if basis == "X" else "M"
    surf_data_qs = list(range(n_s))
    split_body_ops: list[tuple[Any, ...]] = []
    split_recs: list[int] = []
    if surg_anc_qs:
        if ro_op == split_op:
            split_body_ops.append((split_op, surg_anc_qs + surf_data_qs))
            split_recs = list(range(m, m + len(surg_anc_qs)))
            surf_data_rec = list(range(m + len(surg_anc_qs), m + len(surg_anc_qs) + n_s))
            m += len(surg_anc_qs) + n_s
        else:
            split_body_ops.append((split_op, surg_anc_qs))
            split_recs = list(range(m, m + len(surg_anc_qs)))
            m += len(surg_anc_qs)
            split_body_ops.append((ro_op, surf_data_qs))
            surf_data_rec = list(range(m, m + n_s))
            m += n_s
    else:
        split_body_ops.append((ro_op, surf_data_qs))
        surf_data_rec = list(range(m, m + n_s))
        m += n_s
    ticks.append(("BODY", split_body_ops))

    x_out_u_blk, z_out_u_blk, m = _compile_synchronized_mem_rounds(
        ticks,
        [n_u],
        [hx_u],
        [hz_u],
        [uhr_xa_off],
        [uhr_za_off],
        [uhr_layers_shifted],
        r_out,
        m,
    )
    x_out_u = [x_out_u_blk[t][0] for t in range(r_out)]
    z_out_u = [z_out_u_blk[t][0] for t in range(r_out)]

    ticks.append(("READOUT", [(ro_op, list(range(n_s, n_base)) + list(range(ref0, nq)))]))
    uhr_data_rec = list(range(m, m + n_u))
    ref_rec = list(range(m + n_u, m + n_u + k_u))
    m += n_u + k_u

    dets: list[list[int]] = []
    det_rounds: list[int] = []
    ps_dets: list[int] = []

    # 1a) UHR Stage-1 interior rounds 0 .. r_u_in - 1
    for t in range(r_u_in):
        if t == 0:
            for i in range(len(hx_u)):
                dets.append([x_in_u[0][i]])
                det_rounds.append(0)
            for j in range(len(hz_u)):
                dets.append([z_in_u[0][j]])
                det_rounds.append(0)
        else:
            for i in range(len(hx_u)):
                dets.append([x_in_u[t - 1][i], x_in_u[t][i]])
                det_rounds.append(t)
            for j in range(len(hz_u)):
                dets.append([z_in_u[t - 1][j], z_in_u[t][j]])
                det_rounds.append(t)

    # 1b) Surface Li prep + r_ps rounds aligned to finish at round r_u_in - 1
    s_r0 = r_u_in - r_ps
    for ts in range(r_ps):
        rd_s = s_r0 + ts
        if ts == 0:
            if not bad_postselect_bug:
                for i in det_x0_s:
                    if _in_ps_radius(hx_s[i]):
                        ps_dets.append(len(dets))
                    dets.append([x_in_s[0][i]])
                    det_rounds.append(rd_s)
                for j in det_z0_s:
                    if _in_ps_radius(hz_s[j]):
                        ps_dets.append(len(dets))
                    dets.append([z_in_s[0][j]])
                    det_rounds.append(rd_s)
            else:
                bad_i = next(i for i in range(len(hx_s)) if i not in det_x0_s)
                ps_dets.append(len(dets))
                dets.append([x_in_s[0][bad_i]])
                det_rounds.append(rd_s)
        else:
            for i in range(len(hx_s)):
                if not bad_postselect_bug and _in_ps_radius(hx_s[i]):
                    ps_dets.append(len(dets))
                dets.append([x_in_s[ts - 1][i], x_in_s[ts][i]])
                det_rounds.append(rd_s)
            for j in range(len(hz_s)):
                if not bad_postselect_bug and _in_ps_radius(hz_s[j]):
                    ps_dets.append(len(dets))
                dets.append([z_in_s[ts - 1][j], z_in_s[ts][j]])
                det_rounds.append(rd_s)

    x_in_last = x_in_s[-1] + x_in_u[-1]
    z_in_last = z_in_s[-1] + z_in_u[-1]
    in_same_last, in_diff_last = (x_in_last, z_in_last) if surg_axis == "Z" else (z_in_last, x_in_last)
    merge_same, merge_diff = (x_merge, z_merge) if surg_axis == "Z" else (z_merge, x_merge)
    out_same_u, out_diff_u = (x_out_u, z_out_u) if surg_axis == "Z" else (z_out_u, x_out_u)

    # Sparse Stage-1 -> MERGE[0] diff helpers
    ker_T_data = [0] * n_kt
    for k_i, w in enumerate(ker_T_anc):
        acc = 0
        for j in _bits(w):
            acc ^= T_data[j]
        ker_T_data[k_i] = acc
    zero_anc_all = [j for j, ta in enumerate(T_anc) if ta == 0]
    zero_anc_map: dict[int, int] = {}
    for j in zero_anc_all:
        if T_data[j] and T_data[j] not in zero_anc_map:
            zero_anc_map[T_data[j]] = j

    # 2) MERGE rounds (r_u_in .. r_u_in + r_merge - 1)
    for tm in range(r_merge):
        rnd = r_u_in + tm
        if tm == 0:
            for idx_s, s_d in enumerate(S_data):
                c_b = _gf2_solve_row_combo(same_h_base, s_d, prefer_idx=idx_s)
                assert c_b is not None
                dets.append(sorted([merge_same[0][idx_s]] + [in_same_last[r] for r in _bits(c_b)]))
                det_rounds.append(rnd)
            for j in zero_anc_all:
                if T_data[j] == 0:
                    dets.append([merge_diff[0][j]])
                    det_rounds.append(rnd)
            for j_b, h_row in enumerate(diff_h_base):
                if j_b < len(T_anc) and T_anc[j_b] == 0 and T_data[j_b] == h_row:
                    dets.append([merge_diff[0][j_b], in_diff_last[j_b]])
                elif h_row in zero_anc_map:
                    dets.append([merge_diff[0][zero_anc_map[h_row]], in_diff_last[j_b]])
                else:
                    c_sol = _gf2_solve_row_combo(
                        ker_T_data, h_row, prefer_idx=j_b if j_b < n_kt else None
                    )
                    assert c_sol is not None
                    w_j = 0
                    for idx in _bits(c_sol):
                        w_j ^= ker_T_anc[idx]
                    dets.append(sorted([merge_diff[0][j] for j in _bits(w_j)] + [in_diff_last[j_b]]))
                det_rounds.append(rnd)
        else:
            for i in range(n_hx_m):
                dets.append([x_merge[tm - 1][i], x_merge[tm][i]])
                det_rounds.append(rnd)
            for j in range(n_hz_m):
                dets.append([z_merge[tm - 1][j], z_merge[tm][j]])
                det_rounds.append(rnd)

    # 3) SPLIT & immediate surface readout (r_split_rd = r_u_in + r_merge) -> UHR r_out rounds
    r_split_rd = r_u_in + r_merge
    seen_split_u = gf2.Echelon([])
    ec_anc_emitted = gf2.Echelon([])
    base_same_cnt = len(same_h_base)
    for i, s_dat in enumerate(S_data):
        if s_dat == 0:
            d = [merge_same[-1][i]] + [split_recs[a] for a in _bits(S_anc[i])]
            if d and seen_split_u.add(1 << i):
                ec_anc_emitted.add(S_anc[i])
                dets.append(sorted(d))
                det_rounds.append(r_split_rd)

    split_extra_cands: list[tuple[int, int, int]] = []
    for u in ker_S_data:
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
            d = [merge_same[-1][i] for i in _bits(u)] + [split_recs[a] for a in _bits(s_anc_comb)]
            if d:
                dets.append(sorted(d))
                det_rounds.append(r_split_rd)

    # Same-sector split checks: surface terminated into surf_data_rec, UHR continues into out_same_u[0]
    same_h_s = hx_s if surg_axis == "Z" else hz_s
    diff_h_s = hz_s if surg_axis == "Z" else hx_s
    n_same_s = len(same_h_s)
    n_diff_s = len(diff_h_s)
    n_same_u = len(hx_u) if surg_axis == "Z" else len(hz_u)
    n_diff_u = len(hz_u) if surg_axis == "Z" else len(hx_u)

    for r_i, h_row_s in enumerate(same_h_s):
        u_r = _gf2_solve_row_combo(S_data, h_row_s, prefer_idx=r_i)
        assert u_r is not None
        s_anc_comb = 0
        for i in _bits(u_r):
            s_anc_comb ^= S_anc[i]
        dets.append(
            sorted(
                [surf_data_rec[q] for q in _bits(h_row_s)]
                + [merge_same[-1][i] for i in _bits(u_r)]
                + [split_recs[a] for a in _bits(s_anc_comb)]
            )
        )
        det_rounds.append(r_split_rd)

    for r_iu in range(n_same_u):
        r_i = n_same_s + r_iu
        h_row = same_h_base[r_i]
        u_r = _gf2_solve_row_combo(S_data, h_row, prefer_idx=r_i)
        assert u_r is not None
        s_anc_comb = 0
        for i in _bits(u_r):
            s_anc_comb ^= S_anc[i]
        dets.append(
            sorted(
                [out_same_u[0][r_iu]]
                + [merge_same[-1][i] for i in _bits(u_r)]
                + [split_recs[a] for a in _bits(s_anc_comb)]
            )
        )
        det_rounds.append(r_split_rd)

    for r_ju in range(n_diff_u):
        r_j = n_diff_s + r_ju
        h_row = diff_h_base[r_j]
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
        dets.append(sorted([out_diff_u[0][r_ju]] + [merge_diff[-1][j] for j in _bits(w_r)]))
        det_rounds.append(r_split_rd)

    for to in range(1, r_out):
        rnd = r_split_rd + to
        for i_u in range(len(hx_u)):
            dets.append([x_out_u[to - 1][i_u], x_out_u[to][i_u]])
            det_rounds.append(rnd)
        for j_u in range(len(hz_u)):
            dets.append([z_out_u[to - 1][j_u], z_out_u[to][j_u]])
            det_rounds.append(rnd)

    # 4) READOUT checks in `basis` on UHR data
    ro_checks_u = hx_u if basis == "X" else hz_u
    ro_out_u = x_out_u[-1] if basis == "X" else z_out_u[-1]
    for i, row in enumerate(ro_checks_u):
        dets.append(sorted([ro_out_u[i]] + [uhr_data_rec[q] for q in _bits(row)]))
        det_rounds.append(r_split_rd + r_out - 1)

    # Observables with Claim-C1 same-sector split Pauli frame:
    # Since basis != surg_axis, every observable in `basis` lies in same sector and needs T_anc * p_l == s_l
    obs: list[list[int]] = []
    s_mask = int(surf["x_log"] if basis == "X" else surf["z_log"])
    u_bars = xb_u if basis == "X" else zb_u
    all_data_rec = surf_data_rec + uhr_data_rec

    def _same_obs_with_split_frame(p_op: int, ref_r: int) -> list[int]:
        s_l = 0
        for j, td in enumerate(T_data):
            if _dot(p_op, td):
                s_l |= 1 << j
        if n_anc_surg > 0:
            p_l = _gf2_solve_col_linear(T_anc, n_anc_surg, s_l)
            assert p_l is not None, "Failed to solve split Pauli frame T_anc * p_l = s_l"
        else:
            assert s_l == 0
            p_l = 0
        return sorted([all_data_rec[q] for q in _bits(p_op)] + [ref_r] + [split_recs[a] for a in _bits(p_l)])

    obs.append(_same_obs_with_split_frame(s_mask | (int(u_bars[slot_idx]) << n_s), ref_rec[slot_idx]))
    for l in range(k_u):
        if l == slot_idx:
            continue
        obs.append(_same_obs_with_split_frame(int(u_bars[l]) << n_s, ref_rec[l]))

    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        noiseless_qubits=ref_qs,
        postselect_detectors=ps_dets,
        meta={
            "primitive": "INJ_HYBRID",
            "basis": basis,
            "surgery_axis": surg_axis,
            "d_surface": d_surface,
            "slot_idx": slot_idx,
            "m_layers": ladder_m,
            "c_links": c_links,
            "r_ps": r_ps,
            "r_u_in": r_u_in,
            "r_merge": r_merge,
            "r_out": r_out,
            "num_rounds": r_u_in + r_merge + r_out,
            "ps_radius": ps_radius,
            "n_postselect_detectors": len(ps_dets),
            "n_bridge_ancillas": bridge["n_bridge_ancillas"],
            "max_wx": bridge["max_wx"],
            "max_wz": bridge["max_wz"],
            "k_uhr": k_u,
            "x_bars_uhr": xb_u,
            "z_bars_uhr": zb_u,
        },
    )


def compile_native_inj_context(
    code_or_n: Any,
    *,
    hx: Sequence[int] | None = None,
    hz: Sequence[int] | None = None,
    x_bars: Sequence[int] | None = None,
    z_bars: Sequence[int] | None = None,
    basis: str = "X",
    r_ps: int = 3,
    r_out: int = 3,
    target_slot: int | None = None,
    interleave: bool = True,
    round_layers_override: Sequence[Sequence[tuple[str, int, int]]] | None = None,
) -> TickCircuit:
    """Compile Liu et al. native simultaneous `k`-carrier INJ circuit on the competition contract.

    Constructs systematic `(xp, zp, sites)` partition and compacted `CX` carrier encoder
    via `ftqc_extractors.injection`, executes noisy preparation + carrier encoder + `r_ps`
    post-selection rounds (`D_ps = tc.postselect_detectors`) + `r_out` MEM rounds inside BODY,
    and reads out all `k` injected logical slots (or single `target_slot` if specified).
    """
    if basis not in ("Z", "X"):
        raise CircuitSpecError("INVALID-BASIS", f"Expected 'Z' or 'X', got {basis!r}")
    if r_ps < 2:
        raise CircuitSpecError("INVALID-RPS", f"r_ps must be >= 2, got {r_ps}")
    code, n, hx_list, hz_list, xb, zb = _code_fields(code_or_n, hx, hz, x_bars, z_bars)
    k = len(xb)

    pairs = [[xb[i], zb[i], 0, 0] for i in range(k)]
    spec = {
        "memory": {"n": n, "hx": hx_list, "hz": hz_list},
        "logicals": pairs,
        "method": "general",
    }
    res_inj = ext_inj.analyze(spec)
    if res_inj.get("status") != "proved":
        raise CircuitSpecError("NATIVE-INJ-REFUSED", str(res_inj))

    # Recompute exact partition and CNOT gates to compile physical BODY layers
    _n_unused, _hx_u, _hz_u, pairs_checked = ext_inj.logicals(spec)
    sites, plus_qs, zero_qs, _bells, _cleaned, raw_gates = ext_inj.layout(
        spec, n, hx_list, hz_list, pairs_checked
    )
    cx_pairs = [(int(g[1]), int(g[2])) for g in raw_gates if g[0] == "CX"]
    cx_layers = _pack_disjoint_cx(cx_pairs)

    if basis == "X":
        rx_qs = sorted(set(sites) | set(plus_qs))
        r_qs = sorted(set(zero_qs))
    else:
        r_qs = sorted(set(sites) | set(zero_qs))
        rx_qs = sorted(set(plus_qs))
    rx_mask = sum(1 << q for q in rx_qs)
    r_mask = sum(1 << q for q in r_qs)

    # Checks whose X (resp. Z) support avoids incompatible R (resp. RX) prep and sites
    # wait: after carrier_encoder CXs on `sites` (|+>^k -> |+>^k for basis="X" or |0>^k -> |0>^k for basis="Z"),
    # any H_X check contained in RX qubits has deterministic +1 in round 0, and H_Z in R qubits has +1!
    det_x0 = [i for i, row in enumerate(hx_list) if (row & ~rx_mask) == 0]
    det_z0 = [j for j, row in enumerate(hz_list) if (row & ~r_mask) == 0]

    xa0 = n
    za0 = n + len(hx_list)
    nq = za0 + len(hz_list)
    xa_qs = [xa0 + i for i in range(len(hx_list))]
    za_qs = [za0 + j for j in range(len(hz_list))]

    if round_layers_override is not None:
        round_layers = [list(lay) for lay in round_layers_override]
        sched_meta = {"source": "override", "depth_cnots": len(round_layers), "ticks_per_round": len(round_layers) + 2}
    else:
        sched = schedule_css_round(
            code if code is not None else n,
            None if code is not None else hx_list,
            None if code is not None else hz_list,
            x_anc0=xa0,
            z_anc0=za0,
            interleave=interleave,
        )
        round_layers = sched["round_layers"]
        sched_meta = {k_s: v_s for k_s, v_s in sched.items() if k_s != "round_layers"}

    ticks: list[tuple[str, list[tuple[Any, ...]]]] = []
    prep_ops: list[tuple[Any, ...]] = []
    if r_qs:
        prep_ops.append(("R", r_qs))
    if rx_qs:
        prep_ops.append(("RX", rx_qs))
    ticks.append(("BODY", prep_ops))
    for flat_cx in cx_layers:
        if flat_cx:
            ticks.append(("BODY", [("CX", flat_cx)]))

    m = 0
    x_recs: list[list[int]] = []
    z_recs: list[list[int]] = []
    for _t in range(r_ps + r_out):
        xr, zr, m = _emit_css_round_ticks(ticks, round_layers, xa_qs, za_qs, m)
        x_recs.append(xr)
        z_recs.append(zr)

    ro_op = "MX" if basis == "X" else "M"
    ticks.append(("READOUT", [(ro_op, list(range(n)))]))
    data_rec = list(range(m, m + n))
    m += n

    dets: list[list[int]] = []
    det_rounds: list[int] = []
    ps_dets: list[int] = []

    for i in det_x0:
        ps_dets.append(len(dets))
        dets.append([x_recs[0][i]])
        det_rounds.append(0)
    for j in det_z0:
        ps_dets.append(len(dets))
        dets.append([z_recs[0][j]])
        det_rounds.append(0)

    for t in range(1, r_ps + r_out):
        for i in range(len(hx_list)):
            if t < r_ps:
                ps_dets.append(len(dets))
            dets.append([x_recs[t - 1][i], x_recs[t][i]])
            det_rounds.append(t)
        for j in range(len(hz_list)):
            if t < r_ps:
                ps_dets.append(len(dets))
            dets.append([z_recs[t - 1][j], z_recs[t][j]])
            det_rounds.append(t)

    ro_checks = hx_list if basis == "X" else hz_list
    ro_prev = x_recs[-1] if basis == "X" else z_recs[-1]
    for idx, row in enumerate(ro_checks):
        d_list = [ro_prev[idx]]
        mm = row
        while mm:
            lsb = mm & -mm
            d_list.append(data_rec[lsb.bit_length() - 1])
            mm ^= lsb
        dets.append(d_list)
        det_rounds.append(r_ps + r_out - 1)

    # Use stabilizer-cleaned logical representatives from ext_inj.layout so zero overlap
    # occurs with incompatible single-qubit prep (`zero_qs` for X / `plus_qs` for Z).
    bars_use = [int(c[0 if basis == "X" else 1]) for c in _cleaned]
    slot_indices = [target_slot] if target_slot is not None else list(range(k))
    obs: list[list[int]] = []
    for l in slot_indices:
        o_list: list[int] = []
        mm = int(bars_use[l])
        while mm:
            lsb = mm & -mm
            o_list.append(data_rec[lsb.bit_length() - 1])
            mm ^= lsb
        obs.append(o_list)

    return TickCircuit(
        nq=nq,
        ticks=ticks,
        detectors=dets,
        observables=obs,
        det_rounds=det_rounds,
        postselect_detectors=ps_dets,
        meta={
            "primitive": "INJ_NATIVE",
            "basis": basis,
            "n_data": n,
            "k": k,
            "carrier_sites": sites,
            "carrier_cx_count": len(cx_pairs),
            "carrier_cx_layers": len(cx_layers),
            "r_ps": r_ps,
            "r_out": r_out,
            "num_rounds": r_ps + r_out,
            "n_postselect_detectors": len(ps_dets),
            "schedule": sched_meta,
            "x_bars": xb,
            "z_bars": zb,
        },
    )
