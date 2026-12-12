"""Circuit builders for Algorithmic Fault Tolerance (AFT) with correlated decoding.

Supports multi-block transversal surface-code schedules with rotated fold-transversal
Hadamard (H_rot), syndrome extraction (SE), Placement-B Knill teleportation barriers
with split graphlike seam detectors, and qLDPC correlated gadgets.

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

from typing import Any

from ftqc_codes.codes import load as load_code, rotated_plaquettes
from ftqc_faults.audit.circuit import Circuit
from ftqc_faults.audit.library import with_idles


def rot_rc(r: int, c: int, d: int, k: int) -> tuple[int, int]:
    """Rotate grid coordinate (r, c) in [0..d-1]^2 by k * 90 deg CW."""
    k_mod = k % 4
    rr, cc = r, c
    for _ in range(k_mod):
        rr, cc = cc, d - 1 - rr
    return rr, cc


def surface_plaquette_setup(d: int) -> tuple[int, list[Any], list[int], list[int], tuple[str, ...], tuple[str, ...]]:
    """Return canonical layout and hook orders for `rotated_surface:d`."""
    if type(d) is not int or d < 3 or d % 2 == 0:
        raise ValueError(f"AFT-DISTANCE-COLLAPSE: rotated_surface distance d must be odd >= 3, got {d!r}")
    code = load_code(f"rotated_surface:{d}")
    plaqs = list(rotated_plaquettes(d))
    n_q = int(code.n)
    row0 = sum(1 << i for i in range(d))
    row_is_lx = all((row0 & int(h)).bit_count() % 2 == 0 for h in code.hz)
    lx_supp = list(range(d)) if row_is_lx else [r * d for r in range(d)]
    lz_supp = [r * d for r in range(d)] if row_is_lx else list(range(d))
    zshape = ("NW", "NE", "SW", "SE")
    nshape = ("NW", "SW", "NE", "SE")
    base_x = nshape if row_is_lx else zshape
    base_z = zshape if row_is_lx else nshape
    return n_q, plaqs, lx_supp, lz_supp, base_x, base_z


def build_aft_surface_circuit(
    d: int,
    blocks: int,
    prep_bases: list[str],
    ops: list[tuple[Any, ...]],
    meas_bases: list[str],
    terminal_obs: list[tuple[int, str]],
    *,
    bad_hooks: bool = False,
    tracked_coords: bool = True,
    se_follows_rot: bool = True,
    raw_h_no_perm: bool = False,
    transpose_cx: bool = False,
    phys_cx180: bool = False,
    transport_obs: bool = True,
    with_spectator_idles: bool = True,
    name: str = "aft",
) -> dict[str, Any]:
    """Build explicit scheduled multi-block transversal surface-code circuit + LOP metadata."""
    if type(blocks) is not int or blocks < 1:
        raise ValueError(f"blocks must be positive int, got {blocks!r}")
    if len(prep_bases) != blocks or len(meas_bases) != blocks:
        raise ValueError("prep_bases and meas_bases must match block count")

    n_q, plaqs, lx_supp, lz_supp, base_x, base_z = surface_plaquette_setup(d)
    c_cnt = len(plaqs)
    stride = n_q + c_cnt
    layers: list[list[tuple[Any, ...]]] = []
    block_rots = [0] * blocks
    recs: list[tuple[Any, ...]] = []
    epoch_gates: list[tuple[Any, ...]] = []
    se_rounds_count = 0

    def _data_idx(b: int, r: int, c: int, rot_k: int) -> int:
        rr, cc = rot_rc(r, c, d, rot_k)
        return b * stride + rr * d + cc

    layers.append([
        ("R" if prep_bases[b] == "Z" else "RX", b * stride + q)
        for b in range(blocks)
        for q in range(n_q)
    ])

    all_data_qubits = [b * stride + q for b in range(blocks) for q in range(n_q)]

    def _append_layer_with_data_idles(tick_ops: list[tuple[Any, ...]]) -> None:
        if not with_spectator_idles:
            layers.append(tick_ops)
            return
        touched = set()
        for op in tick_ops:
            for q in op[1:]:
                if isinstance(q, int):
                    touched.add(q)
        padded = list(tick_ops)
        for dq in all_data_qubits:
            if dq not in touched:
                padded.append(("I", dq))
        layers.append(padded)

    def _se_rounds(num_r: int, active_blocks: list[int], tag: str) -> None:
        nonlocal se_rounds_count
        if num_r < 0:
            raise ValueError(f"AFT-DISTANCE-COLLAPSE: SE rounds must be >= 0, got {num_r}")
        for r_idx in range(num_r):
            se_rounds_count += 1
            r_prep: list[tuple[Any, ...]] = []
            for b in active_blocks:
                anc_off = b * stride + n_q
                for i, (ax, _, _) in enumerate(plaqs):
                    r_prep.append(("RX" if ax == "X" else "R", anc_off + i))
            _append_layer_with_data_idles(r_prep)
            for step in range(4):
                tick: list[tuple[Any, ...]] = []
                xo, zo = (base_z, base_x) if bad_hooks else (base_x, base_z)
                for b in active_blocks:
                    anc_off = b * stride + n_q
                    rk = block_rots[b] if (se_follows_rot and not raw_h_no_perm) else 0
                    for i, (ax, _, cells) in enumerate(plaqs):
                        corner = (xo if ax == "X" else zo)[step]
                        if corner in cells:
                            lr, lc = divmod(cells[corner], d)
                            dq_phys = _data_idx(b, lr, lc, rk)
                            aq = anc_off + i
                            tick.append(("CX", aq, dq_phys) if ax == "X" else ("CX", dq_phys, aq))
                if tick:
                    _append_layer_with_data_idles(tick)
            m_tick: list[tuple[Any, ...]] = []
            for b in active_blocks:
                anc_off = b * stride + n_q
                for i, (ax, _, _) in enumerate(plaqs):
                    aq = anc_off + i
                    m_tick.append(("MX" if ax == "X" else "M", aq))
                    recs.append(("SE", tag, r_idx, b, i, ax, len(layers), aq))
            _append_layer_with_data_idles(m_tick)

    def _emit_h(b: int) -> None:
        _append_layer_with_data_idles([("H", b * stride + q) for q in range(n_q)])
        if not raw_h_no_perm:
            block_rots[b] = (block_rots[b] + 1) % 4
        epoch_gates.append((len(layers) - 1, "H", b))

    def _emit_cx(c_blk: int, t_blk: int) -> None:
        tick: list[tuple[Any, ...]] = []
        pair_map: dict[int, int] = {}
        for q in range(n_q):
            lr, lc = divmod(q, d)
            if tracked_coords:
                qc = _data_idx(c_blk, lr, lc, block_rots[c_blk])
                qt = _data_idx(t_blk, lr, lc, block_rots[t_blk])
            elif phys_cx180:
                qc = c_blk * stride + lr * d + lc
                qt = t_blk * stride + (d - 1 - lr) * d + (d - 1 - lc)
            elif transpose_cx:
                qc = c_blk * stride + lr * d + lc
                qt = t_blk * stride + lc * d + lr
            else:
                qc = c_blk * stride + q
                qt = t_blk * stride + q
            tick.append(("CX", qc, qt))
            pair_map[qc] = qt
        _append_layer_with_data_idles(tick)
        epoch_gates.append((len(layers) - 1, "CX", c_blk, t_blk, pair_map))

    se_epoch = 0
    for item in ops:
        kind = item[0]
        if kind == "SE":
            _se_rounds(int(item[1]), list(range(blocks)), f"se{se_epoch}")
            se_epoch += 1
        elif kind == "H":
            _emit_h(int(item[1]))
        elif kind == "S":
            b = int(item[1])
            _append_layer_with_data_idles([("S", b * stride + q) for q in range(n_q)])
            epoch_gates.append((len(layers) - 1, "S", b))
        elif kind == "SDG":
            b = int(item[1])
            _append_layer_with_data_idles([("SDG", b * stride + q) for q in range(n_q)])
            epoch_gates.append((len(layers) - 1, "SDG", b))
        elif kind == "CX":
            _emit_cx(int(item[1]), int(item[2]))
        elif kind == "CZ":
            a_blk, b_blk = int(item[1]), int(item[2])
            _emit_h(b_blk)
            _emit_cx(a_blk, b_blk)
            _emit_h(b_blk)
        elif kind == "I":
            _append_layer_with_data_idles([])
        else:
            raise ValueError(f"Unknown AFT op {item!r}")

    m_final: list[tuple[Any, ...]] = []
    for b in range(blocks):
        mb = meas_bases[b]
        cmd = "M" if mb == "Z" else "MX"
        for q in range(n_q):
            pq = b * stride + q
            m_final.append((cmd, pq))
            recs.append(("FINAL", "final", 0, b, q, mb, len(layers), pq))
    layers.append(m_final)

    obs_recs: list[int] = []
    obs_basis_mismatch = False
    for b, ax in terminal_obs:
        if ax != meas_bases[b]:
            obs_basis_mismatch = True
            continue
        supp = lx_supp if ax == "X" else lz_supp
        rk = block_rots[b] if not raw_h_no_perm else 0
        for q in supp:
            lr, lc = divmod(q, d)
            pq = _data_idx(b, lr, lc, rk)
            for idx in range(len(recs) - blocks * n_q, len(recs)):
                if recs[idx][7] == pq:
                    obs_recs.append(idx)
                    break

    spec_res: dict[str, Any] = {
        "name": name,
        "d": d,
        "blocks": blocks,
        "stride": stride,
        "n_q": n_q,
        "total_qubits": blocks * stride,
        "plaqs": plaqs,
        "lx_supp": lx_supp,
        "lz_supp": lz_supp,
        "layers": layers,
        "recs": recs,
        "obs_recs": obs_recs,
        "prep_bases": list(prep_bases),
        "meas_bases": list(meas_bases),
        "terminal_obs": list(terminal_obs),
        "epoch_gates": epoch_gates,
        "final_rots": list(block_rots),
        "se_rounds_count": se_rounds_count,
        "raw_h_no_perm": raw_h_no_perm,
        "se_follows_rot": se_follows_rot,
        "bad_hooks": bad_hooks,
        "obs_basis_mismatch": obs_basis_mismatch,
        "with_spectator_idles": with_spectator_idles,
    }
    if transport_obs and not obs_basis_mismatch:
        from .lop_projector import analyze_active_epoch_pullback

        pb = analyze_active_epoch_pullback(spec_res, raise_on_error=False)
        if (
            not pb["non_css"]
            and not pb["mixed_sector_cx"]
            and not pb["plaquette_mismatch"]
            and not pb["cycle_holonomy_mismatch"]
            and not pb["prep_meas_mismatch"]
        ):
            trans_obs_recs: list[int] = []
            for comp in pb["epoch_comps"]:
                term_bs = comp["term_blocks"]
                if not term_bs:
                    continue
                b0 = term_bs[0]
                ax0 = comp["term_axes"][b0]
                supp0 = lx_supp if ax0 == "X" else lz_supp
                rk0 = block_rots[b0] if not raw_h_no_perm else 0
                base_qs = [
                    rot_rc(q // d, q % d, d, rk0)[0] * d + rot_rc(q // d, q % d, d, rk0)[1]
                    for q in supp0
                ]
                for b in term_bs:
                    perm_b = comp["term_phys_from_anchor"][b]
                    for q0 in base_qs:
                        pq = b * stride + perm_b[q0]
                        for idx in range(len(recs) - blocks * n_q, len(recs)):
                            if recs[idx][7] == pq:
                                trans_obs_recs.append(idx)
                                break
            if trans_obs_recs:
                spec_res["obs_recs"] = trans_obs_recs
    return spec_res


def build_placement_b_knill_circuit(
    d: int,
    *,
    sector: str = "Z",
    b_rounds: int | None = None,
    bad_hooks: bool = False,
    split_detectors: bool = True,
    with_spectator_idles: bool = True,
    name: str | None = None,
) -> tuple[Circuit, dict[str, Any]]:
    """Build 3-block (Q, A1, B1) Placement-B Knill teleportation barrier with split graphlike detectors."""
    sec = sector.upper()
    if sec not in ("X", "Z"):
        raise ValueError(f"sector must be 'X' or 'Z', got {sector!r}")
    b_r = d if b_rounds is None else int(b_rounds)
    if b_r < 0:
        raise ValueError(f"AFT-UNPAID-WINDOW-CUT: buffer rounds {b_r} < 0")

    n_q, plaqs, lx, lz, bx, bz = surface_plaquette_setup(d)
    stride = n_q + len(plaqs)
    total_q = 3 * stride
    klayers: list[list[tuple[Any, ...]]] = []

    p0_cmd = "R" if sec == "Z" else "RX"
    klayers.append(
        [(p0_cmd, q) for q in range(n_q)]
        + [("RX", stride + q) for q in range(n_q)]
        + [("R", 2 * stride + q) for q in range(n_q)]
    )
    klayers.append([("CX", stride + q, 2 * stride + q) for q in range(n_q)])

    krecs: list[tuple[Any, ...]] = []

    def _knill_se(blks: list[int]) -> dict[tuple[int, int, str], int]:
        klayers.append([
            ("RX" if ax == "X" else "R", b * stride + n_q + i)
            for b in blks
            for i, (ax, _, _) in enumerate(plaqs)
        ])
        xo, zo = (bz, bx) if bad_hooks else (bx, bz)
        for st in range(4):
            tk: list[tuple[Any, ...]] = []
            for b in blks:
                for i, (ax, _, cells) in enumerate(plaqs):
                    cn = (xo if ax == "X" else zo)[st]
                    if cn in cells:
                        dq = b * stride + cells[cn]
                        aq = b * stride + n_q + i
                        tk.append(("CX", aq, dq) if ax == "X" else ("CX", dq, aq))
            klayers.append(tk)
        mtk: list[tuple[Any, ...]] = []
        r0: dict[tuple[int, int, str], int] = {}
        for b in blks:
            for i, (ax, _, _) in enumerate(plaqs):
                aq = b * stride + n_q + i
                mtk.append(("MX" if ax == "X" else "M", aq))
                r0[(b, i, ax)] = len(krecs)
                krecs.append((b, i, ax, len(klayers)))
        klayers.append(mtk)
        return r0

    kse_pre = _knill_se([0, 1, 2])
    klayers.append([("CX", q, stride + q) for q in range(n_q)])
    m_qa: list[tuple[Any, ...]] = []
    rq_off = len(krecs)
    for b in (0, 1):
        cmd = "MX" if b == 0 else "M"
        for q in range(n_q):
            m_qa.append((cmd, b * stride + q))
            krecs.append(("QA", b, q, len(klayers)))
    klayers.append(m_qa)

    kse_post = [_knill_se([2]) for _ in range(b_r)]
    fin_cmd = "M" if sec == "Z" else "MX"
    mf_b = [(fin_cmd, 2 * stride + q) for q in range(n_q)]
    bf_off = len(krecs)
    for q in range(n_q):
        krecs.append(("B_FIN", 2, q, len(klayers)))
    klayers.append(mf_b)

    kdets: list[list[int]] = []
    tele_base = rq_off + (n_q if sec == "Z" else 0)
    for i, (ax, _, cells) in enumerate(plaqs):
        if ax != sec:
            continue
        kdets.append([kse_pre[(0, i, sec)]])
        if split_detectors:
            kdets.append([kse_pre[(1, i, sec)], kse_pre[(2, i, sec)]])
            kdets.append([kse_pre[(0, i, sec)], kse_pre[(1, i, sec)]] + [tele_base + q for q in cells.values()])
            if kse_post:
                kdets.append([kse_pre[(2, i, sec)], kse_post[0][(2, i, sec)]])
                for r_j in range(1, len(kse_post)):
                    kdets.append([kse_post[r_j - 1][(2, i, sec)], kse_post[r_j][(2, i, sec)]])
                kdets.append([kse_post[-1][(2, i, sec)]] + [bf_off + q for q in cells.values()])
            else:
                kdets.append([kse_pre[(2, i, sec)]] + [bf_off + q for q in cells.values()])
        else:
            # Unsplit hyperedge-inducing detector combining Q, A1, and B1 across teleportation
            kdets.append([kse_pre[(0, i, sec)], kse_pre[(1, i, sec)]] + [tele_base + q for q in cells.values()])
            if kse_post:
                kdets.append([kse_pre[(1, i, sec)], kse_post[0][(2, i, sec)]])
                for r_j in range(1, len(kse_post)):
                    kdets.append([kse_post[r_j - 1][(2, i, sec)], kse_post[r_j][(2, i, sec)]])
                kdets.append([kse_post[-1][(2, i, sec)]] + [bf_off + q for q in cells.values()])
            else:
                kdets.append([kse_pre[(1, i, sec)]] + [bf_off + q for q in cells.values()])

    l_supp = lz if sec == "Z" else lx
    kobs = [[tele_base + q for q in l_supp] + [bf_off + q for q in l_supp]]
    tag = name or f"knill_d{d}_b{b_r}_{sec}"
    ticks = with_idles(klayers, total_q) if with_spectator_idles else klayers
    circ = Circuit(ticks, total_q, detectors=kdets, observables=kobs, outputs=[], name=tag)
    meta = {
        "d": d,
        "sector": sec,
        "b_rounds": b_r,
        "split_detectors": split_detectors,
        "total_qubits": total_q,
        "physical_qubits_per_block": stride,
        "ticks": len(circ.ticks),
    }
    return circ, meta


def build_aft_qldpc_gadget_circuit(
    code_name: str,
    *,
    kind: str = "memory",
    sector: str = "Z",
    rounds: int = 2,
    schedule: str = "group_lp",
    direction: str = "A_to_B",
) -> tuple[Circuit, int, int]:
    """Build correlated CSS qLDPC memory, two-block transversal CNOT, or fold-H circuit."""
    from ftqc_decoders.cluster_cert import build_bb_fold_h_circuit, build_qldpc_memory_circuit
    from ftqc_compose.qldpc_magic_factories import build_two_block_transversal_cnot_circuit

    code = load_code(code_name)
    phys_per_block = int(code.n) + len(code.hx) + len(code.hz)
    if kind == "memory":
        circ = build_qldpc_memory_circuit(code, basis=sector.upper(), rounds=rounds, schedule=schedule)
        return circ, len(circ.ticks), phys_per_block
    if kind == "two_block_cnot":
        circ, nticks = build_two_block_transversal_cnot_circuit(
            code, rounds=rounds, basis=sector.upper(), schedule=schedule, direction=direction
        )
        return circ, int(nticks), phys_per_block
    if kind == "fold_h":
        circ = build_bb_fold_h_circuit(code_name, basis=sector.upper(), rounds=rounds)
        return circ, len(circ.ticks), phys_per_block
    raise ValueError(f"Unknown qLDPC gadget kind {kind!r}")
