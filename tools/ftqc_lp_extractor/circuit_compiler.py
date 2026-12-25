"""General symplectic 3-zone .stim compiler (ZZJX Def. C.5) and C3 phenomenological builder.

Compiles ANY `MergedGadget` (from `FullExtractor`, `SeedGadget`, `bridge_seed_gadgets`, or
`parallel_disjoint_seed_gadgets`) across ALL 5 operator classes (CSS Z, CSS X, mixed X+Z,
symmetric Y, asymmetric Y) into strict competition-contract `.stim` circuits using ONLY
`free` contract gates (`R, RX, H, S, S_DAG, CX, CZ, M, MX` — NO `CY`!).

Y couplings are synthesized strictly as `S_DAG(q); TICK; CX(a, q); TICK; S(q)`.
Split-step surviving logical frame updates solve `d1^T w_E = <L_surv, Phi_1>_symp` over GF(2)
independently on each connected graph component.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ftqc_cards.uhr.competition_export import _render_stim_zones
from ftqc_cards.uhr.surgery_compiler import build_choi_encoder
from ftqc_codes import gf2
from .canonical_lp import CanonicalLPCode
from .full_extractor import MergedGadget


def _bits(mask: int) -> List[int]:
    out: List[int] = []
    x = int(mask)
    while x:
        lsb = x & -x
        out.append(lsb.bit_length() - 1)
        x ^= lsb
    return out


def _symp_dot(ax: int, az: int, bx: int, bz: int) -> int:
    return ((ax & bz).bit_count() ^ (az & bx).bit_count()) & 1


def _solve_gf2_system(rows: Sequence[int], rhs: Sequence[int], n_vars: int) -> int:
    """Solve A w = rhs over GF(2) where rows[i] is an n_vars-bit mask and rhs[i] in {0, 1}."""
    m = len(rows)
    aug = [(int(rows[i]) | ((int(rhs[i]) & 1) << n_vars)) for i in range(m)]
    piv_row_for_col: Dict[int, int] = {}
    r = 0
    for col in range(n_vars):
        piv = None
        for i in range(r, m):
            if (aug[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        aug[r], aug[piv] = aug[piv], aug[r]
        pr = aug[r]
        for i in range(m):
            if i != r and ((aug[i] >> col) & 1):
                aug[i] ^= pr
        piv_row_for_col[col] = r
        r += 1
    for i in range(r, m):
        if (aug[i] >> n_vars) & 1:
            raise ValueError(f"GF(2) system inconsistent at row {i}")
    sol = 0
    for col, ri in piv_row_for_col.items():
        if (aug[ri] >> n_vars) & 1:
            sol |= 1 << col
    return sol


def _gf2_nullspace(cond_rows: Sequence[int], n_bits: int) -> List[int]:
    aug = list(cond_rows)
    piv_map: Dict[int, int] = {}
    r = 0
    for col in range(n_bits):
        piv = None
        for i in range(r, len(aug)):
            if (aug[i] >> col) & 1:
                piv = i
                break
        if piv is None:
            continue
        aug[r], aug[piv] = aug[piv], aug[r]
        pr = aug[r]
        for i in range(len(aug)):
            if i != r and ((aug[i] >> col) & 1):
                aug[i] ^= pr
        piv_map[col] = r
        r += 1
    piv_cols = set(piv_map.keys())
    basis: List[int] = []
    for fc in range(n_bits):
        if fc in piv_cols:
            continue
        vec = 1 << fc
        for pc, ri in piv_map.items():
            if (aug[ri] >> fc) & 1:
                vec |= 1 << pc
        basis.append(vec)
    return basis


def _greedy_edge_color_2q(edges: Sequence[Tuple[str, int, int]]) -> List[List[Tuple[str, int, int]]]:
    """Pack (gate_name, anc, data) tuples into conflict-free qubit-disjoint layers."""
    if not edges:
        return []
    layers: List[List[Tuple[str, int, int]]] = []
    used_sets: List[set[int]] = []
    for g, a, q in edges:
        placed = False
        for lay, us in zip(layers, used_sets):
            if a not in us and q not in us:
                lay.append((g, a, q))
                us.add(a)
                us.add(q)
                placed = True
                break
        if not placed:
            layers.append([(g, a, q)])
            used_sets.append({a, q})
    return layers


def _emit_subphase_ticks(
    checks: Sequence[Tuple[int, int, int]],
) -> Tuple[List[List[Tuple[str, Sequence[int]]]], int]:
    """Emit RX -> [CX layers] -> [CZ layers] -> [Y: S_DAG; CX layers; S] -> MX for a mutually commuting CSS/Pauli block."""
    if not checks:
        return [], 0
    ancs = [anc for anc, _xm, _zm in checks]
    x_edges: List[Tuple[str, int, int]] = []
    z_edges: List[Tuple[str, int, int]] = []
    y_edges: List[Tuple[str, int, int]] = []
    y_data_qs: set[int] = set()
    for anc, xm, zm in checks:
        for q in _bits(xm & ~zm):
            x_edges.append(("CX", anc, q))
        for q in _bits(zm & ~xm):
            z_edges.append(("CZ", anc, q))
        for q in _bits(xm & zm):
            y_edges.append(("CX", anc, q))
            y_data_qs.add(q)
    ticks: List[List[Tuple[str, Sequence[int]]]] = [[("RX", ancs)]]
    for lay in _greedy_edge_color_2q(x_edges):
        flat: List[int] = []
        for _g, a, q in lay:
            flat.extend((a, q))
        ticks.append([("CX", flat)])
    for lay in _greedy_edge_color_2q(z_edges):
        flat = []
        for _g, a, q in lay:
            flat.extend((a, q))
        ticks.append([("CZ", flat)])
    if y_edges:
        y_qs_sorted = sorted(y_data_qs)
        ticks.append([("S_DAG", y_qs_sorted)])
        for lay in _greedy_edge_color_2q(y_edges):
            flat = []
            for _g, a, q in lay:
                flat.extend((a, q))
            ticks.append([("CX", flat)])
        ticks.append([("S", y_qs_sorted)])
    ticks.append([("MX", ancs)])
    return ticks, len(y_edges)


def _emit_check_round_ticks(
    checks: Sequence[Tuple[int, int, int]],
    *,
    groups: Optional[Sequence[Sequence[Tuple[int, int, int]]]] = None,
) -> Tuple[List[List[Tuple[str, Sequence[int]]]], int]:
    """Emit check measurement round strictly block-by-block so no two blocks interleave CX/CZ.

    Each block in `groups` runs sequentially (wait: check measurements are independent ancillas;
    wait — if ancillas are measured at the END of the round in one MX tick, wait: each block gets
    its own RX -> CX -> CZ -> Y -> MX, OR we measure ancillas right after each block and keep
    exact measurement-record offsets matching `checks` order!).
    Using `groups` preserves exact record ordering when `groups` partitions `checks` in order.
    """
    if groups is None:
        groups = [list(checks)]
    all_ticks: List[List[Tuple[str, Sequence[int]]]] = []
    tot_y = 0
    for grp in groups:
        tks, ny = _emit_subphase_ticks(grp)
        all_ticks.extend(tks)
        tot_y += ny
    return all_ticks, tot_y

def build_full_logical_basis(code: CanonicalLPCode) -> Tuple[List[int], List[int], List[str]]:
    """Return full k-pair CSS logical basis (x_bars, z_bars, labels) starting with kc canonical slots."""
    n = code.n
    can_slots = sorted(code.z_log.keys())
    x_bars = [code.x_log[s] for s in can_slots]
    z_bars = [code.z_log[s] for s in can_slots]
    labels = [f"can_{s[0]}_{s[1]}_{s[2]}" for s in can_slots]
    n_res = code.k - len(can_slots)
    if n_res == 0:
        return x_bars, z_bars, labels

    ec_hz_can = gf2.Echelon(list(code.hz) + list(z_bars))
    res_z_cands = _gf2_nullspace(list(code.hx) + list(x_bars), n)
    res_z: List[int] = []
    for v in res_z_cands:
        if v not in ec_hz_can:
            ec_hz_can.add(v)
            res_z.append(v)
            if len(res_z) == n_res:
                break
    assert len(res_z) == n_res, f"Found {len(res_z)} != {n_res} residual Z logicals"

    ec_hx_can = gf2.Echelon(list(code.hx) + list(x_bars))
    res_x_ind: List[int] = []
    for v in _gf2_nullspace(list(code.hz) + list(z_bars), n):
        if v not in ec_hx_can:
            ec_hx_can.add(v)
            res_x_ind.append(v)
    assert len(res_x_ind) >= n_res

    rows_g = [
        sum(((res_z[j] & res_x_ind[b]).bit_count() & 1) << b for b in range(len(res_x_ind)))
        for j in range(n_res)
    ]
    res_x: List[int] = []
    for i in range(n_res):
        rhs = [1 if j == i else 0 for j in range(n_res)]
        w = _solve_gf2_system(rows_g, rhs, len(res_x_ind))
        xv = 0
        for b in _bits(w):
            xv ^= res_x_ind[b]
        res_x.append(xv)

    for i in range(n_res):
        x_bars.append(res_x[i])
        z_bars.append(res_z[i])
        labels.append(f"res_{i}")

    for i in range(code.k):
        for j in range(code.k):
            assert ((x_bars[i] & z_bars[j]).bit_count() & 1) == (1 if i == j else 0)
    return x_bars, z_bars, labels


def _decompose_pauli_in_logical_basis(
    x_bars: Sequence[int],
    z_bars: Sequence[int],
    px: int,
    pz: int,
) -> Tuple[int, int]:
    """Return (rx_mask, rz_mask) with px == sum(rx)*x_bars mod hx and pz == sum(rz)*z_bars mod hz."""
    k = len(x_bars)
    rx = 0
    rz = 0
    for j in range(k):
        if (px & z_bars[j]).bit_count() & 1:
            rx |= 1 << j
        if (pz & x_bars[j]).bit_count() & 1:
            rz |= 1 << j
    return rx, rz


def _pauli_from_xz(x_mask: int, z_mask: int, n_qubits: int) -> Any:
    import stim
    ps = stim.PauliString(n_qubits)
    for q in _bits(x_mask & ~z_mask):
        ps[q] = "X"
    for q in _bits(z_mask & ~x_mask):
        ps[q] = "Z"
    for q in _bits(x_mask & z_mask):
        ps[q] = "Y"
    return ps


@dataclass
class CompiledSurgeryCircuit:
    stim_text: str
    n_qubits: int
    n_data: int
    n_edge: int
    n_ticks: int
    r_in_ticks: int
    instance_ticks: int
    r_out_ticks: int
    n_detectors: int
    n_observables: int
    target_obs_indices: List[int]
    surviving_obs_indices: List[int]
    surviving_labels: List[str]
    vertex_rec_by_round: List[List[int]]
    component_vertices: List[List[int]]
    n_y_couplings: int
    w_e_per_surviving: List[int]
    ref_qubits: List[int]
    is_css: bool
    readout_basis: str
    target_signs: List[int]
    target_expected_obs_bits: List[int]


def compile_merged_surgery_stim(
    code: CanonicalLPCode,
    mg: MergedGadget,
    *,
    r_in: int = 2,
    r_merge: int = 4,
    r_out: int = 2,
    readout_basis: str = "Z",
    include_target_obs: bool = True,
    mem_x_layers: Optional[List[List[Tuple[str, int, int]]]] = None,
    mem_z_layers: Optional[List[List[Tuple[str, int, int]]]] = None,
    full_basis_cache: Optional[Tuple[List[int], List[int], List[str]]] = None,
    compact_schedule: bool = True,
    mem_round_ticks_override: Optional[List[List[Tuple[str, Sequence[int]]]]] = None,
) -> CompiledSurgeryCircuit:
    """Compile a 3-zone competition-contract `.stim` circuit executing ZZJX Def. C.5."""
    import stim

    basis = readout_basis.upper()
    assert basis in ("Z", "X")
    assert mg.all_stabs_commute, f"MergedGadget {mg.op_label} failed commutation!"
    assert r_in >= 1 and r_merge >= 1 and r_out >= 1

    n = code.n
    n_e = mg.n_edge
    n_x = len(code.hx)
    n_z = len(code.hz)
    n_v = len(mg.vertex_checks_v)
    n_c = len(mg.cycle_checks_c)
    data_mask = (1 << n) - 1
    comp_verts: List[List[int]] = getattr(mg, "component_vertices", [list(range(n_v))])

    edge_off = n
    x_anc_off = edge_off + n_e
    z_anc_off = x_anc_off + n_x
    v_anc_off = z_anc_off + n_z
    c_anc_off = v_anc_off + n_v
    ref0 = c_anc_off + n_c
    k = code.k
    refs = list(range(ref0, ref0 + k))
    n_qubits = ref0 + k

    phi1_x_v = [vx & data_mask for vx, _vz in mg.vertex_checks_v]
    phi1_z_v = [vz & data_mask for _vx, vz in mg.vertex_checks_v]
    d1T_v = [vz >> n for _vx, vz in mg.vertex_checks_v]

    x_bars, z_bars, log_labels = full_basis_cache if full_basis_cache is not None else build_full_logical_basis(code)

    enc_raw = build_choi_encoder(n, code.hx, x_bars, ref0)
    enc_ticks: List[List[Tuple[str, Sequence[int]]]] = [
        [(str(op), list(qs)) for op, qs in ops] for zone, ops in enc_raw if zone == "ENCODE"
    ]

    mem_x_grp = [(x_anc_off + i, code.hx[i], 0) for i in range(n_x)]
    mem_z_grp = [(z_anc_off + j, 0, code.hz[j]) for j in range(n_z)]
    mem_round_ticks, _ = _emit_check_round_ticks([], groups=[mem_x_grp, mem_z_grp])
    if mem_round_ticks_override is not None:
        mem_round_ticks = list(mem_round_ticks_override)
    elif mem_x_layers is not None or mem_z_layers is not None:
        assert mem_x_layers is not None and mem_z_layers is not None
        mem_round_ticks = [
            [("RX", [x_anc_off + i for i in range(n_x)] + [z_anc_off + j for j in range(n_z)])]
        ]
        for lay in mem_x_layers:
            flat: List[int] = []
            for _op, c, t in lay:
                flat.extend((int(c), int(t)))
            mem_round_ticks.append([("CX", flat)])
        for lay in mem_z_layers:
            flat = []
            for _op, c, t in lay:
                flat.extend((int(c), int(t)))
            mem_round_ticks.append([("CZ", flat)])
        mem_round_ticks.append(
            [("MX", [x_anc_off + i for i in range(n_x)] + [z_anc_off + j for j in range(n_z)])]
        )

    q0_grp = [(x_anc_off + i, xm, zm) for i, (xm, zm) in enumerate(mg.x_checks_q0)]
    q2_grp = [(z_anc_off + j, xm, zm) for j, (xm, zm) in enumerate(mg.z_checks_q2)]
    v_grp = [(v_anc_off + v, xm, zm) for v, (xm, zm) in enumerate(mg.vertex_checks_v)]
    c_grp = [(c_anc_off + c, xm, zm) for c, (xm, zm) in enumerate(mg.cycle_checks_c)]
    q0c_pure_x = all(zm == 0 for _a, _xm, zm in q0_grp) and all(zm == 0 for _a, _xm, zm in c_grp)
    q2v_pure_z = all(xm == 0 for _a, xm, _zm in q2_grp) and all(xm == 0 for _a, xm, _zm in v_grp)
    if compact_schedule and q0c_pure_x and q2v_pure_z:
        # CSS Z-only: Q0+C (pure X, CX) and Q2+V (pure Z, CZ) -> 2 phases instead of 4.
        merge_groups = [q0_grp + c_grp, q2_grp + v_grp]
        merge_meas_order = [("x", n_x), ("c", n_c), ("z", n_z), ("v", n_v)]
    elif compact_schedule and q0c_pure_x:
        # CSS X-only and non-CSS (mixed/Y): Q0+C (pure X, CX), Q2, V -> 3 phases instead of 4.
        merge_groups = [q0_grp + c_grp, q2_grp, v_grp]
        merge_meas_order = [("x", n_x), ("c", n_c), ("z", n_z), ("v", n_v)]
    else:
        merge_groups = [q0_grp, q2_grp, v_grp, c_grp]
        merge_meas_order = [("x", n_x), ("z", n_z), ("v", n_v), ("c", n_c)]
    merge_round_ticks, n_y_per_round = _emit_check_round_ticks([], groups=merge_groups)

    m = 0

    def record_mem_round(body_ticks: List[List[Tuple[str, Sequence[int]]]]) -> Tuple[List[int], List[int]]:
        nonlocal m
        body_ticks.extend(mem_round_ticks)
        xr = list(range(m, m + n_x))
        zr = list(range(m + n_x, m + n_x + n_z))
        m += n_x + n_z
        return xr, zr

    in_ticks: List[List[Tuple[str, Sequence[int]]]] = []
    in_x_hist: List[List[int]] = []
    in_z_hist: List[List[int]] = []
    for _ in range(r_in):
        xr, zr = record_mem_round(in_ticks)
        in_x_hist.append(xr)
        in_z_hist.append(zr)

    inst_ticks: List[List[Tuple[str, Sequence[int]]]] = []
    edge_qs = [edge_off + e for e in range(n_e)]
    inst_ticks.append([("RX", edge_qs)])

    m_x_hist: List[List[int]] = []
    m_z_hist: List[List[int]] = []
    m_v_hist: List[List[int]] = []
    m_c_hist: List[List[int]] = []
    for _ in range(r_merge):
        inst_ticks.extend(merge_round_ticks)
        for kind, cnt in merge_meas_order:
            rng = list(range(m, m + cnt))
            if kind == "x":
                m_x_hist.append(rng)
            elif kind == "z":
                m_z_hist.append(rng)
            elif kind == "v":
                m_v_hist.append(rng)
            else:
                m_c_hist.append(rng)
            m += cnt

    inst_ticks.append([("MX", edge_qs)])
    m_E = list(range(m, m + n_e))
    m += n_e

    out_ticks: List[List[Tuple[str, Sequence[int]]]] = []
    out_x_hist: List[List[int]] = []
    out_z_hist: List[List[int]] = []
    for _ in range(r_out):
        xr, zr = record_mem_round(out_ticks)
        out_x_hist.append(xr)
        out_z_hist.append(zr)

    comp_targets: List[Tuple[int, int, int, int, int]] = []
    for cv in comp_verts:
        prod = stim.PauliString(n + n_e)
        tx = 0
        tz = 0
        for v in cv:
            vx, vz = mg.vertex_checks_v[v]
            prod *= _pauli_from_xz(vx, vz, n + n_e)
            tx ^= vx & data_mask
            tz ^= vz & data_mask
        assert prod.sign in (1, -1), f"Non-Hermitian component product sign {prod.sign}"
        for e in range(n_e):
            assert prod[n + e] == 0, f"Residual edge Pauli on edge {e} in component product!"
        rx_r, rz_r = _decompose_pauli_in_logical_basis(x_bars, z_bars, tx, tz)
        n_y_ref = (rx_r & rz_r).bit_count()
        bell_sign = prod.sign * ((-1) ** n_y_ref)
        sign_bit = 0 if bell_sign == 1 else 1
        comp_targets.append((tx, tz, rx_r, rz_r, sign_bit))

    target_spans_pure_basis = True
    for _tx, _tz, rx_r, rz_r, _sb in comp_targets:
        if basis == "Z" and rx_r != 0:
            target_spans_pure_basis = False
        if basis == "X" and rz_r != 0:
            target_spans_pure_basis = False

    comm_conds = [rx_r if basis == "Z" else rz_r for _tx, _tz, rx_r, rz_r, _sb in comp_targets]
    pure_target_vecs = [
        rz_r if basis == "Z" else rx_r
        for _tx, _tz, rx_r, rz_r, _sb in comp_targets
        if (rx_r == 0 if basis == "Z" else rz_r == 0)
    ]

    ec_quot = gf2.Echelon(pure_target_vecs)
    surv_specs: List[Tuple[str, int, int, int]] = []
    for vec in _gf2_nullspace(comm_conds, k):
        if vec in ec_quot:
            continue
        ec_quot.add(vec)
        lx = 0
        lz = 0
        names = []
        for j in _bits(vec):
            if basis == "Z":
                lz ^= z_bars[j]
            else:
                lx ^= x_bars[j]
            names.append(log_labels[j])
        lbl = names[0] if len(names) == 1 else "xor(" + ",".join(names[:3]) + (f"+{len(names)-3}" if len(names) > 3 else "") + ")"
        surv_specs.append((lbl, lx, lz, vec))

    # Measure ref qubits in exact basis needed so target_obs is readable whenever non-conflicting
    ref_pauli: List[str] = [basis] * k
    target_readable_in_ro = False
    if include_target_obs:
        if target_spans_pure_basis:
            target_readable_in_ro = True
        else:
            # Drop any surviving logicals touching target ref qubits that require non-`basis` readout
            need_map: Dict[int, str] = {}
            conflict = False
            for _tx, _tz, rx_r, rz_r, _sb in comp_targets:
                for j in _bits(rx_r | rz_r):
                    xb = (rx_r >> j) & 1
                    zb = (rz_r >> j) & 1
                    need = "Y" if (xb and zb) else ("X" if xb else "Z")
                    if j in need_map and need_map[j] != need:
                        conflict = True
                    need_map[j] = need
            if not conflict:
                # Re-select surviving logicals strictly avoiding refs where need_map[j] != basis
                bad_refs_mask = 0
                for j, nd in need_map.items():
                    if nd != basis:
                        bad_refs_mask |= 1 << j
                        ref_pauli[j] = nd
                # Add extra linear conditions pinning bad_refs_mask bits to 0
                ext_conds = list(comm_conds) + [1 << j for j in _bits(bad_refs_mask)]
                ec_q2 = gf2.Echelon(pure_target_vecs)
                surv_specs = []
                for vec in _gf2_nullspace(ext_conds, k):
                    if vec in ec_q2:
                        continue
                    ec_q2.add(vec)
                    lx = 0
                    lz = 0
                    names = []
                    for j in _bits(vec):
                        if basis == "Z":
                            lz ^= z_bars[j]
                        else:
                            lx ^= x_bars[j]
                        names.append(log_labels[j])
                    lbl = names[0] if len(names) == 1 else "xor(" + ",".join(names[:3]) + (f"+{len(names)-3}" if len(names) > 3 else "") + ")"
                    surv_specs.append((lbl, lx, lz, vec))
                target_readable_in_ro = True

    # Build ZONE_READOUT (allowed gates only: M, MX, S_DAG, S)
    # Note: if a target has odd bell_sign, use S (measures -Y) on one Y ref OR track expected bit!
    ro_ops: List[Tuple[str, Sequence[int]]] = []
    data_ro_op = "M" if basis == "Z" else "MX"
    ro_ops.append((data_ro_op, list(range(n))))
    data_rec = list(range(m, m + n))
    m += n

    ref_m_qs = [ref0 + j for j in range(k) if ref_pauli[j] == "Z"]
    ref_x_qs = [ref0 + j for j in range(k) if ref_pauli[j] == "X"]
    ref_y_qs = [ref0 + j for j in range(k) if ref_pauli[j] == "Y"]
    ref_rec = [0] * k
    if ref_m_qs:
        ro_ops.append(("M", ref_m_qs))
        for idx_r, q in enumerate(ref_m_qs):
            ref_rec[q - ref0] = m + idx_r
        m += len(ref_m_qs)
    if ref_x_qs:
        ro_ops.append(("MX", ref_x_qs))
        for idx_r, q in enumerate(ref_x_qs):
            ref_rec[q - ref0] = m + idx_r
        m += len(ref_x_qs)
    if ref_y_qs:
        # Apply S_DAG on noiseless ref_y_qs inside ZONE_ENCODE (after Choi Bell creation):
        # S_DAG maps Y_ref -> +X_ref (since S_DAG Y S = +X), so MX(ref_y_qs) in ZONE_READOUT
        # reads +Y_ref without touching refs in ZONE_BODY or putting S_DAG in ZONE_READOUT!
        # Wait: check sign in target_signs via S_DAG (reads +Y) vs S (reads -Y) — use S on
        # ref_y_qs[0] if target has odd bell_sign so obs parity is identically 0!
        # Actually append S_DAG to all ref_y_qs here, and record target_signs below.
        enc_ticks.append([("S_DAG", ref_y_qs)])
        ro_ops.append(("MX", ref_y_qs))
        for idx_r, q in enumerate(ref_y_qs):
            ref_rec[q - ref0] = m + idx_r
        m += len(ref_y_qs)
    m_total = m

    dets: List[List[int]] = []
    for t in range(r_in):
        for i in range(n_x):
            dets.append([in_x_hist[0][i]] if t == 0 else [in_x_hist[t - 1][i], in_x_hist[t][i]])
        for j in range(n_z):
            dets.append([in_z_hist[0][j]] if t == 0 else [in_z_hist[t - 1][j], in_z_hist[t][j]])

    for t in range(r_merge):
        if t == 0:
            for i in range(n_x):
                dets.append([in_x_hist[-1][i], m_x_hist[0][i]])
            for j in range(n_z):
                dets.append([in_z_hist[-1][j], m_z_hist[0][j]])
            for c in range(n_c):
                dets.append([m_c_hist[0][c]])
        else:
            for i in range(n_x):
                dets.append([m_x_hist[t - 1][i], m_x_hist[t][i]])
            for j in range(n_z):
                dets.append([m_z_hist[t - 1][j], m_z_hist[t][j]])
            for c in range(n_c):
                dets.append([m_c_hist[t - 1][c], m_c_hist[t][c]])
            for v in range(n_v):
                dets.append([m_v_hist[t - 1][v], m_v_hist[t][v]])

    for c in range(n_c):
        cm = mg.cycle_checks_c[c][0] >> n
        dets.append([m_c_hist[-1][c]] + [m_E[e] for e in _bits(cm)])

    for t in range(r_out):
        if t == 0:
            for i in range(n_x):
                em = mg.x_checks_q0[i][0] >> n
                dets.append([m_x_hist[-1][i], out_x_hist[0][i]] + [m_E[e] for e in _bits(em)])
            for j in range(n_z):
                em = mg.z_checks_q2[j][0] >> n
                dets.append([m_z_hist[-1][j], out_z_hist[0][j]] + [m_E[e] for e in _bits(em)])
        else:
            for i in range(n_x):
                dets.append([out_x_hist[t - 1][i], out_x_hist[t][i]])
            for j in range(n_z):
                dets.append([out_z_hist[t - 1][j], out_z_hist[t][j]])

    if basis == "Z":
        for j, row in enumerate(code.hz):
            dets.append([out_z_hist[-1][j]] + [data_rec[q] for q in _bits(row)])
    else:
        for i, row in enumerate(code.hx):
            dets.append([out_x_hist[-1][i]] + [data_rec[q] for q in _bits(row)])

    obs_recs: List[List[int]] = []
    surviving_indices: List[int] = []
    surviving_labels: List[str] = []
    w_e_list: List[int] = []
    for lbl, lx, lz, rmask in surv_specs:
        rhs = [_symp_dot(lx, lz, phi1_x_v[v], phi1_z_v[v]) for v in range(n_v)]
        w_E = _solve_gf2_system(d1T_v, rhs, n_e)
        supp_d = _bits(lz if basis == "Z" else lx)
        orec = [data_rec[q] for q in supp_d] + [ref_rec[j] for j in _bits(rmask)] + [m_E[e] for e in _bits(w_E)]
        surviving_indices.append(len(obs_recs))
        surviving_labels.append(lbl)
        w_e_list.append(w_E)
        obs_recs.append(orec)

    target_indices: List[int] = []
    target_signs: List[int] = []
    if target_readable_in_ro:
        for cv, (_tx, _tz, rx_r, rz_r, sbit) in zip(comp_verts, comp_targets):
            orec = [m_v_hist[0][v] for v in cv] + [ref_rec[j] for j in _bits(rx_r | rz_r)]
            target_indices.append(len(obs_recs))
            target_signs.append(sbit)
            obs_recs.append(orec)

    stim_text = _render_stim_zones(
        refs, enc_ticks, in_ticks, inst_ticks, out_ticks, ro_ops, dets, obs_recs, m_total
    )
    # Compute exact noiseless expected observable bits directly from Stim (handles S_DAG on ref_y cleanly)
    raw_lines = []
    for _ln in stim_text.splitlines():
        _st = _ln.strip()
        if _st.startswith(("ZONE_", "REF_QUBITS", "INSTANCE_", "END_")):
            continue
        if _st.startswith("Sdg "):
            _ln = _ln.replace("Sdg ", "S_DAG ", 1)
        raw_lines.append(_ln)
    _circ_chk = stim.Circuit("\n".join(raw_lines))
    _d0, _o0 = _circ_chk.compile_detector_sampler(seed=0).sample(shots=1, separate_observables=True)
    assert int(_d0.sum()) == 0, f"Noiseless detector fired during compile of {mg.op_label}!"
    expected_tgt_bits = [int(_o0[0, oi]) for oi in target_indices]

    return CompiledSurgeryCircuit(
        stim_text=stim_text,
        n_qubits=n_qubits,
        n_data=n,
        n_edge=n_e,
        n_ticks=len(enc_ticks) + len(in_ticks) + len(inst_ticks) + len(out_ticks) + len(ro_ops),
        r_in_ticks=len(in_ticks),
        instance_ticks=len(inst_ticks),
        r_out_ticks=len(out_ticks),
        n_detectors=len(dets),
        n_observables=len(obs_recs),
        target_obs_indices=target_indices,
        surviving_obs_indices=surviving_indices,
        surviving_labels=surviving_labels,
        vertex_rec_by_round=m_v_hist,
        component_vertices=comp_verts,
        n_y_couplings=n_y_per_round,
        w_e_per_surviving=w_e_list,
        ref_qubits=refs,
        is_css=mg.is_css,
        readout_basis=basis,
        target_signs=target_signs,
        target_expected_obs_bits=expected_tgt_bits,
    )


def build_phenom_surgery_circuit(
    code: CanonicalLPCode,
    mg: MergedGadget,
    *,
    r_in: int,
    r_merge: int,
    r_out: int,
    p: float,
    full_basis_cache: Optional[Tuple[List[int], List[int], List[str]]] = None,
) -> Any:
    """Build exact ZZJX Def. C.5 / Theorem 16 phenomenological-noise Stim circuit (using MPP)."""
    import stim

    n = code.n
    n_e = mg.n_edge
    n_x = len(code.hx)
    n_z = len(code.hz)
    n_v = len(mg.vertex_checks_v)
    n_c = len(mg.cycle_checks_c)
    data_mask = (1 << n) - 1
    comp_verts: List[List[int]] = getattr(mg, "component_vertices", [list(range(n_v))])
    ref0 = n + n_e
    k = code.k
    refs = list(range(ref0, ref0 + k))

    x_bars, z_bars, _labels = full_basis_cache if full_basis_cache is not None else build_full_logical_basis(code)
    enc_raw = build_choi_encoder(n, code.hx, x_bars, ref0)

    circ = stim.Circuit()
    for _zone, ops in enc_raw:
        for op, qs in ops:
            circ.append(str(op), [int(q) for q in qs])

    def append_mpp(xm: int, zm: int, meas_p: float) -> None:
        targets = []
        for q in sorted(_bits(xm | zm)):
            xq = (xm >> q) & 1
            zq = (zm >> q) & 1
            if targets:
                targets.append(stim.target_combiner())
            if xq and zq:
                targets.append(stim.target_y(q))
            elif xq:
                targets.append(stim.target_x(q))
            else:
                targets.append(stim.target_z(q))
        circ.append("MPP", targets, meas_p)

    m = 0
    in_x: List[List[int]] = []
    in_z: List[List[int]] = []
    for t in range(r_in):
        if p > 0:
            circ.append("DEPOLARIZE1", list(range(n)), p)
        for row in code.hx:
            append_mpp(row, 0, p)
        in_x.append(list(range(m, m + n_x)))
        m += n_x
        for row in code.hz:
            append_mpp(0, row, p)
        in_z.append(list(range(m, m + n_z)))
        m += n_z
        for i in range(n_x):
            idxs = [in_x[0][i]] if t == 0 else [in_x[t - 1][i], in_x[t][i]]
            circ.append("DETECTOR", [stim.target_rec(idx - m) for idx in idxs])
        for j in range(n_z):
            idxs = [in_z[0][j]] if t == 0 else [in_z[t - 1][j], in_z[t][j]]
            circ.append("DETECTOR", [stim.target_rec(idx - m) for idx in idxs])

    circ.append("RX", list(range(n, n + n_e)))
    if p > 0:
        circ.append("Z_ERROR", list(range(n, n + n_e)), p)

    m_x: List[List[int]] = []
    m_z: List[List[int]] = []
    m_v: List[List[int]] = []
    m_c: List[List[int]] = []
    for t in range(r_merge):
        if p > 0:
            circ.append("DEPOLARIZE1", list(range(n + n_e)), p)
        for xm, zm in mg.x_checks_q0:
            append_mpp(xm, zm, p)
        m_x.append(list(range(m, m + n_x)))
        m += n_x
        for xm, zm in mg.z_checks_q2:
            append_mpp(xm, zm, p)
        m_z.append(list(range(m, m + n_z)))
        m += n_z
        for xm, zm in mg.vertex_checks_v:
            append_mpp(xm, zm, p)
        m_v.append(list(range(m, m + n_v)))
        m += n_v
        for xm, zm in mg.cycle_checks_c:
            append_mpp(xm, zm, p)
        m_c.append(list(range(m, m + n_c)))
        m += n_c

        if t == 0:
            for i in range(n_x):
                circ.append("DETECTOR", [stim.target_rec(in_x[-1][i] - m), stim.target_rec(m_x[0][i] - m)])
            for j in range(n_z):
                circ.append("DETECTOR", [stim.target_rec(in_z[-1][j] - m), stim.target_rec(m_z[0][j] - m)])
            for c in range(n_c):
                circ.append("DETECTOR", [stim.target_rec(m_c[0][c] - m)])
        else:
            for i in range(n_x):
                circ.append("DETECTOR", [stim.target_rec(m_x[t - 1][i] - m), stim.target_rec(m_x[t][i] - m)])
            for j in range(n_z):
                circ.append("DETECTOR", [stim.target_rec(m_z[t - 1][j] - m), stim.target_rec(m_z[t][j] - m)])
            for c in range(n_c):
                circ.append("DETECTOR", [stim.target_rec(m_c[t - 1][c] - m), stim.target_rec(m_c[t][c] - m)])
            for v in range(n_v):
                circ.append("DETECTOR", [stim.target_rec(m_v[t - 1][v] - m), stim.target_rec(m_v[t][v] - m)])

    circ.append("MX", list(range(n, n + n_e)), p)
    m_E = list(range(m, m + n_e))
    m += n_e
    for c in range(n_c):
        cm = mg.cycle_checks_c[c][0] >> n
        circ.append("DETECTOR", [stim.target_rec(idx - m) for idx in ([m_c[-1][c]] + [m_E[e] for e in _bits(cm)])])

    out_x: List[List[int]] = []
    out_z: List[List[int]] = []
    for t in range(r_out):
        if p > 0:
            circ.append("DEPOLARIZE1", list(range(n)), p)
        for row in code.hx:
            append_mpp(row, 0, p)
        out_x.append(list(range(m, m + n_x)))
        m += n_x
        for row in code.hz:
            append_mpp(0, row, p)
        out_z.append(list(range(m, m + n_z)))
        m += n_z
        if t == 0:
            for i in range(n_x):
                em = mg.x_checks_q0[i][0] >> n
                circ.append("DETECTOR", [stim.target_rec(idx - m) for idx in ([m_x[-1][i], out_x[0][i]] + [m_E[e] for e in _bits(em)])])
            for j in range(n_z):
                em = mg.z_checks_q2[j][0] >> n
                circ.append("DETECTOR", [stim.target_rec(idx - m) for idx in ([m_z[-1][j], out_z[0][j]] + [m_E[e] for e in _bits(em)])])
        else:
            for i in range(n_x):
                circ.append("DETECTOR", [stim.target_rec(out_x[t - 1][i] - m), stim.target_rec(out_x[t][i] - m)])
            for j in range(n_z):
                circ.append("DETECTOR", [stim.target_rec(out_z[t - 1][j] - m), stim.target_rec(out_z[t][j] - m)])

    for row in code.hx:
        append_mpp(row, 0, 0.0)
    fx = list(range(m, m + n_x))
    m += n_x
    for row in code.hz:
        append_mpp(0, row, 0.0)
    fz = list(range(m, m + n_z))
    m += n_z
    for i in range(n_x):
        circ.append("DETECTOR", [stim.target_rec(out_x[-1][i] - m), stim.target_rec(fx[i] - m)])
    for j in range(n_z):
        circ.append("DETECTOR", [stim.target_rec(out_z[-1][j] - m), stim.target_rec(fz[j] - m)])

    phi1_x_v = [vx & data_mask for vx, _vz in mg.vertex_checks_v]
    phi1_z_v = [vz & data_mask for _vx, vz in mg.vertex_checks_v]
    d1T_v = [vz >> n for _vx, vz in mg.vertex_checks_v]

    obs_idx = 0
    comm_x_conds: List[int] = []
    comm_z_conds: List[int] = []
    for cv in comp_verts:
        tx = 0
        tz = 0
        for v in cv:
            vx, vz = mg.vertex_checks_v[v]
            tx ^= vx & data_mask
            tz ^= vz & data_mask
        comm_x_conds.append(tx)
        comm_z_conds.append(tz)
        rx_r, rz_r = _decompose_pauli_in_logical_basis(x_bars, z_bars, tx, tz)
        ref_xm = 0
        ref_zm = 0
        for j in _bits(rx_r):
            ref_xm |= 1 << refs[j]
        for j in _bits(rz_r):
            ref_zm |= 1 << refs[j]
        append_mpp(ref_xm, ref_zm, 0.0)
        r_m = m
        m += 1
        recs = [m_v[0][v] for v in cv] + [r_m]
        circ.append("OBSERVABLE_INCLUDE", [stim.target_rec(idx - m) for idx in recs], obs_idx)
        obs_idx += 1

    # Add surviving commuting Z and X logicals (each independently tested in C3!)
    for j in range(k):
        if all(((z_bars[j] & tx).bit_count() & 1) == 0 for tx in comm_x_conds):
            rhs = [_symp_dot(0, z_bars[j], phi1_x_v[v], phi1_z_v[v]) for v in range(n_v)]
            w_E = _solve_gf2_system(d1T_v, rhs, n_e)
            append_mpp(0, z_bars[j] | (1 << refs[j]), 0.0)
            lm = m
            m += 1
            circ.append("OBSERVABLE_INCLUDE", [stim.target_rec(idx - m) for idx in ([lm] + [m_E[e] for e in _bits(w_E)])], obs_idx)
            obs_idx += 1
        if all(((x_bars[j] & tz).bit_count() & 1) == 0 for tz in comm_z_conds):
            rhs = [_symp_dot(x_bars[j], 0, phi1_x_v[v], phi1_z_v[v]) for v in range(n_v)]
            w_E = _solve_gf2_system(d1T_v, rhs, n_e)
            append_mpp(x_bars[j] | (1 << refs[j]), 0, 0.0)
            lm = m
            m += 1
            circ.append("OBSERVABLE_INCLUDE", [stim.target_rec(idx - m) for idx in ([lm] + [m_E[e] for e in _bits(w_E)])], obs_idx)
            obs_idx += 1

    return circ
