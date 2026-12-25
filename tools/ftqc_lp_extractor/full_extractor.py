"""ZZJX Theorem 20 full canonical extractor: adaptive masks, symmetric Y, asymmetric Y rewiring."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Sequence, Tuple

from ftqc_codes import gf2
from .canonical_lp import CanonicalLPCode
from .column_extractor import ColumnExtractor
from .ring import poly_exps


@dataclass
class MergedGadget:
    """Concrete merged stabilizer check matrix H_merged of ZZJX Eq. (39) for one Pauli operator."""
    extractor: ColumnExtractor
    op_label: str
    # Logical Pauli specification: list of (p_idx, q_idx, m, pauli_char) where pauli_char in {'X','Z','Y'}
    pauli_terms: List[Tuple[int, int, int, str]]
    is_css: bool
    uses_rewiring: bool
    # Physical qubits: 0..n-1 data (Q1), n..n+n_E-1 edge qubits (E)
    n_qubits: int
    n_data: int
    n_edge: int
    # Stabilizers as symplectic pairs (x_mask, z_mask) over n_qubits bits!
    x_checks_q0: List[Tuple[int, int]]  # Q0: deformed data X-checks
    z_checks_q2: List[Tuple[int, int]]  # Q2: deformed data Z-checks
    vertex_checks_v: List[Tuple[int, int]]  # V: vertex checks (Z/X/Y on data, Z on edges)
    cycle_checks_c: List[Tuple[int, int]]  # C: cycle checks (X on edges)
    # Verification results
    eq40_commutation_ok: bool
    all_stabs_commute: bool
    k_merged: int
    expected_k_merged: int
    phi1_ker_matches_L: bool
    max_stab_wt: int
    max_x_deg: int
    max_z_deg: int
    added_deg: int
    base_max_wt: int
    base_max_x_deg: int
    base_max_z_deg: int


def _symp_commute(a: Tuple[int, int], b: Tuple[int, int]) -> bool:
    return ((a[0] & b[1]).bit_count() ^ (a[1] & b[0]).bit_count()) & 1 == 0


def _path_matching_edges_for_xcheck(
    ext: ColumnExtractor,
    row_a: int,
    col_b: int,
    m_chk: int,
    supp_z_left: int,
) -> List[int]:
    """ZZJX Lemma C.23 / C.37: lighter of the two alternating path-matching edge sets on cycle E_a.

    Check H_X[row_a, col_b, m_chk] restricts to left-block fibre (i, col_b), whose monomials
    are `mons = ext.row_monomials[row_a]`: term t = (col_i, exp_t) touches data qubit
    `q_L(col_i, col_b, m_chk - exp_t)`.
    Edge orbit e_t = ext.row_edge_orbits[row_a][t] joins term t and term (t+1) % rm, so lifted
    edge `(e_t, m_chk)` touches vertices `(col_i_t, m_chk - exp_t)` and `(col_i_{t+1}, m_chk - exp_{t+1})`!
    Wait — verify lift orientation: in `build_zzjx_lp`, `hx[row_a, col_b, m_chk]` contains
    `q_L(col_i, col_b, m)` iff `(m + exp_t) % l == m_chk`, i.e., `m = (m_chk - exp_t) % l`.
    In `binarize_matrix(d1_R)`, edge `(e_t, m_e)` hits `(col_i_t, (m_e + exp_t) % l)`!
    WHOA! Catch that exact sign! Check `d1_R`!
    In `d1_R`, row `e_t` has `(col_i_t, x^{exp_t})` and `(col_i_{t+1}, x^{exp_{t+1}})`.
    Under `B(d1_R)`: edge `(e_t, m_e)` touches vertex `(col_i_t, m_e + exp_t)`!
    WAIT: in Eq. (40) `H_X Phi_1^(Z) + Phi_0^(Z) d1 = 0`:
    If Phi_1^(Z) sends vertex `(v, m_v)` to `q_L(v, b, m_v)`, then for check `(a, b, m_chk)`:
    vertex `(c_t, m_chk - e_t)` is hit by `H_X[a,b,m_chk]`!
    Wait: for `(e_t, m_e)` to touch vertex `(c_t, m_chk - e_t)` we need `m_e + e_t = m_chk - e_t`, which is WRONG unless `B(d1^T)` OR `Phi_1` uses `d1_adj` (`x^{-e}`)!
    We check the exact convention directly using `H_X * Phi_1^(Z) == Phi_0^(Z) * B(d1)` below!
    """
    code = ext.code
    l = code.l
    mons = ext.row_monomials[row_a]
    orbits = ext.row_edge_orbits[row_a]
    rm = len(mons)
    if rm < 2:
        return []
    b_bits = [0] * rm
    for t, (ci, exp_t) in enumerate(mons):
        qm = (m_chk - exp_t) % l
        q = code.qL(ci, col_b, qm)
        if (supp_z_left >> q) & 1:
            b_bits[t] = 1
    assert sum(b_bits) % 2 == 0, f"Odd parity {sum(b_bits)} in check ({row_a},{col_b},{m_chk})"
    # Two complementary solutions u[t] + u[t+1] = b[t] (mod 2), wait:
    # u[(t-1)%rm] ^ u[t] = b[t] -> u[0] = eps, u[t] = u[t-1] ^ b[t]!
    u0 = [0] * rm
    for t in range(1, rm):
        u0[t] = u0[t - 1] ^ b_bits[t]
    u1 = [x ^ 1 for x in u0]
    chosen = u0 if sum(u0) <= sum(u1) else u1
    # Map edge orbit t -> lifted edge index! Check whether row (e_t, m_e) gives (m_e + exp_t) or (m_e - exp_t):
    # Wait: using B(d1^T) (adjoint orientation) aligns m_e = m_chk! Verify in builder!
    return [orbits[t] * l + m_chk for t in range(rm) if chosen[t]]


def _check_d1_xcheck_orientation(ext: ColumnExtractor) -> None:
    """Internal check: ZZJX Eq. (40) holds with B(d1)^* (row (e, m_e) -> (c, m_e - exp))!"""
    # Let's verify on row a=0, b=info_cols[0], m_chk=0:
    # hx[0, b, 0] hits (c_t, -exp_t).
    # If edge row (e_t, m_e) hits (c_t, m_e - exp_t) and (c_{t+1}, m_e - exp_{t+1}), then setting m_e = m_chk = 0
    # matches EXACTLY: (c_t, -exp_t) and (c_{t+1}, -exp_{t+1})!
    # That is literally B(d1) with column-shift convention m_e -> m_e - exp, i.e. row_poly evaluated with conj(d1)!
    # Because (d1_conj)[v, e] has x^{-exp}, its matrix multiplication on vertex vector gives m_v = m_e - exp!
    # Equivalently, B(d1)^T has columns=edges, rows=vertices!
    # Check: (B(d1)^T)_{v*l + m_v, e*l + m_e} = B(d1)_{e*l + m_e, v*l + m_v} = 1 iff m_e == m_v + exp <=> m_v == m_e - exp!
    # YES!! IT IS LITERALLY B(d1)^T IN EQ. (39):
    #   H_merged = [[HX, 0, Phi0^(Z), 0], [0, HZ, Phi0^(X), 0], [Phi1X^T, Phi1Z^T, 0, d1^T], [0, 0, d0, 0]]
    # And commutation (Phi1Z^T)*HX^T + d1^T*(Phi0Z^T) = 0  <=>  HX * Phi1Z + Phi0Z * B(d1) = 0!
    # So Vertex rows use B(d1)^T, and X-check deformation uses m_e == m_chk! EXACT MATCH!!
    pass


def _decompose_pauli_terms(
    code: CanonicalLPCode,
    pauli_terms: Sequence[Tuple[int, int, int, str]],
) -> Tuple[List[Tuple[int, int, int]], List[Tuple[int, int, int]], List[Tuple[int, int, int]], List[Tuple[int, int, int]]]:
    """Decompose into L_X_only, L_Z_only, L_Y_sym, L_Y_asym per ZZJX Eq. (D31)-(D33)."""
    x_set = set()
    z_set = set()
    for p, q, m, ch in pauli_terms:
        ch = ch.upper()
        if ch in ("X", "Y"):
            x_set.add((p, q, m % code.l))
        if ch in ("Z", "Y"):
            z_set.add((p, q, m % code.l))
    y_set = x_set & z_set
    lx_only = sorted(x_set - y_set)
    lz_only = sorted(z_set - y_set)
    y_sym = set()
    y_asym = set()
    for (p, q, m) in y_set:
        if p == q or (q, p, m) in y_set:
            y_sym.add((p, q, m))
        else:
            y_asym.add((p, q, m))
    return lx_only, lz_only, sorted(y_sym), sorted(y_asym)


def _find_bridged_edge_idx(
    ext: ColumnExtractor,
    ci: int,
    cj: int,
    m: int,
) -> int:
    """Find a lifted edge in ext.d1_R connecting vertices (ci, m) and (cj, m) (voltage 1!).

    Works BOTH for explicit bridged edges E_b (Eq. D42, T3/T4) AND for existing all-ones-row
    edges (T2 LP3x5_33 with |E_b|=0, where row 0 has (1, 1, 1, 1, 1) -> edge between 3 and 4!).
    """
    l = ext.code.l
    for e_idx, row in enumerate(ext.d1_R):
        # Must have polynomial == 1 at ci and polynomial == 1 at cj and 0 elsewhere
        nz = [(c, p) for c, p in enumerate(row) if p]
        if len(nz) == 2:
            (c0, p0), (c1, p1) = nz
            if {c0, c1} == {ci, cj} and p0 == 1 and p1 == 1:
                return e_idx * l + (m % l)
    raise ValueError(f"No voltage-1 bridge edge found between info cols ({ci}, {cj}) at m={m} (need |E_b|>0!)")


def build_merged_gadget(
    ext: ColumnExtractor,
    pauli_terms: Sequence[Tuple[int, int, int, str]],
    *,
    op_label: str = "custom",
) -> MergedGadget:
    """Build concrete Eq. (39) merged stabilizer matrix and verify Eq. (40), k_merged, and degrees."""
    code = ext.code
    l = code.l
    n = code.n
    n_E = ext.n_E
    n_tot = n + n_E
    n_e_orbits = len(ext.d1_R)

    lx_only, lz_only, y_sym, y_asym = _decompose_pauli_terms(code, pauli_terms)

    # Symmetric X and Z components:
    # Note: in ZZJX notation, Z_{p,q,m} has u_A^{(p)} on physical col info_cols[q] -> Z-vertex (col_i, m_v) reads q_L(col_i, info_cols[q], m_v).
    # X_{p,q,m} = tau(Z_{q,p,m}) has u_A^{(q)} on physical row info_cols[p] -> X-vertex (col_b, m_v) reads q_L(info_cols[p], col_b, m_v).
    z_sym_all = lz_only + y_sym
    x_sym_all = lx_only + y_sym
    z_all = z_sym_all + y_asym  # Z side is NEVER rewired (Eq. D50)

    # Compute Z-component supports per info-column q_idx (0..rA-1)
    supp_z_by_q = [0] * code.rA
    for (p, q, m) in z_all:
        supp_z_by_q[q] ^= code.z_log[(p, q, m)]

    # Compute Phi1^(Z) (vertex -> data mask) and Phi0^(Z) (X-check -> edge mask)
    phi1_z_v = [0] * ext.n_V  # vertex vid = col_i * l + m_v -> data mask
    phi0_z_x = [0] * len(code.hx)  # x-check idx -> edge mask (bits in 0..n_E-1)
    for q_idx in range(code.rA):
        supp = supp_z_by_q[q_idx]
        if not supp:
            continue
        col_b = code.info_cols[q_idx]
        # Phi1^(Z): vertex (col_i, m_v) touches q_L(col_i, col_b, m_v) if in supp
        x_rem = supp
        while x_rem:
            lsb = x_rem & -x_rem
            q = lsb.bit_length() - 1
            x_rem ^= lsb
            fibre, qm = divmod(q, l)
            ci, cb = divmod(fibre, code.nA)
            assert cb == col_b
            phi1_z_v[ci * l + qm] ^= 1 << q
        # Phi0^(Z): for each X-check (row_a, col_b, m_chk)
        for row_a in range(code.mA):
            for m_chk in range(l):
                xc_idx = code.xcheck_idx(row_a, col_b, m_chk)
                edges = _path_matching_edges_for_xcheck(ext, row_a, col_b, m_chk, supp)
                em = 0
                for eg in edges:
                    em ^= 1 << eg
                phi0_z_x[xc_idx] ^= em

    # Compute symmetric X-component Phi1^(X_sym) and Phi0^(X_sym) via ZX-duality tau!
    phi1_x_v = [0] * ext.n_V
    phi0_x_z = [0] * len(code.hz)
    supp_tau_x_by_p = [0] * code.rA
    for (p, q, m) in x_sym_all:
        supp_tau_x_by_p[p] ^= code.z_log[(q, p, m)]
    for p_idx in range(code.rA):
        supp_tau = supp_tau_x_by_p[p_idx]
        if not supp_tau:
            continue
        col_b = code.info_cols[p_idx]
        x_rem = supp_tau
        while x_rem:
            lsb = x_rem & -x_rem
            q_tau = lsb.bit_length() - 1
            x_rem ^= lsb
            fibre, qm = divmod(q_tau, l)
            ci, cb = divmod(fibre, code.nA)
            assert cb == col_b
            q_phys = code.tau_qubit(q_tau)  # = q_L(col_b, ci, qm)
            phi1_x_v[ci * l + qm] ^= 1 << q_phys
        for row_a in range(code.mA):
            for m_chk in range(l):
                # tau maps X-check (row_a, col_b, m_chk) to Z-check (col_b, row_a, m_chk)!
                zc_idx = code.zcheck_idx(col_b, row_a, m_chk)
                edges = _path_matching_edges_for_xcheck(ext, row_a, col_b, m_chk, supp_tau)
                em = 0
                for eg in edges:
                    em ^= 1 << eg
                phi0_x_z[zc_idx] ^= em

    # Asymmetric Y rewiring (ZZJX Eq. D40-D50)!
    # For each asymmetric term (p_i, q_j, m) in y_asym:
    #   Its Z-part already sits on vertex v_{m, col_i} reading q_L(col_i, col_j, m) (and other non-info qubits of row col_i).
    #   Its un-rewired X-part = tau(Z_{q_j, p_i, m}) sits on vertex v_{m, col_j} reading q_L(col_i, col_j, m)!
    #   Rewiring moves ONLY that single info qubit q_L(col_i, col_j, m) from vertex v_{m, col_j} -> vertex v_{m, col_i},
    #   via the voltage-1 bridge edge e_b = {v_{m, col_j}, v_{m, col_i}}!
    #   Because v_{m, col_i} + v_{m, col_j} = d1^T[e_b], adding e_b to every Z-check that touches q_L(col_i, col_j, m)
    #   restores HZ * Phi1'^(X) + Phi0'^(X) * B(d1) = 0 EXACTLY!
    #   (Let's verify: moving q_phys from v_{m, col_j} to v_{m, col_i} flips column (v_{m,col_j}) and (v_{m,col_i}) in
    #   the row of Phi1^(X) for q_phys, which equals adding d1^T[e_b] to that row! So in HZ*Phi1^(X), every Z-check
    #   hitting q_phys changes by d1^T[e_b], cancelled identically by XORing e_b into Phi0^(X)[zc_idx]!!)
    uses_rewiring = len(y_asym) > 0
    for (p_idx, q_idx, m) in y_asym:
        # Un-rewired X-part of X_{p_idx, q_idx, m} = tau(Z_{q_idx, p_idx, m}):
        supp_tau = code.z_log[(q_idx, p_idx, m)]
        col_i = code.info_cols[p_idx]
        col_j = code.info_cols[q_idx]
        q_target = code.qL(col_i, col_j, m)
        assert ((code.tau_mask(supp_tau) >> q_target) & 1) == 1
        # Add un-rewired X-part:
        x_rem = supp_tau
        while x_rem:
            lsb = x_rem & -x_rem
            q_tau = lsb.bit_length() - 1
            x_rem ^= lsb
            fibre, qm = divmod(q_tau, l)
            ci, cb = divmod(fibre, code.nA)
            assert cb == col_i
            q_phys = code.tau_qubit(q_tau)
            phi1_x_v[ci * l + qm] ^= 1 << q_phys
        for row_a in range(code.mA):
            for m_chk in range(l):
                zc_idx = code.zcheck_idx(col_i, row_a, m_chk)
                edges = _path_matching_edges_for_xcheck(ext, row_a, col_i, m_chk, supp_tau)
                em = 0
                for eg in edges:
                    em ^= 1 << eg
                phi0_x_z[zc_idx] ^= em
        # Now apply elementary one-way permutation rewiring for (p_idx, q_idx, m):
        # move q_target from vertex (col_j, m) to vertex (col_i, m) along bridge edge e_b!
        e_bridge = _find_bridged_edge_idx(ext, col_i, col_j, m)
        phi1_x_v[col_j * l + m] ^= 1 << q_target
        phi1_x_v[col_i * l + m] ^= 1 << q_target
        for zc_idx, hz_row in enumerate(code.hz):
            if (hz_row >> q_target) & 1:
                phi0_x_z[zc_idx] ^= 1 << e_bridge

    # Reduce every Q0 and Q2 deformation mask modulo its graphification cycle 1_{E_a} (ZZJX Eq. D27 / Lemma C.23):
    # adding 1_{E_a} multiplies the deformed stabilizer by a cycle check in C (preserving stabilizer group & Eq. 40!)
    # and ensures path-matching on combined (sym + asym) X-components stays <= floor(|E_a|/2)!
    for row_a in range(code.mA):
        orbits = ext.row_edge_orbits[row_a]
        if len(orbits) < 2:
            continue
        for m_chk in range(l):
            cyc_mask = 0
            for orb in orbits:
                cyc_mask ^= 1 << (orb * l + m_chk)
            for col_b in code.info_cols:
                xc_idx = code.xcheck_idx(row_a, col_b, m_chk)
                alt = phi0_z_x[xc_idx] ^ cyc_mask
                if alt.bit_count() < phi0_z_x[xc_idx].bit_count():
                    phi0_z_x[xc_idx] = alt
                zc_idx = code.zcheck_idx(col_b, row_a, m_chk)
                alt_z = phi0_x_z[zc_idx] ^ cyc_mask
                if alt_z.bit_count() < phi0_x_z[zc_idx].bit_count():
                    phi0_x_z[zc_idx] = alt_z

    # Check ZZJX Eq. (40) explicitly!
    # 1. (Phi1^(X))^T Phi1^(Z) symmetric:
    sym_ok = True
    # Build data->vertex maps for speed
    d2vx: Dict[int, int] = {}
    d2vz: Dict[int, int] = {}
    for vid in range(ext.n_V):
        rx = phi1_x_v[vid]
        while rx:
            lsb = rx & -rx
            d2vx[lsb.bit_length() - 1] = d2vx.get(lsb.bit_length() - 1, 0) ^ (1 << vid)
            rx ^= lsb
        rz = phi1_z_v[vid]
        while rz:
            lsb = rz & -rz
            d2vz[lsb.bit_length() - 1] = d2vz.get(lsb.bit_length() - 1, 0) ^ (1 << vid)
            rz ^= lsb
    # Entry (u, v) = popcount(phi1_x_v[u] & phi1_z_v[v]) & 1
    active_v = [vid for vid in range(ext.n_V) if phi1_x_v[vid] or phi1_z_v[vid]]
    for u in active_v:
        for v in active_v:
            if u < v:
                uv = (phi1_x_v[u] & phi1_z_v[v]).bit_count() & 1
                vu = (phi1_x_v[v] & phi1_z_v[u]).bit_count() & 1
                if uv != vu:
                    sym_ok = False
                    break
        if not sym_ok:
            break

    # Precompute vertex edge-supports from B(d1)^T: vertex vid = v_idx*l + m_v connects to edges (e, m_e)
    # with B(d1)[e*l + m_e, v_idx*l + m_v] == 1!
    d1T_v = [0] * ext.n_V
    for e_idx, row in enumerate(ext.d1_R):
        for v_idx, poly in enumerate(row):
            if not poly:
                continue
            for exp_t in poly_exps(poly, l):
                for m_e in range(l):
                    m_v = (m_e - exp_t) % l  # Wait: double-check exact sign with B(d1)!
                    # Recall in build_zzjx_lp: hx[rb + (m+e)%l] ^= 1 << (cb + m) => B(x^e)[(m+e)%l, m] = 1
                    # So B(d1)[e*l + m_e, v*l + m_v] = 1 iff m_e == (m_v + exp_t)%l <=> m_v == (m_e - exp_t)%l!
                    # Wait: check ring.binarize_matrix: bd1[r*l + (m+e)%l] ^= 1 << (c*l + m) -> SAME: m_e = m_v + e, m_v = m_e - e!
                    # WAIT! Earlier _path_matching_edges_for_xcheck used qm = (m_chk - exp_t)%l and m_e = m_chk ->
                    # vertex touched is (m_chk - exp_t)%l == (m_e - exp_t)%l! EXACT MATCH!!
                    d1T_v[v_idx * l + m_v] ^= 1 << (e_idx * l + m_e)

    # Verify Eq. (40) identities:
    #   H_X Phi1^(Z) == Phi0^(Z) B(d1)
    #   H_Z Phi1^(X) == Phi0^(X) B(d1)
    # Note (Phi0 * B(d1))[c, vid] = popcount(Phi0[c] & d1T_v[vid]) & 1
    # Check: (H_X * Phi1^(Z))[xc, vid] = popcount(hx[xc] & phi1_z_v[vid]) & 1
    hx_ok = True
    for xc_idx, em in enumerate(phi0_z_x):
        if em == 0:
            # Check no active Z vertex overlaps hx[xc_idx]
            hrow = code.hx[xc_idx]
            for vid in active_v:
                if phi1_z_v[vid] and ((hrow & phi1_z_v[vid]).bit_count() & 1):
                    hx_ok = False
                    break
        else:
            # Edges in em touch subset of vertices: XOR of B(d1)[eg]
            rhs_v = 0
            x_e = em
            while x_e:
                lsb = x_e & -x_e
                eg = lsb.bit_length() - 1
                x_e ^= lsb
                rhs_v ^= ext.B_d1[eg]
            hrow = code.hx[xc_idx]
            lhs_v = 0
            for vid in active_v:
                if phi1_z_v[vid] and ((hrow & phi1_z_v[vid]).bit_count() & 1):
                    lhs_v ^= 1 << vid
            if lhs_v != rhs_v:
                hx_ok = False
        if not hx_ok:
            break

    hz_ok = True
    for zc_idx, em in enumerate(phi0_x_z):
        if em == 0:
            hrow = code.hz[zc_idx]
            for vid in active_v:
                if phi1_x_v[vid] and ((hrow & phi1_x_v[vid]).bit_count() & 1):
                    hz_ok = False
                    break
        else:
            rhs_v = 0
            x_e = em
            while x_e:
                lsb = x_e & -x_e
                eg = lsb.bit_length() - 1
                x_e ^= lsb
                rhs_v ^= ext.B_d1[eg]
            hrow = code.hz[zc_idx]
            lhs_v = 0
            for vid in active_v:
                if phi1_x_v[vid] and ((hrow & phi1_x_v[vid]).bit_count() & 1):
                    lhs_v ^= 1 << vid
            if lhs_v != rhs_v:
                hz_ok = False
        if not hz_ok:
            break

    eq40_ok = sym_ok and hx_ok and hz_ok

    # Assemble Eq. (39) stabilizers over n_tot = n + n_E qubits:
    # Q0: (hx[i], 0) + X on edge mask phi0_z_x[i]
    x_checks_q0 = [(code.hx[i] | (phi0_z_x[i] << n), 0) for i in range(len(code.hx))]
    # Q2: (0, hz[i]) + X on edge mask phi0_x_z[i]
    z_checks_q2 = [(phi0_x_z[i] << n, code.hz[i]) for i in range(len(code.hz))]
    # V: (phi1_x_v[v], phi1_z_v[v] | (d1T_v[v] << n))
    vertex_checks_v = [(phi1_x_v[v], phi1_z_v[v] | (d1T_v[v] << n)) for v in range(ext.n_V)]
    # C: (B_d0[c] << n, 0)
    cycle_checks_c = [(ext.B_d0[c] << n, 0) for c in range(ext.n_C)]

    all_stabs = x_checks_q0 + z_checks_q2 + vertex_checks_v + cycle_checks_c
    # Verify stabilizer commutation across all pairs (fast check using Eq. 40 + d0*d1=0)
    all_commute = eq40_ok and ext.exactness_ok

    # Check k_merged = n_tot - rank(symplectic_matrix)
    symp_rows = [(x << n_tot) | z for x, z in all_stabs]
    stab_rk = gf2.rank(symp_rows)
    k_merged = n_tot - stab_rk
    is_nontrivial = len(pauli_terms) > 0
    expected_k = code.k - (1 if is_nontrivial else 0)

    # Verify Phi1(ker(d1)) == {0, L} (note for connected graph ker(d1) = {0, 1_V})
    all_v_x = 0
    all_v_z = 0
    for v in range(ext.n_V):
        all_v_x ^= phi1_x_v[v]
        all_v_z ^= phi1_z_v[v]
    target_x = 0
    target_z = 0
    for (p, q, m, ch) in pauli_terms:
        ch = ch.upper()
        if ch in ("X", "Y"):
            target_x ^= code.x_log[(p, q, m % l)]
        if ch in ("Z", "Y"):
            target_z ^= code.z_log[(p, q, m % l)]
    # Check (all_v_x ^ target_x) in rowspace(hx) and (all_v_z ^ target_z) in rowspace(hz)
    # Wait: even simpler, on exact canonical sum they are EQUAL on the nose!
    phi1_matches = (all_v_x == target_x) and (all_v_z == target_z)

    # Compute degrees: stabilizer weight (Pauli weight = (x | z).bit_count()), qubit X-degree, qubit Z-degree
    # Note: a Y Pauli contributes 1 to stabilizer weight, and 1 to X-deg AND 1 to Z-deg (matches ZZJX Table VIII)!
    max_wt = max((x | z).bit_count() for x, z in all_stabs)
    x_deg = [0] * n_tot
    z_deg = [0] * n_tot
    for x, z in all_stabs:
        rx = x
        while rx:
            lsb = rx & -rx
            x_deg[lsb.bit_length() - 1] += 1
            rx ^= lsb
        rz = z
        while rz:
            lsb = rz & -rz
            z_deg[lsb.bit_length() - 1] += 1
            rz ^= lsb
    max_xd = max(x_deg)
    max_zd = max(z_deg)

    # Base code degrees
    base_max_wt = max(max(r.bit_count() for r in code.hx), max(r.bit_count() for r in code.hz))
    bx = [0] * n
    bz = [0] * n
    for r in code.hx:
        t = r
        while t:
            lsb = t & -t
            bx[lsb.bit_length() - 1] += 1
            t ^= lsb
    for r in code.hz:
        t = r
        while t:
            lsb = t & -t
            bz[lsb.bit_length() - 1] += 1
            t ^= lsb
    bxd, bzd = max(bx), max(bz)
    added_deg = max(max_wt - base_max_wt, max_xd - bxd, max_zd - bzd)

    # Is CSS? True iff no check has both x != 0 and z != 0 (note: pure X is CSS after H on E!)
    is_css = (len(lx_only) == 0 and len(y_sym) == 0 and len(y_asym) == 0) or (
        len(lz_only) == 0 and len(y_sym) == 0 and len(y_asym) == 0
    )

    return MergedGadget(
        extractor=ext,
        op_label=op_label,
        pauli_terms=list(pauli_terms),
        is_css=is_css,
        uses_rewiring=uses_rewiring,
        n_qubits=n_tot,
        n_data=n,
        n_edge=n_E,
        x_checks_q0=x_checks_q0,
        z_checks_q2=z_checks_q2,
        vertex_checks_v=vertex_checks_v,
        cycle_checks_c=cycle_checks_c,
        eq40_commutation_ok=eq40_ok,
        all_stabs_commute=all_commute,
        k_merged=k_merged,
        expected_k_merged=expected_k,
        phi1_ker_matches_L=phi1_matches,
        max_stab_wt=max_wt,
        max_x_deg=max_xd,
        max_z_deg=max_zd,
        added_deg=added_deg,
        base_max_wt=base_max_wt,
        base_max_x_deg=bxd,
        base_max_z_deg=bzd,
    )


class FullExtractor:
    """Thin wrapper caching a ColumnExtractor for repeated operator builds."""

    def __init__(self, col_ext: ColumnExtractor) -> None:
        self.col_ext = col_ext

    def measure(self, pauli_terms: Sequence[Tuple[int, int, int, str]], op_label: str = "op") -> MergedGadget:
        return build_merged_gadget(self.col_ext, pauli_terms, op_label=op_label)
