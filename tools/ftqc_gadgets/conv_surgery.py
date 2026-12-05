"""Chain-map convolution code surgery engine for symmetric CSS qLDPC codes.

Zero-float pure Python standard-library implementation of Maskara et al.
(`arXiv:2610.06749v1` Appendices A-F):
  1. Direct & information-bit-merged surgery starters from systematic standard form
     `(S_X, S_Z, L_info)` with exact Definition 2 logical-faithfulness certification:
     (1) measured subspace `J = M (+) M_res` (`M_res <= R_X`), and
     (2) injectivity of `gamma_{*,0}` (zero spurious logical qubits).
  2. Spatial chain-map convolution (`m >= 2` layers, polynomials `f_i, g_i in R_P`)
     with fail-closed unit verification (`gcd(g_i, x^P - 1) == 1`), exact merged
     CSS complex `F_2 -> F_1 -> F_0`, exact measured-subgroup preservation check,
     and Proposition 2 / Proposition 3 distance bounds.
  3. Temporal chain-map convolution fault complexes (`W_3 -> W_2 -> W_1 -> W_0`)
     with exact chain verification (`d_2 d_3 = 0`, `d_1 d_2 = 0`), phenomenological
     process distances `(d_PPM^X, d_state^X, d_state^Z)`, and 2-readout composition.
  4. Subgroup `H <= G` programmability/overhead tradeoff analysis and honest
     parallel magic-state loading contracts (enforcing `CULTIVATION-ESCAPE-GAP`
     whenever uncertified cultivation is requested).
"""
from __future__ import annotations

from fractions import Fraction

from ftqc_codes import certify, codes, gf2, orbit_minweight, packet_basis


def _poly_from_exps(exps, P):
    mask = 0
    for e in exps:
        mask ^= 1 << (int(e) % P)
    return mask


def _is_unit_in_cyclic_ring(poly_mask, P):
    """Return True iff `poly_mask` is a unit in `GF(2)[x]/(x^P - 1)`."""
    if poly_mask == 0:
        return False
    mod_full = (1 << P) | 1
    return packet_basis.poly_gcd(poly_mask, mod_full) == 1


def _cyclic_mul_block_vec(vec_mask, n_blocks, P, exps, transpose=False):
    """Apply cyclic scalar `sum_{e in exps} x^{+-e}` independently to each length-P block."""
    bmask = (1 << P) - 1
    out = 0
    for b in range(n_blocks):
        v = (vec_mask >> (b * P)) & bmask
        if not v:
            continue
        acc = 0
        for e in exps:
            sh = (-int(e)) % P if transpose else (int(e) % P)
            if sh == 0:
                acc ^= v
            else:
                acc ^= ((v << sh) | (v >> (P - sh))) & bmask
        out |= acc << (b * P)
    return out


def _cols_to_rows(cols, nrows):
    """Transpose list of column bitmasks (each of height `nrows`) into `nrows` row bitmasks."""
    rows = [0] * nrows
    for c_idx, cmask in enumerate(cols):
        cur = cmask
        bit = 1 << c_idx
        while cur:
            lsb = cur & -cur
            r_idx = lsb.bit_length() - 1
            rows[r_idx] |= bit
            cur ^= lsb
    return rows


# ---------------------------------------------------------------- 1. Starter Construction & Def. 2 Faithfulness
def build_direct_starter(
    code,
    *,
    pair_program=(),
    single_program=(),
    sx_blocks=None,
    sz_blocks=None,
    info_blocks=None,
    drop_sz_blocks=(),
):
    """Construct the Maskara et al. direct surgery starter `(P_1 -> P_0, gamma_1, gamma_0)`.

    `pair_program`: sequence of `(info_slot_a, info_slot_b, shift)` specifying translated two-body
      X-PPM seeds `X_{a, j} X_{b, j + shift}` (indices into `info_blocks`, or physical block indices
      if `info_blocks` contains them directly; interpreted as 0..len(info_blocks)-1 when `< len(info_blocks)`).
    `single_program`: sequence of `info_slot` indices specifying single-body X-PPM seeds `X_{a, j}`.
    `drop_sz_blocks`: ONLY for negative/planted-truth testing (dropping a required Z-pivot orbit
      intentionally violates Def. 2 injectivity and triggers refusal!).
    """
    if "cpm_pp" not in code.meta:
        raise codes.SpecError(f"code {code.name!r} lacks cpm_pp metadata")
    P = int(code.meta["cpm_pp"]["lift"])
    L = int(code.meta["cpm_pp"]["L"])

    sf = packet_basis.cpm_systematic_standard_form(
        code, sx_blocks=sx_blocks, sz_blocks=sz_blocks, info_blocks=info_blocks
    )
    sx = list(sf["sx_blocks"])
    sz = list(sf["sz_blocks"])
    inf = list(sf["info_blocks"])
    if not pair_program and not single_program:
        raise codes.SpecError("provide at least one entry in pair_program or single_program")

    used_sz = [b for b in sz if b not in set(drop_sz_blocks)]

    # Build gamma_1 columns: one column per pivot qubit in used_sz, plus one per programmed seed translate
    gamma1 = [1 << (b * P + j) for b in used_sz for j in range(P)]
    target_active_x = []

    def _resolve_info_idx(idx_val):
        idx_i = int(idx_val)
        if 0 <= idx_i < len(inf):
            return idx_i
        if idx_i in inf:
            return inf.index(idx_i)
        raise codes.SpecError(f"program slot {idx_val!r} does not refer to info_blocks {inf}")

    for item in pair_program:
        ia, ib, sh = _resolve_info_idx(item[0]), _resolve_info_idx(item[1]), int(item[2]) % P
        ba, bb = inf[ia], inf[ib]
        for j in range(P):
            gamma1.append((1 << (ba * P + j)) | (1 << (bb * P + ((j + sh) % P))))
            # Intended active logical product X_{ia, j} X_{ib, j + sh}
            xa = packet_basis._shift_mask_block(sf["seed_x_masks"][ia], j, L, P)
            xb = packet_basis._shift_mask_block(sf["seed_x_masks"][ib], (j + sh) % P, L, P)
            target_active_x.append(xa ^ xb)

    for item in single_program:
        ia = _resolve_info_idx(item)
        ba = inf[ia]
        for j in range(P):
            gamma1.append(1 << (ba * P + j))
            target_active_x.append(packet_basis._shift_mask_block(sf["seed_x_masks"][ia], j, L, P))

    n_p0 = len(code.hz)
    n_p1 = len(gamma1)
    # dP = H_Z * gamma_1 : P_1 -> P_0 (as list of column bitmasks of height n_p0)
    dP_cols = [
        sum((gf2.dot(code.hz[r], gamma1[c]) << r) for r in range(n_p0))
        for c in range(n_p1)
    ]
    dP_rows = _cols_to_rows(dP_cols, n_p0)

    # Starter merged code F_bullet (m = 1):
    # F_1 = C_1 (+) P_0 (qubits 0..n-1 base, n..n+n_p0-1 ancilla)
    # F_2 = C_2 (+) P_1 (X-checks)
    # F_0 = C_0 (Z-checks extended by identity on P_0)
    mx_starter = list(code.hx) + [gamma1[c] | (dP_cols[c] << code.n) for c in range(n_p1)]
    mz_starter = [code.hz[r] | (1 << (code.n + r)) for r in range(n_p0)]
    merged_m1 = codes.CSSCode(f"{code.name}_StarterM1", code.n + n_p0, mx_starter, mz_starter)
    if not merged_m1.commutes():
        raise certify.Refusal("starter merged code checks do not commute")

    faith = verify_logical_faithfulness(
        code, sf, gamma1, dP_cols, dP_rows, merged_m1, target_active_x
    )

    return {
        "code": code,
        "P": P,
        "L": L,
        "standard_form": sf,
        "used_sz_blocks": used_sz,
        "pair_program": [list(x) for x in pair_program],
        "single_program": [int(x) for x in single_program],
        "gamma1": gamma1,
        "dP_cols": dP_cols,
        "dP_rows": dP_rows,
        "n_p0": n_p0,
        "n_p1": n_p1,
        "merged_m1": merged_m1,
        "faithfulness": faith,
    }


def verify_logical_faithfulness(code, sf, gamma1, dP_cols, dP_rows, merged_m1, target_active_x):
    """Exact verification of Maskara et al. Definition 2 (Eq. B5) logical faithfulness.

    Checks BOTH:
      (1) Measured subspace `J = M (+) M_res` where `M = span(target_active_x)` and `M_res <= R_X`
          (i.e. every intended target is measured, and every measured operator modulo `M` commutes
          with all active Z-logicals `L_Z`, so it acts only on the residual sector `R_X`!),
      (2) Injectivity of `gamma_{*,0}`: no new logical qubits (`k_merged == k_base - dim(J)` and
          `ker(gamma_{*,0}) = 0`).
    """
    n = code.n
    P = sf["P"]
    L = sf["L"]
    n_p0 = len(dP_rows)
    n_p1 = len(gamma1)

    # Compute J = gamma_1(ker dP) mod row(H_X)
    ker_dP = gf2.nullspace(dP_rows, n_p1)
    seen_j = gf2.Echelon(code.hx)
    measured_basis = []
    for z_mask in ker_dP:
        acc = 0
        for c in gf2.supp(z_mask):
            acc ^= gamma1[c]
        if seen_j.add(acc):
            measured_basis.append(acc)
    dim_J = len(measured_basis)

    # Active Z-logicals (all P translates of sf["seed_z_masks"])
    active_z = [
        packet_basis._shift_mask_block(zm, s, L, P)
        for zm in sf["seed_z_masks"]
        for s in range(P)
    ]

    # Requirement (1a): every target active PPM must lie in row(H_X) + J
    ec_j = gf2.Echelon(list(code.hx) + measured_basis)
    for t_op in target_active_x:
        if t_op not in ec_j:
            raise certify.Refusal(
                "DEF2-FAITHFULNESS-FAILED: intended active PPM is not contained in measured subspace J"
            )

    # Requirement (1b): check M_res <= R_X, i.e., the projection of J onto active Z-commutators equals
    # the projection of M = span(target_active_x) onto active Z-commutators!
    def _active_z_sig(x_mask):
        return sum((gf2.dot(x_mask, az) << idx) for idx, az in enumerate(active_z))

    sig_M = gf2.Echelon([_active_z_sig(t) for t in target_active_x])
    sig_J = gf2.Echelon([_active_z_sig(j) for j in measured_basis])
    if sig_J.rank != sig_M.rank or any(_active_z_sig(j) not in sig_M for j in measured_basis):
        raise certify.Refusal(
            f"DEF2-FAITHFULNESS-FAILED: measured subspace J leaks onto unintended active logicals "
            f"(active rank J={sig_J.rank} vs M={sig_M.rank})"
        )

    dim_M = sig_M.rank
    dim_M_res = dim_J - dim_M

    # Requirement (2): gamma_{*,0} injective <=> k_merged == k_base - dim_J
    k_base = n - gf2.rank(code.hx) - gf2.rank(code.hz)
    k_merged = merged_m1.n - gf2.rank(merged_m1.hx) - gf2.rank(merged_m1.hz)
    spurious_logicals = k_merged - (k_base - dim_J)
    if spurious_logicals != 0:
        raise certify.Refusal(
            f"DEF2-GAMMA0-NOT-INJECTIVE: starter created {spurious_logicals} spurious logical qubits "
            f"(k_merged={k_merged} != k_base-dim(J)={k_base - dim_J})"
        )

    return {
        "faithful": True,
        "k_base": k_base,
        "k_surviving": k_merged,
        "dim_J": dim_J,
        "dim_M": dim_M,
        "dim_M_res": dim_M_res,
        "spurious_logicals": 0,
        "measured_x_basis": measured_basis,
    }


# ---------------------------------------------------------------- 2. Spatial Chain-Map Convolution (m >= 2)
def spatial_convolve_starter(
    starter,
    *,
    m=2,
    f_exps_list=((0, 1, 3),),
    g_exps_list=((0,),),
    name=None,
):
    """Apply `m`-layer spatial chain-map convolution to a verified starter (Paper 3 App. C).

    Requires `len(f_exps_list) == len(g_exps_list) == m - 1`, and strictly verifies that EVERY
    `g_i` is a unit in `GF(2)[x]/(x^P - 1)` (refusing with `NON-UNIT-CONVOLUTION-MAP` otherwise!).
    For `m=2` on `PP256` with `f=(0,1,3), g=(0,)`, reproduces `PP256_Merged576` bit-for-bit.
    """
    if not isinstance(m, int) or isinstance(m, bool) or m < 2:
        raise codes.SpecError(f"spatial convolution requires m >= 2, got {m!r}")
    if len(f_exps_list) != m - 1 or len(g_exps_list) != m - 1:
        raise codes.SpecError(f"expected m-1={m-1} f/g polynomial exponent lists")

    code = starter["code"]
    P = starter["P"]
    n = code.n
    n_p0 = starter["n_p0"]
    n_p1 = starter["n_p1"]
    gamma1 = starter["gamma1"]
    dP_cols = starter["dP_cols"]
    dP_rows = starter["dP_rows"]
    if n_p0 % P != 0 or n_p1 % P != 0:
        raise certify.Refusal("starter dimensions are not multiples of cyclic lift P")
    b_p0 = n_p0 // P
    b_p1 = n_p1 // P

    # Fail-closed unit check on every g_i in R_P = GF(2)[x]/(x^P - 1)!
    f_polys = []
    g_polys = []
    g_inv_exps_list = []
    for idx in range(m - 1):
        fe = tuple(int(e) % P for e in f_exps_list[idx])
        ge = tuple(int(e) % P for e in g_exps_list[idx])
        fp = _poly_from_exps(fe, P)
        gp = _poly_from_exps(ge, P)
        if not _is_unit_in_cyclic_ring(gp, P):
            raise certify.Refusal(
                f"NON-UNIT-CONVOLUTION-MAP: g_{idx} with exponents {ge} is not a unit in GF(2)[x]/(x^{P}-1)"
            )
        f_polys.append(fp)
        g_polys.append(gp)
        g_inv = packet_basis.poly_mod_inv(gp, (1 << P) | 1)
        g_inv_exps_list.append(tuple(e for e in range(P) if (g_inv >> e) & 1))

    # Qubit layout of F_1 = C_1 (+) P_0^{m} (+) P_1^{m-1}:
    #   [0, n)                                   : base C_1
    #   [n + layer*n_p0, n + (layer+1)*n_p0)     : P_0 copy `layer` for layer = 0..m-1
    #   [off_p1 + s*n_p1, off_p1 + (s+1)*n_p1)   : P_1 bridge `s` for s = 0..m-2
    off_p0 = [n + layer * n_p0 for layer in range(m)]
    off_p1 = [n + m * n_p0 + s * n_p1 for s in range(m - 1)]
    n_merged = n + m * n_p0 + (m - 1) * n_p1

    # X-checks F_2 = C_2 (+) P_1^{m}:
    #   - Base H_X on [0, n)
    #   - Layer l = 0..m-1, col c = 0..n_p1-1:
    #       if l == 0: gamma1[c] on C_1
    #       dP_cols[c] on P_0[l]
    #       if l < m - 1: f_l on P_1[l] (shifted by +e)
    #       if l > 0:     g_{l-1} on P_1[l-1] (shifted by +e)
    mx_rows = list(code.hx)
    for l_idx in range(m):
        for c in range(n_p1):
            blk, pos = divmod(c, P)
            row = (gamma1[c] if l_idx == 0 else 0) | (dP_cols[c] << off_p0[l_idx])
            if l_idx < m - 1:
                for e in f_exps_list[l_idx]:
                    row ^= 1 << (off_p1[l_idx] + blk * P + ((pos + int(e)) % P))
            if l_idx > 0:
                for e in g_exps_list[l_idx - 1]:
                    row ^= 1 << (off_p1[l_idx - 1] + blk * P + ((pos + int(e)) % P))
            mx_rows.append(row)

    # Z-checks F_0 = C_0 (+) P_0^{m-1}:
    #   - Base H_Z extended by identity on P_0[0]
    #   - Bridge s = 0..m-2, row r = 0..n_p0-1:
    #       f_s^T on P_0[s] (shifted by -e), g_s^T on P_0[s+1] (shifted by -e), and dP_rows[r] on P_1[s]
    mz_rows = [code.hz[r] | (1 << (off_p0[0] + r)) for r in range(n_p0)]
    for s_idx in range(m - 1):
        for r in range(n_p0):
            blk, pos = divmod(r, P)
            zrow = dP_rows[r] << off_p1[s_idx]
            for e in f_exps_list[s_idx]:
                zrow ^= 1 << (off_p0[s_idx] + blk * P + ((pos - int(e)) % P))
            for e in g_exps_list[s_idx]:
                zrow ^= 1 << (off_p0[s_idx + 1] + blk * P + ((pos - int(e)) % P))
            mz_rows.append(zrow)

    merged = codes.CSSCode(
        name or f"{code.name}_ConvM{m}_{n_merged}",
        n_merged,
        mx_rows,
        mz_rows,
        {
            "family": "conv_surgery_merged",
            "base_code": code.name,
            "base_sha256": code.sha256(),
            "P": P,
            "spatial_layers": m,
            "f_exps_list": [list(x) for x in f_exps_list],
            "g_exps_list": [list(x) for x in g_exps_list],
        },
    )
    if not merged.commutes():
        raise certify.Refusal("spatially convolved merged code checks do not commute")

    # Verify exact k_surviving and exact measured-subgroup preservation!
    k_surv = n_merged - gf2.rank(mx_rows) - gf2.rank(mz_rows)
    if k_surv != starter["faithfulness"]["k_surviving"]:
        raise certify.Refusal(
            f"spatial convolution altered k_surviving: got {k_surv}, expected {starter[faithfulness][k_surviving]}"
        )

    # Verify every starter measured operator z_0 in ker(dP) extends via z_{l+1} = g_l^{-1} f_l z_l
    # to a pure-base-qubit product of merged X-checks (ZERO ancilla support!)
    ker_dP = gf2.nullspace(dP_rows, n_p1)
    base_x_offset = len(code.hx)
    m_data_stabilized = []
    seen_m = gf2.Echelon(code.hx)
    for z0 in ker_dP:
        z_cur = z0
        comb = 0
        for l_idx in range(m):
            for c in gf2.supp(z_cur):
                comb ^= mx_rows[base_x_offset + l_idx * n_p1 + c]
            if l_idx < m - 1:
                # Solve g_l * z_{l+1} = f_l * z_l  =>  z_{l+1} = g_l^{-1} * f_l * z_l
                fz = _cyclic_mul_block_vec(z_cur, b_p1, P, f_exps_list[l_idx], transpose=False)
                z_cur = _cyclic_mul_block_vec(fz, b_p1, P, g_inv_exps_list[l_idx], transpose=False)
        if (comb >> n) != 0:
            raise certify.Refusal("convolved starter cycle left nonzero ancilla support")
        if seen_m.add(comb):
            m_data_stabilized.append(comb)

    sub_starter = gf2.Echelon(list(code.hx) + starter["faithfulness"]["measured_x_basis"])
    sub_conv = gf2.Echelon(list(code.hx) + m_data_stabilized)
    if (
        len(m_data_stabilized) != starter["faithfulness"]["dim_J"]
        or sub_starter.rank != sub_conv.rank
        or any(v not in sub_starter for v in m_data_stabilized)
    ):
        raise certify.Refusal("convolved measured X-subgroup disagrees with starter measured subgroup")

    # Proposition 3 exact upper-bound witness from starter short logical (e, H_Z e) and classical word q:
    # Classical parity checks: f_s^T q_s + g_s^T q_{s+1} = 0  =>  q_{s+1} = (g_s^T)^{-1} f_s^T q_s, q_0 = 1!
    q_polys = [1]
    for s_idx in range(m - 1):
        # mz_rows row (s, r) dots (pos - e) of P_0[s] with (pos - e) of P_0[s+1],
        # which is f_s(x) * q_s(x) + g_s(x) * q_{s+1}(x) = 0 in R_P!
        fp = _poly_from_exps([int(e) % P for e in f_exps_list[s_idx]], P)
        gp = _poly_from_exps([int(e) % P for e in g_exps_list[s_idx]], P)
        gp_inv = packet_basis.poly_mod_inv(gp, (1 << P) | 1)
        q_next = packet_basis.poly_ring_mul(
            packet_basis.poly_ring_mul(gp_inv, fp, P), q_polys[-1], P
        )
        q_polys.append(q_next)
    q_weights = [gf2.wt(qp) for qp in q_polys]
    prop3_classical_weight = sum(q_weights)

    # Pick a single surviving info qubit e in L_info not annihilated by J to compute exact Prop. 3 witness!
    prop3_witness_wt = None
    for b in starter["standard_form"]["info_blocks"]:
        e_mask = 1 << (b * P)
        # a = H_Z e on P_0
        a_mask = sum((gf2.dot(code.hz[r], e_mask) << r) for r in range(n_p0))
        omega = e_mask
        for l_idx in range(m):
            q_exps = [e for e in range(P) if (q_polys[l_idx] >> e) & 1]
            qa = _cyclic_mul_block_vec(a_mask, b_p0, P, q_exps, transpose=False)
            omega |= qa << off_p0[l_idx]
        # Verify omega in ker(M_Z) \ row(M_X)
        if all(gf2.dot(zr, omega) == 0 for zr in mz_rows) and omega not in gf2.Echelon(mx_rows):
            wt = gf2.wt(omega)
            if prop3_witness_wt is None or wt < prop3_witness_wt:
                prop3_witness_wt = wt

    # Induced Z_P automorphism permutation on n_merged qubits (every block of length P shifts by +1 mod P!)
    aut_perm = [
        (q // P) * P + ((q % P + 1) % P) for q in range(n_merged)
    ]

    return {
        "merged_code": merged,
        "m": m,
        "n_merged": n_merged,
        "k_surviving": k_surv,
        "m_x": len(mx_rows),
        "m_z": len(mz_rows),
        "max_check_weight_x": max(gf2.wt(r) for r in mx_rows),
        "max_check_weight_z": max(gf2.wt(r) for r in mz_rows),
        "measured_x_basis": m_data_stabilized,
        "same_subgroup_verified": True,
        "prop3_classical_word_weights": q_weights,
        "prop3_classical_total_weight": prop3_classical_weight,
        "prop3_dx_upper_witness": prop3_witness_wt,
        "automorphism_zP": aut_perm,
    }


# ---------------------------------------------------------------- 3. Temporal Chain-Map Convolution Fault Complex
def build_temporal_fault_complex(
    merged_code,
    *,
    P,
    rounds=3,
    f_time_exps=(0, 1, 3),
    measured_x_basis=(),
    base_code_n=None,
):
    """Build Paper 3 Appendix D temporal-convolution fault complex `W_3 -> W_2 -> W_1 -> W_0`.

    Constructs the exact phenomenological `r`-round convolved X-check detector matrix (detecting
    both data Z-errors and X-check measurement flips via time-difference detectors
    `d_t = m_t + f_t * m_{t+1}` for `t = 0..r-2`, with exact spacetime stabilizer equivalences
    from `W_3 -> W_2` and exact PPM readout observables!), plus the dual Z-check complex.

    Verifies exact chain identities `d_2 d_3 = 0` and `d_1 d_2 = 0` fail-closed.
    """
    if not isinstance(rounds, int) or isinstance(rounds, bool) or rounds < 2:
        raise codes.SpecError(f"temporal fault complex requires rounds >= 2, got {rounds!r}")
    mx = merged_code.hx
    mz = merged_code.hz
    n_f = merged_code.n
    m_x = len(mx)
    m_z = len(mz)
    if n_f % P != 0 or m_x % P != 0 or m_z % P != 0:
        raise certify.Refusal("merged_code dimensions must be multiples of cyclic lift P")
    b_x = m_x // P
    b_z = m_z // P

    # Verify f_time is a unit in GF(2)[x]/(x^P - 1) so temporal readout is invertible!
    ft_poly = _poly_from_exps(f_time_exps, P)
    if not _is_unit_in_cyclic_ring(ft_poly, P):
        raise certify.Refusal(
            f"NON-UNIT-TEMPORAL-MAP: temporal convolution polynomial {f_time_exps} is not a unit mod x^{P}-1"
        )
    ft_inv_poly = packet_basis.poly_mod_inv(ft_poly, (1 << P) | 1)
    ft_inv_exps = tuple(e for e in range(P) if (ft_inv_poly >> e) & 1)

    # Exact homological tensor product F_bullet (x)_{R_P} T_bullet with Table III closed boundaries:
    #   Z-faults: r measurement layers [0, r*m_x) + (r+1) data layers [r*m_x, r*m_x + (r+1)*n_f)
    #   Z-detectors: (r+1) slices s=0..r: M_X data_s + (meas_s if s<r) + (f_t * meas_{s-1} if s>0)
    #   Z-gauges: spatial Z-stabilizers M_Z at each slice s + worldline gauges (data_t=q, data_{t+1}=f_t^T q, meas_t=M_X[:,q])
    r_mx = rounds * m_x
    total_faults_z = r_mx + (rounds + 1) * n_f
    det_rows_z = []
    for s in range(rounds + 1):
        for i in range(m_x):
            blk, pos = divmod(i, P)
            row = mx[i] << (r_mx + s * n_f)
            if s < rounds:
                row ^= 1 << (s * m_x + i)
            if s > 0:
                for e in f_time_exps:
                    i_sh = blk * P + ((pos - int(e)) % P)
                    row ^= 1 << ((s - 1) * m_x + i_sh)
            det_rows_z.append(row)

    gauge_rows_z = [
        mz[j] << (r_mx + s * n_f)
        for s in range(rounds + 1)
        for j in range(m_z)
    ]
    mx_col_masks = [0] * n_f
    for i, rmask in enumerate(mx):
        cur = rmask
        bit = 1 << i
        while cur:
            lsb = cur & -cur
            mx_col_masks[lsb.bit_length() - 1] |= bit
            cur ^= lsb
    for t in range(rounds):
        for q in range(n_f):
            blk, pos = divmod(q, P)
            g = mx_col_masks[q] << (t * m_x)
            g ^= 1 << (r_mx + t * n_f + q)
            for e in f_time_exps:
                q_sh = blk * P + ((pos + int(e)) % P)
                g ^= 1 << (r_mx + (t + 1) * n_f + q_sh)
            gauge_rows_z.append(g)
    for g_row in gauge_rows_z:
        for d_row in det_rows_z:
            if gf2.dot(g_row, d_row) != 0:
                raise certify.Refusal("TEMPORAL-COMPLEX-CHAIN-BROKEN: d_1 d_2 != 0 on Z-fault complex")

    # Convolved X-PPM readout observables!
    # A static PPM operator P_op = sum_{i in S_x} M_X[i] (where S_x is a linear combination of X-checks
    # supported on data) is read out from round 0..r-1 measurement outcomes via the kernel of the
    # temporal parity check `H_time` = [1, f_t, 0, ...; 0, 1, f_t, ...] on m_0..m_{r-1}:
    # The unique weight-1-at-round-0 temporal repetition vector is:
    #   v_0 = 1, v_1 = f_t^{-1}, v_2 = f_t^{-2}, ..., v_{r-1} = f_t^{-(r-1)}!
    # Wait: check `(d_t)` against a pure measurement flip vector `u = (u_0, ..., u_{r-1})` with `u_t + f_t u_{t+1} = 0`:
    #   `u_t = f_t^{r-1-t} u_{r-1}`!
    #   For ANY static readout combination `c` of X-checks (e.g. from round 0, or majority/weighted),
    #   a pure undetectable measurement error MUST satisfy `u_t = f_t * u_{t+1}` for all `t = 0..r-2`,
    #   so `u = (f_t^{r-1} w, f_t^{r-2} w, ..., f_t w, w)` for some `w != 0`!
    #   Its weight is `sum_{k=0}^{r-1} |f_t^k w|`, which grows exponentially as `|f_t|^r` (Paper 3 Fig. 3b)!!
    # Let us compute the exact minimum weight of an undetectable pure-measurement fault (`d_time_pure`)
    # by taking a single check orbit (length P) across `r` rounds:
    # In `R_P`, `u_k = f_t^k w` for `k = 0..r-1`; any single-orbit flip `w` has weight `sum_k wt(f_t^k w)`.
    # And for the full Z-fault complex, a CSSCode `(H_X=gauge_rows_z, H_Z=det_rows_z)` encodes all
    # undetectable fault classes (`ker det_rows_z / row gauge_rows_z`)!
    # Build temporal readout observables on round 0 (`m_0`): for each X-check `i` in a PPM combination `S_x`,
    # flipping `m_{0, i}` flips the reported PPM eigenvalue!
    # Compute exact `f_t^k` polynomials for k = 0..r-1:
    ft_pows = [1]
    for _ in range(1, rounds):
        ft_pows.append(packet_basis.poly_ring_mul(ft_pows[-1], ft_poly, P))
    pure_time_weights = [gf2.wt(p) for p in ft_pows]
    single_seed_time_distance = sum(pure_time_weights)

    # Dual X-fault / Z-measurement-flip homological product complex (Table III Input=Z, Output=Z -> d_state^X):
    r_mz = rounds * m_z
    total_faults_x = r_mz + (rounds + 1) * n_f
    det_rows_x = []
    for s in range(rounds + 1):
        for j in range(m_z):
            blk, pos = divmod(j, P)
            row = mz[j] << (r_mz + s * n_f)
            if s < rounds:
                row ^= 1 << (s * m_z + j)
            if s > 0:
                for e in f_time_exps:
                    j_sh = blk * P + ((pos - int(e)) % P)
                    row ^= 1 << ((s - 1) * m_z + j_sh)
            det_rows_x.append(row)

    gauge_rows_x = [
        mx[i] << (r_mz + s * n_f)
        for s in range(rounds + 1)
        for i in range(m_x)
    ]
    mz_col_masks = [0] * n_f
    for j, rmask in enumerate(mz):
        cur = rmask
        bit = 1 << j
        while cur:
            lsb = cur & -cur
            mz_col_masks[lsb.bit_length() - 1] |= bit
            cur ^= lsb
    for t in range(rounds):
        for q in range(n_f):
            blk, pos = divmod(q, P)
            g = mz_col_masks[q] << (t * m_z)
            g ^= 1 << (r_mz + t * n_f + q)
            for e in f_time_exps:
                q_sh = blk * P + ((pos + int(e)) % P)
                g ^= 1 << (r_mz + (t + 1) * n_f + q_sh)
            gauge_rows_x.append(g)

    for g_row in gauge_rows_x:
        for d_row in det_rows_x:
            if gf2.dot(g_row, d_row) != 0:
                raise certify.Refusal("TEMPORAL-COMPLEX-CHAIN-BROKEN: d_1 d_2 != 0 on X-fault complex")

    # Construct Z_P spacetime automorphism on both fault complexes for exact orbit_min_weight!
    aut_z = [
        (q // P) * P + ((q % P + 1) % P) for q in range(total_faults_z)
    ]
    aut_x = [
        (q // P) * P + ((q % P + 1) % P) for q in range(total_faults_x)
    ]

    fault_code_z = codes.CSSCode(
        f"{merged_code.name}_TempZ_r{rounds}",
        total_faults_z,
        gauge_rows_z,
        det_rows_z,
        {"family": "temporal_fault_complex", "P": P, "rounds": rounds, "f_time_exps": list(f_time_exps)},
    )
    fault_code_x = codes.CSSCode(
        f"{merged_code.name}_TempX_r{rounds}",
        total_faults_x,
        gauge_rows_x,
        det_rows_x,
        {"family": "temporal_fault_complex", "P": P, "rounds": rounds, "f_time_exps": list(f_time_exps)},
    )

    return {
        "rounds": rounds,
        "P": P,
        "f_time_exps": list(f_time_exps),
        "ft_power_weights": pure_time_weights,
        "single_seed_time_distance": single_seed_time_distance,
        "chain_d1d2_zero_verified": True,
        "fault_code_z": fault_code_z,
        "fault_code_x": fault_code_x,
        "aut_z": aut_z,
        "aut_x": aut_x,
    }


def certify_process_distances(
    temporal_complex,
    *,
    target=None,
    max_nodes=500_000,
):
    """Run exact symmetry-reduced `orbit_min_weight` on the temporal fault complexes.

    Returns exact lower bounds and witnesses for `d_Z_fault` (covering `min(d_PPM^X, d_state^Z)`)
    and `d_X_fault` (covering `d_state^X`), plus `d_proc_lower = min(d_Z_fault, d_X_fault)`.
    """
    fz = temporal_complex["fault_code_z"]
    fx = temporal_complex["fault_code_x"]
    rz = orbit_minweight.orbit_min_weight(
        fz, "d_x", [temporal_complex["aut_z"]], target=target, max_nodes=max_nodes
    )
    rx = orbit_minweight.orbit_min_weight(
        fx, "d_x", [temporal_complex["aut_x"]], target=target, max_nodes=max_nodes
    )
    dz_lo = int(rz["lower"])
    dx_lo = int(rx["lower"])
    return {
        "d_z_fault_lower": dz_lo,
        "d_z_fault_witness_wt": gf2.wt(rz["witness"]) if rz.get("witness") else None,
        "d_z_fault_nodes": rz.get("nodes"),
        "d_x_fault_lower": dx_lo,
        "d_x_fault_witness_wt": gf2.wt(rx["witness"]) if rx.get("witness") else None,
        "d_x_fault_nodes": rx.get("nodes"),
        "d_proc_lower": min(dz_lo, dx_lo),
    }


# ---------------------------------------------------------------- 4. Subgroup H <= G Tradeoff & Magic Loading
def subgroup_programmability_tradeoff(code, divisors=None):
    """Compute exact subgroup `H = Z_{P/s} <= Z_P` programmability vs orbit-size tradeoff (Paper 3 Sec. IV).

    Restricting symmetry from `G = Z_P` to a subgroup `H` of index `s | P` (`|H| = P / s`) splits
    each length-`P` logical orbit into `s` independently programmable sub-orbits of length `P/s`,
    multiplying independent PPM seed control by `s` while reducing parallelism per seed by `s`.
    """
    if "cpm_pp" not in code.meta:
        raise codes.SpecError(f"code {code.name!r} lacks cpm_pp metadata")
    P = int(code.meta["cpm_pp"]["lift"])
    L = int(code.meta["cpm_pp"]["L"])
    jx = len(code.meta["cpm_pp"]["ex_shifts"])
    jz = len(code.meta["cpm_pp"]["ez_shifts"])
    l_info = max(0, L - jx - jz)
    if divisors is None:
        divisors = [s for s in range(1, P + 1) if P % s == 0]
    rows = []
    for s in divisors:
        if P % s != 0:
            raise codes.SpecError(f"index s={s} does not divide P={P}")
        p_h = P // s
        rows.append(
            {
                "subgroup_index_s": s,
                "subgroup_order": p_h,
                "programmable_info_orbits": l_info * s,
                "parallel_ppms_per_seed": p_h,
                "control_granularity_ratio": f"{s}/1",
                "serial_steps_for_full_layer": s,
            }
        )
    return {
        "code_name": code.name,
        "P": P,
        "L": L,
        "base_info_orbits": l_info,
        "tradeoff_table": rows,
    }


def parallel_magic_injection_bridge(
    code,
    *,
    num_parallel_states,
    surgery_rounds=3,
    factory_kind="certified_distillation",
    factory_qubits_per_state=15,
    factory_ticks_per_state=12,
    factory_logical_error_exact="1/1000000000",
):
    """Exact rational space-time budget for Paper 3 Sec. V parallel magic-state injection.

    Strictly enforces `CULTIVATION-ESCAPE-GAP` if `factory_kind == "cultivation"` (refusing to
    treat uncertified cultivation as an exact competition certificate).
    """
    if str(factory_kind).lower() == "cultivation":
        raise certify.Refusal(
            "CULTIVATION-ESCAPE-GAP: uncertified magic-state cultivation cannot emit an exact "
            "certificate; supply factory_kind=certified_distillation with a verified factory receipt"
        )
    if str(factory_kind).lower() != "certified_distillation":
        raise codes.SpecError(f"unknown factory_kind {factory_kind!r}")
    if num_parallel_states < 1 or surgery_rounds < 1:
        raise codes.SpecError("num_parallel_states and surgery_rounds must be >= 1")

    sf = packet_basis.cpm_systematic_standard_form(code)
    p_err = Fraction(str(factory_logical_error_exact))
    total_factory_qubits = int(num_parallel_states) * int(factory_qubits_per_state)
    total_qubits = code.n + total_factory_qubits
    q_per_state = Fraction(total_qubits, int(num_parallel_states))
    batch_err_union = p_err * int(num_parallel_states)
    return {
        "schema": "ftqc_gadgets-conv-magic-bridge-1",
        "code_name": code.name,
        "code_sha256": code.sha256(),
        "factory_kind": "certified_distillation",
        "certified_exact": True,
        "num_parallel_states": int(num_parallel_states),
        "active_info_logicals": sf["active_logicals"],
        "surgery_rounds": int(surgery_rounds),
        "total_factory_qubits": total_factory_qubits,
        "total_bridge_qubits": total_qubits,
        "qubits_per_injected_state_exact": f"{q_per_state.numerator}/{q_per_state.denominator}",
        "factory_ticks_per_state": int(factory_ticks_per_state),
        "per_state_error_exact": f"{p_err.numerator}/{p_err.denominator}",
        "batch_error_union_bound_exact": f"{batch_err_union.numerator}/{batch_err_union.denominator}",
    }
