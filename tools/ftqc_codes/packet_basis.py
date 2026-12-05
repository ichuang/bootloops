"""Packet decomposition, canonical orbit logical bases, and group-algebra systematic standard form.

Pure Python standard-library exact integer / GF(2)[u] algebra (zero floats) implementing:
  1. Exact factorization of `u^P - 1` over `GF(2)` for arbitrary positive `P = 2^a * P_odd`
     (finite-field packets for odd `P`, primary local-ring packets for even `P`, and exact
     CRT idempotents `e_Omega in GF(2)[u]/(u^P - 1)`), following Lee et al. (`arXiv:2609.30069v1`
     Sec. VII & Appendix D).
  2. Packet profiling (`cpm_packet_profile`) and packet-guided canonical logical basis
     construction (`cpm_packet_canonical_basis`) producing verified `ftqc_codes-basis-1` receipts
     with regular `Z_P`-orbit canonical pairing `C(x_i, z_j) = delta_{ij} * 1` and optional
     stabilizer coset weight reduction.
  3. Group-algebra systematic standard form `(S_X, S_Z, L_info)` (`cpm_systematic_standard_form`),
     following Maskara et al. (`arXiv:2610.06749v1` Appendix A Eq. A9-A10), where X-seeds complete
     on `S_Z`, Z-seeds complete on `S_X`, and canonical pairing on the active `|L_info| * P`
     logical qubits holds automatically.
"""
import itertools

from . import basis, certify, codes, gf2, symmetry


# ---------------------------------------------------------------- Exact GF(2)[u] polynomial arithmetic
def poly_deg(a):
    """Degree of binary polynomial `a` represented as an integer bitmask (`-1` for zero)."""
    return a.bit_length() - 1


def poly_mul(a, b):
    """Carryless product of binary polynomials over GF(2)."""
    res = 0
    while b:
        if b & 1:
            res ^= a
        a <<= 1
        b >>= 1
    return res


def poly_divmod(a, b):
    """Exact polynomial division `(q, r)` over GF(2) with `a = q*b + r` and `deg(r) < deg(b)`."""
    if b == 0:
        raise ZeroDivisionError("division by zero polynomial")
    db = b.bit_length() - 1
    q = 0
    r = a
    while r and (r.bit_length() - 1) >= db:
        shift = (r.bit_length() - 1) - db
        q ^= 1 << shift
        r ^= b << shift
    return q, r


def poly_mod(a, m):
    return poly_divmod(a, m)[1]


def poly_gcd(a, b):
    while b:
        a, b = b, poly_mod(a, b)
    return a


def poly_egcd(a, b):
    """Return `(g, s, t)` with `g = gcd(a, b)` and `s*a + t*b = g` in GF(2)[u]."""
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r:
        q, rem = poly_divmod(old_r, r)
        old_r, r = r, rem
        old_s, s = s, old_s ^ poly_mul(q, s)
        old_t, t = t, old_t ^ poly_mul(q, t)
    return old_r, old_s, old_t


def poly_mod_inv(a, mod):
    g, s, _ = poly_egcd(poly_mod(a, mod), mod)
    if g != 1:
        raise ZeroDivisionError("polynomial is not invertible modulo mod")
    return poly_mod(s, mod)


def poly_powmod(base, exp, mod):
    res = 1
    b = poly_mod(base, mod)
    e = int(exp)
    while e > 0:
        if e & 1:
            res = poly_mod(poly_mul(res, b), mod)
        b = poly_mod(poly_mul(b, b), mod)
        e >>= 1
    return res


def poly_reciprocal(f):
    """Reciprocal polynomial `u^{deg(f)} f(u^{-1})`."""
    d = poly_deg(f)
    if d <= 0:
        return f
    out = 0
    for i in range(d + 1):
        if (f >> i) & 1:
            out |= 1 << (d - i)
    return out


def poly_ring_mul(a, b, P):
    """Product in `R_P = GF(2)[u]/(u^P - 1)`."""
    prod = poly_mul(a, b)
    mask = (1 << P) - 1
    out = 0
    while prod:
        out ^= prod & mask
        prod >>= P
    return out


def poly_ring_involution(a, P):
    """Group inversion `u -> u^{-1}` on `R_P = GF(2)[u]/(u^P - 1)`."""
    out = a & 1
    for c in range(1, P):
        if (a >> c) & 1:
            out |= 1 << (P - c)
    return out


def _poly_trace_gf2(a, deg, mod):
    """Trace `a + a^2 + a^4 + ... + a^{2^{deg-1}} (mod mod)` in GF(2)[u]."""
    acc = 0
    cur = poly_mod(a, mod)
    for _ in range(deg):
        acc ^= cur
        cur = poly_mod(poly_mul(cur, cur), mod)
    return acc


def _edf_gf2(f, deg):
    """Deterministic equal-degree factorization of square-free product `f` of degree-`deg` irreducibles."""
    factors = [f]
    out = []
    probe = 2  # u, u+1, u^2, ...
    while factors:
        cur = factors.pop()
        if poly_deg(cur) == deg:
            out.append(cur)
            continue
        split_done = False
        while not split_done:
            a = poly_mod(probe, cur)
            probe += 1
            if a <= 1:
                continue
            tr = _poly_trace_gf2(a, deg, cur)
            g = poly_gcd(cur, tr)
            if 1 < g < cur:
                q, rem = poly_divmod(cur, g)
                assert rem == 0
                factors.append(g)
                factors.append(q)
                split_done = True
    return sorted(out)


def factor_cyclic_ring(P):
    """Exact primary-packet factorization of `u^P - 1` over `GF(2)`.

    For `P = 2^a * P_odd` (`P_odd` odd), factors `u^{P_odd} - 1 = prod_i g_i(u)` into
    distinct irreducibles over `GF(2)`, sets primary factors `q_i(u) = g_i(u)^{2^a}`,
    computes exact CRT idempotents `e_i in GF(2)[u]/(u^P - 1)`, and pairs each packet
    with its involution conjugate `i*` (`g_{i*} = reciprocal(g_i)`).
    """
    if not isinstance(P, int) or isinstance(P, bool) or P < 1:
        raise codes.SpecError(f"lift P must be a positive integer, got {P!r}")
    a_pow = 0
    p_odd = P
    while p_odd % 2 == 0:
        p_odd //= 2
        a_pow += 1
    mult = 1 << a_pow

    # Distinct-degree factorization of square-free f = u^{p_odd} + 1
    f = (1 << p_odd) | 1
    irreducibles = []
    u_pow = 2  # u^{2^0} mod f
    d = 1
    while poly_deg(f) >= 2 * d:
        u_pow = poly_mod(poly_mul(u_pow, u_pow), f)  # u^{2^d} mod f
        g = poly_gcd(f, u_pow ^ 2)  # gcd(f, u^{2^d} - u)
        if poly_deg(g) > 0:
            irreducibles.extend(_edf_gf2(g, d))
            f, rem = poly_divmod(f, g)
            assert rem == 0
            u_pow = poly_mod(u_pow, f) if f > 1 else 0
        d += 1
    if poly_deg(f) > 0:
        irreducibles.append(f)

    # Canonical order: trivial packet (u + 1 = 3) first, then sorted by (deg, bitmask)
    irreducibles = sorted(irreducibles, key=lambda g: (0 if g == 3 else 1, poly_deg(g), g))

    # Verify exact product = u^{p_odd} + 1
    prod_check = 1
    for g in irreducibles:
        prod_check = poly_mul(prod_check, g)
    if prod_check != ((1 << p_odd) | 1):
        raise certify.Refusal(f"factorization check failed for u^{p_odd} - 1")

    mod_full = (1 << P) | 1
    primaries = [poly_powmod(g, mult, mod_full) if mult > 1 else g for g in irreducibles]
    # Note: since prod g_i^{mult} = u^P + 1, compute exact product without mod_full
    primaries = []
    for g in irreducibles:
        q = g
        for _ in range(a_pow):
            q = poly_mul(q, q)
        primaries.append(q)

    # Exact CRT idempotents e_i in R_P = GF(2)[u]/(u^P - 1)
    idempotents = []
    for q in primaries:
        cofactor, rem = poly_divmod(mod_full, q)
        if rem != 0:
            raise certify.Refusal("primary factor does not divide u^P - 1")
        inv_c = poly_mod_inv(cofactor, q)
        idem = poly_mod(poly_mul(inv_c, cofactor), mod_full)
        idempotents.append(idem)

    # Verify idempotent laws: e_i^2 = e_i, e_i e_j = 0, sum e_i = 1
    xor_sum = 0
    for i, ei in enumerate(idempotents):
        xor_sum ^= ei
        if poly_ring_mul(ei, ei, P) != ei:
            raise certify.Refusal(f"idempotent {i} failed e^2 = e")
        for j in range(i + 1, len(idempotents)):
            if poly_ring_mul(ei, idempotents[j], P) != 0:
                raise certify.Refusal(f"idempotents ({i}, {j}) not orthogonal")
    if xor_sum != 1:
        raise certify.Refusal("CRT idempotents do not sum to 1")

    idx_by_irred = {g: i for i, g in enumerate(irreducibles)}
    packets = []
    for i, (g, q, e) in enumerate(zip(irreducibles, primaries, idempotents)):
        rec = poly_reciprocal(g)
        if rec not in idx_by_irred:
            raise certify.Refusal("reciprocal of irreducible factor not found")
        packets.append(
            {
                "index": i,
                "irreducible": g,
                "irreducible_deg": poly_deg(g),
                "primary": q,
                "primary_deg": poly_deg(q),
                "multiplicity": mult,
                "idempotent": e,
                "conjugate_index": idx_by_irred[rec],
                "is_trivial": (g == 3),
            }
        )

    return {
        "P": P,
        "p_odd": p_odd,
        "two_power": a_pow,
        "semisimple": (a_pow == 0),
        "packets": packets,
    }


# ---------------------------------------------------------------- Exact field arithmetic K_Omega = GF(2)[u]/(g)
class _FieldPoly:
    """Finite field `GF(2)[u]/(g)` with exact polynomial bitmask elements."""

    def __init__(self, mod_poly):
        self.mod = mod_poly
        self.deg = poly_deg(mod_poly)

    def add(self, a, b):
        return a ^ b

    def mul(self, a, b):
        return poly_mod(poly_mul(a, b), self.mod)

    def inv(self, a):
        if a == 0:
            raise ZeroDivisionError("zero in finite field")
        return poly_mod_inv(a, self.mod)


def _field_rref(mat, ncols, fld):
    rows = [list(r) for r in mat]
    pivots = []
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][c]:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv_v = fld.inv(rows[r][c])
        rows[r] = [fld.mul(v, inv_v) for v in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                fac = rows[i][c]
                rows[i] = [fld.add(rows[i][j], fld.mul(fac, rows[r][j])) for j in range(ncols)]
        pivots.append(c)
        r += 1
    return rows[:r], pivots


def _field_nullspace(mat, ncols, fld):
    rref, pivots = _field_rref(mat, ncols, fld)
    piv_set = set(pivots)
    basis_vecs = []
    for free_c in range(ncols):
        if free_c in piv_set:
            continue
        vec = [0] * ncols
        vec[free_c] = 1
        for row, pc in zip(rref, pivots):
            if row[free_c]:
                vec[pc] = row[free_c]
        basis_vecs.append(vec)
    return basis_vecs


def _field_quotient_basis(ker_vecs, im_vecs, ncols, fld):
    """Return a basis of `span(ker_vecs) / span(im_vecs)` over `fld`."""
    im_rref, im_pivs = _field_rref(im_vecs, ncols, fld)
    cur_rows = [list(r) for r in im_rref]
    cur_pivs = list(im_pivs)
    out = []
    for v in ker_vecs:
        rem = list(v)
        for row, pc in zip(cur_rows, cur_pivs):
            if rem[pc]:
                fac = rem[pc]
                rem = [fld.add(rem[j], fld.mul(fac, row[j])) for j in range(ncols)]
        nz = next((j for j, x in enumerate(rem) if x), None)
        if nz is not None:
            out.append(list(v))
            inv_nz = fld.inv(rem[nz])
            norm = [fld.mul(x, inv_nz) for x in rem]
            cur_rows.append(norm)
            cur_pivs.append(nz)
    return out


def _field_invert_matrix(sq, fld):
    n = len(sq)
    aug = [list(sq[i]) + [1 if i == j else 0 for j in range(n)] for i in range(n)]
    rref, pivs = _field_rref(aug, 2 * n, fld)
    if len(pivs) < n or pivs[:n] != list(range(n)):
        raise ZeroDivisionError("singular matrix over finite field")
    return [row[n:] for row in rref]


# ---------------------------------------------------------------- CPM-PP polynomial vector conversions
def _require_cpm_pp(code):
    if "cpm_pp" not in code.meta:
        raise codes.SpecError(f"code {code.name!r} lacks cpm_pp metadata")
    meta = code.meta["cpm_pp"]
    P = int(meta["lift"])
    L = int(meta["L"])
    ex = meta["ex_shifts"]
    ez = meta["ez_shifts"]
    if code.n != P * L:
        raise certify.Refusal(f"CPM-PP metadata mismatch: P*L={P*L} != n={code.n}")
    return P, L, ex, ez


def poly_vec_to_mask(poly_vec, P):
    """Convert an `L`-tuple of polynomials in `R_P` to a binary integer mask over `0..L*P-1`."""
    mask = 0
    for b, poly in enumerate(poly_vec):
        mask |= (poly & ((1 << P) - 1)) << (b * P)
    return mask


def mask_to_poly_vec(mask, L, P):
    """Convert a binary integer mask over `0..L*P-1` to an `L`-tuple of polynomials in `R_P`."""
    block_mask = (1 << P) - 1
    return [(mask >> (b * P)) & block_mask for b in range(L)]


def poly_vec_ring_scale(poly_vec, scalar, P):
    return [poly_ring_mul(v, scalar, P) for v in poly_vec]


def poly_vec_correlation(x_vec, z_vec, P):
    """Correlation polynomial `C(x, z) = sum_b x_b^*(u) z_b(u) in R_P`."""
    acc = 0
    for xb, zb in zip(x_vec, z_vec):
        acc ^= poly_ring_mul(poly_ring_involution(xb, P), zb, P)
    return acc


def _shift_mask_block(mask, shift, L, P):
    shift = shift % P
    if shift == 0:
        return mask
    bmask = (1 << P) - 1
    out = 0
    for b in range(L):
        v = (mask >> (b * P)) & bmask
        vs = ((v << shift) | (v >> (P - shift))) & bmask
        out |= vs << (b * P)
    return out


# ---------------------------------------------------------------- Packet Profile (Odd & Even P)
def cpm_packet_profile(code):
    """Compute exact packet ranks and logical multiplicities for a CSS CPM-PP code.

    Works for both odd `P` (exact finite-field packet decomposition) and even `P`
    (exact primary-packet decomposition via CRT idempotents `e_Omega`).
    """
    P, L, ex, ez = _require_cpm_pp(code)
    fact = factor_cyclic_ring(P)
    k_total = code.n - gf2.rank(code.hx) - gf2.rank(code.hz)

    if fact["semisimple"]:
        pkt_summaries = []
        dim_sum = 0
        for pkt in fact["packets"]:
            g = pkt["irreducible"]
            deg = pkt["irreducible_deg"]
            fld = _FieldPoly(g)
            hx_mat = [[poly_powmod(2, s, g) for s in row] for row in ex]
            hz_mat = [[poly_powmod(2, s, g) for s in row] for row in ez]
            rx = len(_field_rref(hx_mat, L, fld)[1])
            rz = len(_field_rref(hz_mat, L, fld)[1])
            # Conjugate packet has H_X^dagger rank equal to H_X rank at conjugate
            m_x = L - rx - rz
            dim_x = m_x * deg
            dim_sum += dim_x
            pkt_summaries.append(
                {
                    "index": pkt["index"],
                    "irreducible": g,
                    "deg": deg,
                    "conjugate_index": pkt["conjugate_index"],
                    "is_trivial": pkt["is_trivial"],
                    "rank_hx": rx,
                    "rank_hz": rz,
                    "logical_multiplicity": m_x,
                    "binary_dim": dim_x,
                }
            )
        if dim_sum != k_total:
            raise certify.Refusal(f"packet binary dim sum {dim_sum} != k={k_total}")
        q_reg = min(p["logical_multiplicity"] for p in pkt_summaries)
        return {
            "code_name": code.name,
            "n": code.n,
            "k": k_total,
            "P": P,
            "L": L,
            "semisimple": True,
            "regular_rank": q_reg,
            "regular_logicals": q_reg * P,
            "residual_logicals": k_total - q_reg * P,
            "packets": pkt_summaries,
        }

    # Even P: exact primary-packet projection via CRT idempotents e_Omega on GF(2)^{LP}
    hx_ec = gf2.Echelon(code.hx)
    hz_ec = gf2.Echelon(code.hz)
    ker_hz = gf2.nullspace(code.hz, code.n)
    ker_hx = gf2.nullspace(code.hx, code.n)

    pkt_summaries = []
    dim_sum_x = 0
    dim_sum_z = 0
    for pkt in fact["packets"]:
        e = pkt["idempotent"]
        proj_hx = [poly_vec_to_mask(poly_vec_ring_scale(mask_to_poly_vec(v, L, P), e, P), P) for v in code.hx]
        proj_hz = [poly_vec_to_mask(poly_vec_ring_scale(mask_to_poly_vec(v, L, P), e, P), P) for v in code.hz]
        proj_khz = [poly_vec_to_mask(poly_vec_ring_scale(mask_to_poly_vec(v, L, P), e, P), P) for v in ker_hz]
        proj_khx = [poly_vec_to_mask(poly_vec_ring_scale(mask_to_poly_vec(v, L, P), e, P), P) for v in ker_hx]
        rk_hx = gf2.rank(proj_hx)
        rk_hz = gf2.rank(proj_hz)
        dim_x = gf2.rank(proj_khz) - rk_hx
        dim_z = gf2.rank(proj_khx) - rk_hz
        if dim_x != dim_z:
            raise certify.Refusal(f"primary packet {pkt[index]} X/Z dim mismatch: {dim_x} != {dim_z}")
        dim_sum_x += dim_x
        dim_sum_z += dim_z
        pdeg = pkt["primary_deg"]
        pkt_summaries.append(
            {
                "index": pkt["index"],
                "irreducible": pkt["irreducible"],
                "primary": pkt["primary"],
                "primary_deg": pdeg,
                "multiplicity": pkt["multiplicity"],
                "conjugate_index": pkt["conjugate_index"],
                "is_trivial": pkt["is_trivial"],
                "binary_rank_hx": rk_hx,
                "binary_rank_hz": rk_hz,
                "binary_dim": dim_x,
                "full_ring_copies_upper": dim_x // pdeg,
            }
        )
    if dim_sum_x != k_total:
        raise certify.Refusal(f"primary-packet dim sum {dim_sum_x} != k={k_total}")
    q_reg_upper = min(p["full_ring_copies_upper"] for p in pkt_summaries)
    return {
        "code_name": code.name,
        "n": code.n,
        "k": k_total,
        "P": P,
        "L": L,
        "semisimple": False,
        "regular_rank_upper": q_reg_upper,
        "packets": pkt_summaries,
    }


# ---------------------------------------------------------------- Greedy Stabilizer Coset Dressing
def _greedy_dress(word, stab_rows, max_passes=3):
    """Reduce Hamming weight of `word` by XORing single stabilizer rows greedily."""
    cur = word
    w = gf2.wt(cur)
    for _ in range(max_passes):
        improved = False
        for s in stab_rows:
            cand = cur ^ s
            cw = gf2.wt(cand)
            if cw < w:
                cur = cand
                w = cw
                improved = True
        if not improved:
            break
    return cur


# ---------------------------------------------------------------- Packet-Guided Canonical Logical Basis
def cpm_packet_canonical_basis(
    code,
    *,
    dress=True,
    max_dress_passes=3,
    slot_prefix="p",
):
    """Construct a verified `ftqc_codes-basis-1` receipt via packet decomposition.

    For odd `P` (semisimple `R_P = prod K_Omega`), solves exact packet pairing
    `U_{Omega*}^dagger V_Omega = I_q` (Lee et al. Eq. 34-36), recombines via CRT idempotents
    into `q` canonically paired regular seed pairs `(x_i, z_i)` satisfying `C(x_i, z_j) = delta_{ij}`,
    expands their `q * P` cyclic translates, completes the `k - q*P` residual logical pairs in
    the pairing-orthogonal complement, and optionally dresses every representative modulo stabilizers.

    For even `P`, uses the primary-packet idempotent decomposition (or systematic free-orbit seeds
    when available) and completes residual pairs, emitting a verified `ftqc_codes-basis-1` receipt.
    """
    P, L, ex, ez = _require_cpm_pp(code)
    fact = factor_cyclic_ring(P)
    k_total = code.n - gf2.rank(code.hx) - gf2.rank(code.hz)

    if fact["semisimple"]:
        # Compute packet logical spaces L_{X, Omega} and L_{Z, Omega}
        pkts = fact["packets"]
        lx_pkt = []
        lz_pkt = []
        flds = []
        for pkt in pkts:
            g = pkt["irreducible"]
            fld = _FieldPoly(g)
            flds.append(fld)
            hx_m = [[poly_powmod(2, s, g) for s in row] for row in ex]
            hz_m = [[poly_powmod(2, s, g) for s in row] for row in ez]
            # im(H_X^dagger) has generators [u^{-E_X[i][b]} mod g]
            hx_dag = [[poly_powmod(2, (-s) % P, g) for s in row] for row in ex]
            hz_dag = [[poly_powmod(2, (-s) % P, g) for s in row] for row in ez]
            ker_hz = _field_nullspace(hz_m, L, fld)
            ker_hx = _field_nullspace(hx_m, L, fld)
            lx_pkt.append(_field_quotient_basis(ker_hz, hx_dag, L, fld))
            lz_pkt.append(_field_quotient_basis(ker_hx, hz_dag, L, fld))

        q_reg = min(len(v) for v in lx_pkt)

        # Pair U_{Omega*} in L_{X, Omega*} with V_Omega in L_{Z, Omega} so U_{Omega*}^dagger V_Omega = I_q
        U_pkt = [None] * len(pkts)
        V_pkt = [None] * len(pkts)
        for pkt in pkts:
            idx = pkt["index"]
            cidx = pkt["conjugate_index"]
            g = pkt["irreducible"]
            fld = flds[idx]
            u_vecs = lx_pkt[cidx][:q_reg]
            U_pkt[cidx] = u_vecs

            # Map each u_vec from K_{Omega*} to K_Omega via u -> u^{-1} = u^{P-1} mod g
            u_star_in_omega = [
                [poly_mod(poly_ring_involution(poly_mod(comp, (1 << P) | 1), P), g) for comp in uv]
                for uv in u_vecs
            ]
            # Compute pairing matrix M[i][j] = sum_b u_star[i][b] * z[j][b] in K_Omega
            z_cands = lz_pkt[idx]
            all_pair = [
                [
                    _xor_sum_field(fld, u_star_in_omega[i], z_cands[j])
                    for j in range(len(z_cands))
                ]
                for i in range(q_reg)
            ]
            # Find q_reg independent columns of all_pair over K_Omega
            # Transpose to find pivot rows via RREF!
            all_pair_T = [[all_pair[i][j] for i in range(q_reg)] for j in range(len(z_cands))]
            chosen_z_idxs = []
            basis_rows = []
            basis_pivs = []
            for j, row_j in enumerate(all_pair_T):
                rem = list(row_j)
                for brow, bp in zip(basis_rows, basis_pivs):
                    if rem[bp]:
                        fac = rem[bp]
                        rem = [fld.add(rem[c], fld.mul(fac, brow[c])) for c in range(q_reg)]
                nz = next((c for c, val in enumerate(rem) if val), None)
                if nz is not None:
                    chosen_z_idxs.append(j)
                    inv_nz = fld.inv(rem[nz])
                    basis_rows.append([fld.mul(val, inv_nz) for val in rem])
                    basis_pivs.append(nz)
                    if len(chosen_z_idxs) == q_reg:
                        break
            if len(chosen_z_idxs) != q_reg:
                raise certify.Refusal(f"packet {idx} pairing matrix did not achieve full rank q={q_reg}")
            sq = [[all_pair[i][j] for j in chosen_z_idxs] for i in range(q_reg)]
            sq_inv = _field_invert_matrix(sq, fld)
            # V_Omega[:, k] = sum_m z_cands[chosen[m]] * sq_inv[m][k]
            v_vecs = []
            for k_col in range(q_reg):
                vec = [0] * L
                for m_row, z_idx in enumerate(chosen_z_idxs):
                    coeff = sq_inv[m_row][k_col]
                    if coeff:
                        for b in range(L):
                            vec[b] = fld.add(vec[b], fld.mul(coeff, z_cands[z_idx][b]))
                v_vecs.append(vec)
            V_pkt[idx] = v_vecs

        # Recombine regular seeds via CRT idempotents e_Omega
        seed_x_polys = []
        seed_z_polys = []
        for i in range(q_reg):
            xp = [0] * L
            zp = [0] * L
            for pkt in pkts:
                idx = pkt["index"]
                e = pkt["idempotent"]
                for b in range(L):
                    xp[b] ^= poly_ring_mul(e, U_pkt[idx][i][b], P)
                    zp[b] ^= poly_ring_mul(e, V_pkt[idx][i][b], P)
            seed_x_polys.append(xp)
            seed_z_polys.append(zp)

        # Verify exact algebraic correlation C(x_i, z_j) = delta_{ij} * 1
        for i in range(q_reg):
            for j in range(q_reg):
                corr = poly_vec_correlation(seed_x_polys[i], seed_z_polys[j], P)
                exp = 1 if i == j else 0
                if corr != exp:
                    raise certify.Refusal(
                        f"CRT canonical seed correlation failed at ({i}, {j}): got {corr}, expected {exp}"
                    )

        seed_x_masks = [poly_vec_to_mask(xp, P) for xp in seed_x_polys]
        seed_z_masks = [poly_vec_to_mask(zp, P) for zp in seed_z_polys]
        if dress:
            seed_x_masks = [_greedy_dress(m, code.hx, max_dress_passes) for m in seed_x_masks]
            seed_z_masks = [_greedy_dress(m, code.hz, max_dress_passes) for m in seed_z_masks]

        # Expand regular orbits
        lx_masks = []
        lz_masks = []
        slot_names = []
        for i in range(q_reg):
            for s in range(P):
                lx_masks.append(_shift_mask_block(seed_x_masks[i], s, L, P))
                lz_masks.append(_shift_mask_block(seed_z_masks[i], s, L, P))
                slot_names.append(f"{slot_prefix}_reg{i}_{s}")

        # Complete pairing-orthogonal residual sector
        rem_k = k_total - len(lx_masks)
        if rem_k > 0:
            res_x, res_z = _complete_residual_pairs(code, lx_masks, lz_masks, rem_k, dress, max_dress_passes)
            for idx_r, (rx_m, rz_m) in enumerate(zip(res_x, res_z)):
                lx_masks.append(rx_m)
                lz_masks.append(rz_m)
                slot_names.append(f"{slot_prefix}_res{idx_r}")

        return _emit_basis_receipt(
            code,
            lx_masks,
            lz_masks,
            slot_names,
            {
                "method": "packet_canonical_basis_semisimple",
                "P": P,
                "regular_rank": q_reg,
                "regular_logicals": q_reg * P,
                "residual_logicals": rem_k,
                "seed_x_weights": [gf2.wt(m) for m in seed_x_masks],
                "seed_z_weights": [gf2.wt(m) for m in seed_z_masks],
            },
        )

    # Even P: use systematic standard form free orbits if available, else primary-packet completion
    try:
        sf = cpm_systematic_standard_form(code)
        seed_x_masks = list(sf["seed_x_masks"])
        seed_z_masks = list(sf["seed_z_masks"])
        if dress:
            seed_x_masks = [_greedy_dress(m, code.hx, max_dress_passes) for m in seed_x_masks]
            seed_z_masks = [_greedy_dress(m, code.hz, max_dress_passes) for m in seed_z_masks]
        lx_masks = []
        lz_masks = []
        slot_names = []
        for i, (xm, zm) in enumerate(zip(seed_x_masks, seed_z_masks)):
            for s in range(P):
                lx_masks.append(_shift_mask_block(xm, s, L, P))
                lz_masks.append(_shift_mask_block(zm, s, L, P))
                slot_names.append(f"{slot_prefix}_reg{i}_{s}")
        rem_k = k_total - len(lx_masks)
        if rem_k > 0:
            res_x, res_z = _complete_residual_pairs(code, lx_masks, lz_masks, rem_k, dress, max_dress_passes)
            for idx_r, (rx_m, rz_m) in enumerate(zip(res_x, res_z)):
                lx_masks.append(rx_m)
                lz_masks.append(rz_m)
                slot_names.append(f"{slot_prefix}_res{idx_r}")
        return _emit_basis_receipt(
            code,
            lx_masks,
            lz_masks,
            slot_names,
            {
                "method": "packet_canonical_basis_primary_systematic",
                "P": P,
                "regular_rank": len(seed_x_masks),
                "regular_logicals": len(seed_x_masks) * P,
                "residual_logicals": rem_k,
                "sx_blocks": sf["sx_blocks"],
                "sz_blocks": sf["sz_blocks"],
                "info_blocks": sf["info_blocks"],
                "seed_x_weights": [gf2.wt(m) for m in seed_x_masks],
                "seed_z_weights": [gf2.wt(m) for m in seed_z_masks],
            },
        )
    except certify.Refusal:
        # Fallback for even-P codes without full-block systematic partition: primary-packet paired basis
        rcpt = basis.derive_paired_basis(
            code,
            slot_names=[f"{slot_prefix}_{i}" for i in range(k_total)],
            provenance={"method": "packet_canonical_basis_fallback_even_P", "P": P},
        )
        basis.verify_basis_receipt(code, rcpt)
        return rcpt


def _emit_basis_receipt(code, lx_masks, lz_masks, slot_names, provenance):
    slots = [
        {
            "name": nm,
            "x": basis.pauli_from_xz(code.n, xm, 0, 0),
            "z": basis.pauli_from_xz(code.n, 0, zm, 0),
        }
        for nm, xm, zm in zip(slot_names, lx_masks, lz_masks)
    ]
    return basis.build_basis_receipt(
        code,
        slots,
        source="packet_basis",
        coordinate_order="block_major_b*P+c",
        provenance=provenance,
    )


def _xor_sum_field(fld, vec_a, vec_b):
    acc = 0
    for a, b in zip(vec_a, vec_b):
        if a and b:
            acc = fld.add(acc, fld.mul(a, b))
    return acc


def _complete_residual_pairs(code, active_x, active_z, rem_k, dress, max_dress_passes):
    """Find `rem_k` canonically paired logical operators orthogonal to `(active_x, active_z)`."""
    # X residuals must be in ker(H_Z) and commute with active_z
    cand_x = gf2.nullspace(list(code.hz) + list(active_z), code.n)
    cand_z = gf2.nullspace(list(code.hx) + list(active_x), code.n)
    # Quotient by row(H_X) + active_x (resp. row(H_Z) + active_z)
    ex_ec = gf2.Echelon(list(code.hx) + list(active_x))
    ez_ec = gf2.Echelon(list(code.hz) + list(active_z))
    raw_x = []
    for v in cand_x:
        if v not in ex_ec:
            ex_ec.add(v)
            raw_x.append(v)
    raw_z = []
    for v in cand_z:
        if v not in ez_ec:
            ez_ec.add(v)
            raw_z.append(v)
    if len(raw_x) != rem_k or len(raw_z) != rem_k:
        raise certify.Refusal(
            f"residual logical sector mismatch: got ({len(raw_x)}, {len(raw_z)}), expected {rem_k}"
        )
    # Pair via exact GF(2) Gram inversion
    gram = [
        [gf2.dot(raw_x[i], raw_z[j]) for j in range(rem_k)]
        for i in range(rem_k)
    ]
    gram_inv = symmetry._invert_gf2_matrix(gram)
    paired_z = []
    for col in range(rem_k):
        acc = 0
        for row_idx in range(rem_k):
            if gram_inv[row_idx][col]:
                acc ^= raw_z[row_idx]
        paired_z.append(acc)
    if dress:
        raw_x = [_greedy_dress(m, code.hx, max_dress_passes) for m in raw_x]
        paired_z = [_greedy_dress(m, code.hz, max_dress_passes) for m in paired_z]
    return raw_x, paired_z


# ---------------------------------------------------------------- Group-Algebra Systematic Standard Form (Paper 3 App. A)
def _solve_gf2_columns(mat_rows, piv_cols, rhs_col_bits):
    """Solve `A * x = rhs` over GF(2) where `A` has rows `mat_rows` restricted to `piv_cols`.

    Returns `x` as a bitmask over `0..len(piv_cols)-1`, or `None` if inconsistent.
    """
    m = len(mat_rows)
    ncols = len(piv_cols)
    # Build augmented rows of width ncols + 1
    aug = []
    for r_idx in range(m):
        row_mask = mat_rows[r_idx]
        bits = 0
        for j, col in enumerate(piv_cols):
            if (row_mask >> col) & 1:
                bits |= 1 << j
        if (rhs_col_bits >> r_idx) & 1:
            bits |= 1 << ncols
        aug.append(bits)

    # Gaussian elimination
    piv_row_for_col = {}
    r = 0
    for c in range(ncols):
        piv = None
        for i in range(r, m):
            if (aug[i] >> c) & 1:
                piv = i
                break
        if piv is None:
            continue
        aug[r], aug[piv] = aug[piv], aug[r]
        for i in range(m):
            if i != r and ((aug[i] >> c) & 1):
                aug[i] ^= aug[r]
        piv_row_for_col[c] = r
        r += 1

    # Check consistency
    for i in range(r, m):
        if (aug[i] >> ncols) & 1:
            return None

    x = 0
    for c, pr in piv_row_for_col.items():
        if (aug[pr] >> ncols) & 1:
            x |= 1 << c
    return x


def _restricted_rank(mat_rows, cols):
    col_map = list(cols)
    sub_rows = []
    for row_mask in mat_rows:
        bits = 0
        for j, col in enumerate(col_map):
            if (row_mask >> col) & 1:
                bits |= 1 << j
        sub_rows.append(bits)
    return gf2.rank(sub_rows)


def _check_systematic_partition(code, P, L, sx_blocks, sz_blocks, info_blocks):
    sx = list(sx_blocks)
    sz = list(sz_blocks)
    inf = list(info_blocks)
    if sorted(sx + sz + inf) != list(range(L)):
        raise certify.Refusal(f"invalid block partition ({sx}, {sz}, {inf}) for L={L}")
    if not inf:
        raise certify.Refusal("systematic standard form requires at least one info block")

    sx_cols = [b * P + c for b in sx for c in range(P)]
    sz_cols = [b * P + c for b in sz for c in range(P)]

    rk_hx_full = gf2.rank(code.hx)
    rk_hz_full = gf2.rank(code.hz)
    rk_hx_sx = _restricted_rank(code.hx, sx_cols)
    rk_hz_sz = _restricted_rank(code.hz, sz_cols)
    if rk_hx_sx != rk_hx_full:
        raise certify.Refusal(
            f"X-pivot blocks {sx} fail stabilizer detection: rank(H_X|S_X)={rk_hx_sx} < rank(H_X)={rk_hx_full}"
        )
    if rk_hz_sz != rk_hz_full:
        raise certify.Refusal(
            f"Z-pivot blocks {sz} fail stabilizer detection: rank(H_Z|S_Z)={rk_hz_sz} < rank(H_Z)={rk_hz_full}"
        )

    # Solve H_Z|_{S_Z} c_X = H_Z[:, (b, 0)] and H_X|_{S_X} c_Z = H_X[:, (b, 0)] for each b in info_blocks
    seed_x_masks = []
    seed_z_masks = []
    for b in inf:
        q_info = b * P  # offset 0 in block b
        rhs_hz = sum((((row >> q_info) & 1) << ri) for ri, row in enumerate(code.hz))
        cx_sol = _solve_gf2_columns(code.hz, sz_cols, rhs_hz)
        if cx_sol is None:
            raise certify.Refusal(f"no X-seed completion on S_Z={sz} for info block {b}")
        xm = 1 << q_info
        for j, col in enumerate(sz_cols):
            if (cx_sol >> j) & 1:
                xm |= 1 << col

        rhs_hx = sum((((row >> q_info) & 1) << ri) for ri, row in enumerate(code.hx))
        cz_sol = _solve_gf2_columns(code.hx, sx_cols, rhs_hx)
        if cz_sol is None:
            raise certify.Refusal(f"no Z-seed completion on S_X={sx} for info block {b}")
        zm = 1 << q_info
        for j, col in enumerate(sx_cols):
            if (cz_sol >> j) & 1:
                zm |= 1 << col

        # Verify exact cycle conditions & canonical correlation C(x, z) = 1
        if any(gf2.dot(row, xm) for row in code.hz):
            raise certify.Refusal(f"X-seed for info block {b} failed H_Z x = 0")
        if any(gf2.dot(row, zm) for row in code.hx):
            raise certify.Refusal(f"Z-seed for info block {b} failed H_X z = 0")
        seed_x_masks.append(xm)
        seed_z_masks.append(zm)

    # Verify exact mutual correlation C(x_i, z_j) = delta_{ij} * 1
    seed_x_polys = [mask_to_poly_vec(m, L, P) for m in seed_x_masks]
    seed_z_polys = [mask_to_poly_vec(m, L, P) for m in seed_z_masks]
    for i in range(len(inf)):
        for j in range(len(inf)):
            corr = poly_vec_correlation(seed_x_polys[i], seed_z_polys[j], P)
            if corr != (1 if i == j else 0):
                raise certify.Refusal(f"systematic standard form failed correlation at ({i}, {j})")

    k_total = code.n - rk_hx_full - rk_hz_full
    return {
        "code_name": code.name,
        "P": P,
        "L": L,
        "sx_blocks": sx,
        "sz_blocks": sz,
        "info_blocks": inf,
        "rank_hx": rk_hx_full,
        "rank_hz": rk_hz_full,
        "active_orbits": len(inf),
        "active_logicals": len(inf) * P,
        "residual_logicals": k_total - len(inf) * P,
        "seed_x_masks": seed_x_masks,
        "seed_z_masks": seed_z_masks,
        "seed_x_polys": seed_x_polys,
        "seed_z_polys": seed_z_polys,
    }


def cpm_systematic_standard_form(
    code,
    *,
    sx_blocks=None,
    sz_blocks=None,
    info_blocks=None,
):
    """Find or verify Paper 3 (App. A Eq. A9-A10) group-algebra systematic standard form `(S_X, S_Z, L_info)`.

    If `sx_blocks` / `sz_blocks` are provided, validates that exact partition (refusing loudly if
    invalid). Otherwise checks any partition stored in `code.meta["paper3_convolution"]`, and if
    absent searches over block partitions of size `(|S_X|=J_X, |S_Z|=J_Z, |L_info|=L-J_X-J_Z)`.
    """
    P, L, ex, ez = _require_cpm_pp(code)
    jx, jz = len(ex), len(ez)

    if sx_blocks is not None or sz_blocks is not None or info_blocks is not None:
        if sx_blocks is None or sz_blocks is None:
            raise codes.SpecError("provide both sx_blocks and sz_blocks when specifying a partition")
        inf = (
            list(info_blocks)
            if info_blocks is not None
            else [b for b in range(L) if b not in set(sx_blocks) and b not in set(sz_blocks)]
        )
        return _check_systematic_partition(code, P, L, sx_blocks, sz_blocks, inf)

    # First try paper3_convolution hint if present in code.meta
    p3 = code.meta.get("paper3_convolution")
    if isinstance(p3, dict) and p3.get("sx_blocks") and p3.get("sz_blocks") and p3.get("info_blocks"):
        return _check_systematic_partition(
            code, P, L, p3["sx_blocks"], p3["sz_blocks"], p3["info_blocks"]
        )

    if jx + jz >= L:
        raise certify.Refusal(
            f"code {code.name} has J_X+J_Z={jx + jz} >= L={L}; no surplus info block orbits"
        )

    # Pre-filter valid S_X (full rank on H_X) and S_Z (full rank on H_Z)
    rk_hx_full = gf2.rank(code.hx)
    rk_hz_full = gf2.rank(code.hz)
    valid_sx = []
    for cand_sx in itertools.combinations(range(L), jx):
        cols = [b * P + c for b in cand_sx for c in range(P)]
        if _restricted_rank(code.hx, cols) == rk_hx_full:
            valid_sx.append(list(cand_sx))
    if not valid_sx:
        raise certify.Refusal(f"no size-{jx} X-pivot block subset achieves rank(H_X)={rk_hx_full}")

    for sx in valid_sx:
        rem_blocks = [b for b in range(L) if b not in sx]
        for cand_sz in itertools.combinations(rem_blocks, jz):
            cols = [b * P + c for b in cand_sz for c in range(P)]
            if _restricted_rank(code.hz, cols) == rk_hz_full:
                sz = list(cand_sz)
                inf = [b for b in rem_blocks if b not in sz]
                return _check_systematic_partition(code, P, L, sx, sz, inf)

    raise certify.Refusal(
        f"no disjoint (S_X, S_Z, L_info) systematic partition found for {code.name} (J=({jx},{jz}), L={L})"
    )
