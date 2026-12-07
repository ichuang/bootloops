"""Binarized Quantum Reed-Solomon (GRS) CSS codes and exact all-orders failure bounds.

Implements RSBB-1, RSBB-2, and RSBB-4 (Theorems 4.4 and Section 4.3 hardening) using
exact `Fraction` and `int` arithmetic only — zero IEEE-754 floats. Never imports
`ftqc_codes.concat` (which is k_inner == 1 only) or `ftqc_compose`.
"""

from __future__ import annotations

from fractions import Fraction
from math import comb
from typing import Mapping, Sequence

from . import gf2
from .codes import CSSCode
from .galois_qudits import (
    WILLS_S11_NORMAL_GEN,
    WILLS_S11_POLY,
    GF2sField,
    gf2s_field,
)


def build_grs_check_matrices(
    field: GF2sField,
    alphas: Sequence[int],
    vs: Sequence[int],
    d: int,
) -> tuple[list[list[int]], list[list[int]], list[int]]:
    """Construct dual GRS check matrices (L_X, L_Z) over GF(2^s) with L_X L_Z^T = 0."""
    n = len(alphas)
    if d < 2:
        raise ValueError(f"GRS distance d must be >= 2, got {d}")
    if not (2 * (d - 1) < n <= field.q):
        raise ValueError(f"Must satisfy 2*(d-1) < n <= q ({2*(d-1)} < {n} <= {field.q})")
    if len(set(alphas)) != n:
        raise ValueError("Evaluation points `alphas` must be pairwise distinct")
    if len(vs) != n or any((v & field.mask) == 0 for v in vs):
        raise ValueError("Column multipliers `vs` must be n nonzero elements of GF(2^s)")

    us: list[int] = []
    for i in range(n):
        prod = vs[i] & field.mask
        for j in range(n):
            if j != i:
                prod = field.mul(prod, alphas[i] ^ alphas[j])
        us.append(field.inv(prod))

    lx = [[field.mul(vs[i], field.pow(alphas[i], a)) for i in range(n)] for a in range(d - 1)]
    lz = [[field.mul(us[i], field.pow(alphas[i], b)) for i in range(n)] for b in range(d - 1)]

    for a in range(d - 1):
        for b in range(d - 1):
            acc = 0
            for i in range(n):
                acc ^= field.mul(lx[a][i], lz[b][i])
            if acc != 0:
                raise RuntimeError(f"GRS orthogonality failed at ({a},{b})")
    return lx, lz, us


def binarize_quantum_rs(
    field: GF2sField,
    lx: Sequence[Sequence[int]],
    lz: Sequence[Sequence[int]],
    col_bases_x: Sequence[Sequence[int]],
    col_bases_z: Sequence[Sequence[int]],
    row_basis_x: Sequence[int],
    row_basis_z: Sequence[int],
    *,
    name: str | None = None,
) -> dict[str, object]:
    """Binarize GRS (L_X, L_Z) into CSS (H_X, H_Z) under RSBB-1 / ERRATUM-1.

    Per RSBB-1, `row_basis_x` (E) and `row_basis_z` (F) must be global F_2-bases
    independent of block index i, while `col_bases_x[i]` (B_i) and `col_bases_z[i]`
    (B~_i) must be trace-dual F_2-bases for every block i (using B~_i for H_X columns
    and B_i for H_Z columns so Tr(x b~) maps H_X to H_Z^perp).
    """
    r = len(lx)
    if r == 0 or len(lz) != r:
        raise ValueError("L_X and L_Z must have the same nonzero row count d - 1")
    n = len(lx[0])
    s = field.s
    if len(col_bases_x) != n or len(col_bases_z) != n:
        raise ValueError("Need n per-block column bases for X and Z")
    if not field.is_basis(row_basis_x) or not field.is_basis(row_basis_z):
        raise ValueError("INVALID-RSBB-BASES: global row_basis_x (E) and row_basis_z (F) must be F_2-bases")

    for i in range(n):
        bi = col_bases_x[i]
        bti = col_bases_z[i]
        if not field.is_basis(bi) or not field.is_basis(bti):
            raise ValueError(f"INVALID-RSBB-BASES: block {i} basis is not a valid F_2-basis")
        for mu in range(s):
            for nu in range(s):
                want = 1 if mu == nu else 0
                if field.trace(field.mul(bi[mu], bti[nu])) != want:
                    raise ValueError(
                        f"INVALID-RSBB-BASES: block {i} col_bases_x and col_bases_z are not trace-dual at ({mu},{nu})"
                    )

    hx_rows: list[int] = []
    for a in range(r):
        for mu in range(s):
            row = 0
            e_mu = row_basis_x[mu]
            for i in range(n):
                prod_elem = field.mul(e_mu, lx[a][i])
                bti = col_bases_z[i]
                for nu in range(s):
                    if field.trace(field.mul(prod_elem, bti[nu])):
                        row |= 1 << (i * s + nu)
            hx_rows.append(row)

    hz_rows: list[int] = []
    for b in range(r):
        for rho in range(s):
            row = 0
            f_rho = row_basis_z[rho]
            for i in range(n):
                prod_elem = field.mul(f_rho, lz[b][i])
                bi = col_bases_x[i]
                for nu in range(s):
                    if field.trace(field.mul(prod_elem, bi[nu])):
                        row |= 1 << (i * s + nu)
            hz_rows.append(row)

    n_bin = n * s
    d_q = r + 1
    k_q = n - 2 * r
    cname = name or f"qrs_q{field.q}_n{n}_k{k_q}_d{d_q}"
    css = CSSCode(
        cname,
        n_bin,
        hx_rows,
        hz_rows,
        meta={"family": "binarized_qrs", "s": s, "q": field.q, "n_qudits": n, "k_qudits": k_q, "d_qudit": d_q},
    )
    if not css.commutes():
        raise RuntimeError("Binarized QRS check matrices failed H_X H_Z^T = 0 mod 2")
    rx = gf2.rank(hx_rows)
    rz = gf2.rank(hz_rows)
    if rx != r * s or rz != r * s:
        raise RuntimeError(f"Expected full binary check ranks ({r*s}, {r*s}), got ({rx}, {rz})")
    k_bin = n_bin - rx - rz
    if k_bin != s * k_q:
        raise RuntimeError(f"Expected k_bin={s*k_q}, got {k_bin}")
    return {
        "code": css,
        "hx": hx_rows,
        "hz": hz_rows,
        "ranks": (rx, rz),
        "k_binary": k_bin,
        "s": s,
        "q": field.q,
        "n_qudits": n,
        "k_qudits": k_q,
        "d_qudit": d_q,
    }


def canonical_rs_code(
    s: int,
    n: int,
    d: int,
    *,
    basis_mode: str = "self_dual",
    alphas: Sequence[int] | None = None,
    vs: Sequence[int] | None = None,
    mod_poly: int | None = None,
    name: str | None = None,
) -> dict[str, object]:
    """Construct canonical binarized [[s*n, s*(n-2d+2), >=d]]_2 GRS CSS code."""
    f = gf2s_field(s, mod_poly=mod_poly)
    if alphas is None:
        alphas_use = list(range(1, n + 1)) if n < f.q else list(range(n))
    else:
        alphas_use = list(alphas)
    vs_use = [1] * n if vs is None else list(vs)
    lx, lz, us = build_grs_check_matrices(f, alphas_use, vs_use, d)

    mode = basis_mode.lower()
    if mode == "self_dual":
        if s == 11 and f.mod_poly == WILLS_S11_POLY:
            b0 = f.normal_basis(WILLS_S11_NORMAL_GEN)
        elif s % 4 != 0:
            _, b0 = f.find_self_dual_normal_basis()
        else:
            b0 = f.build_non_normal_self_dual_basis()
        bt0 = list(b0)
    elif mode == "non_normal_self_dual":
        b0 = f.build_non_normal_self_dual_basis()
        bt0 = list(b0)
    elif mode == "poly":
        b0 = f.poly_basis()
        bt0 = f.trace_dual_basis(b0)
    else:
        raise ValueError(f"Unknown basis_mode {basis_mode!r}")

    out = binarize_quantum_rs(
        f,
        lx,
        lz,
        [b0] * n,
        [bt0] * n,
        b0,
        bt0,
        name=name or f"qrs_s{s}_n{n}_d{d}_{mode}",
    )
    out["alphas"] = alphas_use
    out["vs"] = vs_use
    out["us"] = us
    return out


# =====================================================================
# Exact All-Orders Bounds (RSBB-2) & MDS Collision Enumerator (RSBB-4)
# =====================================================================

def binom_tail_exact(m: int, ge_k: int, p: Fraction) -> Fraction:
    """Exact Fraction probability Pr[Bin(m, p) >= ge_k]."""
    if ge_k <= 0:
        return Fraction(1, 1)
    if ge_k > m or p <= 0:
        return Fraction(0, 1)
    if p >= 1:
        return Fraction(1, 1)
    q = Fraction(1, 1) - p
    tot = Fraction(0, 1)
    for j in range(ge_k, m + 1):
        tot += comb(m, j) * (p ** j) * (q ** (m - j))
    return min(Fraction(1, 1), tot)


def rs_tier1_space_failure(
    n: int,
    d: int,
    p_blk: Fraction,
    *,
    noise_model: str = "IID-Dep",
) -> Fraction:
    """Exact RSBB-2 Tier-1 Zero-Mixing bound at unique radius t = (d - 1) // 2."""
    t = (d - 1) // 2
    if p_blk <= 0:
        return Fraction(0, 1)
    if t >= n:
        return Fraction(0, 1)
    nm = noise_model.strip()
    if nm == "IID-Dep":
        return binom_tail_exact(n, t + 1, p_blk)
    if nm == "LS":
        return min(Fraction(1, 1), Fraction(comb(n, t + 1)) * (p_blk ** (t + 1)))
    raise ValueError(f"Unsupported noise_model {noise_model!r}; expected IID-Dep or LS")


def rs_tier1_timelike_failure(
    r: int,
    p_round_meas: Fraction,
    *,
    noise_model: str = "IID-Dep",
    strict_gt_on_even: bool = False,
) -> Fraction:
    """Sound >= ceil(r/2) time-like majority failure bound over r syndrome rounds."""
    if strict_gt_on_even and r % 2 == 0:
        raise ValueError(
            "TIMELIKE-TIE-UNSOUND: even r requires >= ceil(r/2) failure threshold; "
            "strict > r/2 omits 50-50 ties (RSBB-2)"
        )
    if r <= 0 or p_round_meas <= 0:
        return Fraction(0, 1)
    thresh = (r + 1) // 2  # ceil(r / 2)
    nm = noise_model.strip()
    if nm == "IID-Dep":
        return binom_tail_exact(r, thresh, p_round_meas)
    if nm == "LS":
        return min(Fraction(1, 1), Fraction(comb(r, thresh)) * (p_round_meas ** thresh))
    raise ValueError(f"Unsupported noise_model {noise_model!r}")


def mds_weight_enumerator(w: int, n: int, d: int, q: int) -> int:
    """Exact number W_{w,n,d} of weight-w codewords in an [n, n-d+1, d]_q MDS code."""
    if w == 0:
        return 1
    if w < d or w > n:
        return 0
    alt = 0
    for j in range(w - d + 1):
        term = comb(w - 1, j) * (q ** (w - d - j))
        alt += term if j % 2 == 0 else -term
    return comb(n, w) * (q - 1) * alt


def mds_collision_numerator(w: int, wp: int, n: int, d: int, q: int) -> int:
    """Exact Theorem 4.4 upper bound on |E(w, <= wp)| in F_q^n."""
    if w <= 0 or w > n or wp < 0:
        return 0
    tot = 0
    for wc in range(d, min(n, w + wp) + 1):
        Wwc = mds_weight_enumerator(wc, n, d, q)
        if Wwc == 0:
            continue
        inner = 0
        for a in range(min(w, wc) + 1):
            for b in range(min(w - a, wc - a) + 1):
                o = w - a - b
                if o <= n - wc and a - o >= wc - wp:
                    inner += comb(wc, a) * comb(wc - a, b) * comb(n - wc, o) * ((q - 2) ** b) * ((q - 1) ** o)
        tot += Wwc * inner
    return tot


def alpha_mld_mds(n: int, d: int, q: int, e: int) -> Fraction:
    """Closed-form MDS weight-enumerator bound on weight-e MLD collision probability."""
    t = (d - 1) // 2
    if e <= t:
        return Fraction(0, 1)
    if e >= d:
        return Fraction(1, 1)
    num = mds_collision_numerator(e, e, n, d, q)
    den = comb(n, e) * ((q - 1) ** e)
    return min(Fraction(1, 1), Fraction(num, den))


def rs_tier2_mld_bound(
    n: int,
    d: int,
    q: int,
    p_blk: Fraction,
    *,
    noise_model: str = "IID-Dep",
    twirling_justified: bool = True,
) -> Fraction:
    """Hardened Tier-2 exact all-orders MDS collision bound (requires twirling or N_1=0 proof)."""
    if not twirling_justified:
        raise ValueError("C73-UNJUSTIFIED-MIXING: Tier-2 MDS mixing requires explicit basis twirling or N_1=0 proof")
    if p_blk <= 0:
        return Fraction(0, 1)
    t = (d - 1) // 2
    nm = noise_model.strip()
    if nm == "IID-Dep":
        one_minus_p = Fraction(1, 1) - p_blk
        tot = Fraction(0, 1)
        for e in range(t + 1, n + 1):
            alpha = alpha_mld_mds(n, d, q, e) if e < d else Fraction(1, 1)
            tot += alpha * comb(n, e) * (p_blk ** e) * (one_minus_p ** (n - e))
        return min(Fraction(1, 1), tot)
    if nm == "LS":
        cur_max = Fraction(0, 1)
        alphas: dict[int, Fraction] = {}
        for e in range(t + 1, d + 1):
            cur_max = max(cur_max, alpha_mld_mds(n, d, q, e))
            alphas[e] = cur_max
        tot = alphas[t + 1] * comb(n, t + 1) * (p_blk ** (t + 1))
        for e in range(t + 2, d + 1):
            diff = alphas[e] - alphas[e - 1]
            if diff > 0:
                tot += diff * comb(n, e) * (p_blk ** e)
        return min(Fraction(1, 1), tot)
    raise ValueError(f"Unsupported noise_model {noise_model!r}")


# =====================================================================
# Section 4.3 Cat-Prep, TLF, Remark 13 & Fubini Hardening
# =====================================================================

def stirling2(n: int, k: int) -> int:
    if n == 0 and k == 0:
        return 1
    if n <= 0 or k <= 0 or k > n:
        return 0
    dp = [[0] * (k + 1) for _ in range(n + 1)]
    dp[0][0] = 1
    for i in range(1, n + 1):
        for j in range(1, min(i, k) + 1):
            dp[i][j] = dp[i - 1][j - 1] + j * dp[i - 1][j]
    return dp[n][k]


def fubini_tilde_exact(b: int, q_rej: Fraction) -> Fraction:
    """Geometric-hardened ordered-Bell Fubini factor B_tilde_b(q_rej) (Eq. 255)."""
    if b < 0:
        raise ValueError(f"Fubini order b must be >= 0, got {b}")
    if b == 0:
        return Fraction(1, 1)
    if q_rej >= 1:
        raise ValueError(f"q_rej must be < 1 for finite retry renewal, got {q_rej}")
    if q_rej < 0:
        raise ValueError(f"q_rej must be >= 0, got {q_rej}")
    denom = Fraction(1, 1) - q_rej
    tot = Fraction(0, 1)
    fact = 1
    for k in range(1, b + 1):
        fact *= k
        tot += Fraction(stirling2(b, k) * fact) / (denom ** k)
    return tot


def hardened_per_symbol_env(
    sym_rates_by_nu: Sequence[Mapping[int, Fraction]] | Fraction,
    q: int | None = None,
) -> Fraction:
    """Compute symmetric per-symbol envelope sum_{mu != 0} max_nu P[Meas, mu | nu]."""
    if isinstance(sym_rates_by_nu, Fraction):
        return sym_rates_by_nu
    if not sym_rates_by_nu:
        raise ValueError("sym_rates_by_nu must be nonempty")
    all_mus: set[int] = set()
    for row in sym_rates_by_nu:
        for mu in row:
            if mu != 0:
                all_mus.add(mu)
    if q is not None and any(mu < 1 or mu >= q for mu in all_mus):
        raise ValueError("Nonzero field symbols must lie in 1..q-1")
    return sum((max(row.get(mu, Fraction(0, 1)) for row in sym_rates_by_nu) for mu in all_mus), Fraction(0, 1))


def hardened_cat_prep_bounds(
    n: int,
    R: int,
    p_1: Fraction,
    p_3: Fraction,
    p_ft: Fraction,
    p_zz: Fraction,
) -> dict[str, object]:
    """Exact conditional cat-prep bounds dividing joint errors by p_{acc,cat}^{lo} (Eqs. 25, 27)."""
    if R < 1 or n < 3:
        raise ValueError(f"Need n >= 3 and R >= 1, got n={n}, R={R}")
    p_acc_cat_lo = (
        ((Fraction(1, 1) - p_1) ** (n // 2))
        * ((Fraction(1, 1) - p_3) ** ((n + 1) // 2 - 1))
        * ((Fraction(1, 1) - p_ft) ** (R * (n - 1)))
    )
    if p_acc_cat_lo <= 0:
        raise ValueError("Certified cat-prep acceptance lower bound dropped to <= 0")
    n_zz = 2 * R * (n - 1)
    cond_wt_ge = {
        w: min(Fraction(1, 1), binom_tail_exact(n_zz, w, p_zz) / p_acc_cat_lo)
        for w in range(1, R + 1)
    }
    prep_fail = Fraction(1, 1) - ((Fraction(1, 1) - p_1) ** (n // 2)) * ((Fraction(1, 1) - p_3) ** ((n + 1) // 2 - 1))
    ft_round_fail = Fraction(1, 1) - ((Fraction(1, 1) - p_ft) ** (n - 1))
    gt_R_joint = min(Fraction(1, 1), prep_fail * (ft_round_fail ** R) + binom_tail_exact(n_zz, R + 1, p_zz))
    gt_R_cond = min(Fraction(1, 1), gt_R_joint / p_acc_cat_lo)
    return {
        "p_acc_cat_lo": p_acc_cat_lo,
        "eps_cat_xwt_ge_cond": cond_wt_ge,
        "eps_cat_gt_R_joint": gt_R_joint,
        "eps_cat_gt_R_cond": gt_R_cond,
    }


def hardened_tlf3_bound(d: int, M: int, q: int, p_cat_max: Fraction) -> Fraction:
    """Exact Eq. (244) all-orders TLF Case-3 bound under symmetric per-symbol envelope."""
    if p_cat_max <= 0:
        return Fraction(0, 1)
    tot = Fraction(0, 1)
    for w in range(M + 1, d - 1 + M + 1):
        n_mds = mds_weight_enumerator(w, d - 1 + M, M + 1, q) // comb(d - 1 + M, w)
        inner = Fraction(comb(d - 1, w) * (q - 1), (q - 1) ** w)
        for s1 in range(1, min(w - 1, d - 1) + 1):
            inner += Fraction(comb(d - 1, s1) * comb(M, w - s1), (q - 1) ** s1)
        tot += Fraction(n_mds, q - 1) * (p_cat_max ** w) * inner
    return min(Fraction(1, 1), tot)


def hardened_remark13_bound(d: int, M: int, p_cons: Fraction, p_cat_max: Fraction) -> Fraction:
    """Widened all-orders Remark 13 bound covering all patterns outside Cases 1-3 (Eq. 249)."""
    L = d - 1 + M
    term_a = binom_tail_exact(L, 2, p_cons)
    term_b = (Fraction(1, 1) - ((Fraction(1, 1) - p_cons) ** L)) * (
        Fraction(1, 1) - ((Fraction(1, 1) - p_cat_max) ** L)
    )
    return min(Fraction(1, 1), term_a + term_b)
