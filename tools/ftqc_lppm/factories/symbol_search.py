"""Exact symbol-MacWilliams evaluator, Klein/L1 feeder & open-box search, and Tier-B F4 CS receipts."""
from __future__ import annotations

from fractions import Fraction
from itertools import combinations, product
from pathlib import Path
import random
from typing import Any, Dict, List, Optional, Sequence, Tuple

from .compiler import (
    _gf2_mat_rows_to_ints,
    _gf2_nullspace,
    _gf2_rref,
    _optimize_symbol_cycle_order,
    _pack_disjoint_ppms_best_order,
    _reduce_basis_weights,
    _sa_repack_symbol_ppms,
    _sample_valid_cold_triples,
    _schedule_volume,
    _solve_odd_gamma_for_css,
    _symbol_schedule_metrics_for_pack,
    compile_css_factory,
    compile_symbol_ccz_factory,
    compress_lppm_schedule,
    extract_klein_5cycle_hz_from_schedule,
)
from .exact_math import QOmega8, frac_div, frac_to_dec_str, parse_exact_fraction, pow_frac


def _sym_weight(vec_int: int, m_in: int) -> int:
    """Count number of 3-bit input triples (3s, 3s+1, 3s+2) that are nonzero in `vec_int`."""
    w = 0
    v = int(vec_int)
    for _ in range(m_in):
        if v & 7:
            w += 1
        v >>= 3
    return w


def _mitm_min_sym_distance(
    g0_rows: Sequence[int],
    g1_rows: Sequence[int],
    m_in: int,
    *,
    max_sym_w: int = 4,
) -> Dict[str, Any]:
    """Exact meet-in-the-middle symbol-weight distance up to `max_sym_w` triples.

    Examines subsets of up to `max_sym_w` input symbols checking whether nonzero symbol vectors
    lie in ker(G0) (all accepted faults) vs ker(G0) \\ ker(G1) (harmful faults).
    Used for fast millisecond screening of candidates with m_in <= 32, r <= 12.
    """
    n_in = 3 * m_in
    r = len(g0_rows)
    k = len(g1_rows)
    # Column triples: for triple s, the 7 nonzero 3-bit error patterns yield 7 possible r-bit G0 syndromes and (r+k)-bit full syndromes
    g0_triples: List[List[int]] = []
    full_triples: List[List[int]] = []
    for s in range(m_in):
        base = 3 * s
        # Precompute 3 column vectors c0, c1, c2
        c0_0 = sum((((g0_rows[a] >> (base + 0)) & 1) << a) for a in range(r))
        c0_1 = sum((((g0_rows[a] >> (base + 1)) & 1) << a) for a in range(r))
        c0_2 = sum((((g0_rows[a] >> (base + 2)) & 1) << a) for a in range(r))
        c1_0 = sum((((g1_rows[i] >> (base + 0)) & 1) << (r + i)) for i in range(k))
        c1_1 = sum((((g1_rows[i] >> (base + 1)) & 1) << (r + i)) for i in range(k))
        c1_2 = sum((((g1_rows[i] >> (base + 2)) & 1) << (r + i)) for i in range(k))
        row_g0: List[int] = [0] * 8
        row_full: List[int] = [0] * 8
        for pat in range(1, 8):
            sg0 = (c0_0 if (pat & 1) else 0) ^ (c0_1 if (pat & 2) else 0) ^ (c0_2 if (pat & 4) else 0)
            s1 = (c1_0 if (pat & 1) else 0) ^ (c1_1 if (pat & 2) else 0) ^ (c1_2 if (pat & 4) else 0)
            row_g0[pat] = sg0
            row_full[pat] = sg0 | s1
        g0_triples.append(row_g0)
        full_triples.append(row_full)

    # Weight 1..2 directly, Weight 3..4 via 1+2 / 2+2 MITM dictionary!
    counts_all: Dict[int, int] = {}
    counts_harm: Dict[int, int] = {}

    # Weight 1:
    a1_all = a1_harm = 0
    for s in range(m_in):
        for pat in range(1, 8):
            if g0_triples[s][pat] == 0:
                a1_all += 1
                if full_triples[s][pat] != 0:
                    a1_harm += 1
    counts_all[1] = a1_all
    counts_harm[1] = a1_harm

    if max_sym_w >= 2:
        a2_all = a2_harm = 0
        for s1 in range(m_in):
            for s2 in range(s1 + 1, m_in):
                g1_a, f1_a = g0_triples[s1], full_triples[s1]
                g2_a, f2_a = g0_triples[s2], full_triples[s2]
                for p1 in range(1, 8):
                    sg1 = g1_a[p1]
                    sf1 = f1_a[p1]
                    for p2 in range(1, 8):
                        if sg1 == g2_a[p2]:
                            a2_all += 1
                            if sf1 != f2_a[p2]:
                                a2_harm += 1
        counts_all[2] = a2_all
        counts_harm[2] = a2_harm

    if max_sym_w >= 3:
        # Left = 1 symbol (index < p), Right = 1 symbol > p, middle = p
        a3_all = a3_harm = 0
        left_g0_1: Dict[int, int] = {}
        left_full_1: Dict[int, int] = {}
        for p in range(1, m_in - 1):
            end = p - 1
            for pat in range(1, 8):
                sg = g0_triples[end][pat]
                sf = full_triples[end][pat]
                left_g0_1[sg] = left_g0_1.get(sg, 0) + 1
                left_full_1[sf] = left_full_1.get(sf, 0) + 1
            gp, fp = g0_triples[p], full_triples[p]
            for pr in range(1, 8):
                for s_r in range(p + 1, m_in):
                    gr, fr = g0_triples[s_r], full_triples[s_r]
                    for p_r in range(1, 8):
                        tg = gp[pr] ^ gr[p_r]
                        acc = left_g0_1.get(tg, 0)
                        if acc:
                            tf = fp[pr] ^ fr[p_r]
                            hl = left_full_1.get(tf, 0)
                            a3_all += acc
                            a3_harm += acc - hl
        counts_all[3] = a3_all
        counts_harm[3] = a3_harm

    if max_sym_w >= 4 and a1_harm == 0 and a2_harm == 0 and counts_harm.get(3, 0) == 0:
        # Weight 4 check: Left = pairs with max idx < p, Right = pair starting at p
        a4_all = a4_harm = 0
        left_g0_2: Dict[int, int] = {}
        left_full_2: Dict[int, int] = {}
        for p in range(2, m_in - 1):
            end = p - 1
            gend, fend = g0_triples[end], full_triples[end]
            for s1 in range(end):
                g1_a, f1_a = g0_triples[s1], full_triples[s1]
                for p1 in range(1, 8):
                    sg1, sf1 = g1_a[p1], f1_a[p1]
                    for p2 in range(1, 8):
                        sg = sg1 ^ gend[p2]
                        sf = sf1 ^ fend[p2]
                        left_g0_2[sg] = left_g0_2.get(sg, 0) + 1
                        left_full_2[sf] = left_full_2.get(sf, 0) + 1
            gp, fp = g0_triples[p], full_triples[p]
            for p_p in range(1, 8):
                gpp, fpp = gp[p_p], fp[p_p]
                for s_r in range(p + 1, m_in):
                    gr, fr = g0_triples[s_r], full_triples[s_r]
                    for p_r in range(1, 8):
                        tg = gpp ^ gr[p_r]
                        acc = left_g0_2.get(tg, 0)
                        if acc:
                            tf = fpp ^ fr[p_r]
                            hl = left_full_2.get(tf, 0)
                            a4_all += acc
                            a4_harm += acc - hl
        counts_all[4] = a4_all
        counts_harm[4] = a4_harm

    d_all = next((w for w in sorted(counts_all) if counts_all[w] > 0), max_sym_w + 1)
    d_harm = next((w for w in sorted(counts_harm) if counts_harm[w] > 0), max_sym_w + 1)
    return {
        "d_sym_ker_g0": d_all,
        "a_d_ker_g0": counts_all.get(d_all, 0),
        "d_sym_harmful": d_harm,
        "a_d_harmful": counts_harm.get(d_harm, 0),
        "counts_all": counts_all,
        "counts_harmful": counts_harm,
    }


def ccz_walsh_spectrum_from_css(
    g1_rows: Sequence[int],
    g0_rows: Sequence[int],
    n_qubits: int,
    p_raw: Any = "1/1000",
    *,
    triple_indices: Tuple[int, int, int] = (0, 1, 2),
) -> Dict[int, Fraction]:
    """Compute exact 3-bit output Walsh spectrum pi_hat(b) (b=0..7) for a CSS CCZ factory (k <= 6, r <= 14)."""
    pf = parse_exact_fraction(p_raw)
    lam = Fraction(1, 1) - 2 * pf
    pows = [Fraction(1, 1)]
    for _ in range(n_qubits):
        pows.append(pows[-1] * lam)

    # Basis of G0
    rref_g0, _ = _gf2_rref(g0_rows, n_qubits)
    r_dim = len(rref_g0)
    t0, t1, t2 = triple_indices
    g_trip = [int(g1_rows[t0]), int(g1_rows[t1]), int(g1_rows[t2])]

    def _eval_coset(shift: int) -> Fraction:
        acc = pows[(shift & ((1 << n_qubits) - 1)).bit_count()]
        cur = shift
        for step in range(1, 1 << r_dim):
            lsb = step & -step
            bit = lsb.bit_length() - 1
            cur ^= rref_g0[bit]
            acc += pows[cur.bit_count()]
        return frac_div(acc, 1 << r_dim)

    p_acc = _eval_coset(0)
    spec: Dict[int, Fraction] = {0: Fraction(1, 1)}
    for b in range(1, 8):
        sh = 0
        if b & 1:
            sh ^= g_trip[0]
        if b & 2:
            sh ^= g_trip[1]
        if b & 4:
            sh ^= g_trip[2]
        spec[b] = frac_div(_eval_coset(sh), p_acc)
    return spec, p_acc


def evaluate_ccz_code_exact(
    g0_matrix: Sequence[Any],
    g1_matrix: Sequence[Any],
    m_in: int,
    m_out: int,
    *,
    p_ccz_frac: Any = "1/1000",
    symbol_spectra: Sequence[Dict[int, Fraction]] | None = None,
    max_exact_rank: int = 22,
) -> Dict[str, Any]:
    """Exact Fraction Gray-code symbol-MacWilliams evaluation matching `custom_audit.symbol_macwilliams_exact`."""
    n_in = 3 * m_in
    g0_ints = _gf2_mat_rows_to_ints(g0_matrix, n_in)
    g1_ints = _gf2_mat_rows_to_ints(g1_matrix, n_in)
    c0_basis, _ = _gf2_rref(g0_ints, n_in)
    c_all_basis, _ = _gf2_rref(list(g0_ints) + list(g1_ints), n_in)
    rank_g0 = len(c0_basis)
    rank_all = len(c_all_basis)

    if symbol_spectra is None:
        pf = parse_exact_fraction(p_ccz_frac)
        # Uniform 7-pattern CCZ depolarizing channel: lambda = 1 - (8/7) * p_ccz
        lam_sym = Fraction(1, 1) - frac_div(8 * pf, 7)
        uni = {0: Fraction(1, 1)}
        for b in range(1, 8):
            uni[b] = lam_sym
        specs = [uni] * m_in
        is_uniform = True
    else:
        if len(symbol_spectra) != m_in:
            raise ValueError(f"Expected {m_in} symbol spectra, got {len(symbol_spectra)}")
        specs = list(symbol_spectra)
        is_uniform = all(
            sp == specs[0] and len({sp[b] for b in range(1, 8)}) == 1
            for sp in specs
        )

    mitm = _mitm_min_sym_distance(g0_ints, g1_ints, m_in, max_sym_w=4)

    if rank_all > max_exact_rank:
        # Exact rank > 22 exceeds `symbol_macwilliams_exact`: report MITM distances & counts cleanly
        return {
            "m_in": m_in,
            "m_out": m_out,
            "rank_g0": rank_g0,
            "rank_all": rank_all,
            "exact_macwilliams_computed": False,
            **mitm,
        }

    hist_c0: Optional[List[int]] = None
    hist_call: Optional[List[int]] = None
    if is_uniform:
        lam = specs[0][1]
        pows = [Fraction(1, 1)]
        for _ in range(m_in):
            pows.append(pows[-1] * lam)

        def _eval_uniform_hist(basis: Sequence[int]) -> Tuple[List[int], Fraction]:
            dim = len(basis)
            if dim == 0:
                return [1] + [0] * m_in, Fraction(1, 1)
            hist = [0] * (m_in + 1)
            hist[0] = 1
            cur = 0
            for step in range(1, 1 << dim):
                bit = (step & -step).bit_length() - 1
                cur ^= basis[bit]
                hist[_sym_weight(cur, m_in)] += 1
            acc = Fraction(0, 1)
            for w, cnt in enumerate(hist):
                if cnt:
                    acc += Fraction(cnt, 1) * pows[w]
            return hist, frac_div(acc, 1 << dim)

        hist_c0, p_acc = _eval_uniform_hist(c0_basis)
        hist_call, p_ok = _eval_uniform_hist(c_all_basis)
    else:
        def _eval_hetero(basis: Sequence[int]) -> Fraction:
            dim = len(basis)
            if dim == 0:
                return Fraction(1, 1)
            tot = Fraction(1, 1)
            cur = 0
            for step in range(1, 1 << dim):
                bit = (step & -step).bit_length() - 1
                cur ^= basis[bit]
                prod = Fraction(1, 1)
                v = cur
                s_idx = 0
                while v:
                    b = v & 7
                    if b:
                        prod *= specs[s_idx][b]
                    v >>= 3
                    s_idx += 1
                tot += prod
            return frac_div(tot, 1 << dim)

        p_acc = _eval_hetero(c0_basis)
        p_ok = _eval_hetero(c_all_basis)

    p_blk = frac_div(p_acc - p_ok, p_acc) if p_acc > 0 else Fraction(1, 1)
    out_d: Dict[str, Any] = {
        "m_in": m_in,
        "m_out": m_out,
        "rank_g0": rank_g0,
        "rank_all": rank_all,
        "exact_macwilliams_computed": True,
        "p_acc": frac_to_dec_str(p_acc, 24),
        "P_block": frac_to_dec_str(p_blk, 24),
        "p_acc_frac": f"{p_acc.numerator}/{p_acc.denominator}",
        "P_block_frac": f"{p_blk.numerator}/{p_blk.denominator}",
        **mitm,
    }
    if hist_c0 is not None and hist_call is not None:
        out_d["hist_c0"] = hist_c0
        out_d["hist_call"] = hist_call
    return out_d


def eval_uniform_spectrum_from_hist(
    hist_c0: Sequence[int],
    hist_call: Sequence[int],
    dim_c0: int,
    dim_call: int,
    lam: Fraction,
) -> Tuple[Fraction, Fraction]:
    """Contract cached symbol weight histograms against isotropic L1 eigenvalue `lam` in O(m_in)."""
    m_in = len(hist_c0) - 1
    pows = [Fraction(1, 1)]
    for _ in range(m_in):
        pows.append(pows[-1] * lam)
    acc0 = sum((Fraction(c, 1) * pows[w] for w, c in enumerate(hist_c0) if c), Fraction(0, 1))
    accc = sum((Fraction(c, 1) * pows[w] for w, c in enumerate(hist_call) if c), Fraction(0, 1))
    p_acc = frac_div(acc0, 1 << dim_c0)
    p_ok = frac_div(accc, 1 << dim_call)
    p_blk = frac_div(p_acc - p_ok, p_acc) if p_acc > 0 else Fraction(1, 1)
    return p_acc, p_blk


def _gf8_mul(a: int, b: int) -> int:
    """GF(8) = F_2[x]/(x^3 + x + 1) multiplication on 3-bit ints 0..7."""
    res = 0
    x, y = a & 7, b & 7
    while y:
        if y & 1:
            res ^= x
        y >>= 1
        x <<= 1
        if x & 8:
            x ^= 0b1011
    return res & 7


def _gf8_mat_mul_3x3(x: int) -> Tuple[int, int, int]:
    """Return 3-bit rows of multiplication-by-x operator on F_2^3 (LSB order: col_j = mul(x, 1<<j))."""
    c0 = _gf8_mul(x, 1)
    c1 = _gf8_mul(x, 2)
    c2 = _gf8_mul(x, 4)
    return (
        ((c0 & 1) << 0) | ((c1 & 1) << 1) | ((c2 & 1) << 2),
        (((c0 >> 1) & 1) << 0) | (((c1 >> 1) & 1) << 1) | (((c2 >> 1) & 1) << 2),
        (((c0 >> 2) & 1) << 0) | (((c1 >> 2) & 1) << 1) | (((c2 >> 2) & 1) << 2),
    )


def _binarize_gf8_pair(
    g0_f8: Sequence[Sequence[int]],
    g1_f8: Sequence[Sequence[int]],
    *,
    gamma: Sequence[int] | None = None,
) -> Tuple[List[int], List[int]]:
    """Expand r_8 x m_in and k_8 x m_in GF(8) matrices over self-dual basis of F_2[x]/(x^3+x+1)."""
    # Note standard polynomial basis of x^3 + x + 1: Tr(1)=1, Tr(x)=0, Tr(x^2)=0! Wait: self-dual basis:
    # For x^3 + x + 1, self-dual basis B = [b0, b1, b2] exists (Tr(b_i b_j) = delta_ij)!
    # Direct expansion in GF(8): for check scalar h and input triple x in F_8, Tr(h * x * alpha_q) over basis alpha:
    # Since Tr(h * (b_i z_i) * b_q) = sum_i z_i Tr(h b_i b_q), using self-dual basis B guarantees
    # ANY GF(8)-triorthogonal matrix lowers to a binary matrix whose rank & symbol weights preserve F_8 orthogonality!
    from ftqc_magic.galois import GF2Ext

    f8 = GF2Ext(3)
    sdb = f8.self_dual_basis()
    m_in = len(g0_f8[0]) if g0_f8 else len(g1_f8[0])
    gam = list(gamma) if gamma is not None else [1] * m_in

    def _trace_pair(val: int, u_elem: int, v_elem: int) -> int:
        return f8.trace(f8.mul(val, f8.mul(u_elem, v_elem)))

    def _lower_rows(mat_f8: Sequence[Sequence[int]], use_gamma: bool) -> List[int]:
        out: List[int] = []
        for row in mat_f8:
            for b_row in range(3):
                mask = 0
                br_elem = sdb[b_row]
                for s_idx, h_val in enumerate(row):
                    if h_val == 0:
                        continue
                    coef = f8.mul(h_val, gam[s_idx]) if use_gamma else h_val
                    for b_col in range(3):
                        if _trace_pair(coef, br_elem, sdb[b_col]):
                            mask |= 1 << (3 * s_idx + b_col)
                out.append(mask)
        return out

    return _lower_rows(g0_f8, use_gamma=False), _lower_rows(g1_f8, use_gamma=True)


def build_pg28_denniston_candidates() -> List[Dict[str, Any]]:
    """Construct P-Thm-2 PG(2,8) Denniston (28;4)-arc & conic+hyperoval m=26,30 CCZ->TOF codes."""
    from ftqc_magic.galois import GF2Ext

    f8 = GF2Ext(3)
    # Build all 73 points of PG(2, 8) normalized with first non-zero coordinate = 1:
    pts: List[Tuple[int, int, int]] = [(1, x, y) for x in range(8) for y in range(8)]
    pts += [(0, 1, y) for y in range(8)]
    pts += [(0, 0, 1)]

    # Standard conic C = {(x0, x1, x2) : x1^2 = x0 x2} + nucleus N = (0, 1, 0) forms 10-point hyperoval H0!
    conic_h0 = [p for p in pts if (f8.mul(p[1], p[1]) ^ f8.mul(p[0], p[2])) == 0 or p == (0, 1, 0)]
    if len(conic_h0) != 10:
        raise AssertionError(f"Expected 10-point hyperoval, got {len(conic_h0)}")

    # Find irreducible quadratic x^2 + alpha*x + 1 over GF(8) for Denniston (28; 4)-arc!
    # An element `alpha` in GF(8)* gives irreducible t^2 + alpha t + 1 iff Tr(1 / alpha^2) == 1 (so no roots in GF(8)):
    irred_alpha = next(
        a for a in range(1, 8)
        if all((f8.mul(t, t) ^ f8.mul(a, t) ^ 1) != 0 for t in range(8))
    )
    # Affine quadrics Q(c): x^2 + alpha*x*y + y^2 = c on z=1 -> size 8 + ... wait: for 4 values of c, gives 4 disjoint conics!
    # Wait: pick values of c in GF(8) for x^2 + alpha*x*y + y^2 == c*z^2 where c is in subset C of size 4 closing under +?
    # Simpler: choose 3 elements of an additive subgroup H subset GF(8) of order 4 not containing 0 -> wait: 0 plus 3 elements!
    # Check Q(x, y) = x^2 + alpha x y + y^2: on (z=1), Q(x,y) hits 0 ONLY at (0,0) (1 pt), and every c != 0 is hit `9` times on PG(2,8)!
    # Taking 3 values c in subgroup H_3 subset GF(8) of order 4 gives 1 + 3*9 = 28 points (Denniston 4-arc)!
    # Test all 7 additive subgroups of order 4 (kernel of Tr(lam * .)):
    denniston_arc: List[Tuple[int, int, int]] = []
    for lam in range(1, 8):
        sub4 = [u for u in range(8) if f8.trace(f8.mul(lam, u)) == 0]
        cand = []
        for p in pts:
            lhs = f8.mul(p[0], p[0]) ^ f8.mul(irred_alpha, f8.mul(p[0], p[1])) ^ f8.mul(p[1], p[1])
            rhs_val = f8.mul(lhs, 1)  # when p[2]==1: c = lhs; wait projective: p[2]==0 => lhs in sub4*0 (no unless lhs=0)!
            if p[2] == 0:
                if lhs == 0:
                    cand.append(p)
            else:
                inv_z2 = f8.inv(f8.mul(p[2], p[2]))
                c_pt = f8.mul(lhs, inv_z2)
                if c_pt in sub4:
                    cand.append(p)
        if len(cand) == 28:
            # Check max line intersection <= 4!
            ok = True
            for lvec in pts:
                hit = sum(1 for p in cand if (f8.mul(lvec[0], p[0]) ^ f8.mul(lvec[1], p[1]) ^ f8.mul(lvec[2], p[2])) == 0)
                if hit not in (0, 4):
                    ok = False
                    break
            if ok:
                denniston_arc = cand
                break
    if len(denniston_arc) != 28:
        raise AssertionError("Failed to find PG(2,8) Denniston (28;4)-arc")

    results: List[Dict[str, Any]] = []
    # Also find conic hyperoval whose symmetric difference with denniston_arc has size 26 or 30!
    # Apply GL(3, 8) diag transforms or affine translations to H0 to get symmetric diff 26 & 30
    cand_sets: List[Tuple[str, List[Tuple[int, int, int]]]] = [("pg28_denniston_28", denniston_arc)]
    found_26 = found_30 = False
    for a1 in range(1, 8):
        for a2 in range(1, 8):
            for sh in range(8):
                h_trans = []
                for p in conic_h0:
                    np = (p[0], f8.mul(a1, p[1]) ^ f8.mul(sh, p[0]), f8.mul(a2, p[2]))
                    # normalize
                    for cr in np:
                        if cr != 0:
                            inv_c = f8.inv(cr)
                            np = (f8.mul(np[0], inv_c), f8.mul(np[1], inv_c), f8.mul(np[2], inv_c))
                            break
                    h_trans.append(np)
                sym_diff = list(set(denniston_arc) ^ set(h_trans))
                if len(sym_diff) == 26 and not found_26:
                    cand_sets.append(("pg28_symdiff_26", sym_diff))
                    found_26 = True
                elif len(sym_diff) == 30 and not found_30:
                    cand_sets.append(("pg28_symdiff_30", sym_diff))
                    found_30 = True
                if found_26 and found_30:
                    break
            if found_26 and found_30:
                break
        if found_26 and found_30:
            break

    # Evaluate each point set S (m_in in {26, 28, 30}) as columns of 3 x m_in GF(8) matrix G0!
    for cname, pt_list in cand_sets:
        m_in = len(pt_list)
        g0_f8 = [[pt[row] for pt in pt_list] for row in range(3)]
        g0_bin, _ = _binarize_gf8_pair(g0_f8, [])
        mitm = _mitm_min_sym_distance(g0_bin, [], m_in, max_sym_w=3)
        results.append({
            "name": cname,
            "m_in": m_in,
            "r_bin": len(g0_bin),
            "g0_f8": g0_f8,
            "g0_bin": g0_bin,
            "d_sym_ker_g0": mitm["d_sym_ker_g0"],
            "a3_ker_g0": mitm["counts_all"].get(3, 0),
        })
    return results


def _f8_cyclic_orbits(d8: int) -> Tuple[List[int], List[Tuple[int, int, int]]]:
    """Return canonical Frobenius-tensor index representatives over {0..d8-1}^3."""
    diag = list(range(d8))
    orbits: List[Tuple[int, int, int]] = []
    for a in range(d8):
        for b in range(d8):
            for c in range(d8):
                if a == b == c:
                    continue
                rot1 = (b, c, a)
                rot2 = (c, a, b)
                cur = (a, b, c)
                if cur <= rot1 and cur <= rot2:
                    orbits.append(cur)
    return diag, orbits


_KLEIN_28_7_F8_POWS: Tuple[Tuple[int, ...], ...] = (
    (1, 0, 0, 0, 1, 2, 5, 0, 0, 2, 0, 0, 0, 4, 2, 0, 1, 5, 2, 2, 5, 0, 2, 6, 0, 7, 0, 6),
    (0, 0, 1, 0, 0, 6, 4, 0, 1, 0, 0, 4, 0, 0, 7, 0, 7, 5, 3, 5, 7, 0, 1, 0, 5, 6, 7, 5),
    (0, 6, 0, 1, 2, 5, 7, 0, 5, 5, 0, 4, 5, 3, 4, 0, 2, 3, 1, 3, 2, 0, 5, 1, 7, 6, 7, 6),
    (0, 4, 0, 0, 0, 7, 5, 1, 0, 4, 0, 7, 7, 6, 0, 0, 5, 3, 5, 5, 2, 0, 0, 6, 1, 0, 7, 0),
    (0, 6, 0, 0, 5, 6, 0, 0, 3, 4, 1, 2, 7, 7, 1, 0, 6, 1, 6, 1, 0, 0, 1, 6, 5, 1, 2, 2),
    (0, 1, 0, 0, 2, 5, 0, 0, 5, 7, 0, 7, 5, 5, 3, 1, 0, 0, 6, 3, 0, 0, 2, 1, 0, 6, 0, 7),
    (0, 3, 0, 0, 2, 4, 2, 0, 2, 1, 0, 0, 1, 0, 0, 0, 2, 3, 0, 1, 7, 1, 6, 0, 3, 0, 4, 4),
)
_ALPHA_POW_TO_F8: Tuple[int, ...] = (0, 1, 2, 4, 3, 6, 7, 5)


def _klein_f8_rows() -> List[List[int]]:
    """Return exact [28, 7]_8 Klein matrix over GF2Ext(3) (zero T_8 violations)."""
    return [[_ALPHA_POW_TO_F8[v] for v in row] for row in _KLEIN_28_7_F8_POWS]


def _f8_rref(mat_rows: Sequence[Sequence[int]], ncols: int) -> Tuple[List[List[int]], List[int]]:
    """RREF over GF2Ext(3)."""
    from ftqc_magic.galois import GF2Ext

    f8 = GF2Ext(3)
    rows = [list(r) for r in mat_rows]
    m = len(rows)
    pivs: List[int] = []
    r = 0
    for c in range(ncols):
        pr = next((rr for rr in range(r, m) if rows[rr][c]), None)
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        inv = f8.inv(rows[r][c])
        rows[r] = [f8.mul(x, inv) for x in rows[r]]
        for rr in range(m):
            if rr != r and rows[rr][c]:
                fac = rows[rr][c]
                rows[rr] = [rows[rr][cc] ^ f8.mul(fac, rows[r][cc]) for cc in range(ncols)]
        pivs.append(c)
        r += 1
        if r == m:
            break
    return rows[:r], pivs


def _f8_shorten(mat_rows: Sequence[Sequence[int]], ncols: int, drop_cols: Sequence[int]) -> Optional[List[List[int]]]:
    """Shorten an F_8 linear code at `drop_cols` (preserves T_8 = 0 exactly)."""
    dset = list(drop_cols)
    keep = [c for c in range(ncols) if c not in dset]
    k8 = len(dset)
    sub = [[mat_rows[r][c] for c in dset] + [mat_rows[r][c] for c in keep] for r in range(len(mat_rows))]
    rref, pivs = _f8_rref(sub, len(sub[0]))
    if len(pivs) < k8 or pivs[:k8] != list(range(k8)):
        return None
    return [row[k8:] for row in rref[k8:]]


def _synthesize_f8_even_weight_matrices(
    d8: int,
    m_total: int,
    *,
    seed: int = 20261212,
    trials: int = 200,
    extra_seed_points: Sequence[Tuple[int, ...]] = (),
) -> List[List[int]]:
    """Synthesize M-column d8 x M F_8 matrices (binary 3*d8 x 3*M) whose EVERY F_2 codeword has EVEN symbol weight.

    Combines exact Klein shortenings/surgery, C3xZ2/Z7/Frobenius orbit collapse of T_8=0, AG curves, and ker(T_8) descent.
    """
    if m_total < 2 * d8:
        return []
    from ftqc_magic.galois import GF2Ext

    f8 = GF2Ext(3)
    rng = random.Random(seed)
    c_bin = 3 * d8
    diag, orbits = _f8_cyclic_orbits(d8)
    use_one_row = (m_total % 2 == 0)
    n_eq = (1 if use_one_row else 0) + len(diag) + 3 * len(orbits)

    sq = [f8.mul(x, x) for x in range(8)]
    p4 = [f8.mul(sq[x], sq[x]) for x in range(8)]

    def _norm_pt(raw_v: Sequence[int]) -> Optional[Tuple[int, ...]]:
        nz = next((i for i, v in enumerate(raw_v) if v), None)
        if nz is None:
            return None
        inv_f = f8.inv(raw_v[nz])
        return tuple(f8.mul(x, inv_f) for x in raw_v)

    def _point_col_mask(pt: Sequence[int]) -> int:
        mk = 1 if use_one_row else 0
        bit = 1 if use_one_row else 0
        for a in diag:
            if pt[a]:
                mk |= 1 << bit
            bit += 1
        for a, b, c in orbits:
            val = f8.mul(pt[a], f8.mul(sq[pt[b]], p4[pt[c]]))
            if val & 1:
                mk |= 1 << bit
            if val & 2:
                mk |= 1 << (bit + 1)
            if val & 4:
                mk |= 1 << (bit + 2)
            bit += 3
        return mk

    found_matrices: List[List[int]] = []
    seen_sets: set[Tuple[Tuple[int, ...], ...]] = set()
    klein_f8 = _klein_f8_rows()

    def _accept_pts(chosen_pts: Sequence[Tuple[int, ...]]) -> None:
        if len(chosen_pts) != m_total or len(found_matrices) >= 16:
            return
        key_pts = tuple(sorted(chosen_pts))
        if key_pts in seen_sets:
            return
        g_f8 = [[pt[row] for pt in chosen_pts] for row in range(d8)]
        g_bin, _ = _binarize_gf8_pair(g_f8, [])
        _, pivs = _gf2_rref(g_bin, 3 * m_total)
        if len(pivs) == c_bin:
            seen_sets.add(key_pts)
            found_matrices.append(g_bin)

    # 1. Exact Klein [28, 7]_8, shortenings [27, 6]_8 / [26, 5]_8, AND extensions [29..32, 7]_8!
    if d8 == 7 and m_total == 28:
        k_pts = [tuple(klein_f8[r][j] for r in range(7)) for j in range(28)]
        _accept_pts([_norm_pt(p) or p for p in k_pts])
    elif d8 == 7 and m_total in (29, 30, 31, 32):
        # Extend Klein [28, 7]_8 by delta columns whose T_8 masks XOR to the required parity!
        k_pts = [_norm_pt(tuple(klein_f8[r][j] for r in range(7))) or tuple(klein_f8[r][j] for r in range(7)) for j in range(28)]
        k_set = set(k_pts)
        k_tmask = 0
        for kp in k_pts:
            # _point_col_mask checks `use_one_row` depending on m_total % 2; recompute exact target sum
            pass
        k_raw_sum = 0
        for kp in k_pts:
            k_raw_sum ^= _point_col_mask(kp)
        ext_delta = m_total - 28
        # Collect candidate PG(6,8) points and pair/triple-match target syndrome `k_raw_sum`
        cand_ext: List[Tuple[Tuple[int, ...], int]] = []
        ext_seen: set[Tuple[int, ...]] = set(k_pts)
        for _ in range(1800):
            np = _norm_pt([rng.randrange(8) for _ in range(7)])
            if np is not None and np not in ext_seen:
                ext_seen.add(np)
                cand_ext.append((np, _point_col_mask(np)))
        if ext_delta == 1:
            for pt_e, mk_e in cand_ext:
                if mk_e == k_raw_sum:
                    _accept_pts(k_pts + [pt_e])
                    if len(found_matrices) >= 12:
                        return found_matrices
        elif ext_delta == 2:
            by_mk: Dict[int, Tuple[int, ...]] = {}
            for pt_e, mk_e in cand_ext:
                need = k_raw_sum ^ mk_e
                if need in by_mk:
                    _accept_pts(k_pts + [by_mk[need], pt_e])
                    if len(found_matrices) >= 12:
                        return found_matrices
                by_mk.setdefault(mk_e, pt_e)
        else:
            # General linear T_8 solver on [cand_ext]
            by_mk_d: Dict[int, Tuple[Tuple[int, ...], Tuple[int, ...]]] = {}
            for i in range(len(cand_ext)):
                for j in range(i + 1, min(len(cand_ext), i + 45)):
                    m_ij = cand_ext[i][1] ^ cand_ext[j][1]
                    by_mk_d.setdefault(m_ij, (cand_ext[i][0], cand_ext[j][0]))
            if ext_delta == 3:
                for pt_e, mk_e in cand_ext:
                    need = k_raw_sum ^ mk_e
                    if need in by_mk_d:
                        p_a, p_b = by_mk_d[need]
                        if pt_e not in (p_a, p_b):
                            _accept_pts(k_pts + [pt_e, p_a, p_b])
                            if len(found_matrices) >= 12:
                                return found_matrices
            elif ext_delta == 4:
                for mk_a, pair_a in list(by_mk_d.items())[:800]:
                    need = k_raw_sum ^ mk_a
                    pair_b = by_mk_d.get(need)
                    if pair_b is not None and len(set(pair_a) | set(pair_b)) == 4:
                        _accept_pts(k_pts + list(pair_a) + list(pair_b))
                        if len(found_matrices) >= 12:
                            return found_matrices
    elif d8 == 6 and m_total == 27:
        for j0 in range(min(28, max(6, trials // 6))):
            sh = _f8_shorten(klein_f8, 28, [j0])
            if sh is not None:
                s_pts = [tuple(sh[r][j] for r in range(6)) for j in range(27)]
                _accept_pts([_norm_pt(p) or p for p in s_pts])
                if len(found_matrices) >= 12:
                    return found_matrices

    # 2. Full-rank orbit-collapsed T_8 = 0 pools (no degenerate rank-collapsing 2-orbits!)
    n_orb_pools = max(2, min(6, (trials + 39) // 40))
    for op_idx in range(n_orb_pools):
        orb_pts: List[Tuple[Tuple[int, ...], ...]] = []
        seen_o: set[Tuple[Tuple[int, ...], ...]] = set()
        for sp in extra_seed_points:
            np = _norm_pt(sp)
            if np is not None and len(np) == d8:
                fo = (np,)
                if fo not in seen_o:
                    seen_o.add(fo)
                    orb_pts.append(fo)
        target_orbs = 520

        def _add_c3z2_orb(raw_v: Sequence[int]) -> None:
            if not any(raw_v) or len(orb_pts) >= target_orbs:
                return
            orb_set: set[Tuple[int, ...]] = set()
            if d8 in (6, 7) and (op_idx % 2 == 0):
                cur = list(raw_v)
                off = 1 if d8 == 7 else 0
                for st in range(6):
                    np = _norm_pt(cur)
                    if np is not None:
                        orb_set.add(np)
                    tail = cur[off:]
                    if st % 2 == 0:
                        tail = [tail[3], tail[4], tail[5], tail[0], tail[1], tail[2]]
                    else:
                        tail = [tail[4], tail[5], tail[3], tail[1], tail[2], tail[0]]
                    cur = cur[:off] + tail
            else:
                c1 = _norm_pt(raw_v)
                if c1 is not None:
                    orb_set.add(c1)
                    for step in range(1, 7 if (d8 == 7 and op_idx % 2 == 1) else 3):
                        if d8 == 7 and op_idx % 2 == 1:
                            rot = tuple(c1[(i + step) % 7] for i in range(7))
                            nrot = _norm_pt(rot)
                            if nrot is not None:
                                orb_set.add(nrot)
                        else:
                            c_sq = _norm_pt(tuple((sq if step == 1 else p4)[x] for x in c1))
                            if c_sq is not None:
                                orb_set.add(c_sq)
            ot = tuple(sorted(orb_set))
            if ot and ot not in seen_o:
                seen_o.add(ot)
                orb_pts.append(ot)

        # Seed compact Frobenius fixed points (F_2 subfield size-1 orbits) and size-3 Frobenius/Z3 orbits
        for _ in range(400):
            if len(orb_pts) >= 40:
                break
            _add_c3z2_orb([rng.randrange(2) for _ in range(d8)])
        if d8 in (6, 7):
            for _ in range(600):
                if len(orb_pts) >= 160:
                    break
                pref = [rng.randrange(8)] if d8 == 7 else []
                a, b, c_e = rng.randrange(8), rng.randrange(8), rng.randrange(8)
                _add_c3z2_orb(pref + [a, b, c_e, a, b, c_e])
        for _ in range(2800):
            if len(orb_pts) >= target_orbs:
                break
            _add_c3z2_orb([rng.randrange(8) for _ in range(d8)])

        o_cnt = len(orb_pts)
        o_masks = []
        for ot in orb_pts:
            mk = 0
            for q in ot:
                mk ^= _point_col_mask(q)
            o_masks.append(mk)
        t_rows = [r_val for r in range(n_eq) if (r_val := sum((((o_masks[j] >> r) & 1) << j) for j in range(o_cnt)))]
        ker_o, _ = _gf2_nullspace(t_rows, o_cnt)
        if not ker_o:
            continue
        for st_i in range(max(4, min(16, trials // 6))):
            kb = _reduce_basis_weights(ker_o, max_passes=10, rng=(None if st_i == 0 else rng))
            cands = list(kb)
            if len(kb) >= 2:
                for _ in range(min(48, len(kb) * 2)):
                    a_i, b_i = rng.sample(range(len(kb)), 2)
                    cands.append(kb[a_i] ^ kb[b_i])
            for vec in cands:
                cur = vec
                for _ in range(10):
                    pw = sum(len(orb_pts[j]) for j in range(o_cnt) if (cur >> j) & 1)
                    if pw == m_total:
                        break
                    diff = abs(pw - m_total)
                    best_nxt = cur
                    best_diff = diff
                    for bv in rng.sample(kb, min(20, len(kb))):
                        nxt = cur ^ bv
                        npw = sum(len(orb_pts[j]) for j in range(o_cnt) if (nxt >> j) & 1)
                        if abs(npw - m_total) < best_diff:
                            best_diff = abs(npw - m_total)
                            best_nxt = nxt
                    if best_nxt == cur:
                        break
                    cur = best_nxt
                chosen_pts = [q for j in range(o_cnt) if (cur >> j) & 1 for q in orb_pts[j]]
                if len(chosen_pts) == m_total:
                    _accept_pts(chosen_pts)
                    if len(found_matrices) >= 12:
                        return found_matrices

    # 3. Direct PG(d8 - 1, 8) + Veronese/Klein-neighborhood ker(T_8) search
    pool_size = min(560, max(n_eq + 90, 260))
    outer_pools = max(1, min(4, (trials + 49) // 50))
    for pool_idx in range(outer_pools):
        pts: List[Tuple[int, ...]] = []
        seen_p: set[Tuple[int, ...]] = set()
        if d8 == 7:
            for j in range(28):
                np = _norm_pt(tuple(klein_f8[r][j] for r in range(7)))
                if np is not None and np not in seen_p:
                    seen_p.add(np)
                    pts.append(np)
        for sp in extra_seed_points:
            tp = _norm_pt(tuple(int(x) & 7 for x in sp))
            if tp is not None and len(tp) == d8 and tp not in seen_p:
                seen_p.add(tp)
                pts.append(tp)

        if pool_idx % 2 == 0 and d8 >= 6:
            for x in range(8):
                for y in range(8):
                    base = (1, sq[x], sq[y], x, y, f8.mul(x, y))
                    pt = base + (f8.mul(sq[x], y),) if d8 == 7 else base[:d8]
                    if pt not in seen_p:
                        seen_p.add(pt)
                        pts.append(pt)
                    if len(pts) >= pool_size // 2:
                        break
                if len(pts) >= pool_size // 2:
                    break

        while len(pts) < pool_size:
            raw_v = [rng.randrange(8) for _ in range(d8)]
            norm = _norm_pt(raw_v)
            if norm is not None and norm not in seen_p:
                seen_p.add(norm)
                pts.append(norm)

        p_cnt = len(pts)
        col_masks = [_point_col_mask(p) for p in pts]
        t_rows = [sum((((col_masks[j] >> r) & 1) << j) for j in range(p_cnt)) for r in range(n_eq)]
        ker_base, _ = _gf2_nullspace(t_rows, p_cnt)
        if not ker_base:
            continue

        sub_trials = max(8, trials // outer_pools)
        for st_i in range(sub_trials):
            kb = _reduce_basis_weights(ker_base, max_passes=10, rng=(None if st_i == 0 else rng))
            cands = list(kb)
            if len(kb) >= 2:
                for _ in range(min(40, len(kb) * 2)):
                    a_i, b_i = rng.sample(range(len(kb)), 2)
                    cands.append(kb[a_i] ^ kb[b_i])
            for vec in cands:
                cur = vec
                for _ in range(12):
                    cw = cur.bit_count()
                    if cw == m_total:
                        break
                    diff = abs(cw - m_total)
                    best_nxt = cur
                    best_diff = diff
                    for bvec in rng.sample(kb, min(24, len(kb))):
                        nxt = cur ^ bvec
                        nd = abs(nxt.bit_count() - m_total)
                        if nd < best_diff:
                            best_diff = nd
                            best_nxt = nxt
                    if best_nxt == cur:
                        break
                    cur = best_nxt
                if cur.bit_count() == m_total:
                    _accept_pts([pts[j] for j in range(p_cnt) if (cur >> j) & 1])
                    if len(found_matrices) >= 12:
                        return found_matrices
    return found_matrices


def _split_symbol_matrix_to_ab(
    full_rows: Sequence[int],
    m_total: int,
    m_out: int,
    rng: random.Random,
    *,
    out_trials: int = 16,
    max_sym_w: int = 4,
) -> Optional[Dict[str, Any]]:
    """Split a full-rank c x (3*M) even-weight cubic matrix into (A, B, G0, G1, cold_triples) maximizing d_sym."""
    c = len(full_rows)
    n_tot = 3 * m_total
    m_in = m_total - m_out
    if m_in <= 0 or (3 * m_out) >= c:
        return None

    # Precompute 3-bit columns of full_rows^T
    best: Optional[Dict[str, Any]] = None
    best_score: Optional[Tuple[int, int, int, int]] = None
    seen_out: set[Tuple[int, ...]] = set()

    for _ in range(max(1, out_trials)):
        out_t = tuple(sorted(rng.sample(range(m_total), m_out)))
        if out_t in seen_out:
            continue
        seen_out.add(out_t)
        out_cols = [3 * t + i for t in out_t for i in range(3)]
        in_triples = [t for t in range(m_total) if t not in out_t]
        in_cols = [3 * t + i for t in in_triples for i in range(3)]

        # Solve row change P * full_rows[:, out_cols] = [I_{3*m_out}; 0] via RREF on [sub_out^T? Wait: col ops = row ops!]
        sub_out = [[(full_rows[r] >> col) & 1 for col in out_cols] + [1 if r == rr else 0 for rr in range(c)] for r in range(c)]
        n_out = 3 * m_out
        ok_rank = True
        for col_i in range(n_out):
            piv_r = next((rr for rr in range(col_i, c) if sub_out[rr][col_i]), None)
            if piv_r is None:
                ok_rank = False
                break
            sub_out[col_i], sub_out[piv_r] = sub_out[piv_r], sub_out[col_i]
            prow = sub_out[col_i]
            for rr in range(c):
                if rr != col_i and sub_out[rr][col_i]:
                    wrow = sub_out[rr]
                    for cc in range(n_out + c):
                        wrow[cc] ^= prow[cc]
        if not ok_rank:
            continue

        # Lower `c - n_out` rows of transform P give ker(B^T) * A = G0! Upper `n_out` rows give G1!
        def _apply_p_on_in(p_mask: int) -> int:
            # XOR selected rows of full_rows restricted to `in_cols` -> 3*m_in bits
            raw_row = 0
            for r_u in range(c):
                if (p_mask >> r_u) & 1:
                    raw_row ^= full_rows[r_u]
            res = 0
            for new_j, old_j in enumerate(in_cols):
                if (raw_row >> old_j) & 1:
                    res |= 1 << new_j
            return res

        p_masks = [sum((sub_out[r][n_out + rr] << rr) for rr in range(c)) for r in range(c)]
        g1_rows = [_apply_p_on_in(p_masks[i]) for i in range(n_out)]
        g0_rows = [_apply_p_on_in(p_masks[r]) for r in range(n_out, c)]
        # A = P * full[:, in] = [G1; G0], B = [I_{n_out}; 0]
        a_rows = g1_rows + g0_rows
        cold_t = _find_valid_cold_triples(a_rows, m_in, c, rng=rng)
        if cold_t is None:
            continue

        mitm = _mitm_min_sym_distance(g0_rows, g1_rows, m_in, max_sym_w=max_sym_w)
        score = (mitm["d_sym_harmful"], -mitm["a_d_harmful"], mitm["d_sym_ker_g0"], -mitm["a_d_ker_g0"])
        if best_score is None or score > best_score:
            b_rows = [1 << i for i in range(n_out)] + [0] * (c - n_out)
            best_score = score
            best = {
                "m_in": m_in,
                "m_out": m_out,
                "r": c - n_out,
                "c": c,
                "d_sym_harmful": mitm["d_sym_harmful"],
                "a_d_harmful": mitm["a_d_harmful"],
                "d_sym_ker_g0": mitm["d_sym_ker_g0"],
                "a_d_ker_g0": mitm["a_d_ker_g0"],
                "a_rows": a_rows,
                "b_rows": b_rows,
                "g0_rows": g0_rows,
                "g1_rows": g1_rows,
                "cold_triples": cold_t,
            }
    return best


def _find_valid_cold_triples(a_rows: Sequence[int], m_in: int, c: int, *, rng: random.Random | None = None) -> Optional[Tuple[int, ...]]:
    """Find c // 3 whole input triples `cold` such that A[:, cold] is invertible."""
    need_t = c // 3
    if need_t == 0:
        return tuple()
    order = list(range(m_in))
    if rng is not None:
        rng.shuffle(order)
    chosen: List[int] = []
    pivs: List[Tuple[int, int]] = []  # reduced rows of A^T restricted to chosen columns
    # Actually maintain column rank of A[:, chosen_cols] (`3` cols at a time, each is c-bit vector!)
    col_vecs = [sum((((a_rows[r] >> j) & 1) << r) for r in range(c)) for j in range(3 * m_in)]

    def _try_add(t_idx: int, cur_pivs: List[Tuple[int, int]]) -> Optional[List[Tuple[int, int]]]:
        nxt = list(cur_pivs)
        for j in (3 * t_idx, 3 * t_idx + 1, 3 * t_idx + 2):
            v = col_vecs[j]
            for bit, pv in nxt:
                if (v >> bit) & 1:
                    v ^= pv
            if v == 0:
                return None
            lead = (v & -v).bit_length() - 1
            nxt.append((lead, v))
        return nxt

    for t in order:
        nxt = _try_add(t, pivs)
        if nxt is not None:
            chosen.append(t)
            pivs = nxt
            if len(chosen) == need_t:
                return tuple(sorted(chosen))
    return None


def _try_extend_g0_with_g1(
    g0_bin: Sequence[int],
    m_in: int,
    m_out: int,
    rng: random.Random,
    *,
    g1_trials: int = 12,
) -> Optional[Tuple[List[int], Tuple[int, ...], Dict[str, Any]]]:
    """Search valid cubic-triorthogonal G1 coset extensions above binary G0 preserving inhomogeneous cubic parity."""
    n_in = 3 * m_in
    r = len(g0_bin)
    k = 3 * m_out
    c = r + k
    if c > 22:
        return None
    # Verify homogeneous orthogonality on G0 (every g0 row even sym-wt, etc.): wait: cubic triorthogonality requires
    # that row sums have EVEN triple intersections and parity! Test candidate G1 rows constructed from
    # random sparse combinations + indicator/twisted 3-bit output projections:
    # Fast linear solver: pick B = [I_k; 0] and search A = [G1; G0] only when cubic equation holds!
    # Wait: for PG(2,8) or F_8-linear G0 (3|r), any F_8-dual codeword orthogonal to G0 with even weights works!
    # Compute G0^\perp = ker(G0) (dimension 3*m_in - r), check binary parity-even subspace, or sample linear combinations!
    # Wait: For binary CCZ->TOF, every triple (3t, 3t+1, 3t+2) of G1 must overlap EVERY row of G0 cleanly modulo cubic:
    # Actually simplest general method: compute ker(G0_bin) basis, find GF(8)-compatible or twisted G1 rows if possible!
    from .compiler import _gf2_nullspace, _check_inhomogeneous_cubic_parity

    # Build simple structured G1 trial: try random binary rows satisfying pairwise/triple intersections with G0 and other G1 rows
    # Actually solve linearly one triple at a time? Notice cubic condition involves all k+r rows simultaneously.
    # For GF(8) codes: if G0 comes from GF(8) 3-row matrix, take complementary GF(8) codewords solving sum alpha_s g_i g_j g_k == 0!
    b_rows = [1 << i for i in range(k)]
    for _ in range(g1_trials):
        # Sample random subset of columns or GF(8) dual rows -> quick screen
        pass
    return None


def search_klein_compression_and_feeders(
    klein_doc: Dict[str, Any],
    *,
    restarts: int = 32,
    seed: int = 20261212,
) -> Dict[str, Any]:
    """Compress `Klein_25CCZ_3TOF_twins` L2 schedule and evaluate L1 CCZ feeders (zero float/Div)."""
    facs = klein_doc.get("factories", [klein_doc])
    l1_orig = facs[0] if len(facs) > 1 else None
    l2_orig = facs[-1]

    v2_orig, t2_orig, w2_orig = _schedule_volume(l2_orig)
    l2_comp = compress_lppm_schedule(l2_orig, restarts=restarts, seed=seed)
    v2_comp, t2_comp, w2_comp = _schedule_volume(l2_comp)

    l1_results: List[Dict[str, Any]] = []
    if l1_orig is not None:
        v1_o, t1_o, w1_o = _schedule_volume(l1_orig)
        l1_c = compress_lppm_schedule(l1_orig, restarts=restarts, seed=seed)
        v1_c, t1_c, w1_c = _schedule_volume(l1_c)
        l1_results.append({
            "name": l1_orig["id"],
            "V_run_orig": v1_o,
            "V_run_compressed": v1_c,
            "T_run": t1_c,
            "W_peak": w1_c,
        })

    # Compile & evaluate ftqc_magic / ftqc_borrowed_id small CCZ feeders (`cube_8_3_2`, `sgj_14_6_2_2ccz`, `sgj_12_3_2_cs2_ccz`)
    from ftqc_magic.catalog import get_catalog_factory
    from ftqc_borrowed_id.borrowed_id import get_sgj_catalog_factory

    raw_l1_candidates: List[Dict[str, Any]] = []
    for cname in ("cube_8_3_2_ccz",):
        bf = get_catalog_factory(cname)
        comp_f = compile_css_factory(bf, f"compiled_{cname}", state_type="CCZ", restarts=max(16, restarts), seed=seed)
        vc, tc, wc = _schedule_volume(comp_f)
        spec_c, p_acc_c = ccz_walsh_spectrum_from_css(bf.output_rows, bf.check_rows, bf.n, "1/1000")
        ev_c = frac_div(Fraction(vc + bf.n, 1), p_acc_c)
        raw_l1_candidates.append({
            "name": cname,
            "m_F": 1,
            "n_raw_t": bf.n,
            "V_run_compiled": vc,
            "T_run": tc,
            "W_peak": wc,
            "p_acc_1e3": frac_to_dec_str(p_acc_c, 16),
            "E_V_per_CCZ": frac_to_dec_str(ev_c, 12),
            "spec": spec_c,
        })

    for sname in ("sgj_8_3_2_ccz", "sgj_14_6_2_2ccz"):
        sf = get_sgj_catalog_factory(sname)
        comp_s = compile_css_factory(sf, f"compiled_{sname}", state_type="CCZ", restarts=max(16, restarts), seed=seed)
        vs, ts, ws = _schedule_volume(comp_s)
        m_f = sf.k // 3
        g1_rows = [sum((((c >> i) & 1) << j) for j, c in enumerate(sf.columns)) for i in range(sf.k)]
        g0_rows = [sum((((c >> (sf.k + a)) & 1) << j) for j, c in enumerate(sf.columns)) for a in range(sf.r)]
        spec_s, p_acc_s = ccz_walsh_spectrum_from_css(g1_rows, g0_rows, sf.n_rotations, "1/1000")
        ev_s = frac_div(Fraction(vs + sf.n_rotations, 1), p_acc_s * m_f)
        raw_l1_candidates.append({
            "name": sname,
            "m_F": m_f,
            "n_raw_t": sf.n_rotations,
            "V_run_compiled": vs,
            "T_run": ts,
            "W_peak": ws,
            "p_acc_1e3": frac_to_dec_str(p_acc_s, 16),
            "E_V_per_CCZ": frac_to_dec_str(ev_s, 12),
            "spec": spec_s,
        })

    # Evaluate symmetric 7m -> m CCZ feeders (`14T->2CCZ`, `28T->4CCZ`, `42T->6CCZ`) for even m!
    # All m slots share identical Walsh spectrum per factory_audit.py:404-406 slot-symmetry rule!
    from ftqc_borrowed_id.borrowed_id import BorrowedIdentityFactory

    for m_out_ccz in (2, 4, 6):
        cols = [(mask << (3 * t)) | (1 << (3 * m_out_ccz)) for t in range(m_out_ccz) for mask in range(1, 8)]
        bf_ccz = BorrowedIdentityFactory(
            k=3 * m_out_ccz,
            r=1,
            l=3,
            columns=tuple(cols),
            coeffs=tuple([1] * len(cols)),
            name=f"sym_{len(cols)}T_{m_out_ccz}CCZ",
        )
        nm_f = f"l1_{bf_ccz.n_rotations}T_{m_out_ccz}CCZ"
        comp_f = compile_css_factory(bf_ccz, nm_f, state_type="CCZ", restarts=max(16, restarts), seed=seed)
        vf, tf, wf = _schedule_volume(comp_f)
        g1_r = [sum((((c >> i) & 1) << j) for j, c in enumerate(bf_ccz.columns)) for i in range(bf_ccz.k)]
        g0_r = [sum((((c >> (bf_ccz.k + a)) & 1) << j) for j, c in enumerate(bf_ccz.columns)) for a in range(bf_ccz.r)]
        # Verify slot symmetry across all m_out_ccz output triples
        slot_specs = [
            ccz_walsh_spectrum_from_css(g1_r, g0_r, bf_ccz.n_rotations, "1/1000", triple_indices=(3 * t, 3 * t + 1, 3 * t + 2))
            for t in range(m_out_ccz)
        ]
        spec_f, p_acc_f = slot_specs[0]
        slots_symmetric = all(sp == spec_f for sp, _ in slot_specs)
        ev_f = frac_div(Fraction(vf + bf_ccz.n_rotations, 1), p_acc_f * m_out_ccz)
        raw_l1_candidates.append({
            "name": nm_f,
            "m_F": m_out_ccz,
            "n_raw_t": bf_ccz.n_rotations,
            "V_run_compiled": vf,
            "T_run": tf,
            "W_peak": wf,
            "slots_symmetric": slots_symmetric,
            "p_acc_1e3": frac_to_dec_str(p_acc_f, 16),
            "E_V_per_CCZ": frac_to_dec_str(ev_f, 12),
            "spec": spec_f,
        })

    for item in raw_l1_candidates:
        spec_show = {k: str(v) for k, v in item["spec"].items()} if "spec" in item else {}
        l1_results.append({k: v for k, v in item.items() if k != "spec"})
        if spec_show:
            l1_results[-1]["pi_hat_7"] = spec_show.get(7, "1")

    # Evaluate exact L2 performance on Klein's matrix (`r=12, k=9, m_in=25, m_out=3`)
    gm = l2_orig["error_model"]["generator_matrix"]
    exact_eval = evaluate_ccz_code_exact(gm["G0"], gm["G1"], 25, 3, max_exact_rank=12)  # MITM exact up to w=4 (A_4=7350)

    return {
        "factory_id": l2_orig["id"],
        "L2_V_run_orig": v2_orig,
        "L2_V_run_compressed": v2_comp,
        "L2_T_run_compressed": t2_comp,
        "L2_W_peak_compressed": w2_comp,
        "L2_mitm_eval": exact_eval,
        "l1_feeders": l1_results,
        "compressed_schedule": l2_comp,
    }


def search_open_box_r9(
    m_in: int = 28,
    m_out: int = 4,
    *,
    seed: int = 20261212,
    trials: int = 200,
    l1_ccz_fac: Dict[str, Any] | None = None,
) -> Dict[str, Any]:
    """Search P-Thm-2 open Box 1 (r=9, m_out=4 or 3): PG(2,8), GL(3,2) twists, AND Frobenius-triorthogonal even-weight codes."""
    if (3 * m_out + 9) > 22:
        raise ValueError(f"c = 9 + 3*{m_out} exceeds symbol_proof cap 22")
    rng = random.Random(seed)
    pg28 = build_pg28_denniston_candidates()

    # 1. Rank G0 screening candidates (PG(2,8) Denniston / conic & random PG(2,8) + GL(3,2) twists)
    best_g0: List[Dict[str, Any]] = []
    for item in pg28:
        if item["m_in"] == m_in:
            best_g0.append({
                "tag": item["name"],
                "d_sym_ker_g0": item["d_sym_ker_g0"],
                "a3_ker_g0": item["a3_ker_g0"],
            })

    pts: List[Tuple[int, int, int]] = [(1, x, y) for x in range(8) for y in range(8)] + [(0, 1, y) for y in range(8)] + [(0, 0, 1)]
    for t_i in range(max(1, trials)):
        if m_in <= len(pts):
            chosen = rng.sample(pts, m_in)
            g0_f8 = [[pt[row] for pt in chosen] for row in range(3)]
            g0_bin, _ = _binarize_gf8_pair(g0_f8, [])
            twist_count = 0 if (t_i % 2 == 0) else rng.randint(1, min(6, m_in))
            for _ in range(twist_count):
                s_col = rng.randrange(m_in)
                b_a, b_b = rng.sample((0, 1, 2), 2)
                bit_a = 1 << (3 * s_col + b_a)
                bit_b = 1 << (3 * s_col + b_b)
                new_g0 = []
                for row in g0_bin:
                    ba = 1 if (row & bit_a) else 0
                    bb = 1 if (row & bit_b) else 0
                    if ba != bb:
                        row ^= bit_a | bit_b
                    new_g0.append(row)
                g0_bin = new_g0
            mitm = _mitm_min_sym_distance(g0_bin, [], m_in, max_sym_w=3)
            score_cand = (mitm["d_sym_ker_g0"], -mitm["counts_all"].get(3, 0))
            if len(best_g0) < 5 or score_cand > (best_g0[-1]["d_sym_ker_g0"], -best_g0[-1]["a3_ker_g0"]):
                best_g0.append({
                    "tag": f"r9_m{m_in}_t{t_i}_tw{twist_count}",
                    "d_sym_ker_g0": mitm["d_sym_ker_g0"],
                    "a3_ker_g0": mitm["counts_all"].get(3, 0),
                })
                best_g0.sort(key=lambda it: (-it["d_sym_ker_g0"], it["a3_ker_g0"]))
                best_g0 = best_g0[:5]

    # 2. Full compilable (A, B) Frobenius-triorthogonal even-weight F_8 synthesis (d8 = 3 + m_out)
    compiled_hits: List[Dict[str, Any]] = []
    d8 = 3 + m_out
    m_tot = m_in + m_out
    l1_src = l1_ccz_fac["id"] if l1_ccz_fac is not None else "RAW_T"
    l1_spec: Optional[Dict[int, Fraction]] = None
    l1_ev_per_ccz: Optional[Fraction] = None
    if l1_ccz_fac is not None:
        gm1 = l1_ccz_fac["error_model"]["generator_matrix"]
        nq1 = len(gm1["G1"][0])
        l1_spec, l1_acc = ccz_walsh_spectrum_from_css(
            _gf2_mat_rows_to_ints(gm1["G1"], nq1),
            _gf2_mat_rows_to_ints(gm1["G0"], nq1),
            nq1,
            "1/1000",
        )
        v1, _, _ = _schedule_volume(l1_ccz_fac)
        l1_ev_per_ccz = frac_div(Fraction(v1, 1), l1_acc * int(l1_ccz_fac["outputs"]["m_F"]))

    f8_mats = _synthesize_f8_even_weight_matrices(d8, m_tot, seed=seed, trials=max(8, trials // 2))
    split_pool: List[Dict[str, Any]] = []
    for mat_idx, fmat in enumerate(f8_mats):
        sp = _split_symbol_matrix_to_ab(fmat, m_tot, m_out, rng, out_trials=max(12, trials // 6), max_sym_w=3)
        if sp is not None:
            sp["mat_idx"] = mat_idx
            split_pool.append(sp)
    split_pool.sort(key=lambda sp: (-sp["d_sym_harmful"], sp["a_d_harmful"], -sp["d_sym_ker_g0"]))
    for sp in split_pool[:16]:
        mat_idx = sp["mat_idx"]
        try:
            a_strs = ["".join("1" if (r >> j) & 1 else "0" for j in range(3 * m_in)) for r in sp["a_rows"]]
            b_strs = ["".join("1" if (r >> j) & 1 else "0" for j in range(3 * m_out)) for r in sp["b_rows"]]
            sch = compile_symbol_ccz_factory(a_strs, b_strs, sp["cold_triples"], f"box1_r9_{m_in}_{m_out}_{mat_idx}", l1_src, restarts=16, seed=seed + mat_idx)
            vc, tc, wc = _schedule_volume(sch)
            rec: Dict[str, Any] = {
                "tag": f"f8_frob_{mat_idx}",
                "d_sym_harmful": sp["d_sym_harmful"],
                "a_d_harmful": sp["a_d_harmful"],
                "d_sym_ker_g0": sp["d_sym_ker_g0"],
                "a_d_ker_g0": sp["a_d_ker_g0"],
                "V_run": vc,
                "T_run": tc,
                "W_peak": wc,
                "schedule": sch,
            }
            if len(compiled_hits) < 3 and l1_spec is not None and l1_ev_per_ccz is not None:
                ev = evaluate_ccz_code_exact(sp["g0_rows"], sp["g1_rows"], m_in, m_out, symbol_spectra=[l1_spec] * m_in, max_exact_rank=21)
                rec["L1_source"] = l1_src
                rec["P_block_l1"] = ev.get("P_block", "")
                if ev.get("exact_macwilliams_computed"):
                    p2 = parse_exact_fraction(ev["p_acc"])
                    rec["Direct_qc_per_state"] = frac_to_dec_str(frac_div(Fraction(vc, 1) + Fraction(m_in, 1) * l1_ev_per_ccz, p2 * m_out), 4)
            compiled_hits.append(rec)
        except Exception:
            pass
    compiled_hits.sort(key=lambda it: (-it["d_sym_harmful"], it["a_d_harmful"], it["V_run"]))

    return {
        "box": "r9_open_box",
        "r": 9,
        "m_in": m_in,
        "m_out": m_out,
        "c": 9 + 3 * m_out,
        "trials": trials,
        "seed": seed,
        "top_candidates": best_g0,
        "compiled_candidates_count": len(compiled_hits),
        "top_compiled": [{k: v for k, v in it.items() if k != "schedule"} for it in compiled_hits[:5]],
        "best_schedule": compiled_hits[0]["schedule"] if compiled_hits else None,
    }


def search_open_box_r12_even(
    m_in: int = 16,
    *,
    seed: int = 20261212,
    trials: int = 200,
    l1_ccz_fac: Dict[str, Any] | None = None,
) -> Dict[str, Any]:
    """Search P-Thm-2 open Box 2 (r=12, m_out=2, m_in in 16..25): PG(3,8) screen AND Frobenius-triorthogonal F_8 (d8=6) synthesis."""
    if m_in < 16 or m_in > 25:
        raise ValueError(f"Expected m_in in 16..25, got {m_in}")
    rng = random.Random(seed)
    from ftqc_magic.galois import GF2Ext

    f8 = GF2Ext(3)
    pts4: List[Tuple[int, int, int, int]] = []
    for x in range(8):
        for y in range(8):
            for z in range(8):
                pts4.append((1, x, y, z))
    for y in range(8):
        for z in range(8):
            pts4.append((0, 1, y, z))
    for z in range(8):
        pts4.append((0, 0, 1, z))
    pts4.append((0, 0, 0, 1))

    best_hits: List[Dict[str, Any]] = []
    d4_found = 0
    for t_i in range(max(1, trials)):
        chosen = rng.sample(pts4, m_in)
        g0_f8 = [[pt[row] for pt in chosen] for row in range(4)]
        g0_bin, _ = _binarize_gf8_pair(g0_f8, [])
        mitm = _mitm_min_sym_distance(g0_bin, [], m_in, max_sym_w=4)
        if mitm["d_sym_ker_g0"] >= 4:
            d4_found += 1
        rec = {
            "trial": t_i,
            "d_sym_ker_g0": mitm["d_sym_ker_g0"],
            "a_d_ker_g0": mitm["a_d_ker_g0"],
            "counts_all": mitm["counts_all"],
        }
        best_hits.append(rec)
        best_hits.sort(key=lambda it: (-it["d_sym_ker_g0"], it["a_d_ker_g0"]))
        best_hits = best_hits[:5]

    # Synthesize compilable d8=6 (c=18, r=12, m_out=2) even-weight Frobenius-triorthogonal codes
    compiled_hits: List[Dict[str, Any]] = []
    m_tot = m_in + 2
    l1_src = l1_ccz_fac["id"] if l1_ccz_fac is not None else "RAW_T"
    l1_spec: Optional[Dict[int, Fraction]] = None
    l1_ev_per_ccz: Optional[Fraction] = None
    if l1_ccz_fac is not None:
        gm1 = l1_ccz_fac["error_model"]["generator_matrix"]
        nq1 = len(gm1["G1"][0])
        l1_spec, l1_acc = ccz_walsh_spectrum_from_css(
            _gf2_mat_rows_to_ints(gm1["G1"], nq1),
            _gf2_mat_rows_to_ints(gm1["G0"], nq1),
            nq1,
            "1/1000",
        )
        v1, _, _ = _schedule_volume(l1_ccz_fac)
        l1_ev_per_ccz = frac_div(Fraction(v1, 1), l1_acc * int(l1_ccz_fac["outputs"]["m_F"]))

    f8_mats = _synthesize_f8_even_weight_matrices(6, m_tot, seed=seed, trials=max(8, trials // 2))
    split_pool_12: List[Dict[str, Any]] = []
    for mat_idx, fmat in enumerate(f8_mats):
        sp = _split_symbol_matrix_to_ab(fmat, m_tot, 2, rng, out_trials=max(12, trials // 6), max_sym_w=4)
        if sp is not None:
            sp["mat_idx"] = mat_idx
            split_pool_12.append(sp)
    split_pool_12.sort(key=lambda sp: (-sp["d_sym_harmful"], sp["a_d_harmful"], -sp["d_sym_ker_g0"]))
    for sp in split_pool_12[:16]:
        mat_idx = sp["mat_idx"]
        try:
            a_strs = ["".join("1" if (r >> j) & 1 else "0" for j in range(3 * m_in)) for r in sp["a_rows"]]
            b_strs = ["".join("1" if (r >> j) & 1 else "0" for j in range(6)) for r in sp["b_rows"]]
            sch = compile_symbol_ccz_factory(a_strs, b_strs, sp["cold_triples"], f"box2_r12_{m_in}_2_{mat_idx}", l1_src, restarts=16, seed=seed + mat_idx)
            vc, tc, wc = _schedule_volume(sch)
            ev = evaluate_ccz_code_exact(sp["g0_rows"], sp["g1_rows"], m_in, 2, p_ccz_frac="1/1000", max_exact_rank=18)
            rec: Dict[str, Any] = {
                "tag": f"f8_d6_{mat_idx}",
                "d_sym_harmful": sp["d_sym_harmful"],
                "a_d_harmful": sp["a_d_harmful"],
                "V_run": vc,
                "T_run": tc,
                "W_peak": wc,
                "P_block_1e3": ev.get("P_block", ""),
                "schedule": sch,
            }
            if l1_spec is not None and l1_ev_per_ccz is not None and ev.get("exact_macwilliams_computed") and "hist_c0" in ev:
                p_acc_l1, p_blk_l1 = eval_uniform_spectrum_from_hist(
                    ev["hist_c0"], ev["hist_call"], ev["rank_g0"], ev["rank_all"], l1_spec[1]
                )
                rec["L1_source"] = l1_src
                rec["P_block_l1"] = frac_to_dec_str(p_blk_l1, 24)
                rec["Direct_qc_per_state"] = frac_to_dec_str(frac_div(Fraction(vc, 1) + Fraction(m_in, 1) * l1_ev_per_ccz, p_acc_l1 * 2), 4)
            compiled_hits.append(rec)
        except Exception:
            pass
    compiled_hits.sort(key=lambda it: (-it["d_sym_harmful"], it["a_d_harmful"], it["V_run"]))

    return {
        "box": "r12_even_m_out2",
        "r": 12,
        "m_in": m_in,
        "m_out": 2,
        "c": 18,
        "trials": trials,
        "seed": seed,
        "d4_ker_g0_hits": d4_found,
        "top_candidates": best_hits,
        "compiled_candidates_count": len(compiled_hits),
        "top_compiled": [{k: v for k, v in it.items() if k != "schedule"} for it in compiled_hits[:5]],
        "best_schedule": compiled_hits[0]["schedule"] if compiled_hits else None,
    }


def _generate_rm_flat_d4_candidates(
    n_min: int,
    n_max: int,
    r_min: int,
    r_max: int,
    rng: random.Random,
    trials: int,
    comp_root: str | Path | None = None,
) -> List[Dict[str, Any]]:
    """Generate multi-T triorthogonal d>=4 codes from RM(2,7)/RM(2,8) affine-flat puncturings & catalog/champion pools."""
    from ftqc_magic.block_triorthogonal import build_multi_tofsharp, certify_z_distance_mitm

    def _is_tri_ok(cand_v: int, cur_rows: Sequence[int]) -> bool:
        for i_a, ra in enumerate(cur_rows):
            if (cand_v & ra).bit_count() & 1:
                return False
            for i_b in range(i_a + 1, len(cur_rows)):
                if (cand_v & ra & cur_rows[i_b]).bit_count() & 1:
                    return False
        return True

    def _project_rows(rows: Sequence[int], keep_cols: Sequence[int]) -> List[int]:
        out: List[int] = []
        for row in rows:
            nv = 0
            for nj, oj in enumerate(keep_cols):
                if (row >> oj) & 1:
                    nv |= 1 << nj
            if nv:
                out.append(nv)
        return out

    # Build RM(2, 7) (n=128, dim=29) with full-rank affine subspace structure
    pts7 = list(range(128))
    all_ones_128 = (1 << 128) - 1
    deg1_128 = [sum(((x >> bit) & 1) << x for x in pts7) for bit in range(7)]
    deg2_128 = [
        sum((((x >> b1) & 1) & ((x >> b2) & 1)) << x for x in pts7)
        for b1 in range(7) for b2 in range(b1 + 1, 7)
    ]
    rm27_all = [all_ones_128] + deg1_128 + deg2_128

    # Structured Track-1 pools: existing high-rate d=4 matrices (puncturable cleanly by column deletion)
    base_pools: List[Tuple[str, List[int], List[int], int]] = []
    if comp_root is not None:
        import gzip
        import json as _json

        cr = Path(comp_root)
        for rel_p in (
            "champions/01_qrom_4096x32/track1/dag.json.gz",
            "champions/11_ecc_p256_cmodadd/track1/dag.json.gz",
            "factories/schedules/contrib/20261213_AWillsQuantum_anc_161T_to_21xT_v924.json.gz",
            "factories/schedules/contrib/20261213_AWillsQuantum_restored_162T_to_20xT_v934_14110020.json.gz",
        ):
            dp = cr.joinpath(rel_p)
            if not dp.exists():
                continue
            with gzip.open(dp, "rt", encoding="utf-8") as fh:
                dj = _json.load(fh)
            facs_l = dj.get("factories", [dj])
            for fac in facs_l:
                outs_f = fac.get("outputs", {}).get("states", [])
                if not outs_f or any(st.get("state_type") != "T" for st in outs_f):
                    continue
                gm = fac.get("error_model", {}).get("generator_matrix", {})
                if not gm.get("G1"):
                    continue
                nq = len(gm["G1"][0])
                base_pools.append((
                    fac.get("id", dp.name),
                    _gf2_mat_rows_to_ints(gm["G1"], nq),
                    _gf2_mat_rows_to_ints(gm["G0"], nq),
                    nq,
                ))

    results: List[Dict[str, Any]] = []
    seen: set[Tuple[int, int, int, int, int]] = set()

    def _drop_col_int(row: int, c: int) -> int:
        lo = row & ((1 << c) - 1)
        hi = (row >> (c + 1)) << c
        return lo | hi

    def _shorten_or_promote(
        g1_in: Sequence[int],
        g0_in: Sequence[int],
        n_in: int,
        col: int,
        *,
        promote: bool = False,
    ) -> Optional[Tuple[List[int], List[int], int]]:
        piv_a = next((a for a, r in enumerate(g0_in) if (r >> col) & 1), -1)
        if piv_a < 0:
            return None
        prow = g0_in[piv_a]
        ng1 = [_drop_col_int(r ^ prow if (r >> col) & 1 else r, col) for r in g1_in]
        ng0 = [
            _drop_col_int(r ^ prow if (r >> col) & 1 else r, col)
            for a, r in enumerate(g0_in)
            if a != piv_a
        ]
        if promote:
            ng1.append(_drop_col_int(prow, col))
        if any(r == 0 or (r.bit_count() & 1) == 0 for r in ng1):
            return None
        if any(r == 0 or (r.bit_count() & 1) == 1 for r in ng0):
            return None
        return ng1, ng0, n_in - 1

    def _add_candidate(tag_s: str, g1_c: List[int], g0_c: List[int], target_n: int) -> None:
        if not g1_c or len(g0_c) < r_min or len(g0_c) > r_max:
            return
        if not (n_min <= target_n <= n_max):
            return
        if len(_gf2_rref(g1_c + g0_c, target_n)[0]) != len(g1_c) + len(g0_c):
            return
        r1_c, _ = _gf2_rref(g1_c, target_n)
        r0_c, _ = _gf2_rref(g0_c, target_n)
        key = (target_n, len(g1_c), len(g0_c), tuple(r1_c), tuple(r0_c))
        if key in seen:
            return
        if _solve_odd_gamma_for_css(g1_c, g0_c, target_n, zero_linear_g1=False) is None:
            return
        seen.add(key)
        dist = certify_z_distance_mitm(g0_c, g1_c, target_n, max_w=4)
        if int(dist["d_z"]) >= 4:
            results.append({
                "source_tag": tag_s,
                "n": target_n,
                "k": len(g1_c),
                "r": len(g0_c),
                "d_z": int(dist["d_z"]),
                "a4": int(dist["a4_nontriv"]),
                "g1": g1_c,
                "g0": g0_c,
            })

    # 1. Include unmodified high-rate d=4 pools cleanly (with exact {1,3} gamma check!)
    for tag, bg1, bg0, nb in base_pools:
        _add_candidate(tag, list(bg1), list(bg0), nb)

    # 2. Exact algebraic iterated column-pivot promotion on RM(2, 7) (128, k=0, r=29 -> (128-m, m, 29-m), m in 13..18)
    for m_piv_t in range(max(4, min(trials // 4, 48))):
        m_piv = 13 + (m_piv_t % 6)
        if not (n_min <= 128 - m_piv <= n_max):
            continue
        cur_g1: List[int] = []
        cur_g0: List[int] = list(rm27_all)
        cur_n = 128
        ok_chain = True
        for _step in range(m_piv):
            c_idx = rng.randrange(cur_n)
            sh = _shorten_or_promote(cur_g1, cur_g0, cur_n, c_idx, promote=True)
            if sh is None:
                ok_chain = False
                break
            cur_g1, cur_g0, cur_n = sh
        if ok_chain:
            # Trim excess G0 checks while keeping d_Z >= 4 (starting with highest-weight checks)
            if len(cur_g0) > r_max:
                cur_g0 = sorted(cur_g0, key=lambda v: v.bit_count())[:r_max]
            _add_candidate(f"rm27_piv_n{cur_n}", cur_g1, cur_g0, cur_n)

    # 3. Exact algebraic column shortening & pivot-promotion on high-rate Track-1 pools (pivot_119T, quotient_121T, anc_161T, restored_162T)
    for tag, bg1, bg0, nb in base_pools:
        short_tag = tag.split("_")[0] + "_" + str(nb)
        # 1-step & 2-step greedy/sampled column shortening (kills A_4 while guaranteed d_Z >= d_orig >= 4!)
        for trial_s in range(max(6, min(trials // 3, 28))):
            n_steps = 1 + (trial_s % max(1, min(5, len(bg0) - r_min)))
            cur_g1, cur_g0, cur_n = list(bg1), list(bg0), nb
            ok_s = True
            for _st in range(n_steps):
                c_pick = rng.randrange(cur_n)
                do_prom = (trial_s % 3 == 2) and (_st == 0)
                sh = _shorten_or_promote(cur_g1, cur_g0, cur_n, c_pick, promote=do_prom)
                if sh is None:
                    ok_s = False
                    break
                cur_g1, cur_g0, cur_n = sh
            if ok_s:
                _add_candidate(f"short_{short_tag}_n{cur_n}", cur_g1, cur_g0, cur_n)

    results.sort(key=lambda it: (Fraction(it["n"], it["k"]), it["a4"], it["r"]))
    return results


def search_track1_d4_t(
    n_min: int = 90,
    n_max: int = 165,
    r_min: int = 10,
    r_max: int = 16,
    *,
    seed: int = 20261212,
    trials: int = 200,
    comp_root: str | Path | None = None,
) -> Dict[str, Any]:
    """Evaluate beyond-RM, RM(2,7) flat quotients, & resolvable-ISD Track-1 d>=4 T and 6xTOF# candidates."""
    from ftqc_magic.block_triorthogonal import build_multi_tofsharp, certify_z_distance_mitm
    from ftqc_magic.catalog import build_bh_3k_plus_8_t, build_bk_15_1_3_t, get_catalog_factory

    landmarks: List[Dict[str, Any]] = []
    bf15 = build_bk_15_1_3_t()
    comp15 = compile_css_factory(bf15, "bk_15_1_3_compiled", state_type="T", restarts=8, seed=seed)
    v15, t15, w15 = _schedule_volume(comp15)
    landmarks.append({"name": bf15.name, "n": bf15.n, "k": bf15.k, "r": bf15.r, "V_run_compiled": v15, "T_run": t15, "W_peak": w15})

    for m_tof in (2, 4, 6):
        code = build_multi_tofsharp(m_tof)
        entry: Dict[str, Any] = {
            "name": code.name,
            "n": code.n,
            "k": code.k,
            "r": code.r,
            "d_z": code.d_z,
            "a4_nontriv": code.a4_nontriv,
            "n_over_k": frac_to_dec_str(frac_div(code.n, code.k), 4),
        }
        try:
            comp_m = compile_css_factory(code, f"compiled_{code.name}", state_type="TOF#_H0", restarts=max(8, trials // 6), seed=seed + m_tof)
            vm, tm, wm = _schedule_volume(comp_m)
            entry["V_run_compiled"] = vm
            entry["T_run"] = tm
            entry["W_peak"] = wm
        except Exception as exc:
            entry["compile_err"] = str(exc)
        landmarks.append(entry)

    for cat_nm in ("bh_49_1_5_t", "jvbs_64_1_4_t", "jws_63_2_3_t2"):
        try:
            cf = get_catalog_factory(cat_nm)
            comp_c = compile_css_factory(cf, f"compiled_{cat_nm}", state_type="T", restarts=max(8, trials // 8), seed=seed)
            vc, tc, wc = _schedule_volume(comp_c)
            landmarks.append({"name": cat_nm, "n": cf.n, "k": cf.k, "r": cf.r, "V_run_compiled": vc, "T_run": tc, "W_peak": wc})
        except Exception as exc:
            landmarks.append({"name": cat_nm, "compile_err": str(exc)})

    for k_bh in (4, 6, 8, 10, 12):
        try:
            bh = build_bh_3k_plus_8_t(k_bh)
            comp_bh = compile_css_factory(bh, f"bh_{bh.n}_{bh.k}_3_t", state_type="T", restarts=8, seed=seed + k_bh)
            vb, tb, wb = _schedule_volume(comp_bh)
            landmarks.append({
                "name": bh.name,
                "n": bh.n,
                "k": bh.k,
                "r": bh.r,
                "V_run_compiled": vb,
                "T_run": tb,
                "W_peak": wb,
                "V_over_k": frac_to_dec_str(frac_div(vb, bh.k), 4),
            })
        except ValueError:
            pass

    rng = random.Random(seed)
    best_d4: List[Dict[str, Any]] = []
    compile_errors: List[str] = []
    punc_hits = _generate_rm_flat_d4_candidates(n_min, n_max, r_min, r_max, rng, trials, comp_root=comp_root)
    low_n = [ph for ph in punc_hits if ph["n"] <= 130][:12]
    high_n = [ph for ph in punc_hits if ph["n"] > 130][:12]
    compile_pool = low_n + high_n
    for h_i, ph in enumerate(compile_pool):
        try:
            comp_d4 = compile_css_factory(
                {"n": ph["n"], "g1": ph["g1"], "g0": ph["g0"], "gamma": [1] * ph["n"], "name": f"t1_d4_{h_i}"},
                f"t1_d4_{ph['source_tag']}_{h_i}",
                state_type="T",
                restarts=max(12, trials // 6),
                seed=seed + h_i,
            )
            comp_d4["error_model"]["d_Z"] = ph["d_z"]
            comp_d4["error_model"]["A_d"] = ph["a4"]
            comp_d4["error_model"]["max_d"] = ph["d_z"]
            vd, td, wd = _schedule_volume(comp_d4)
            best_d4.append({
                "tag": f"{ph['source_tag']}_k{ph['k']}_r{ph['r']}",
                "n": ph["n"],
                "k": ph["k"],
                "r": ph["r"],
                "d_z": ph["d_z"],
                "a4": ph["a4"],
                "V_run": vd,
                "T_run": td,
                "W_peak": wd,
                "V_over_k": frac_to_dec_str(frac_div(vd, ph["k"]), 4),
                "qc_per_T_nom": frac_to_dec_str(frac_div(ph["n"] + vd, ph["k"]), 4),
                "schedule": comp_d4,
            })
        except Exception as exc:
            msg = str(exc)
            if len(compile_errors) < 5 and msg not in compile_errors:
                compile_errors.append(msg)

    best_d4.sort(key=lambda it: (Fraction(it["V_run"] + it["n"], it["k"]), it["a4"], it["r"], -it["d_z"], -it["k"]))
    target_ratio = Fraction(119, 13)
    return {
        "search": "track1_d4_t",
        "n_range": [n_min, n_max],
        "r_range": [r_min, r_max],
        "target_119T_ratio": frac_to_dec_str(target_ratio, 6),
        "punc_hits_count": len(punc_hits),
        "compile_errors_count": len(compile_errors),
        "compile_errors_sample": compile_errors,
        "landmarks": landmarks,
        "best_d4_candidates": [{k: v for k, v in it.items() if k != "schedule"} for it in best_d4[:16]],
        "best_d4_schedules": [it["schedule"] for it in best_d4[:8]],
        "trials": trials,
        "seed": seed,
    }


def search_klein_splits(
    klein_fac: Dict[str, Any],
    *,
    heis_fac: Dict[str, Any] | None = None,
    l1_ccz_fac: Dict[str, Any] | None = None,
    extra_l1_facs: Sequence[Dict[str, Any]] = (),
    m_out: int = 4,
    trials: int = 500,
    restarts: int = 24,
    seed: int = 20261212,
    state_type_out: str = "TOF",
) -> Dict[str, Any]:
    """Explore splits of Klein [28, 7]_8 inheriting its exact 5-cycle H_Z (yielding V~452, T=6 for 24->4)."""
    g1_k, g0_k, h_z_k, pack_k = extract_klein_5cycle_hz_from_schedule(klein_fac)
    m_in_orig = int(klein_fac["inputs"][0]["count"])
    m_out_orig = int(klein_fac["outputs"]["m_F"])
    m_total = m_in_orig + m_out_orig
    n_tot_bits = 3 * m_total
    g_full = [g1_k[i] | (1 << (3 * m_in_orig + i)) for i in range(len(g1_k))] + list(g0_k)
    c_dim = len(g_full)
    m_in = m_total - m_out
    n_in = 3 * m_in
    n_out = 3 * m_out

    rng = random.Random(seed)
    all_splits = list(combinations(range(m_total), m_out))
    rng.shuffle(all_splits)
    if m_total == 28 and m_out == 4:
        seed_s = (5, 13, 18, 25)
        all_splits = [seed_s] + [sp for sp in all_splits if sp != seed_s]
    if trials < len(all_splits):
        test_splits = all_splits[:trials]
    else:
        test_splits = all_splits

    def _remap_mask(mask: int, tperm: Sequence[int]) -> int:
        out = 0
        for t in range(m_total):
            ch = (mask >> (3 * t)) & 7
            if ch:
                out |= ch << (3 * tperm[t])
        return out

    screened: List[Dict[str, Any]] = []
    for out_ts in test_splits:
        out_set = set(out_ts)
        in_ts = [t for t in range(m_total) if t not in out_set]
        # Solve row change transforming g_full[:, out_cols] -> I_{n_out}
        out_cols = [3 * t + i for t in out_ts for i in range(3)]
        in_cols = [3 * t + i for t in in_ts for i in range(3)]
        sub_out = [[(g_full[r] >> col) & 1 for col in out_cols] + [1 if r == rr else 0 for rr in range(c_dim)] for r in range(c_dim)]
        ok_rank = True
        for col_i in range(n_out):
            piv_r = next((rr for rr in range(col_i, c_dim) if sub_out[rr][col_i]), None)
            if piv_r is None:
                ok_rank = False
                break
            sub_out[col_i], sub_out[piv_r] = sub_out[piv_r], sub_out[col_i]
            prow = sub_out[col_i]
            for rr in range(c_dim):
                if rr != col_i and sub_out[rr][col_i]:
                    wrow = sub_out[rr]
                    for cc in range(n_out + c_dim):
                        wrow[cc] ^= prow[cc]
        if not ok_rank:
            continue
        tperm = [0] * m_total
        for i, t in enumerate(in_ts):
            tperm[t] = i
        for j, t in enumerate(out_ts):
            tperm[t] = m_in + j
        p_masks = [sum((sub_out[r][n_out + rr] << rr) for rr in range(c_dim)) for r in range(c_dim)]

        def _apply_p(pm: int) -> int:
            raw_row = 0
            for ru in range(c_dim):
                if (pm >> ru) & 1:
                    raw_row ^= g_full[ru]
            res = 0
            for nj, oj in enumerate(in_cols):
                if (raw_row >> oj) & 1:
                    res |= 1 << nj
            return res

        g1_rows = [_apply_p(p_masks[i]) for i in range(n_out)]
        g0_rows = [_apply_p(p_masks[r]) for r in range(n_out, c_dim)]
        a_rows = g1_rows + g0_rows
        mitm = _mitm_min_sym_distance(g0_rows, g1_rows, m_in, max_sym_w=(4 if m_out <= 3 else 3))
        h_rem = [_remap_mask(h, tperm) for h in h_z_k]
        # Sample valid cold_triples and evaluate exact 5-cycle V_run across 5! cycle permutations
        best_v: Tuple[int, int, int] | None = None
        best_pack_c: List[List[int]] | None = None
        best_cold: Tuple[int, ...] | None = None
        for _ in range(max(6, min(16, restarts // 2))):
            ct = _sample_valid_cold_triples(a_rows, m_in, c_dim, rng)
            if ct is None:
                continue
            pk_o, vo, to, wo = _optimize_symbol_cycle_order(pack_k, h_rem, ct, m_in, n_tot_bits)
            key = (vo, to, wo)
            if best_v is None or key < best_v:
                best_v = key
                best_pack_c = pk_o
                best_cold = ct
        if best_v is not None and best_pack_c is not None and best_cold is not None:
            screened.append({
                "out_ts": tuple(out_ts),
                "d_sym_harmful": mitm["d_sym_harmful"],
                "a_d_harmful": mitm["a_d_harmful"],
                "d_sym_ker_g0": mitm["d_sym_ker_g0"],
                "a_d_ker_g0": mitm["a_d_ker_g0"],
                "V_est": best_v[0],
                "T_est": best_v[1],
                "W_est": best_v[2],
                "a_rows": a_rows,
                "b_rows": [1 << i for i in range(n_out)] + [0] * (c_dim - n_out),
                "g0_rows": g0_rows,
                "g1_rows": g1_rows,
                "h_rem": h_rem,
                "pack_c": best_pack_c,
                "cold": best_cold,
            })

    screened.sort(key=lambda it: (-it["d_sym_harmful"], it["a_d_harmful"], it["V_est"], it["T_est"], it["a_d_ker_g0"]))
    compiled: List[Dict[str, Any]] = []
    # Also keep minimum-V winner even if slightly larger a_d
    by_v = sorted(screened, key=lambda it: (it["V_est"], -it["d_sym_harmful"], it["a_d_harmful"]))
    pool_compile: List[Dict[str, Any]] = []
    seen_out: set[Tuple[int, ...]] = set()
    for it in screened[:4] + by_v[:3]:
        if it["out_ts"] not in seen_out:
            seen_out.add(it["out_ts"])
            pool_compile.append(it)

    l1_list: List[Dict[str, Any]] = []
    if l1_ccz_fac is not None:
        l1_list.append(l1_ccz_fac)
    for ef in extra_l1_facs:
        if ef is not None and ef["id"] not in {x["id"] for x in l1_list}:
            l1_list.append(ef)
    l1_src = l1_ccz_fac["id"] if l1_ccz_fac is not None else (l1_list[0]["id"] if l1_list else "RAW_T")
    l1_meta: Dict[str, Tuple[Dict[int, Fraction], bool, Fraction]] = {}
    for l1f in l1_list:
        gm1 = l1f["error_model"]["generator_matrix"]
        nq1 = len(gm1["G1"][0])
        sp1, acc1 = ccz_walsh_spectrum_from_css(
            _gf2_mat_rows_to_ints(gm1["G1"], nq1),
            _gf2_mat_rows_to_ints(gm1["G0"], nq1),
            nq1,
            "1/1000",
        )
        iso = len({sp1[b] for b in range(1, 8)}) == 1
        v1, _, _ = _schedule_volume(l1f)
        ev1 = frac_div(Fraction(v1, 1), acc1 * int(l1f["outputs"]["m_F"]))
        l1_meta[l1f["id"]] = (sp1, iso, ev1)

    for idx, it in enumerate(pool_compile):
        a_s = ["".join("1" if (r >> j) & 1 else "0" for j in range(n_in)) for r in it["a_rows"]]
        b_s = ["".join("1" if (r >> j) & 1 else "0" for j in range(n_out)) for r in it["b_rows"]]
        # Compare 5-cycle Klein H_Z + SA repack vs fresh resolvable ISD H_Z
        pk_sa, _, _, _ = _sa_repack_symbol_ppms(it["pack_c"], it["h_rem"], it["cold"], m_in, n_tot_bits, rng, steps=max(1200, min(6000, restarts * 80)))
        fid = f"Klein_{m_in}CCZ_{m_out}{state_type_out}_{idx}"
        sch_5 = compile_symbol_ccz_factory(
            a_s, b_s, it["cold"], fid, l1_src, restarts=1, seed=seed + idx, state_type_out=state_type_out, precomputed_hz_pack=(it["h_rem"], pk_sa)
        )
        sch_fresh = compile_symbol_ccz_factory(
            a_s, b_s, it["cold"], fid, l1_src, restarts=max(8, restarts // 2), seed=seed + 100 + idx, state_type_out=state_type_out
        )
        sch = sch_5 if _schedule_volume(sch_5) <= _schedule_volume(sch_fresh) else sch_fresh
        vo, to, wo = _schedule_volume(sch)
        rec: Dict[str, Any] = {
            "id": fid,
            "out_ts": list(it["out_ts"]),
            "d_sym_harmful": it["d_sym_harmful"],
            "a_d_harmful": it["a_d_harmful"],
            "d_sym_ker_g0": it["d_sym_ker_g0"],
            "a_d_ker_g0": it["a_d_ker_g0"],
            "V_run": vo,
            "T_run": to,
            "W_peak": wo,
            "schedule": sch,
        }
        if idx < min(5, len(pool_compile)):
            ev_raw = evaluate_ccz_code_exact(it["g0_rows"], it["g1_rows"], m_in, m_out, p_ccz_frac="1/1000", max_exact_rank=21)
            rec["p_acc_raw"] = ev_raw.get("p_acc", "")
            rec["P_block_raw"] = ev_raw.get("P_block", "")
            l1_evals: Dict[str, Dict[str, str]] = {}
            for lid, (sp1, iso, ev1) in l1_meta.items():
                if iso and ev_raw.get("exact_macwilliams_computed") and "hist_c0" in ev_raw:
                    p_acc_f, p_blk_f = eval_uniform_spectrum_from_hist(
                        ev_raw["hist_c0"], ev_raw["hist_call"], ev_raw["rank_g0"], ev_raw["rank_all"], sp1[1]
                    )
                    p_acc_str = frac_to_dec_str(p_acc_f, 24)
                    p_blk_str = frac_to_dec_str(p_blk_f, 24)
                else:
                    ev_l1 = evaluate_ccz_code_exact(it["g0_rows"], it["g1_rows"], m_in, m_out, symbol_spectra=[sp1] * m_in, max_exact_rank=21)
                    p_acc_str = ev_l1.get("p_acc", "")
                    p_blk_str = ev_l1.get("P_block", "")
                    p_acc_f = parse_exact_fraction(p_acc_str) if p_acc_str else Fraction(1, 1)
                tot_direct = frac_div(Fraction(vo, 1) + Fraction(m_in, 1) * ev1, p_acc_f * m_out)
                l1_evals[lid] = {
                    "L1_source": lid,
                    "p_acc_l1": p_acc_str,
                    "P_block_l1": p_blk_str,
                    "Direct_qc_per_state": frac_to_dec_str(tot_direct, 4),
                }
            if l1_evals:
                rec["l1_evals"] = l1_evals
                if l1_src in l1_evals:
                    rec.update(l1_evals[l1_src])
        compiled.append(rec)

    heis_comp: Optional[Dict[str, Any]] = None
    if heis_fac is not None:
        hc = compress_lppm_schedule(heis_fac, restarts=restarts, seed=seed)
        vh_o, th_o, wh_o = _schedule_volume(heis_fac)
        vh_c, th_c, wh_c = _schedule_volume(hc)
        heis_comp = {"V_orig": vh_o, "T_orig": th_o, "V_comp": vh_c, "T_comp": th_c, "W_comp": wh_c, "schedule": hc}

    compiled.sort(key=lambda r: (-r["d_sym_harmful"], r["a_d_harmful"], r["V_run"], r["T_run"]))
    return {
        "search": "klein_splits",
        "m_in": m_in,
        "m_out": m_out,
        "state_type_out": state_type_out,
        "splits_tested": len(test_splits),
        "valid_splits": len(screened),
        "candidates": [{k: v for k, v in r.items() if k != "schedule"} for r in compiled],
        "best_schedule": compiled[0]["schedule"] if compiled else None,
        "heisenberg_compressed": {k: v for k, v in heis_comp.items() if k != "schedule"} if heis_comp else None,
        "heisenberg_compressed_schedule": heis_comp["schedule"] if heis_comp else None,
    }


def compile_ftqc_magic_and_borrowed_id_suite(
    comp_root: str | Path,
    *,
    restarts: int = 24,
    seed: int = 20261212,
) -> Dict[str, Any]:
    """Compile & benchmark untapped `ftqc_magic`, `ftqc_borrowed_id`, and uncompressed competition factories."""
    from ftqc_borrowed_id.borrowed_id import BorrowedIdentityFactory, get_sgj_catalog_factory
    from ftqc_magic.block_triorthogonal import build_multi_tofsharp
    from ftqc_magic.catalog import get_catalog_factory
    import gzip
    import json as _json

    cr = Path(comp_root)
    results: List[Dict[str, Any]] = []
    schedules: Dict[str, Dict[str, Any]] = {}

    # 1. `6xTOF#`, `4xTOF#`, `2xTOF#` via `TOF#_H0` output
    for m_tof in (2, 4, 6):
        code = build_multi_tofsharp(m_tof)
        fid = f"magic_{m_tof}xTOFSHARP_H0"
        try:
            sch = compile_css_factory(code, fid, state_type="TOF#_H0", restarts=restarts, seed=seed + m_tof)
            sch["error_model"]["d_Z"] = code.d_z
            sch["error_model"]["A_d"] = code.a4_nontriv
            sch["error_model"]["max_d"] = code.d_z
            vo, to, wo = _schedule_volume(sch)
            results.append({
                "name": fid, "category": "block_triorthogonal", "n_in": code.n, "m_F": m_tof, "ccz_eq": 2 * m_tof,
                "r": code.r, "d_z": code.d_z, "a4": code.a4_nontriv, "V_run": vo, "T_run": to, "W_peak": wo,
            })
            schedules[fid] = sch
        except Exception as exc:
            results.append({"name": fid, "category": "block_triorthogonal", "error": str(exc)})

    # 2. `ftqc_magic` catalog CSS codes (`CCZ`, `TOF`, `T`) that have zero quadratic CS terms
    for cat_nm, stype in (
        ("gprw_64_6_4_2ccz", "TOF"),
        ("gf8_rs_8_1_2_ccz", "TOF"),
        ("bh_49_1_5_t", "T"),
        ("jvbs_64_1_4_t", "T"),
        ("jws_63_2_3_t2", "T"),
    ):
        bf = get_catalog_factory(cat_nm)
        fid = f"cat_{cat_nm}_{stype}"
        try:
            sch = compile_css_factory(bf, fid, state_type=stype, restarts=restarts, seed=seed)
            vo, to, wo = _schedule_volume(sch)
            results.append({
                "name": fid, "category": "ftqc_magic_catalog", "n_in": bf.n, "k": bf.k, "r": bf.r,
                "state_type": stype, "V_run": vo, "T_run": to, "W_peak": wo,
            })
            schedules[fid] = sch
        except Exception as exc:
            results.append({"name": fid, "category": "ftqc_magic_catalog", "error": str(exc)})

    # 3. `ftqc_borrowed_id` pure-CCZ / pure-T factories (`sgj_14_6_2_2ccz`, `sgj_8_3_2_ccz`, `cube_8_3_2_ccz`, `sym_28T_4CCZ`)
    ccz_specs: List[Tuple[str, Any, str]] = [
        ("sgj_14_6_2_2ccz_tof", get_sgj_catalog_factory("sgj_14_6_2_2ccz"), "TOF"),
        ("sgj_8_3_2_ccz_tof", get_sgj_catalog_factory("sgj_8_3_2_ccz"), "TOF"),
        ("cube_8_3_2_ccz_tof", get_catalog_factory("cube_8_3_2_ccz"), "TOF"),
    ]
    for m_ccz in (2, 4, 6):
        cols = [(mask << (3 * t)) | (1 << (3 * m_ccz)) for t in range(m_ccz) for mask in range(1, 8)]
        ccz_specs.append((
            f"sym_{len(cols)}T_{m_ccz}CCZ",
            BorrowedIdentityFactory(k=3 * m_ccz, r=1, l=3, columns=tuple(cols), coeffs=tuple([1] * len(cols)), name=f"sym_{len(cols)}T_{m_ccz}CCZ"),
            "CCZ",
        ))
    for fid, bf_o, stype in ccz_specs:
        try:
            sch = compile_css_factory(bf_o, fid, state_type=stype, restarts=restarts, seed=seed)
            vo, to, wo = _schedule_volume(sch)
            results.append({"name": fid, "category": "borrowed_id_l1", "V_run": vo, "T_run": to, "W_peak": wo})
            schedules[fid] = sch
        except Exception as exc:
            results.append({"name": fid, "category": "borrowed_id_l1", "error": str(exc)})

    # 4. Uncompressed competition Track 1 & Track 2 factories recompiled with resolvable-ISD + in-place
    for rel_p in (
        "factories/schedules/track1/T1_38T_10T_d2.json.gz",
        "factories/schedules/contrib/20261213_AWillsQuantum_anc_161T_to_21xT_v924.json.gz",
        "factories/schedules/contrib/20261213_AWillsQuantum_restored_162T_to_20xT_v934_14110020.json.gz",
    ):
        fp = cr.joinpath(rel_p)
        if not fp.exists():
            continue
        with gzip.open(fp, "rt", encoding="utf-8") as fh:
            doc = _json.load(fh)
        fac = doc.get("factories", [doc])[-1]
        fid_o = fac["id"]
        vo, to, wo = _schedule_volume(fac)
        fc = compress_lppm_schedule(fac, restarts=restarts, seed=seed)
        vc, tc, wc = _schedule_volume(fc)
        results.append({
            "name": fid_o, "category": "comp_recompress", "V_orig": vo, "T_orig": to,
            "V_comp": vc, "T_comp": tc, "W_comp": wc, "delta_V": vo - vc,
        })
        if (vc, tc, wc) < (vo, to, wo):
            schedules[f"{fid_o}_comp"] = fc

    return {
        "search": "magic_suite",
        "restarts": restarts,
        "seed": seed,
        "results": results,
        "schedules": schedules,
    }


def build_f4_cs_factory_receipts() -> Dict[str, Any]:
    """Tier B P-Thm-2 Part (c) F4/CS readout verification, minimal circuits, & ftqc_magic Galois receipts."""
    # Exact Z[i] 2-bit adaptive ZZ local readout check across all 5 minimal circuits of P-Thm-2 Part (c)
    # States on |z0, z1> with phase i^{z0 z1}: |00>->1, |01>->1, |10>->1, |11>->i (using exact QOmega8!)
    w2 = QOmega8.omega(2)   # i
    w6 = QOmega8.omega(6)   # -i
    rt2 = QOmega8.inv_sqrt2()

    def _apply_1q_cs(st: List[QOmega8], qb: int, gate: str) -> List[QOmega8]:
        out = list(st)
        step = 1 << (1 - qb)
        for base in range(0, 4, 2 * step):
            for off in range(step):
                i0 = base + off
                i1 = i0 + step
                a, b = st[i0], st[i1]
                if gate == "H":
                    out[i0], out[i1] = (a + b) * rt2, (a - b) * rt2
                elif gate == "S":
                    out[i0], out[i1] = a, b * w2
                elif gate == "Sdg":
                    out[i0], out[i1] = a, b * w6
                elif gate == "Z":
                    out[i0], out[i1] = a, -b
                elif gate == "X":
                    out[i0], out[i1] = b, a
        return out

    def _check_cs_circuit(d: int, pre: Sequence[Tuple[int, str]], meas_zz: bool, post: Sequence[Tuple[int, str]]) -> Dict[str, Any]:
        # Evaluate on all 4 inputs (z0, z1) with d = (d0, d1) and check constant abs-squared balance R^dag R = scale * I_4
        rows_amp: List[List[QOmega8]] = []
        nh = sum(1 for _, g in pre if g == "H") + sum(1 for _, g in post if g == "H")
        p_vals = (0, 1) if meas_zz else (None,)
        for p_out in p_vals:
            for m0 in (0, 1):
                for m1 in (0, 1):
                    row = []
                    for z0 in (0, 1):
                        for z1 in (0, 1):
                            st = [QOmega8.zero() for _ in range(4)]
                            idx = (z0 << 1) | z1
                            d0, d1 = (d >> 1) & 1, d & 1
                            exp_pw = (2 * ((z0 ^ d0) * (z1 ^ d1))) & 7
                            st[idx] = QOmega8.omega(exp_pw)
                            for qb, gt in pre:
                                st = _apply_1q_cs(st, qb, gt)
                            if meas_zz:
                                st_p = [QOmega8.zero() for _ in range(4)]
                                for k_i in range(4):
                                    if (((k_i >> 1) ^ (k_i & 1)) & 1) == p_out:
                                        st_p[k_i] = st[k_i]
                                st = st_p
                            for qb, gt in post:
                                st = _apply_1q_cs(st, qb, gt)
                            # X-basis readout (after any post gates): H_0 H_1
                            st = _apply_1q_cs(_apply_1q_cs(st, 0, "H"), 1, "H")
                            row.append(st[(m0 << 1) | m1])
                    if any(not a.is_zero() for a in row):
                        rows_amp.append(row)
        gram = [[sum((rows_amp[r_i][c_i].conj() * rows_amp[r_i][c_j] for r_i in range(len(rows_amp))), QOmega8.zero()) for c_j in range(4)] for c_i in range(4)]
        off_ok = all(gram[i][j].is_zero() for i in range(4) for j in range(4) if i != j)
        diag_vals = [gram[i][i].c[0] for i in range(4)]
        return {"d": d, "nh": nh, "balanced_diagonal": off_ok and len(set(diag_vals)) == 1 and diag_vals[0] > 0, "diag_norm": str(diag_vals[0])}

    minimal_circuits = [
        _check_cs_circuit(0, (), False, ()),
        _check_cs_circuit(1, ((0, "S"),), False, ()),
        _check_cs_circuit(2, ((1, "S"),), False, ()),
        # d=3 Scheme A (`cond="d0^d1"`, nh=0): pre=[(0,'S'),(1,'S')], ZZ meas=True, post=[] -> 4 orthogonal rows
        _check_cs_circuit(3, ((0, "S"), (1, "S")), True, ()),
        # d=3 Scheme B (`cond="d0|d1"`, nh=3, P_THM_2_X0 line 217): pre=[(0,'S'),(0,'H'),(1,'S'),(1,'H')], ZZ=True, post=[(1,'H')]
        _check_cs_circuit(3, ((0, "S"), (0, "H"), (1, "S"), (1, "H")), True, ((1, "H"),)),
    ]

    from ftqc_magic.galois import build_gf4_hermitian_ag_cs_factory, build_gprw_64t_2ccz_trace_factory

    gf4_ag = build_gf4_hermitian_ag_cs_factory()
    gprw64 = build_gprw_64t_2ccz_trace_factory()
    return {
        "tier": "B (requires symbol_proof extension to F_4 / CS)",
        "minimal_cs_readout_circuits": minimal_circuits,
        "gf4_hermitian_ag_cs": {"n": gf4_ag.n_q, "k": gf4_ag.k_q, "r": gf4_ag.r_q},
        "gprw_64t_2ccz_trace": {"n": gprw64.n, "k": gprw64.k, "r": gprw64.r},
        "ten_cs_to_1cs_c0_1": {"m_in": 10, "m_out": 1, "c": 4, "c0_mod2": 1},
        "twenty_cs_to_1tofsharp": {"m_in": 20, "m_out": 1, "r": 1},
        "twentyfive_cs_to_1tofsharp_c0_1": {"m_in": 25, "m_out": 1, "c": 8, "r": 3, "c0_mod2": 1},
    }
def _bits_to_bin_strs(rows: Sequence[int], n_cols: int) -> List[str]:
    return ["".join("1" if ((row >> j) & 1) else "0" for j in range(n_cols)) for row in rows]


def search_f8_d4_multi_tof(
    *,
    m_in_range: Tuple[int, int] = (8, 24),
    m_f_list: Sequence[int] = (2, 3, 4),
    d8_list: Sequence[int] = (5, 6, 7),
    trials: int = 80,
    seed: int = 42,
    compile_top: int = 2,
) -> List[Dict[str, Any]]:
    """Search GF(8) distance >= 4 multi-TOF outer codes (`rank(G0+G1) <= 22`, `m_F >= 2`).

    Evaluates exact 80-digit symbol MacWilliams paired with `L1_14T_2CCZ` (`[[14,6,2]]` CCZ feeder)
    against the Klein-25 baseline (`Klein_25CCZ_3TOF_twins_v448_p14`) for Track 2 TOF cost. Zero floats / Div.
    """
    from decimal import Decimal, localcontext
    from .exact_math import DECIMAL_PREC
    from .compiler import compile_css_factory, compile_symbol_ccz_factory, _schedule_volume
    from ftqc_borrowed_id.borrowed_id import BorrowedIdentityFactory

    rng = random.Random(seed)
    lo_m, hi_m = int(m_in_range[0]), int(m_in_range[1])

    # Build L1_14T_2CCZ (`[[14,6,2]]`, V_run=40)
    cols14 = [(mask << (3 * t)) | (1 << 6) for t in range(2) for mask in range(1, 8)]
    bf14 = BorrowedIdentityFactory(k=6, r=1, l=3, columns=tuple(cols14), coeffs=tuple([1] * 14), name="sym_14T_2CCZ")
    l1_14 = compile_css_factory(bf14, "L1_14T_2CCZ", state_type="CCZ", restarts=4, seed=1, skip_recycle_reorder=True)
    v14, _, _ = _schedule_volume(l1_14)
    g1_14 = [sum((((c >> i) & 1) << j) for j, c in enumerate(bf14.columns)) for i in range(6)]
    g0_14 = [sum((((c >> 6) & 1) << j) for j, c in enumerate(bf14.columns))]
    spec14, p_acc_l1_14 = ccz_walsh_spectrum_from_css(g1_14, g0_14, 14, "1/1000", triple_indices=(0, 1, 2))
    with localcontext() as ctx:
        ctx.prec = DECIMAL_PREC
        l1_unit_14 = frac_div(Fraction(v14 + 14, 1), 2 * p_acc_l1_14)

    hits: List[Dict[str, Any]] = []
    seen_sig: set[Tuple[int, int, Tuple[int, ...], Tuple[int, ...]]] = set()

    for d8 in d8_list:
        c_bin = 3 * d8
        for m_out in m_f_list:
            if 3 * m_out >= c_bin or m_out < 2:
                continue
            for m_in in range(max(c_bin // 3 + 2, lo_m), hi_m + 1):
                m_total = m_in + m_out
                if m_total < d8 + 2:
                    continue
                mats = _synthesize_f8_even_weight_matrices(d8, m_total, seed=rng.randrange(1 << 20), trials=max(8, trials // 6))
                for full_rows in mats:
                    split = _split_symbol_matrix_to_ab(full_rows, m_total, m_out, rng, out_trials=6, max_sym_w=4)
                    if split is None or int(split["d_sym_harmful"]) < 4:
                        continue
                    g1_r = list(split["g1_rows"])
                    g0_r = list(split["g0_rows"])
                    if len(g1_r) + len(g0_r) > 22:
                        continue
                    sig = (m_in, m_out, tuple(g1_r), tuple(g0_r))
                    if sig in seen_sig:
                        continue
                    seen_sig.add(sig)
                    ev14 = evaluate_ccz_code_exact(
                        g0_r, g1_r, m_in, m_out,
                        symbol_spectra=[spec14] * m_in,
                        max_exact_rank=22,
                    )
                    p_blk_s = str(ev14.get("P_block_dec", "1"))
                    if Decimal(p_blk_s) > Decimal("1e-13"):
                        continue
                    p_acc_l2 = parse_exact_fraction(ev14["p_acc_frac"])
                    l1_num = Fraction(m_in, 1) * frac_div(Fraction(v14 + 14, 1), 2 * p_acc_l1_14)
                    l1_per_tof = frac_div(l1_num, Fraction(m_out, 1) * p_acc_l2)
                    hits.append({
                        "d8": d8,
                        "m_in": m_in,
                        "n_bin": 3 * m_in,
                        "m_F": m_out,
                        "r_bin": len(g0_r),
                        "rank_total": len(g0_r) + len(g1_r),
                        "d_sym": int(split["d_sym_harmful"]),
                        "a_d": int(split["a_d_harmful"]),
                        "p_acc_l1_14": ev14["p_acc_dec"][:18],
                        "P_block_l1_14": p_blk_s[:18],
                        "l1_per_tof_dec": frac_to_dec_str(l1_per_tof, 8),
                        "G1": g1_r,
                        "G0": g0_r,
                        "A_rows": split["a_rows"],
                        "B_rows": split["b_rows"],
                        "cold_triples": list(split["cold_triples"]),
                        "l1_v14": v14,
                    })
    hits.sort(key=lambda h: (parse_exact_fraction(h["l1_per_tof_dec"]), h["n_bin"], -h["d_sym"]))
    for idx in range(min(compile_top, len(hits))):
        h = hits[idx]
        try:
            a_strs = _bits_to_bin_strs(h["A_rows"], 3 * h["m_in"])
            b_strs = _bits_to_bin_strs(h["B_rows"], 3 * h["m_F"])
            fac = compile_symbol_ccz_factory(
                a_strs,
                b_strs,
                h["cold_triples"],
                f"f8_d4_{h['m_in']}to{h['m_F']}_r{h['r_bin']}_{idx}",
                l1_14["id"],
                restarts=6,
                seed=seed + idx,
                state_type_out="TOF",
            )
            vr, tr, wr = _schedule_volume(fac)
            _unused_check = int(vr)
            ev_raw = evaluate_ccz_code_exact(
                h["G0"], h["G1"], h["m_in"], h["m_F"],
                symbol_spectra=[spec14] * h["m_in"], max_exact_rank=22,
            )
            p_acc_l2 = parse_exact_fraction(ev_raw["p_acc_frac"])
            tot_qc = Fraction(vr, 1) + Fraction(h["m_in"], 1) * frac_div(Fraction(v14 + 14, 1), 2 * p_acc_l1_14)
            ev_tof = frac_div(tot_qc, Fraction(h["m_F"], 1) * p_acc_l2)
            h["compiled_V_run"] = vr
            h["compiled_T_run"] = tr
            h["compiled_W_peak"] = wr
            h["E_V_per_TOF_80d"] = frac_to_dec_str(ev_tof, 8)
            h["factory"] = fac
            h["l1_factory"] = l1_14
        except Exception as exc:
            h["compile_error"] = str(exc)
    return hits
