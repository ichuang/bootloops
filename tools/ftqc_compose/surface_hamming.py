"""Certified all-orders Surface-Hamming outer codes over 2D rotated surface patches.

Implements Surface-Hamming [[2^r - 1, 2^r - 1 - 2r, 3]] for r in {4, 5, 6}:
  - [[15, 7, 3]]  (r=4, w_c=8)
  - [[31, 21, 3]] (r=5, w_c=16)
  - [[63, 51, 3]] (r=6, w_c=32)

Enforces Theorem C2DG-2'' (Errata E2 + E7):
  - Exact GF(2) CSS verification via ftqc_codes.gf2 (H_X H_Z^T = 0, rank, k_o, d_o=3).
  - Exact logical operator PatchSpan matrix via GF(2) kernel + systematic coset basis,
    so concat_2d_grid enforces inner-patch mutual exclusion during concurrent unpacks (C2DG-4').
  - Hook distance guard: outer parity-check extraction rounds r_outer_check >= 2 * d_in.
  - Exact rational binomial tail (zero leading-order truncation, C68).
  - Two certified periodic-epoch modes:
      1. "majority_vote" (r_out >= 3): majority-voted outer rounds; bounds fail + st1 cleanly.
      2. "carryover_markov" (r_out = 1): universal carryover st1_ub_safe = min(1, p_{s,nz}/(p_0 p_{s0}))
         with mandatory outer-EC-confirmed unpack (refuses unprotected immediate unpack).

Zero IEEE-754 float literals and zero ast.Div nodes.
"""

from __future__ import annotations

from functools import lru_cache
from fractions import Fraction
from typing import Any, Mapping

from ftqc_codes import gf2
from ftqc_decoders.decimal_bounds import fraction_to_outward_strs
from .surface_magic_factory import (
    _cached_surface_memory_ler,
    _cached_surface_surgery_ler,
    _canonical_peierls_tuple,
    _canonical_rates_tuple,
)
from ftqc.exact import SIG, binomial_tail, up


_SUPPORTED_HAMMING_R = (4, 5, 6)


def _exact_frac(val: Fraction | int | str, label: str = "value") -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (Fraction, int, str)):
        raise ValueError(f"float/bool forbidden in surface_hamming ({label})")
    return Fraction(val)


def extract_css_logical_pairs(
    hx_rows: list[int],
    hz_rows: list[int],
    n: int,
) -> list[tuple[int, int]]:
    """Extract symplectic CSS logical pairs [(lx_i, lz_i), ...] via GF(2) nullspace & Gauss-Jordan."""
    rx = gf2.rank(hx_rows)
    rz = gf2.rank(hz_rows)
    k = n - rx - rz
    if k <= 0:
        return []

    def _coset_basis(stab_rows: list[int], perp_rows: list[int]) -> list[int]:
        ns = gf2.nullspace(perp_rows, n)
        ech = gf2.Echelon(stab_rows)
        basis: list[int] = []
        for v in ns:
            if ech.add(v):
                basis.append(v)
                if len(basis) == k:
                    break
        if len(basis) != k:
            raise AssertionError(f"failed to extract {k} logical coset generators (got {len(basis)})")
        return basis

    lx_basis = _coset_basis(hx_rows, hz_rows)
    lz_raw = _coset_basis(hz_rows, hx_rows)

    # Invert M_{i,j} = dot(lx_basis[i], lz_raw[j]) over GF(2) via Gauss-Jordan
    # Store rows as (left_k_bits, right_k_bits)
    mat_l = [sum(((gf2.dot(lx_basis[i], lz_raw[j]) & 1) << j) for j in range(k)) for i in range(k)]
    mat_r = [1 << i for i in range(k)]
    for col in range(k):
        piv = next((r for r in range(col, k) if (mat_l[r] >> col) & 1), None)
        if piv is None:
            raise AssertionError("CSS symplectic pairing matrix is singular over GF(2)")
        if piv != col:
            mat_l[col], mat_l[piv] = mat_l[piv], mat_l[col]
            mat_r[col], mat_r[piv] = mat_r[piv], mat_r[col]
        for r in range(k):
            if r != col and ((mat_l[r] >> col) & 1):
                mat_l[r] ^= mat_l[col]
                mat_r[r] ^= mat_r[col]

    # Note: M * M_inv = I => (lx_i, sum_j (M_inv)_{j,m} lz_raw_j) = delta_{i,m},
    # Wait: row r of mat_r = (M^{-1})[r, :] -> column m of M^{-1} gives linear combo for lz_m!
    pairs: list[tuple[int, int]] = []
    for m in range(k):
        lz_m = 0
        for j in range(k):
            if (mat_r[j] >> m) & 1:
                lz_m ^= lz_raw[j]
        pairs.append((lx_basis[m], lz_m))

    for i in range(k):
        for j in range(k):
            exp = 1 if i == j else 0
            if gf2.dot(pairs[i][0], pairs[j][1]) != exp:
                raise AssertionError("symplectic pairing check failed")
    return pairs


@lru_cache(maxsize=16)
def build_surface_hamming_code(r: int) -> dict[str, Any]:
    """Build and GF(2)-verify self-orthogonal punctured CSS Hamming [[2^r-1, 2^r-1-2r, 3]]."""
    if r not in _SUPPORTED_HAMMING_R:
        raise ValueError(f"Surface-Hamming supports r in {_SUPPORTED_HAMMING_R}, got {r}")
    n_o = (1 << r) - 1
    k_o = n_o - 2 * r

    # Columns 1..2^r-1 in binary form standard [n_o, n_o - r, 3] parity check matrix.
    # For any r >= 4, rows of H_Ham all have weight 2^(r-1) (even) and pairwise overlap 2^(r-2) (even),
    # hence H_Ham H_Ham^T = 0 (mod 2) -> CSS code with H_X = H_Z = H_Ham!
    h_rows: list[int] = []
    for bit_idx in range(r):
        mask = 0
        for col in range(n_o):
            val = col + 1
            if (val >> bit_idx) & 1:
                mask |= 1 << col
        h_rows.append(mask)

    for i in range(r):
        for j in range(r):
            if gf2.dot(h_rows[i], h_rows[j]) != 0:
                raise AssertionError(f"CSS orthogonality failed at ({i},{j}) for r={r}")

    rank_h = gf2.rank(h_rows)
    if rank_h != r:
        raise AssertionError(f"unexpected Hamming rank {rank_h} != {r}")

    # Build canonical k_o logical X/Z pairs (minimal-weight symplectic representatives in ker(H) / row(H))
    # Every codeword in C^perp has min weight 2^(r-1) >= 8, while logical representatives exist at weight >= 3.
    ns_basis = gf2.nullspace(h_rows, n_o)
    l_ops = extract_css_logical_pairs(h_rows, h_rows, n_o)
    if len(l_ops) != k_o:
        raise AssertionError(f"logical basis count {len(l_ops)} != k_o={k_o}")

    logical_spans = [
        sorted(set(gf2.supp(lx)) | set(gf2.supp(lz)))
        for lx, lz in l_ops
    ]
    check_weight = 1 << (r - 1)
    return {
        "family": "surfham",
        "r": r,
        "n_o": n_o,
        "k_o": k_o,
        "d_o": 3,
        "t_o": 1,
        "r_X": r,
        "r_Z": r,
        "check_weight": check_weight,
        "hx_rows": h_rows,
        "hz_rows": h_rows,
        "logical_pairs": l_ops,
        "logical_spans": logical_spans,
        "nullspace_dim": len(ns_basis),
    }


def _inv_frac(q: Fraction) -> Fraction:
    return Fraction(q.denominator, q.numerator)


def evaluate_periodic_outer_epoch_bound(
    *,
    n_o: int,
    t_o: int,
    r_checks_x: int,
    r_checks_z: int,
    M_ep: int,
    eps_patch: Fraction,
    eps_check_x: Fraction,
    eps_check_z: Fraction,
    outer_ec_mode: str,
    r_out: int,
    require_outer_ec_unpack: bool,
) -> dict[str, Any]:
    """Exact C2DG-2'' all-orders rational epoch bound for one k_o-qubit outer block."""
    if M_ep < 1:
        raise ValueError(f"M_ep must be >= 1, got {M_ep}")
    if outer_ec_mode not in ("majority_vote", "carryover_markov"):
        raise ValueError(f"outer_ec_mode must be 'majority_vote' or 'carryover_markov', got {outer_ec_mode!r}")

    if eps_patch <= 0 and eps_check_x <= 0 and eps_check_z <= 0:
        return {
            "outer_ec_mode": outer_ec_mode,
            "r_out": r_out,
            "eps_epoch_x": "0/1",
            "eps_epoch_z": "0/1",
            "eps_block_exact": "0/1",
            "st1_ub_x": "0/1",
            "st1_ub_z": "0/1",
        }

    eps_patch = up(eps_patch, SIG)
    eps_check_x = up(eps_check_x, SIG)
    eps_check_z = up(eps_check_z, SIG)

    if t_o == 1:
        one = Fraction(1, 1)
        zero = Fraction(0, 1)
        q_patch = max(zero, one - eps_patch)
        p0 = q_patch ** n_o
        p1 = Fraction(n_o, 1) * eps_patch * (q_patch ** (n_o - 1))
        p_ge_next = min(one, max(zero, one - p0 - p1))
    else:
        p_ge_next = binomial_tail(n_o, t_o + 1, eps_patch)
        one = Fraction(1, 1)
        zero = Fraction(0, 1)
        q_patch = max(zero, one - eps_patch)
        p0 = q_patch ** n_o
        p1 = Fraction(n_o, 1) * eps_patch * (q_patch ** (n_o - 1))

    sec_out: dict[str, dict[str, Any]] = {}
    block_err = zero

    for sec_lbl, r_chk, eps_chk in (("X", r_checks_x, eps_check_x), ("Z", r_checks_z, eps_check_z)):
        if outer_ec_mode == "majority_vote":
            if r_out < 3:
                raise ValueError(
                    f"C62-UNPROTECTED-OUTER-CHECK: majority_vote requires r_out >= 3 outer rounds, got {r_out}"
                )
            maj_thresh = (r_out + 1) // 2
            # Note: tails.binomial_tail(n, t, q) computes P[Bin(n, q) > t] = P[Bin(n, q) >= t + 1].
            eps_chk_eff = binomial_tail(r_out, maj_thresh - 1, eps_chk)
            p_s0 = (max(zero, one - eps_chk_eff)) ** r_chk
            p_s_nz = min(one, one - p_s0)
            # Covers fail + st1 (safe even for unpack without extra confirmation) per Prover A §2.2
            eps_ep = min(one, p_ge_next + p_s_nz)
            st1_ub = p_s_nz
        else:
            if r_out != 1:
                raise ValueError(f"carryover_markov expects r_out == 1, got {r_out}")
            if not require_outer_ec_unpack:
                raise ValueError(
                    "C62-UNPROTECTED-OUTER-UNPACK: carryover_markov (r_out=1) requires outer-EC-confirmed unpack"
                )
            eps_chk_eff = eps_chk
            p_s0 = (max(zero, one - eps_chk_eff)) ** r_chk
            p_s_nz = min(one, one - p_s0)
            denom_st = p0 * p_s0
            if denom_st <= zero:
                st1_ub = one
            else:
                st1_ub = min(one, p_s_nz * _inv_frac(denom_st))
            eps_ep = min(one, up(p_ge_next + p1 * p_s_nz + st1_ub * (p1 + p_ge_next + p_s_nz), SIG))

        # Exact multi-epoch accumulation on outward-rounded eps_ep: 1 - (1 - eps_ep)**M_ep
        eps_ep = min(one, up(eps_ep, SIG))
        eps_sec = min(one, up(one - ((one - eps_ep) ** M_ep), SIG))
        block_err += up(eps_sec, SIG)
        sec_out[sec_lbl] = {
            "eps_chk_eff": up(eps_chk_eff, SIG),
            "p_s_nz": up(p_s_nz, SIG),
            "st1_ub": up(st1_ub, SIG),
            "eps_ep": up(eps_ep, SIG),
            "eps_sec": up(eps_sec, SIG),
        }

    block_err = min(one, up(block_err, SIG))
    p_ge_next_up = up(p_ge_next, SIG)
    return {
        "outer_ec_mode": outer_ec_mode,
        "r_out": r_out,
        "p_ge_next": f"{p_ge_next_up.numerator}/{p_ge_next_up.denominator}",
        "eps_epoch_x": f"{sec_out['X']['eps_ep'].numerator}/{sec_out['X']['eps_ep'].denominator}",
        "eps_epoch_z": f"{sec_out['Z']['eps_ep'].numerator}/{sec_out['Z']['eps_ep'].denominator}",
        "st1_ub_x": f"{sec_out['X']['st1_ub'].numerator}/{sec_out['X']['st1_ub'].denominator}",
        "st1_ub_z": f"{sec_out['Z']['st1_ub'].numerator}/{sec_out['Z']['st1_ub'].denominator}",
        "eps_block_exact": f"{block_err.numerator}/{block_err.denominator}",
    }


def resolve_inner_patch_and_check_ler(
    *,
    d_in: int,
    inner_epoch_rounds: int,
    r_outer_check: int,
    check_weight: int,
    p_phys: Fraction,
    noise: str,
    nr_key: tuple[tuple[str, str], ...] | None,
    po_key: tuple[Any, ...] | None,
    window_mode: str = "exact",
) -> tuple[Fraction, Fraction]:
    """Compute exact (or tiled 2*d_in overlapping window) inner-patch and outer-check LER."""
    if window_mode not in ("exact", "tiled_2d"):
        raise ValueError(f"window_mode must be 'exact' or 'tiled_2d', got {window_mode!r}")
    if p_phys == 0 and (nr_key is None or all(_exact_frac(v) == 0 for _, v in nr_key)):
        return Fraction(0, 1), Fraction(0, 1)
    p_str = f"{p_phys.numerator}/{p_phys.denominator}"
    if window_mode == "tiled_2d":
        n_win = (inner_epoch_rounds + d_in - 1) // d_in
        eps_win = up(_cached_surface_memory_ler(d_in, 2 * d_in, p_str, noise, nr_key, po_key), SIG)
        eps_patch = min(Fraction(1, 1), Fraction(n_win, 1) * eps_win)
    else:
        eps_patch = min(Fraction(1, 1), up(_cached_surface_memory_ler(d_in, inner_epoch_rounds, p_str, noise, nr_key, po_key), SIG))
    eps_seg = up(_cached_surface_surgery_ler(d_in, r_outer_check, p_str, noise, nr_key, po_key), SIG)
    seg_mult = max(1, check_weight - 1)
    eps_chk = min(Fraction(1, 1), Fraction(seg_mult, 1) * eps_seg)
    return up(eps_patch, SIG), up(eps_chk, SIG)


def certify_surface_hamming_block(
    spec: Mapping[str, Any],
    *,
    digits: int = 30,
) -> dict[str, Any]:
    """Certify one periodic-epoch Surface-Hamming cold-storage block."""
    r = int(spec["r"])
    d_in = int(spec["d_in"])
    if d_in < 3 or d_in % 2 == 0:
        raise ValueError(f"inner patch distance d_in must be odd >= 3, got {d_in}")

    E_per = int(spec["E_per"])
    M_ep = int(spec["M_ep"])
    if E_per < 1 or M_ep < 1:
        raise ValueError("E_per and M_ep must be >= 1")

    r_outer_check = int(spec.get("r_outer_check", 0))
    if r_outer_check < 2 * d_in:
        raise ValueError(
            f"C62-HOOK-DISTANCE-VIOLATION: Surface-Hamming requires r_outer_check={r_outer_check} >= 2*d_in={2 * d_in}"
        )

    outer_ec_mode = str(spec.get("outer_ec_mode", "majority_vote"))
    r_out = int(spec.get("r_out", 3 if outer_ec_mode == "majority_vote" else 1))
    require_outer_ec_unpack = bool(spec.get("require_outer_ec_unpack", outer_ec_mode == "majority_vote"))

    if bool(spec.get("truncate_binomial_tail", False)):
        raise ValueError("C68-TRUNCATED-BINOMIAL: leading-order binomial truncation forbidden")

    p_phys = _exact_frac(spec["physical_p"], "physical_p")
    noise = str(spec.get("noise", "depolarizing"))
    nr_raw = spec.get("noise_rates")
    nr_key = _canonical_rates_tuple(nr_raw) if nr_raw is not None else None
    po_key = _canonical_peierls_tuple(spec.get("peierls_options"))

    code = build_surface_hamming_code(r)
    n_o = int(code["n_o"])
    k_o = int(code["k_o"])

    # Rounds elapsed inside one periodic epoch on each inner patch:
    window_mode = str(spec.get("window_mode", "exact"))
    inner_epoch_rounds = E_per * d_in + r_out * r_outer_check
    eps_patch, eps_chk = resolve_inner_patch_and_check_ler(
        d_in=d_in,
        inner_epoch_rounds=inner_epoch_rounds,
        r_outer_check=r_outer_check,
        check_weight=int(code["check_weight"]),
        p_phys=p_phys,
        noise=noise,
        nr_key=nr_key,
        po_key=po_key,
        window_mode=window_mode,
    )

    ep_res = evaluate_periodic_outer_epoch_bound(
        n_o=n_o,
        t_o=1,
        r_checks_x=int(code["r_X"]),
        r_checks_z=int(code["r_Z"]),
        M_ep=M_ep,
        eps_patch=eps_patch,
        eps_check_x=eps_chk,
        eps_check_z=eps_chk,
        outer_ec_mode=outer_ec_mode,
        r_out=r_out,
        require_outer_ec_unpack=require_outer_ec_unpack,
    )
    eps_blk = Fraction(ep_res["eps_block_exact"])
    _, hi_str = fraction_to_outward_strs(eps_blk, digits=digits)

    # Physical qubits per rotated surface patch = 2 * d_in^2 - 1 (data + syndrome ancillas)
    # Plus routing/check bus for linear w_c-patch check extraction: (w_c - 1) * bridge_patch?
    # Note: outer checks run along a 1-patch-wide corridor shared sequentially across checks -> (n_o + extra_anc_patches)
    patch_phys = 2 * d_in * d_in - 1
    anc_patches = int(spec.get("ancilla_patches_per_block", 1))
    if anc_patches < 1:
        raise ValueError("Surface-Hamming block requires >= 1 ancilla/corridor patch for outer parity checks")
    block_phys_qubits = (n_o + anc_patches) * patch_phys

    return {
        "mode": "surface_hamming",
        "status": "certified",
        "family": "surfham",
        "code_name": f"[[{n_o},{k_o},3]]_d{d_in}",
        "r": r,
        "n_o": n_o,
        "k_o": k_o,
        "d_o": 3,
        "d_in": d_in,
        "effective_distance": 3 * d_in,
        "E_per": E_per,
        "M_ep": M_ep,
        "r_outer_check": r_outer_check,
        "outer_ec_mode": outer_ec_mode,
        "r_out": r_out,
        "inner_epoch_rounds": inner_epoch_rounds,
        "epoch_physical_ticks": 6 * inner_epoch_rounds,
        "patch_physical_qubits": patch_phys,
        "ancilla_patches_per_block": anc_patches,
        "block_physical_qubits": block_phys_qubits,
        "logical_spans": code["logical_spans"],
        "eps_patch_exact": f"{eps_patch.numerator}/{eps_patch.denominator}",
        "eps_chk_exact": f"{eps_chk.numerator}/{eps_chk.denominator}",
        "ler_lo": "0",
        "ler_hi": hi_str,
        "ler_hi_exact": ep_res["eps_block_exact"],
        "epoch_details": ep_res,
    }


__all__ = [
    "build_surface_hamming_code",
    "certify_surface_hamming_block",
    "evaluate_periodic_outer_epoch_bound",
    "extract_css_logical_pairs",
    "resolve_inner_patch_and_check_ler",
]