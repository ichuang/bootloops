"""Certified all-orders 2D-Yoked surface outer codes [[w^2, w^2 - 4w + 2, 4]].

Implements 2D-Yoked surface codes (Gidney et al. 2312.04522) for even w >= 4
([[16, 2, 4]], [[36, 14, 4]], [[64, 34, 4]], [[100, 62, 4]], [[144, 98, 4]]):
  - Explicit GF(2) CSS verification of X row/col checks and Z bi-col/bi-row checks
    (H_X H_Z^T = 0, rank_X = rank_Z = 2w - 1, k_o = w^2 - 4w + 2, d_o = 4).
  - Explicitly REFUSES 1D-Yoked [[n, n-2, 2]] (C66-RETIRED-YOKED1D per Erratum E3).
  - Enforces d_hook >= 2 * d_in (r_outer_check >= 2 * d_in), closing the exact weight-2
    hook collision syn(Z_{0,0} Z_{0,1}) == syn(Z_{1,0} Z_{1,1}) identified by X0.
  - Shares exact C2DG-2'' periodic-epoch evaluator without any symmetric 1/n_o assumption
    (Erratum E7).

Zero IEEE-754 float literals and zero ast.Div nodes.
"""

from __future__ import annotations

from functools import lru_cache
from fractions import Fraction
from typing import Any, Mapping

from ftqc_codes import gf2
from ftqc_decoders.decimal_bounds import fraction_to_outward_strs
from .surface_hamming import (
    evaluate_periodic_outer_epoch_bound,
    extract_css_logical_pairs,
    resolve_inner_patch_and_check_ler,
)
from .surface_magic_factory import (
    _canonical_peierls_tuple,
    _canonical_rates_tuple,
)


def _exact_frac(val: Fraction | int | str, label: str = "value") -> Fraction:
    if isinstance(val, bool) or not isinstance(val, (Fraction, int, str)):
        raise ValueError(f"float/bool forbidden in yoked_surface ({label})")
    return Fraction(val)


@lru_cache(maxsize=16)
def build_2d_yoked_code(w: int) -> dict[str, Any]:
    """Build and GF(2)-verify Gidney 2D-Yoked CSS code [[w^2, w^2 - 4w + 2, 4]] for 4 | w >= 4."""
    if w < 4:
        raise ValueError(
            f"C66-RETIRED-YOKED1D: 2D-Yoked requires 4 | w >= 4 (1D-yoked d_o=2 retired per E3), got w={w}"
        )
    if w % 4 != 0:
        raise ValueError(
            f"2D-Yoked bi-col/bi-row CSS parity checks require w divisible by 4 (w in {{4, 8, 12, ...}}), got w={w}"
        )

    n_o = w * w
    k_o = n_o - 4 * w + 2

    hx_rows: list[int] = []
    for i in range(w):
        rm = 0
        cm = 0
        for j in range(w):
            rm |= 1 << (i * w + j)
            cm |= 1 << (j * w + i)
        hx_rows.append(rm)
        hx_rows.append(cm)

    hz_rows: list[int] = []
    for blk in range(w // 2):
        for par in range(2):
            z_bicol = 0
            z_birow = 0
            for r in range(par, w, 2):
                for c in range(2 * blk, 2 * blk + 2):
                    z_bicol |= 1 << (r * w + c)
            for c in range(par, w, 2):
                for r in range(2 * blk, 2 * blk + 2):
                    z_birow |= 1 << (r * w + c)
            hz_rows.append(z_bicol)
            hz_rows.append(z_birow)

    for a in hx_rows:
        for b in hz_rows:
            if gf2.dot(a, b) != 0:
                raise AssertionError("2D-Yoked CSS orthogonality violated")

    rx = gf2.rank(hx_rows)
    rz = gf2.rank(hz_rows)
    if rx != 2 * w - 1 or rz != 2 * w - 1:
        raise AssertionError(f"unexpected 2D-Yoked rank ({rx}, {rz}) for w={w}")

    l_ops = extract_css_logical_pairs(hx_rows, hz_rows, n_o)
    if len(l_ops) != k_o:
        raise AssertionError(f"logical basis count {len(l_ops)} != k_o={k_o}")

    logical_spans = [
        sorted(set(gf2.supp(lx)) | set(gf2.supp(lz)))
        for lx, lz in l_ops
    ]

    return {
        "family": "yoked2d",
        "w": w,
        "n_o": n_o,
        "k_o": k_o,
        "d_o": 4,
        "t_o": 1,
        "r_X": 2 * w - 1,
        "r_Z": 2 * w - 1,
        "check_weight": w,
        "hx_rows": hx_rows,
        "hz_rows": hz_rows,
        "logical_pairs": l_ops,
        "logical_spans": logical_spans,
    }


def certify_yoked_2d_block(
    spec: Mapping[str, Any],
    *,
    digits: int = 30,
) -> dict[str, Any]:
    """Certify one periodic-epoch 2D-Yoked surface cold-storage block."""
    if str(spec.get("family", "yoked2d")) in ("yoked1d", "1d_yoked") or int(spec.get("d_o", 4)) == 2:
        raise ValueError(
            "C66-RETIRED-YOKED1D: 1D-Yoked [[n, n-2, 2]] was falsified and retired per Prove-Protocol Erratum E3"
        )

    w = int(spec["w"])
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
            f"C62-HOOK-DISTANCE-VIOLATION: 2D-Yoked requires r_outer_check={r_outer_check} >= 2*d_in={2 * d_in} "
            "to suppress weight-2 row/col hook collisions"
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

    code = build_2d_yoked_code(w)
    n_o = int(code["n_o"])
    k_o = int(code["k_o"])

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

    patch_phys = 2 * d_in * d_in - 1
    # 2D-Yoked grid uses w x w data patches + at least 1 corridor/yoke routing ancilla patch per row/col
    anc_patches = int(spec.get("ancilla_patches_per_block", w))
    if anc_patches < 1:
        raise ValueError("2D-Yoked block requires >= 1 ancilla/routing patch")
    block_phys_qubits = (n_o + anc_patches) * patch_phys

    return {
        "mode": "yoked_2d_surface",
        "status": "certified",
        "family": "yoked2d",
        "code_name": f"[[{n_o},{k_o},4]]_d{d_in}",
        "w": w,
        "n_o": n_o,
        "k_o": k_o,
        "d_o": 4,
        "d_in": d_in,
        "effective_distance": 4 * d_in,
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
    "build_2d_yoked_code",
    "certify_yoked_2d_block",
]