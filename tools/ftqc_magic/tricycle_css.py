"""The tricycle CSS code with X and Z swapped, which carries a transversal CCZ."""

from __future__ import annotations

from typing import Any

from ftqc_codes.transversal_ccz_verify import (
    _canonical_logical_pairs,
    _reindexed_fanout_triples,
    _tricycle_6path_cup_triples,
    apply_x_repetition_fanout,
)


def load_swapped_tricycle_css(Lx: int, Ly: int, Lz: int, *, fanout_m: int = 1) -> dict[str, Any]:
    """Build Theorem J8-1-v2 swapped 3D tricycle CSS code (H_X=vertices wt 6, H_Z=faces wt 4)."""
    from ftqc_codes import codes as fc_codes
    from ftqc_magic.qldpc_factory import build_tricycle_code

    tri = build_tricycle_code(Lx, Ly, Lz)
    n = tri.n_qubits
    # Swap X <-> Z roles so 6-path cup-product CCZ preserves H_Z rowspace
    hx = [int(r) for r in tri.hz_rows]
    hz = [int(r) for r in tri.hx_rows]
    lx, lz = _canonical_logical_pairs(hx, hz, n)
    raw_triples = _tricycle_6path_cup_triples(Lx, Ly, Lz)

    if fanout_m == 1:
        css = fc_codes.CSSCode(name=f"tri_{Lx}x{Ly}x{Lz}_swapped", n=n, hx=tuple(hx), hz=tuple(hz))
        return {
            "name": css.name,
            "n": n,
            "k": len(lx),
            "hx": hx,
            "hz": hz,
            "lx": lx,
            "lz": lz,
            "triples": raw_triples,
            "css_code": css,
        }

    new_triples, m1, m2, m3 = _reindexed_fanout_triples(raw_triples, n, n, n, force_uniform_m=fanout_m)
    if not (m1 == m2 == m3):
        raise ValueError("Asymmetric tricycle degree encountered during symmetric fan-out")
    fan = apply_x_repetition_fanout(hx, hz, lx, lz, n, m1)
    css = fc_codes.CSSCode(
        name=f"tri_{Lx}x{Ly}x{Lz}_fanX{fanout_m}",
        n=fan["n"],
        hx=tuple(fan["hx"]),
        hz=tuple(fan["hz"]),
    )
    return {
        "name": css.name,
        "n": fan["n"],
        "k": fan["k"],
        "hx": fan["hx"],
        "hz": fan["hz"],
        "lx": fan["lx"],
        "lz": fan["lz"],
        "triples": new_triples,
        "css_code": css,
    }
