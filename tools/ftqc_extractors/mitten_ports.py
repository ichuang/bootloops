"""Canonical G-equivariant logical bases, Mitten magic ports, and Pinnacle L/R seeds.

Implements exact GF(2)[G] square-invertible canonical logical pairs {X_bar_g, Z_bar_h}
for 1x2 x 2x1 Group Lifted-Product Mitten codes (arXiv:2607.28795), LP(Rep(d_rep), B)
magic-port complexes, and Pinnacle GB left/right cyclic seed ports.
"""

from __future__ import annotations

from typing import Any, Sequence

from ftqc_codes import codes, constructions, gf2, lp_mitten


class MittenPortRefusal(ValueError):
    """Explicit refusal carrying a structured Phase 3 / B3 gate code."""

    def __init__(self, code: str, message: str) -> None:
        super().__init__(f"[{code}] {message}")
        self.code = code


def _gf2_matrix_inverse(rows: list[int], dim: int) -> list[int] | None:
    """Invert a `dim x dim` GF(2) matrix represented as row bitmasks; returns None if singular."""
    aug = [(rows[r] & ((1 << dim) - 1)) | (1 << (dim + r)) for r in range(dim)]
    for col in range(dim):
        piv = -1
        for r in range(col, dim):
            if (aug[r] >> col) & 1:
                piv = r
                break
        if piv < 0:
            return None
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        for r in range(dim):
            if r != col and ((aug[r] >> col) & 1):
                aug[r] ^= aug[col]
    mask = (1 << dim) - 1
    return [(aug[r] >> dim) & mask for r in range(dim)]


def _apply_gf2_mat_to_basis_vec(mat_cols_by_row: list[int], vec_idx: int, dim: int) -> int:
    """Multiply matrix `M` (`M[row]` bit `col`) by unit basis vector `e_{vec_idx}` -> column `vec_idx`."""
    out = 0
    for r in range(dim):
        if (mat_cols_by_row[r] >> vec_idx) & 1:
            out |= 1 << r
    return out


def _permute_block_mask(mask: int, perm: Sequence[int], n_blocks: int, G: int) -> int:
    out = 0
    for b in range(n_blocks):
        off = b * G
        blk = (mask >> off) & ((1 << G) - 1)
        cur = blk
        while cur:
            lsb = cur & -cur
            idx = lsb.bit_length() - 1
            out |= 1 << (off + perm[idx])
            cur ^= lsb
    return out


def verify_canonical_basis(
    code: codes.CSSCode,
    basis_rec: dict[str, Any],
    *,
    require_orbit_closure: bool = True,
) -> dict[str, Any]:
    """Verify exact stabilizer commutation, symplectic delta pairing, and G-orbit closure.

    Refuses with:
      - `STABILIZER-COMMUTATION-FAILED` if H_Z X_g != 0 or H_X Z_h != 0
      - `BASIS-PAIRING-CORRUPTED` if X_g . Z_h != delta_{g, h}
      - `ORBIT-CLOSURE-FAILED` if L_g(X_e) != X_g
    """
    x_bars: list[int] = list(basis_rec["x_bars"])
    z_bars: list[int] = list(basis_rec["z_bars"])
    G = int(basis_rec["group_size"])
    if len(x_bars) != G or len(z_bars) != G:
        raise MittenPortRefusal("BASIS-PAIRING-CORRUPTED", f"Expected {G} logical pairs, got {len(x_bars)}/{len(z_bars)}")

    for g in range(G):
        xg = x_bars[g]
        zh = z_bars[g]
        for row in code.hz:
            if (xg & row).bit_count() & 1:
                raise MittenPortRefusal("STABILIZER-COMMUTATION-FAILED", f"X_{g} anticommutes with Z check")
        for row in code.hx:
            if (zh & row).bit_count() & 1:
                raise MittenPortRefusal("STABILIZER-COMMUTATION-FAILED", f"Z_{g} anticommutes with X check")

    for g in range(G):
        for h in range(G):
            dot_gh = (x_bars[g] & z_bars[h]).bit_count() & 1
            want = 1 if g == h else 0
            if dot_gh != want:
                raise MittenPortRefusal(
                    "BASIS-PAIRING-CORRUPTED",
                    f"Canonical symplectic pairing mismatch at ({g}, {h}): got {dot_gh}, expected {want}",
                )

    if require_orbit_closure:
        L = basis_rec["left_perms"]
        ident = int(basis_rec["identity"])
        n_blocks = code.n // G
        x_e = x_bars[ident]
        for g in range(G):
            img = _permute_block_mask(x_e, L[g], n_blocks, G)
            if img != x_bars[g]:
                raise MittenPortRefusal(
                    "ORBIT-CLOSURE-FAILED",
                    f"G-orbit closure failed at group element {g}: L_g(X_e) != X_g",
                )

    w_x = [v.bit_count() for v in x_bars]
    w_z = [v.bit_count() for v in z_bars]
    return {
        "verified": True,
        "group_size": G,
        "x_weight_min": min(w_x),
        "x_weight_max": max(w_x),
        "z_weight_min": min(w_z),
        "z_weight_max": max(w_z),
    }


def canonical_group_logical_basis(code_spec: str | codes.CSSCode) -> dict[str, Any]:
    """Construct verified canonical {X_bar_g, Z_bar_h}_{g in G} on a square-invertible 1x2 x 2x1 Mitten LP."""
    code = codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    con = (code.meta or {}).get("construction") or {}
    if con.get("kind") != "group_lifted_product":
        raise MittenPortRefusal("UNSUPPORTED-CANONICAL-BASIS", f"{code.name} is not a group_lifted_product")
    si = con["seed_inputs"]
    gen = con.get("generator_convention", {})
    G = int(si["group_size"])
    m, na = int(si["shape_a"][0]), int(si["shape_a"][1])
    r, kb = int(si["shape_b"][0]), int(si["shape_b"][1])
    if (m, na, r, kb) != (1, 2, 2, 1):
        raise MittenPortRefusal("UNSUPPORTED-SHAPE", f"Expected [1,2]x[2,1], got {[m, na]}x{[r, kb]}")
    if gen.get("coordinate_order", "cell_major") != "cell_major":
        raise MittenPortRefusal("UNSUPPORTED-LAYOUT", "Expected cell_major coordinate order")

    L, R, ident, inv, abelian = constructions.validate_group_action(G, si["left_perms"], si["right_perms"])
    inv_on_hx = str(gen.get("mult_convention", "hx_inv_left_hz_left")) == "hx_inv_left_hz_left"

    # Extract 5 regular matrix blocks directly from code.hx / code.hz:
    # Block layout: D1=(u=0,j=0), D2=(u=0,j=1), D3=(u=1,j=0), D4=(u=1,j=1), D5=(i=0,v=0)
    mask_G = (1 << G) - 1
    hx_blocks = [[[(code.hx[j * G + t] >> (b * G)) & mask_G for t in range(G)] for b in range(5)] for j in range(2)]
    hz_blocks = [[[(code.hz[u * G + t] >> (b * G)) & mask_G for t in range(G)] for b in range(5)] for u in range(2)]

    # Search pivot block (u_star, j_star) where opposite Z-column and opposite X-column are invertible
    # For (u*, j*), block index p_blk = u* * 2 + j*, partner_x = u* * 2 + (1 - j*), partner_z = (1 - u*) * 2 + j*
    chosen = None
    for u_s in (0, 1):
        for j_s in (0, 1):
            p_blk = u_s * 2 + j_s
            px_blk = u_s * 2 + (1 - j_s)
            pz_blk = (1 - u_s) * 2 + j_s
            inv_hz_px = _gf2_matrix_inverse(hz_blocks[u_s][px_blk], G)
            inv_hx_pz = _gf2_matrix_inverse(hx_blocks[j_s][pz_blk], G)
            if inv_hz_px is not None and inv_hx_pz is not None:
                chosen = (u_s, j_s, p_blk, px_blk, pz_blk, inv_hz_px, inv_hx_pz)
                break
        if chosen is not None:
            break

    if chosen is None:
        raise MittenPortRefusal("CANONICAL-BASIS-NOT-INVERTIBLE", f"No square-invertible pivot pair found in {code.name}")

    u_s, j_s, p_blk, px_blk, pz_blk, inv_hz_px, inv_hx_pz = chosen

    # Multiply (M_inv @ M_piv) over GF(2)
    def mat_mul(A_rows: list[int], B_rows: list[int]) -> list[int]:
        out = [0] * G
        for r_i in range(G):
            acc = 0
            cur = A_rows[r_i]
            while cur:
                lsb = cur & -cur
                k = lsb.bit_length() - 1
                acc ^= B_rows[k]
                cur ^= lsb
            out[r_i] = acc
        return out

    mx_map = mat_mul(inv_hz_px, hz_blocks[u_s][p_blk])
    mz_map = mat_mul(inv_hx_pz, hx_blocks[j_s][p_blk])

    x_bars: list[int] = []
    z_bars: list[int] = []
    for g in range(G):
        vx = (1 << (p_blk * G + g)) | (_apply_gf2_mat_to_basis_vec(mx_map, g, G) << (px_blk * G))
        vz = (1 << (p_blk * G + g)) | (_apply_gf2_mat_to_basis_vec(mz_map, g, G) << (pz_blk * G))
        x_bars.append(vx)
        z_bars.append(vz)

    rec = {
        "code": code.name,
        "group_size": G,
        "identity": ident,
        "abelian": abelian,
        "pivot_block": p_blk,
        "left_perms": L,
        "x_bars": x_bars,
        "z_bars": z_bars,
    }
    stats = verify_canonical_basis(code, rec, require_orbit_closure=True)
    rec["stats"] = stats
    return rec


def lp_rep_magic_port(
    d_rep: int,
    b_elems: Sequence[int],
    group_size: int,
    left_perms: Sequence[Sequence[int]],
    right_perms: Sequence[Sequence[int]],
    *,
    name: str | None = None,
) -> codes.CSSCode:
    """Build the Mitten magic-port ancilla complex LP(Rep(d_rep), B) over GF(2)[G]."""
    if d_rep < 2:
        raise ValueError(f"d_rep must be >= 2, got {d_rep}")
    a_rep = [[0] for _ in range(d_rep)]
    # Rep(d_rep) has (d_rep - 1) x d_rep check matrix with adjacent 1s
    a_mat = [[[] for _ in range(d_rep)] for _ in range(d_rep - 1)]
    for i in range(d_rep - 1):
        a_mat[i][i] = [0]
        a_mat[i][i + 1] = [0]
    b_mat = [[list(b_elems)]]
    return constructions.group_lifted_product(
        group_size,
        left_perms,
        right_perms,
        a_mat,
        b_mat,
        mult_convention="hx_inv_left_hz_left",
        name=name or f"LP_Rep{d_rep}_G{group_size}",
    )


def pinnacle_cyclic_seed_ports(code_spec: str | codes.CSSCode) -> dict[str, Any]:
    """Identify minimal-weight cyclic X/Z coset seed ports for Pinnacle GB / 2BGA codes."""
    code = codes.load(code_spec) if isinstance(code_spec, str) else code_spec
    meta = code.meta or {}
    if "two_block_ga" not in meta:
        raise MittenPortRefusal("NOT-2BGA", f"{code.name} lacks two_block_ga metadata")
    tb = meta["two_block_ga"]
    G = int(tb["group_size"])
    ex = gf2.Echelon(code.hx)
    ez = gf2.Echelon(code.hz)
    lx = [v for v in gf2.nullspace(code.hz, code.n) if ex.add(v)]
    lz = [v for v in gf2.nullspace(code.hx, code.n) if ez.add(v)]
    # Greedy weight reduction on canonical representatives via check vectors
    def reduce_word(w: int, stabs: list[int]) -> int:
        cur = w
        improved = True
        while improved:
            improved = False
            for s in stabs:
                cand = cur ^ s
                if cand.bit_count() < cur.bit_count():
                    cur = cand
                    improved = True
        return cur

    rx = [reduce_word(v, code.hx) for v in lx]
    rz = [reduce_word(v, code.hz) for v in lz]
    return {
        "code": code.name,
        "group_size": G,
        "k": len(lx),
        "left_seed_x": min(rx, key=int.bit_count),
        "right_seed_z": min(rz, key=int.bit_count),
        "seed_x_weights": sorted(v.bit_count() for v in rx),
        "seed_z_weights": sorted(v.bit_count() for v in rz),
    }
