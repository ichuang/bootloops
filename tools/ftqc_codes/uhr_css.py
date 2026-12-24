"""Load the ultra-high-rate CSS codes by name or descriptor."""

from __future__ import annotations

from typing import Any, Sequence


def _pair_conjugate_lz_for_lx(
    lx: Sequence[int],
    hx: Sequence[int],
    hz: Sequence[int],
    n: int,
) -> list[int]:
    """Compute exact conjugate Z logical operators `lz` satisfying `dot(lx[i], lz[j]) == delta_{ij}`."""
    from ftqc_codes import gf2 as fc_gf2

    k = len(lx)
    ez = fc_gf2.Echelon(hz)
    cand_z = [int(v) for v in fc_gf2.nullspace(hx, n) if ez.add(v)]
    if len(cand_z) != k:
        raise ValueError(f"CONJUGATE-LOGICAL-MISMATCH: expected {k} independent L_Z ops, got {len(cand_z)}")

    # Invert k x k binary dot-product matrix M[i][j] = dot(lx[i], cand_z[j]) over GF(2)
    aug = [
        (sum((fc_gf2.dot(lx[i], cand_z[j]) << j) for j in range(k)) | (1 << (k + i)))
        for i in range(k)
    ]
    # Note: we want C such that dot(lx[i], sum_c coeff[j][c]*cand_z[c]) = delta_{ij}
    # Let G[j][i] = dot(lx[i], cand_z[j]). Wait: transpose invert M^T cleanly via Gauss-Jordan:
    # Matrix A[i][j] = dot(lx[i], cand_z[j]); right side I_k gives columns of A^{-1}
    mat = list(aug)
    for col in range(k):
        piv = next((r for r in range(col, k) if (mat[r] >> col) & 1), None)
        if piv is None:
            raise ValueError("CONJUGATE-LOGICAL-SINGULAR: lx and L_Z pairing matrix is singular over GF(2)")
        if piv != col:
            mat[col], mat[piv] = mat[piv], mat[col]
        for r in range(k):
            if r != col and ((mat[r] >> col) & 1):
                mat[r] ^= mat[col]

    # Column `c` of A^{-1} is bit (k + row) across row `r`: wait — mat[r] reduced [I | A^{-1}],
    # so row `r` of right half is sum_c (A^{-1})_{r, c} (1<<(k+c)); thus A_{i,r} vs A^{-1}_{r,j} gives sum_r A_{i,r} (A^{-1})_{r,j} = delta_{ij}!
    # Therefore lz[j] = XOR_{r : (mat[r] >> (k + j)) & 1} cand_z[r] (Wait: check sum_r dot(lx[i], cand_z[r]) * inv[r][j] = delta_{ij}!)
    lz: list[int] = []
    for j in range(k):
        acc = 0
        for r in range(k):
            if (mat[r] >> (k + j)) & 1:
                acc ^= cand_z[r]
        lz.append(acc)
    for i in range(k):
        for j in range(k):
            exp_bit = 1 if i == j else 0
            if fc_gf2.dot(lx[i], lz[j]) != exp_bit:
                raise RuntimeError("Internal error in GF(2) conjugate logical pairing")
    return lz


def verify_active_ccz_partition(
    cubic_tensor: dict[str, int],
    sel_a: Sequence[int],
    sel_b: Sequence[int],
    sel_c: Sequence[int],
) -> list[list[int]]:
    """Verify active logical subsets `(sel_a, sel_b, sel_c)` yield strictly disjoint clean CCZ gates."""
    sa = [int(x) for x in sel_a]
    sb = [int(x) for x in sel_b]
    sc = [int(x) for x in sel_c]
    if len(set(sa)) != len(sa) or len(set(sb)) != len(sb) or len(set(sc)) != len(sc):
        raise ValueError("ACTIVE-CCZ-PARTITION-INVALID: duplicate indices in active subsets")
    active_triples: list[list[int]] = []
    for a in sa:
        for b in sb:
            for c in sc:
                if cubic_tensor.get(f"{a},{b},{c}", 0):
                    active_triples.append([a, b, c])
    if not active_triples:
        raise ValueError("TRIVIAL-CCZ-ACTION: active partition produces 0 logical CCZ gates")
    used_a: set[int] = set()
    used_b: set[int] = set()
    used_c: set[int] = set()
    for a, b, c in active_triples:
        if a in used_a or b in used_b or c in used_c:
            raise ValueError(
                f"COUPLED-CCZ-CROSS-TERMS: active partition {sa}x{sb}x{sc} has overlapping CCZ triple {[a, b, c]}"
            )
        used_a.add(a)
        used_b.add(b)
        used_c.add(c)
    return active_triples


def gprw_64_rows() -> tuple[tuple[int, ...], tuple[int, ...]]:
    """Check rows (degree at most 1) and output rows (six quadratic monomials) on the 64 points of F_2^6."""
    n = 64

    def eval_poly(fn) -> int:
        mask = 0
        for pt in range(n):
            bits = [(pt >> i) & 1 for i in range(6)]
            if fn(bits) & 1:
                mask |= 1 << pt
        return mask

    check_rows = (
        (1 << n) - 1,
        *(eval_poly(lambda b, idx=i: b[idx]) for i in range(6)),
    )
    output_rows = (
        eval_poly(lambda b: b[0] & b[1]),
        eval_poly(lambda b: b[2] & b[3]),
        eval_poly(lambda b: b[4] & b[5]),
        eval_poly(lambda b: b[0] & b[2]),
        eval_poly(lambda b: b[1] & b[4]),
        eval_poly(lambda b: b[3] & b[5]),
    )
    return check_rows, output_rows


def load_gprw_64_6_4_css() -> dict[str, Any]:
    """Construct the asymmetric `[[64, 6, (16, 4)]]` CSS code carrying depth-1 `CCZ^(x)2` (`R = 3/32 > 1/12`)."""
    from ftqc_codes import codes as fc_codes, gf2 as fc_gf2
    from ftqc_codes.transversal_ccz_verify import verify_css_transversal_ccz

    check_rows, output_rows = gprw_64_rows()
    n = 64
    hx = [int(r) for r in check_rows]
    lx = [int(r) for r in output_rows]
    g_plus_l = list(hx) + list(lx)
    hz = [int(r) for r in fc_gf2.nullspace(g_plus_l, n)]
    lz = _pair_conjugate_lz_for_lx(lx, hx, hz, n)
    triples = [(i, i, i) for i in range(n)]
    wit = verify_css_transversal_ccz(
        hx, hz, lx, lz, n,
        hx, hz, lx, lz, n,
        hx, hz, lx, lz, n,
        triples,
        require_complete=True,
        require_depth1=True,
        raise_on_fail=True,
    )
    active_triples = verify_active_ccz_partition(
        wit["logical_cubic_tensor"],
        (0, 3),
        (1, 4),
        (2, 5),
    )
    css = fc_codes.CSSCode(
        name="GPRW_64_6_4_2CCZ",
        n=n,
        hx=tuple(hx),
        hz=tuple(hz),
        meta={
            "family": "asymmetric_rm_ccz",
            "d_x_design": 16,
            "d_z_design": 4,
            "active_partition": [[0, 3], [1, 4], [2, 5]],
            "outputs_per_batch": len(active_triples),
        },
    )
    return {
        "css_code": css,
        "n": n,
        "k": len(lx),
        "hx": hx,
        "hz": hz,
        "lx": lx,
        "lz": lz,
        "triples": triples,
        "active_triples": active_triples,
        "outputs_per_batch": len(active_triples),
        "witness": wit,
    }


def load_uhr_css_code(code_spec: Any):
    """Load a standard `ftqc_codes` CSSCode or UHR-specific code (`GPRW_64_6_4_2CCZ`, Klein-4 descriptor)."""
    from ftqc_codes import codes as fc_codes, families_highrate as fh

    if not isinstance(code_spec, str):
        return code_spec
    key = code_spec.strip().lower()
    if key in ("gprw_64_6_4_css", "gprw_64_6_4_2ccz"):
        return load_gprw_64_6_4_css()["css_code"]
    if key.startswith("k4_p"):
        # Canonical format: k4_p{P}_c{c}_d{d}_u{u1}_{u2}
        parts = key.split("_")
        if len(parts) == 6 and parts[1].startswith("p") and parts[2].startswith("c") and parts[3].startswith("d") and parts[4].startswith("u"):
            lift_p = int(parts[1][1:])
            c_val = int(parts[2][1:])
            d_val = int(parts[3][1:])
            u1 = int(parts[4][1:])
            u2 = int(parts[5])
            a = (u1 + d_val) % lift_p
            e = (u2 - c_val - d_val) % lift_p
            f = (c_val + e - u1) % lift_p
            v1 = (e + f + d_val) % lift_p
            b = (v1 - c_val) % lift_p
            v2 = (f - c_val + d_val) % lift_p
            ez = [
                [0, a, b, (a + b) % lift_p, b, 0, (a + b) % lift_p, a],
                [0, c_val, d_val, (c_val + d_val) % lift_p, 0, c_val, d_val, (c_val + d_val) % lift_p],
                [0, e, f, (e + f) % lift_p, (e + f) % lift_p, f, e, 0],
            ]
            ex = [
                [0] * 8,
                [0, u1, v1, (u1 + v1) % lift_p, (v1 - d_val) % lift_p, c_val, (u1 + v1 - c_val) % lift_p, (u1 + d_val) % lift_p],
                [0, u2, v2, (u2 + v2) % lift_p, (u2 + v2 - c_val - d_val) % lift_p, (c_val + v2 - d_val) % lift_p, (d_val + u2 - c_val) % lift_p, (c_val + d_val) % lift_p],
            ]
            return fh.cpm_pair_partition(lift_p, ex, ez, verify_pair_partition=True, name=code_spec.strip())
    return fc_codes.load(code_spec)
