"""Exact GF(2) transversal-CCZ verification & `[m,1,m]_X` fan-out (`ftqc_algo_cert-4`, Theorem J8-1-v2).

Zero IEEE-754 float literals, zero float() conversions, zero ast.Div (`/`) operators.
"""

from __future__ import annotations

from collections import Counter
import hashlib
import json
from typing import Any, Sequence


def _canon_sha256(obj: Any) -> str:
    payload = json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def _gf2_rref(rows: Sequence[int]) -> list[tuple[int, int]]:
    """Return pivot pairs (msb_pos, pivot_row) in row-reduced echelon form."""
    pivots: list[tuple[int, int]] = []
    for raw in rows:
        r = int(raw)
        for pbit, prow in pivots:
            if (r >> pbit) & 1:
                r ^= prow
        if r:
            pbit = r.bit_length() - 1
            new_pivots: list[tuple[int, int]] = []
            for obit, orow in pivots:
                if (orow >> pbit) & 1:
                    orow ^= r
                new_pivots.append((obit, orow))
            new_pivots.append((pbit, r))
            new_pivots.sort(key=lambda x: -x[0])
            pivots = new_pivots
    return pivots


def _gf2_in_rowspace(vec: int, pivots: Sequence[tuple[int, int]]) -> bool:
    v = int(vec)
    for pbit, prow in pivots:
        if (v >> pbit) & 1:
            v ^= prow
    return v == 0


def _gf2_rank(rows: Sequence[int]) -> int:
    return len(_gf2_rref(rows))


def _gf2_dot(a: int, b: int) -> int:
    return (int(a) & int(b)).bit_count() & 1


def _canonical_logical_pairs(hx: Sequence[int], hz: Sequence[int], n: int) -> tuple[list[int], list[int]]:
    """Derive canonical conjugate (L_X, L_Z) basis for a CSS code via exact GF(2)."""
    from ftqc_codes import basis as fc_basis, codes as fc_codes, gf2

    code = fc_codes.CSSCode(name="tmp", n=n, hx=tuple(hx), hz=tuple(hz))
    ex = gf2.Echelon(hx)
    ez = gf2.Echelon(hz)
    raw_lx = [v for v in gf2.nullspace(hz, n) if ex.add(v)]
    raw_lz = [v for v in gf2.nullspace(hx, n) if ez.add(v)]
    lx, lz = fc_basis.pair_css_representatives(code, raw_lx, raw_lz)
    return [int(x) for x in lx], [int(z) for z in lz]


def _validate_single_css_block(
    name: str,
    hx: Sequence[int],
    hz: Sequence[int],
    lx: Sequence[int],
    lz: Sequence[int],
    n: int,
    *,
    require_complete: bool = True,
) -> dict[str, Any]:
    if type(n) is not int or n < 1:
        raise ValueError(f"INVALID-CSS-BLOCK: {name}: n must be positive int, got {n!r}")
    mask_all = (1 << n) - 1
    for label, mat in (("H_X", hx), ("H_Z", hz), ("L_X", lx), ("L_Z", lz)):
        for row in mat:
            if row < 0 or (row & ~mask_all) != 0:
                raise ValueError(f"INVALID-CSS-BLOCK: {name}.{label} row exceeds n={n}")

    for i, xrow in enumerate(hx):
        for j, zrow in enumerate(hz):
            if _gf2_dot(xrow, zrow) != 0:
                raise ValueError(f"INVALID-CSS-ORTHOGONALITY: {name}: H_X[{i}] and H_Z[{j}] anticommute")

    rk_x = _gf2_rank(hx)
    rk_z = _gf2_rank(hz)
    k_expected = n - rk_x - rk_z
    k = len(lx)

    if len(lz) != k:
        raise ValueError(f"INVALID-CSS-BLOCK: {name}: len(L_X)={k} != len(L_Z)={len(lz)}")

    if require_complete and k != k_expected:
        raise ValueError(
            f"INCOMPLETE-CSS-CODE: {name}: k={k} != n - rank(H_X) - rank(H_Z) = {n} - {rk_x} - {rk_z} = {k_expected}"
        )

    for a, lx_row in enumerate(lx):
        for j, zrow in enumerate(hz):
            if _gf2_dot(lx_row, zrow) != 0:
                raise ValueError(f"INVALID-CSS-LOGICAL: {name}: L_X[{a}] anticommutes with H_Z[{j}]")
    for a, lz_row in enumerate(lz):
        for i, xrow in enumerate(hx):
            if _gf2_dot(lz_row, xrow) != 0:
                raise ValueError(f"INVALID-CSS-LOGICAL: {name}: L_Z[{a}] anticommutes with H_X[{i}]")
    for a, lx_row in enumerate(lx):
        for b, lz_row in enumerate(lz):
            want = 1 if a == b else 0
            if _gf2_dot(lx_row, lz_row) != want:
                raise ValueError(
                    f"INVALID-CSS-LOGICAL: {name}: L_X[{a}] . L_Z[{b}] != {want}"
                )

    return {
        "n": n,
        "k": k,
        "rank_hx": rk_x,
        "rank_hz": rk_z,
        "hz_pivots": _gf2_rref(hz),
    }


def _contract_bilinear(
    u: int,
    v: int,
    triples_mod2: Sequence[tuple[int, int, int]],
    pos_a: int,
    pos_b: int,
    pos_out: int,
) -> int:
    """Evaluate exact GF(2) bilinear contraction (u *_T v) into `pos_out` block."""
    out_mask = 0
    for t in triples_mod2:
        if ((u >> t[pos_a]) & 1) and ((v >> t[pos_b]) & 1):
            out_mask ^= 1 << t[pos_out]
    return out_mask


def verify_css_transversal_ccz(
    hx1: Sequence[int],
    hz1: Sequence[int],
    lx1: Sequence[int],
    lz1: Sequence[int],
    n1: int,
    hx2: Sequence[int],
    hz2: Sequence[int],
    lx2: Sequence[int],
    lz2: Sequence[int],
    n2: int,
    hx3: Sequence[int],
    hz3: Sequence[int],
    lx3: Sequence[int],
    lz3: Sequence[int],
    n3: int,
    triples: Sequence[tuple[int, int, int]],
    *,
    require_complete: bool = True,
    require_depth1: bool = True,
    raise_on_fail: bool = False,
) -> dict[str, Any]:
    """Verify Theorem J8-1-v2 exact IFF transversal CCZ across three complete CSS blocks."""
    b1 = _validate_single_css_block("block1", hx1, hz1, lx1, lz1, n1, require_complete=require_complete)
    b2 = _validate_single_css_block("block2", hx2, hz2, lx2, lz2, n2, require_complete=require_complete)
    b3 = _validate_single_css_block("block3", hx3, hz3, lx3, lz3, n3, require_complete=require_complete)

    ns = (n1, n2, n3)
    cnt: Counter[tuple[int, int, int]] = Counter()
    for raw_t in triples:
        if len(raw_t) != 3:
            raise ValueError(f"INVALID-TRANSVERSAL-CCZ-WITNESS: expected 3-tuple, got {raw_t!r}")
        i, j, l = int(raw_t[0]), int(raw_t[1]), int(raw_t[2])
        if not (0 <= i < n1 and 0 <= j < n2 and 0 <= l < n3):
            raise ValueError(f"INVALID-TRANSVERSAL-CCZ-WITNESS: triple {(i, j, l)} out of bounds {ns}")
        cnt[(i, j, l)] += 1
    triples_mod2 = sorted(t for t, c in cnt.items() if (c & 1) == 1)

    deg1: Counter[int] = Counter()
    deg2: Counter[int] = Counter()
    deg3: Counter[int] = Counter()
    for i, j, l in triples_mod2:
        deg1[i] += 1
        deg2[j] += 1
        deg3[l] += 1
    max_deg1 = max(deg1.values(), default=0)
    max_deg2 = max(deg2.values(), default=0)
    max_deg3 = max(deg3.values(), default=0)
    max_deg = max(max_deg1, max_deg2, max_deg3)

    blocks_meta = [
        {"idx": 1, "hx": [int(x) for x in hx1], "lx": [int(x) for x in lx1], "hz_pivots": b1["hz_pivots"]},
        {"idx": 2, "hx": [int(x) for x in hx2], "lx": [int(x) for x in lx2], "hz_pivots": b2["hz_pivots"]},
        {"idx": 3, "hx": [int(x) for x in hx3], "lx": [int(x) for x in lx3], "hz_pivots": b3["hz_pivots"]},
    ]

    # Check (u *_T v) in rowspace(H_{Z, gamma}) iff H_{X,gamma}(u*_T v)^T = 0 and L_{X,gamma}(u*_T v)^T = 0
    orderings = ((0, 1, 2), (0, 2, 1), (1, 2, 0))
    for pa, pb, pg in orderings:
        ba, bb, bg = blocks_meta[pa], blocks_meta[pb], blocks_meta[pg]
        pairs_to_test: list[tuple[str, str, int, int, int, int]] = []
        # Test X_alpha stabilize against {H_X, L_X}_beta -> target gamma, AND X_beta stabilize against H_X_alpha -> gamma
        for ui, u in enumerate(ba["hx"]):
            for vi, v in enumerate(bb["hx"]):
                pairs_to_test.append(("HX", "HX", ui, vi, u, v))
            for vi, v in enumerate(bb["lx"]):
                pairs_to_test.append(("HX", "LX", ui, vi, u, v))
        for ui, u in enumerate(ba["lx"]):
            for vi, v in enumerate(bb["hx"]):
                pairs_to_test.append(("LX", "HX", ui, vi, u, v))

        for u_tag, v_tag, ui, vi, u, v in pairs_to_test:
            res = _contract_bilinear(u, v, triples_mod2, pa, pb, pg)
            hx_fail = any(_gf2_dot(row, res) != 0 for row in bg["hx"])
            lx_fail = any(_gf2_dot(row, res) != 0 for row in bg["lx"])
            in_hz = _gf2_in_rowspace(res, bg["hz_pivots"])
            if (not in_hz) or hx_fail or lx_fail:
                witness = {
                    "alpha": ba["idx"],
                    "beta": bb["idx"],
                    "gamma": bg["idx"],
                    "u_kind": u_tag,
                    "u_index": ui,
                    "v_kind": v_tag,
                    "v_index": vi,
                    "u_mask": hex(u),
                    "v_mask": hex(v),
                    "contract_mask": hex(res),
                    "in_hz_rowspace": in_hz,
                    "hx_gamma_commutes": not hx_fail,
                    "lx_gamma_commutes": not lx_fail,
                }
                if raise_on_fail:
                    raise ValueError(
                        f"INVALID-TRANSVERSAL-CCZ-WITNESS: ({ba['idx']},{bb['idx']})->{bg['idx']} "
                        f"{u_tag}[{ui}] * {v_tag}[{vi}] violates H_Z rowspace"
                    )
                return {
                    "valid": False,
                    "codespace_preserved": False,
                    "error_code": "INVALID-TRANSVERSAL-CCZ-WITNESS",
                    "violation_witness": witness,
                    "max_deg_per_block": [max_deg1, max_deg2, max_deg3],
                    "max_deg": max_deg,
                    "depth1": max_deg <= 1,
                    "num_triples": len(triples_mod2),
                    "logical_cubic_tensor": {},
                }

    if require_depth1 and max_deg > 1:
        if raise_on_fail:
            raise ValueError(
                f"DEPTH2-TRANSVERSAL-CCZ-HALVING: max_deg={max_deg} > 1 without [m,1,m]_X depth-1 fan-out"
            )
        return {
            "valid": False,
            "codespace_preserved": True,
            "error_code": "DEPTH2-TRANSVERSAL-CCZ-HALVING",
            "violation_witness": None,
            "max_deg_per_block": [max_deg1, max_deg2, max_deg3],
            "max_deg": max_deg,
            "depth1": False,
            "num_triples": len(triples_mod2),
            "logical_cubic_tensor": {},
        }

    # Exact cubic phase polynomial tensor T_{a,b,c}
    cubic_tensor: dict[str, int] = {}
    nonzero_triples: list[list[int]] = []
    for a, la in enumerate(lx1):
        for b, lb in enumerate(lx2):
            mab = _contract_bilinear(la, lb, triples_mod2, 0, 1, 2)
            for c, lc in enumerate(lx3):
                if _gf2_dot(mab, lc):
                    cubic_tensor[f"{a},{b},{c}"] = 1
                    nonzero_triples.append([a, b, c])

    payload = {
        "schema": "ftqc_transversal_ccz_witness-1",
        "codespace_preserved": True,
        "blocks": [
            {"n": b1["n"], "k": b1["k"]},
            {"n": b2["n"], "k": b2["k"]},
            {"n": b3["n"], "k": b3["k"]},
        ],
        "max_deg_per_block": [max_deg1, max_deg2, max_deg3],
        "max_deg": max_deg,
        "depth1": max_deg <= 1,
        "num_triples": len(triples_mod2),
        "logical_tensor_triples": nonzero_triples,
    }
    return {
        "valid": True,
        "codespace_preserved": True,
        "error_code": None,
        "violation_witness": None,
        "max_deg_per_block": [max_deg1, max_deg2, max_deg3],
        "max_deg": max_deg,
        "depth1": max_deg <= 1,
        "num_triples": len(triples_mod2),
        "logical_cubic_tensor": cubic_tensor,
        "logical_tensor_triples": nonzero_triples,
        "witness_sha256": _canon_sha256(payload),
    }


def apply_x_repetition_fanout(
    hx: Sequence[int],
    hz: Sequence[int],
    lx: Sequence[int],
    lz: Sequence[int],
    n: int,
    degrees: int | Sequence[int],
) -> dict[str, Any]:
    """Concatenate each physical qubit with `[m_q, 1, m_q]_X` (J8-1-v2) for depth-1 CCZ splitting."""
    if isinstance(degrees, int):
        mults = [degrees] * n
    else:
        mults = [int(m) for m in degrees]
    if len(mults) != n or any(m < 1 for m in mults):
        raise ValueError(f"FANOUT-INVALID-DEGREES: expected length {n} of ints >= 1")

    offsets: list[int] = []
    cur = 0
    for m in mults:
        offsets.append(cur)
        cur += m
    n_new = cur

    def _expand_x_row(row: int) -> int:
        out = 0
        for q in range(n):
            if (row >> q) & 1:
                off = offsets[q]
                m = mults[q]
                out |= ((1 << m) - 1) << off
        return out

    def _expand_z_row(row: int) -> int:
        out = 0
        for q in range(n):
            if (row >> q) & 1:
                out |= 1 << offsets[q]
        return out

    new_hx = [_expand_x_row(r) for r in hx]
    new_lx = [_expand_x_row(r) for r in lx]
    new_hz = [_expand_z_row(r) for r in hz]
    for q in range(n):
        off = offsets[q]
        for r in range(mults[q] - 1):
            new_hz.append((1 << (off + r)) | (1 << (off + r + 1)))
    new_lz = [_expand_z_row(r) for r in lz]

    _validate_single_css_block("fanout_x", new_hx, new_hz, new_lx, new_lz, n_new, require_complete=True)
    return {
        "n": n_new,
        "k": len(new_lx),
        "hx": new_hx,
        "hz": new_hz,
        "lx": new_lx,
        "lz": new_lz,
        "offsets": offsets,
        "mults": mults,
    }


def _reindexed_fanout_triples(
    triples: Sequence[tuple[int, int, int]],
    n1: int,
    n2: int,
    n3: int,
    *,
    force_uniform_m: int | None = None,
) -> tuple[list[tuple[int, int, int]], list[int], list[int], list[int]]:
    cnt1: Counter[int] = Counter()
    cnt2: Counter[int] = Counter()
    cnt3: Counter[int] = Counter()
    for i, j, l in triples:
        cnt1[i] += 1
        cnt2[j] += 1
        cnt3[l] += 1
    m1 = [max(force_uniform_m or 1, cnt1[i]) for i in range(n1)]
    m2 = [max(force_uniform_m or 1, cnt2[j]) for j in range(n2)]
    m3 = [max(force_uniform_m or 1, cnt3[l]) for l in range(n3)]

    def _offs(ms: list[int]) -> list[int]:
        out: list[int] = []
        c = 0
        for m in ms:
            out.append(c)
            c += m
        return out

    o1, o2, o3 = _offs(m1), _offs(m2), _offs(m3)
    u1: Counter[int] = Counter()
    u2: Counter[int] = Counter()
    u3: Counter[int] = Counter()
    new_triples: list[tuple[int, int, int]] = []
    for i, j, l in triples:
        c1, c2, c3 = u1[i], u2[j], u3[l]
        u1[i] += 1
        u2[j] += 1
        u3[l] += 1
        new_triples.append((o1[i] + c1, o2[j] + c2, o3[l] + c3))
    return new_triples, m1, m2, m3


def _tricycle_6path_cup_triples(Lx: int, Ly: int, Lz: int) -> list[tuple[int, int, int]]:
    import itertools
    m_vol = Lx * Ly * Lz
    def vid(x: int, y: int, z: int) -> int:
        return ((x % Lx) * Ly + (y % Ly)) * Lz + (z % Lz)
    out: list[tuple[int, int, int]] = []
    for x in range(Lx):
        for y in range(Ly):
            for z in range(Lz):
                for perm in itertools.permutations((0, 1, 2)):
                    cur = [x, y, z]
                    e: list[int] = []
                    for ax in perm:
                        e.append(ax * m_vol + vid(cur[0], cur[1], cur[2]))
                        cur[ax] += 1
                    out.append((e[0], e[1], e[2]))
    return out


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


def load_cube8_css() -> dict[str, Any]:
    """Canonical `[[8,3,2]]` CSS hypercube code carrying diagonal transversal CCZ."""
    from ftqc_codes import codes as fc_codes

    n = 8
    hx = [0b11111111]
    hz = [0b00001111, 0b00110011, 0b01010101, 0b11111111]
    # Remove redundant all-1s row from H_Z so rank(H_Z)=4 (`8 - 1 - 4 = 3`)
    hz_ind = [0b11110000, 0b00001111, 0b11001100, 0b10101010]
    lx, lz = _canonical_logical_pairs(hx, hz_ind, n)
    css = fc_codes.CSSCode(name="cube_8_3_2", n=n, hx=tuple(hx), hz=tuple(hz_ind))
    return {
        "name": "cube_8_3_2",
        "n": n,
        "k": len(lx),
        "hx": hx,
        "hz": hz_ind,
        "lx": lx,
        "lz": lz,
        "triples": [(i, i, i) for i in range(n)],
        "css_code": css,
    }


def audit_code_transversal_ccz(
    code_name: str,
    triples: Sequence[tuple[int, int, int]] | None = None,
    *,
    require_depth1: bool = True,
) -> dict[str, Any]:
    """Audit whether a named `ftqc_codes` CSS code supports diagonal (or given) transversal CCZ."""
    from ftqc_codes import codes as fc_codes

    if code_name == "cube_8_3_2":
        cdict = load_cube8_css()
        n = cdict["n"]
        hx, hz, lx, lz = cdict["hx"], cdict["hz"], cdict["lx"], cdict["lz"]
        use_triples = cdict["triples"] if triples is None else triples
    else:
        code = fc_codes.load(code_name)
        n = code.n
        hx = [int(r) for r in code.hx]
        hz = [int(r) for r in code.hz]
        lx, lz = _canonical_logical_pairs(hx, hz, n)
        use_triples = [(i, i, i) for i in range(n)] if triples is None else triples

    res = verify_css_transversal_ccz(
        hx, hz, lx, lz, n,
        hx, hz, lx, lz, n,
        hx, hz, lx, lz, n,
        use_triples,
        require_complete=True,
        require_depth1=require_depth1,
        raise_on_fail=False,
    )
    return {
        "code": code_name,
        "n": n,
        "k": len(lx),
        "has_transversal_ccz": bool(res["valid"]),
        **res,
    }
