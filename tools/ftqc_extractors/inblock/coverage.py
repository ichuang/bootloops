"""W4 operator coverage, shift automorphism group analysis, and pricing helpers.

Strictly zero-float and zero ``ast.Div`` (``/``) throughout.
Reproduces and verifies Yoder et al. (arXiv:2506.03094v1) App. A.1–A.2:
  - Code polynomials A = 1 + y + x^3 y^-1, B = 1 + x + x^-1 y^-3.
  - Logical bases Eqs. (32)–(36) for gross (12x6) and two-gross (12x12).
  - Exact 36-element logical shift automorphism group ``<x, y> / ker``.
  - Direct verification that M(s) = A_1(s) (+) A_1(s)^T (NOT A (x) A as printed on p. 47).
  - Exact BFS word length (0, 1, 2) in the 6 generating shifts and their inverses.
  - Exact orbit of logical Paulis reachable via 1 LPU measurement M + <=2 U before and <=2 U^dag after.
  - Exact integer-scaled rational pricing cross-checked against Yoder Table 2.
  - Exact John Blue A = |E| + |V| + |C| weight-scaling helper.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from collections import Counter, deque
from fractions import Fraction
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

from . import SCHEMA_COVERAGE

# Yoder et al. Eq. (27)
YODER_A: Tuple[Tuple[int, int], ...] = ((0, 0), (0, 1), (3, -1))
YODER_B: Tuple[Tuple[int, int], ...] = ((0, 0), (1, 0), (-1, -3))

# Yoder et al. App. A.2 (p. 47) generating shifts (and their inverses)
GENERATING_SHIFTS: Tuple[Tuple[str, Tuple[int, int]], ...] = (
    ("x", (1, 0)),
    ("y", (0, 1)),
    ("x^3y^-1", (3, -1)),
    ("xy^3", (1, 3)),
    ("x^3y^-2", (3, -2)),
    ("x^2y^3", (2, 3)),
)

# Exact Yoder logical bases Eqs. (32)-(36)
CODE_SPECS: Dict[str, Dict[str, Any]] = {
    "gross": {
        "ell": 12,
        "m": 6,
        "n": 144,
        "k": 12,
        "d": 12,
        "p": ((4, 0), (5, 0), (6, 1), (4, 2), (5, 4), (6, 5)),
        "q": ((3, 0), (4, 0), (3, 1), (3, 2), (4, 2), (3, 5)),
        "r": ((0, 0), (8, 0), (1, 1), (9, 1), (3, 4), (11, 4)),
        "s": ((1, 0), (9, 0), (4, 4), (8, 4), (0, 5), (8, 5)),
        "alphas": (((0, 0),), ((3, 5),), ((11, 5),), ((10, 1),), ((5, 4),), ((4, 2),)),
        "betas": (((0, 0),), ((2, 4),), ((1, 2),), ((2, 5),), ((1, 1),), ((3, 1),)),
        "expected_shifts_total": 72,
        "expected_kernel_size": 2,
    },
    "two_gross": {
        "ell": 12,
        "m": 12,
        "n": 288,
        "k": 12,
        "d": 18,
        "p": ((2, 0), (2, 2), (8, 2), (9, 2), (3, 3), (4, 3), (7, 4), (8, 6), (6, 7), (7, 11)),
        "q": ((3, 2), (5, 3), (7, 3), (11, 3), (8, 4), (8, 5), (6, 7), (4, 8), (1, 9), (1, 10)),
        "r": ((4, 2), (11, 2), (0, 5), (1, 5), (5, 5), (6, 5), (1, 8), (8, 8), (2, 11), (10, 11)),
        "s": ((2, 6), (2, 9), (2, 10), (11, 6), (11, 9), (11, 10), (8, 7), (11, 7), (5, 8), (11, 8)),
        "alphas": (((0, 0),), ((0, 3),), ((3, 7),), ((11, 11),), ((2, 9),), ((7, 4),)),
        "betas": (((0, 0),), ((1, 1),), ((4, 0),), ((5, 4),), ((4, 3),), ((3, 5),)),
        "expected_shifts_total": 144,
        "expected_kernel_size": 4,
    },
}

# Yoder Table 2 (p. 7) at p = 1e-3 stored strictly as exact rational strings.
# Rounded printed U rows from campaign task spec:
#   gross U = 4.0e-7 (14 ticks), two-gross U = 3.3e-15 (14 ticks).
# Table 2 log10 rows:
#   gross: I=10^-8.8 (8t), U=10^-6.4 (14t), M=10^-5.0 (120t), C=10^-2.7 (120t)
#   two_gross: I=10^-20.1, U=10^-14.5 (14t), M=[10^-11] (216t), C=[10^-9] (216t)
TABLE2_PRICES: Dict[str, Dict[str, Dict[str, Any]]] = {
    "gross": {
        "I": {"error_rat": "1584893192/1000000000000000000", "log10_str": "-8.8", "ticks": 8, "note": "Yoder Table 2 (10^-8.8+-0.2)"},
        "U": {"error_rat": "4/10000000", "log10_str": "-6.4", "ticks": 14, "note": "Yoder Table 2 (10^-6.4+-0.2 ~= 4.0e-7)"},
        "M": {"error_rat": "1/100000", "log10_str": "-5.0", "ticks": 120, "note": "Yoder Table 2 (10^-5.0+-0.1)"},
        "C": {"error_rat": "2/1000", "log10_str": "-2.7", "ticks": 120, "note": "Yoder Table 2 (10^-2.7+-0.1)"},
    },
    "two_gross": {
        "I": {"error_rat": "794328235/100000000000000000000000000000", "log10_str": "-20.1", "ticks": 8, "note": "Yoder Table 2 (10^-20.1+-0.5)"},
        "U": {"error_rat": "33/10000000000000000", "log10_str": "-14.5", "ticks": 14, "note": "Yoder Table 2 (10^-14.5+-0.4 ~= 3.3e-15)"},
        "M": {"error_rat": "1/100000000000", "log10_str": "-11.0", "ticks": 216, "note": "Yoder Table 2 ([10^-11] assumed)"},
        "C": {"error_rat": "1/1000000000", "log10_str": "-9.0", "ticks": 216, "note": "Yoder Table 2 ([10^-9] assumed)"},
    },
}

# LPU logical operators in 0-indexed logical coordinates (Yoder 1-based: 1 -> 0, 7 -> 6).
# Half-LPU l measures <X0, Z6> \ {I}; half-LPU r measures <X6, Z0> \ {I}.
# Full LPU measures <X0, Z0, X6, Z6> \ {I} (15 operators).
def _pauli_pair_from_label(label: str) -> Tuple[int, int]:
    """Encode a 12-qubit logical Pauli like 'X0', 'Z6', 'Y0Y6', 'X0Z6' as (xmask, zmask)."""
    xm = 0
    zm = 0
    i = 0
    while i < len(label):
        ch = label[i]
        i += 1
        j = i
        while j < len(label) and label[j].isdigit():
            j += 1
        q = int(label[i:j])
        i = j
        if ch == "X":
            xm ^= 1 << q
        elif ch == "Z":
            zm ^= 1 << q
        elif ch == "Y":
            xm ^= 1 << q
            zm ^= 1 << q
        else:
            raise ValueError(f"Bad Pauli char {ch!r} in {label!r}")
    return xm, zm


def pauli_label_from_masks(xmask: int, zmask: int, k: int = 12) -> str:
    """Canonical human label (0-based logical qubit indices) for (xmask, zmask)."""
    parts: List[str] = []
    for q in range(k):
        xb = (xmask >> q) & 1
        zb = (zmask >> q) & 1
        if xb and zb:
            parts.append(f"Y{q}")
        elif xb:
            parts.append(f"X{q}")
        elif zb:
            parts.append(f"Z{q}")
    return "".join(parts) if parts else "I"


def _pauli_kind(xmask: int, zmask: int) -> str:
    if xmask and zmask:
        return "mixed_or_Y"
    if xmask:
        return "pure_X"
    if zmask:
        return "pure_Z"
    return "I"


def _pauli_weight(xmask: int, zmask: int) -> int:
    return (xmask | zmask).bit_count()


HALF_LPU_L_LABELS: Tuple[str, ...] = ("X0", "Z6", "X0Z6")
HALF_LPU_R_LABELS: Tuple[str, ...] = ("X6", "Z0", "Z0X6")
WHOLE_LPU_ONLY_LABELS: Tuple[str, ...] = (
    "Z0",
    "Y0",
    "X6",
    "Y6",
    "X0X6",
    "X0Y6",
    "Z0Z6",
    "Z0Y6",
    "Y0X6",
    "Y0Z6",
    "Y0Y6",
)
# Wait: Z0 and X6 belong to half_LPU_r! Let's partition cleanly into disjoint sets:
#   half_l = <X0, Z6> \ {I} = {X0, Z6, X0Z6} (3 ops)
#   half_r = <X6, Z0> \ {I} = {X6, Z0, Z0X6} (3 ops)
#   whole_only = <X0, Z0, X6, Z6> \ (half_l u half_r u {I}) (9 ops)
WHOLE_LPU_ONLY_9: Tuple[str, ...] = (
    "Y0",
    "Y6",
    "X0X6",
    "X0Y6",
    "Z0Z6",
    "Z0Y6",
    "Y0X6",
    "Y0Z6",
    "Y0Y6",
)
ALL_LPU_15: Tuple[str, ...] = HALF_LPU_L_LABELS + HALF_LPU_R_LABELS + WHOLE_LPU_ONLY_9


# ---------- Exact GF(2) and bivariate ring helpers ----------

def _reject_float(tok: str) -> Any:
    raise ValueError(f"IEEE-754 float literal {tok!r} forbidden in zero-float JSON")


def _reject_const(tok: str) -> Any:
    raise ValueError(f"Non-finite constant {tok!r} forbidden in zero-float JSON")


def assert_no_floats(obj: Any, path: str = "root") -> None:
    if isinstance(obj, bool):
        return
    if isinstance(obj, float):
        raise ValueError(f"IEEE-754 float forbidden at {path}: {obj!r}")
    if isinstance(obj, dict):
        for k, v in obj.items():
            assert_no_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, v in enumerate(obj):
            assert_no_floats(v, f"{path}[{idx}]")


def dump_json_strict(obj: Any, path: Path) -> None:
    assert_no_floats(obj)
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(
        json.dumps(obj, indent=2, sort_keys=True, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    tmp.replace(path)


def _dot_gf2(a: int, b: int) -> int:
    return (a & b).bit_count() & 1


def _supp_bits(x: int) -> List[int]:
    out: List[int] = []
    cur = int(x)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def _poly_to_mask(terms: Sequence[Tuple[int, int]], ell: int, m: int) -> int:
    mask = 0
    for i, j in terms:
        mask ^= 1 << ((i % ell) * m + (j % m))
    return mask


def _poly_mul(
    a: Sequence[Tuple[int, int]],
    b: Sequence[Tuple[int, int]],
    ell: int,
    m: int,
) -> List[Tuple[int, int]]:
    s: set[Tuple[int, int]] = set()
    for i1, j1 in a:
        for i2, j2 in b:
            k = ((i1 + i2) % ell, (j1 + j2) % m)
            if k in s:
                s.remove(k)
            else:
                s.add(k)
    return sorted(s)


def _poly_T(a: Sequence[Tuple[int, int]], ell: int, m: int) -> List[Tuple[int, int]]:
    return sorted({((-i) % ell, (-j) % m) for i, j in a})


def _pair_to_vec(
    left_terms: Sequence[Tuple[int, int]],
    right_terms: Sequence[Tuple[int, int]],
    ell: int,
    m: int,
) -> int:
    half_n = ell * m
    return _poly_to_mask(left_terms, ell, m) | (_poly_to_mask(right_terms, ell, m) << half_n)


def build_yoder_code_and_basis(code_name: str) -> Dict[str, Any]:
    """Build Yoder BB check matrices and symplectic 12-qubit logical basis."""
    spec = CODE_SPECS[code_name]
    ell = int(spec["ell"])
    m = int(spec["m"])
    half_n = ell * m
    aT = _poly_T(YODER_A, ell, m)
    bT = _poly_T(YODER_B, ell, m)
    hx: List[int] = []
    hz: List[int] = []
    for i in range(ell):
        for j in range(m):
            hx.append(_pair_to_mask(YODER_A, YODER_B, i, j, ell, m))
            hz.append(_pair_to_mask(bT, aT, i, j, ell, m))

    # Verify CSS commutation H_X H_Z^T = 0
    for rx in hx:
        for rz in hz:
            if _dot_gf2(rx, rz):
                raise AssertionError(f"CSS commutation failed for {code_name}")

    mu = ((1, 1),)
    xl: List[int] = []
    zl: List[int] = []
    p, q, r, s = spec["p"], spec["q"], spec["r"], spec["s"]
    alphas, betas = spec["alphas"], spec["betas"]
    for a, b in zip(alphas, betas):
        xl.append(_pair_to_vec(_poly_mul(a, p, ell, m), _poly_mul(a, q, ell, m), ell, m))
        zl.append(
            _pair_to_vec(
                _poly_mul(_poly_mul(b, mu, ell, m), _poly_T(s, ell, m), ell, m),
                _poly_mul(_poly_mul(b, mu, ell, m), _poly_T(r, ell, m), ell, m),
                ell,
                m,
            )
        )
    for a, b in zip(alphas, betas):
        bT_l = _poly_T(b, ell, m)
        aT_l = _poly_T(a, ell, m)
        xl.append(_pair_to_vec(_poly_mul(bT_l, r, ell, m), _poly_mul(bT_l, s, ell, m), ell, m))
        zl.append(
            _pair_to_vec(
                _poly_mul(_poly_mul(aT_l, mu, ell, m), _poly_T(q, ell, m), ell, m),
                _poly_mul(_poly_mul(aT_l, mu, ell, m), _poly_T(p, ell, m), ell, m),
                ell,
                m,
            )
        )

    k = int(spec["k"])
    for i in range(k):
        if any(_dot_gf2(xl[i], hz_r) for hz_r in hz):
            raise AssertionError(f"{code_name} X{i} fails H_Z commutation")
        if any(_dot_gf2(zl[i], hx_r) for hx_r in hx):
            raise AssertionError(f"{code_name} Z{i} fails H_X commutation")
        for j in range(k):
            want = 1 if i == j else 0
            if _dot_gf2(xl[i], zl[j]) != want:
                raise AssertionError(f"{code_name} symplectic violation at ({i},{j})")

    return {
        "name": code_name,
        "ell": ell,
        "m": m,
        "n": 2 * half_n,
        "k": k,
        "d": int(spec["d"]),
        "hx": hx,
        "hz": hz,
        "xl": xl,
        "zl": zl,
    }


def _pair_to_mask(
    left_terms: Sequence[Tuple[int, int]],
    right_terms: Sequence[Tuple[int, int]],
    i: int,
    j: int,
    ell: int,
    m: int,
) -> int:
    return _pair_to_vec(
        [(i + u, j + v) for u, v in left_terms],
        [(i + u, j + v) for u, v in right_terms],
        ell,
        m,
    )


def _shift_vec(v: int, dx: int, dy: int, ell: int, m: int) -> int:
    half_n = ell * m
    out = 0
    for qidx in _supp_bits(v):
        half, rem = divmod(qidx, half_n)
        i, j = divmod(rem, m)
        out |= 1 << (half * half_n + ((i + dx) % ell) * m + ((j + dy) % m))
    return out


def _mat_mul_gf2(
    A: Tuple[Tuple[int, ...], ...],
    B: Tuple[Tuple[int, ...], ...],
) -> Tuple[Tuple[int, ...], ...]:
    n = len(A)
    rows: List[Tuple[int, ...]] = []
    for i in range(n):
        row = []
        for j in range(n):
            val = 0
            for t in range(n):
                val ^= A[i][t] & B[t][j]
            row.append(val)
        rows.append(tuple(row))
    return tuple(rows)


def _mat_transpose(A: Sequence[Sequence[int]]) -> Tuple[Tuple[int, ...], ...]:
    r = len(A)
    c = len(A[0]) if r else 0
    return tuple(tuple(A[i][j] for i in range(r)) for j in range(c))


def _mat_kron(
    A: Sequence[Sequence[int]],
    B: Sequence[Sequence[int]],
) -> Tuple[Tuple[int, ...], ...]:
    ra, ca = len(A), len(A[0])
    rb, cb = len(B), len(B[0])
    out: List[Tuple[int, ...]] = []
    for i in range(ra):
        for p in range(rb):
            row = [A[i][j] & B[p][q] for j in range(ca) for q in range(cb)]
            out.append(tuple(row))
    return tuple(out)


def _apply_pauli_action(
    xmask: int,
    zmask: int,
    mx: Tuple[Tuple[int, ...], ...],
    mz: Tuple[Tuple[int, ...], ...],
    k: int = 12,
) -> Tuple[int, int]:
    """Map logical Pauli (xmask, zmask) -> U_s (xmask, zmask) U_s^dag.

    Row i of mx gives the expansion of U_s X_i U_s^dag in the X basis.
    Row i of mz gives the expansion of U_s Z_i U_s^dag in the Z basis.
    """
    nx = 0
    nz = 0
    for i in range(k):
        if (xmask >> i) & 1:
            for j in range(k):
                if mx[i][j]:
                    nx ^= 1 << j
        if (zmask >> i) & 1:
            for j in range(k):
                if mz[i][j]:
                    nz ^= 1 << j
    return nx, nz


def _format_shift(dx: int, dy: int, ell: int, m: int) -> str:
    dx %= ell
    dy %= m
    if dx == 0 and dy == 0:
        return "1"
    parts = []
    if dx == 1:
        parts.append("x")
    elif dx > 1:
        parts.append(f"x^{dx}")
    if dy == 1:
        parts.append("y")
    elif dy > 1:
        parts.append(f"y^{dy}")
    return "".join(parts)


def analyze_code_coverage(code_name: str) -> Dict[str, Any]:
    """Run complete W4 shift-group and 1-shot LPU orbit analysis for gross or two_gross."""
    data = build_yoder_code_and_basis(code_name)
    ell = data["ell"]
    m = data["m"]
    k = data["k"]
    xl = data["xl"]
    zl = data["zl"]
    spec = CODE_SPECS[code_name]

    # Compute exact logical action matrices (mx, mz) for every physical torus shift (dx, dy).
    shift_to_mx: Dict[Tuple[int, int], Tuple[Tuple[int, ...], ...]] = {}
    shift_to_mz: Dict[Tuple[int, int], Tuple[Tuple[int, ...], ...]] = {}
    distinct_actions: Dict[Tuple[Tuple[int, ...], ...], List[Tuple[int, int]]] = {}
    a1_oplus_a1T_matches = 0
    a1_kron_a1_matches = 0
    mz_equals_mx_matches = 0
    mx_mzT_is_id_matches = 0

    for dx in range(ell):
        for dy in range(m):
            mx = tuple(
                tuple(_dot_gf2(_shift_vec(xl[i], dx, dy, ell, m), zl[j]) for j in range(k))
                for i in range(k)
            )
            mz = tuple(
                tuple(_dot_gf2(_shift_vec(zl[i], dx, dy, ell, m), xl[j]) for j in range(k))
                for i in range(k)
            )
            shift_to_mx[(dx, dy)] = mx
            shift_to_mz[(dx, dy)] = mz
            distinct_actions.setdefault(mx, []).append((dx, dy))

            a1 = tuple(mx[i][:6] for i in range(6))
            a2 = tuple(mx[i][6:] for i in range(6, 12))
            off1 = any(mx[i][j] for i in range(6) for j in range(6, 12))
            off2 = any(mx[i][j] for i in range(6, 12) for j in range(6))
            a1T = _mat_transpose(a1)
            if (not off1) and (not off2) and a2 == a1T:
                a1_oplus_a1T_matches += 1
            if _mat_kron(a1, a1) == mx:
                # Note: dim(A1 (x) A1) = 36 != 12, so compare only if dims matched (never true)
                a1_kron_a1_matches += 1
            if mz == mx:
                mz_equals_mx_matches += 1
            # For orthogonal/unitary permutation-like action on CSS: X_i -> X M_x, Z_j -> Z M_z
            # Preservation of commutation requires M_x M_z^T = I_12.
            prod = _mat_mul_gf2(mx, _mat_transpose(mz))
            id12 = tuple(tuple(1 if i == j else 0 for j in range(k)) for i in range(k))
            if prod == id12:
                mx_mzT_is_id_matches += 1

    total_shifts = ell * m
    n_distinct = len(distinct_actions)
    if total_shifts != int(spec["expected_shifts_total"]):
        raise AssertionError(f"{code_name}: expected {spec['expected_shifts_total']} shifts, got {total_shifts}")
    if n_distinct != 36:
        raise AssertionError(f"{code_name}: expected 36 distinct logical actions, got {n_distinct}")
    if a1_oplus_a1T_matches != total_shifts:
        raise AssertionError(f"{code_name}: A2 != A1^T for some shift ({a1_oplus_a1T_matches}/{total_shifts})")
    if mx_mzT_is_id_matches != total_shifts:
        raise AssertionError(f"{code_name}: M_x M_z^T != I_12 for some shift")

    # Build the 12 basic generating shift moves (6 generators + 6 inverses).
    gen_moves: List[Tuple[str, Tuple[int, int], Tuple[Tuple[int, ...], ...]]] = []
    for gname, (gx, gy) in GENERATING_SHIFTS:
        fg = (gx % ell, gy % m)
        ig = ((-gx) % ell, (-gy) % m)
        gen_moves.append((gname, fg, shift_to_mx[fg]))
        gen_moves.append((f"({gname})^-1", ig, shift_to_mx[ig]))

    # Exact BFS over the 36-element logical shift automorphism group.
    id12 = shift_to_mx[(0, 0)]
    bfs_dist: Dict[Tuple[Tuple[int, ...], ...], int] = {id12: 0}
    bfs_word: Dict[Tuple[Tuple[int, ...], ...], List[str]] = {id12: []}
    bfs_shift: Dict[Tuple[Tuple[int, ...], ...], Tuple[int, int]] = {id12: (0, 0)}
    q: deque[Tuple[Tuple[int, ...], ...]] = deque([id12])
    while q:
        cur = q.popleft()
        dcur = bfs_dist[cur]
        wcur = bfs_word[cur]
        scur = bfs_shift[cur]
        for gname, (gx, gy), gmat in gen_moves:
            nxt = _mat_mul_gf2(cur, gmat)
            if nxt not in bfs_dist:
                bfs_dist[nxt] = dcur + 1
                bfs_word[nxt] = wcur + [gname]
                bfs_shift[nxt] = ((scur[0] + gx) % ell, (scur[1] + gy) % m)
                q.append(nxt)

    len_hist = dict(sorted(Counter(bfs_dist.values()).items()))
    max_word_len = max(bfs_dist.values())
    if len(bfs_dist) != 36 or max_word_len != 2:
        raise AssertionError(f"{code_name}: unexpected BFS {len(bfs_dist)}, max={max_word_len}")

    # Precompute logical-action pair (mx, mz) for every group element.
    group_elems: List[Dict[str, Any]] = []
    for mx_mat, dist in sorted(bfs_dist.items(), key=lambda kv: (kv[1], bfs_word[kv[0]])):
        rep = bfs_shift[mx_mat]
        mz_mat = shift_to_mz[rep]
        group_elems.append({
            "rep_shift": list(rep),
            "rep_label": _format_shift(rep[0], rep[1], ell, m),
            "kernel_shifts": [list(s) for s in sorted(distinct_actions[mx_mat])],
            "word_len": dist,
            "word": bfs_word[mx_mat],
            "mx": mx_mat,
            "mz": mz_mat,
        })

    def _compute_orbit(base_labels: Sequence[str]) -> Dict[str, Any]:
        # Each target Pauli (xmask, zmask) keeps the minimum word_len realization.
        reached: Dict[Tuple[int, int], Dict[str, Any]] = {}
        for base_lbl in base_labels:
            bx, bz = _pauli_pair_from_label(base_lbl)
            for elem in group_elems:
                tx, tz = _apply_pauli_action(bx, bz, elem["mx"], elem["mz"], k=k)
                key = (tx, tz)
                wl = int(elem["word_len"])
                rec = {
                    "target_label": pauli_label_from_masks(tx, tz, k=k),
                    "target_kind": _pauli_kind(tx, tz),
                    "target_weight": _pauli_weight(tx, tz),
                    "base_lpu_op": base_lbl,
                    "n_u_before": wl,
                    "n_u_after": wl,
                    "n_u_total": 2 * wl,
                    "shift_label": elem["rep_label"],
                    "shift_word": elem["word"],
                    "xmask": tx,
                    "zmask": tz,
                }
                prev = reached.get(key)
                if prev is None or (wl, base_lbl) < (prev["n_u_before"], prev["base_lpu_op"]):
                    reached[key] = rec

        by_kind = dict(sorted(Counter(v["target_kind"] for v in reached.values()).items()))
        by_weight = dict(sorted(Counter(v["target_weight"] for v in reached.values()).items()))
        by_nu = dict(sorted(Counter(v["n_u_total"] for v in reached.values()).items()))

        # Check all 36 single-qubit Paulis (X_i, Z_i, Y_i for i=0..11)
        single_x = sorted(q for q in range(k) if ((1 << q), 0) in reached)
        single_z = sorted(q for q in range(k) if (0, (1 << q)) in reached)
        single_y = sorted(q for q in range(k) if ((1 << q), (1 << q)) in reached)
        single_x_missing = [q for q in range(k) if q not in single_x]
        single_z_missing = [q for q in range(k) if q not in single_z]
        single_y_missing = [q for q in range(k) if q not in single_y]

        # Sample entries (omit full huge dump? No, orbit size <= 540, small and informative!)
        entries = sorted(
            (
                {
                    "op": v["target_label"],
                    "kind": v["target_kind"],
                    "wt": v["target_weight"],
                    "base": v["base_lpu_op"],
                    "n_u_per_side": v["n_u_before"],
                    "n_u_total": v["n_u_total"],
                    "word": v["shift_word"],
                }
                for v in reached.values()
            ),
            key=lambda d: (d["wt"], d["kind"], d["n_u_total"], d["op"]),
        )
        return {
            "base_ops": list(base_labels),
            "n_base_ops": len(base_labels),
            "orbit_size": len(reached),
            "by_kind": by_kind,
            "by_logical_weight": {str(wt): cnt for wt, cnt in by_weight.items()},
            "by_n_u_total": {str(nu): cnt for nu, cnt in by_nu.items()},
            "single_qubit_coverage": {
                "X_reached": single_x,
                "X_missing": single_x_missing,
                "Z_reached": single_z,
                "Z_missing": single_z_missing,
                "Y_reached": single_y,
                "Y_missing": single_y_missing,
                "all_36_single_qubit_paulis_reachable": (
                    len(single_x) == k and len(single_z) == k and len(single_y) == k
                ),
            },
            "sample_orbits": entries[:40],
            "all_reached_ops_compact": [e["op"] for e in entries],
        }

    orb_half_l = _compute_orbit(HALF_LPU_L_LABELS)
    orb_half_r = _compute_orbit(HALF_LPU_R_LABELS)
    orb_half_union = _compute_orbit(HALF_LPU_L_LABELS + HALF_LPU_R_LABELS)
    orb_whole_all = _compute_orbit(ALL_LPU_15)

    # Multi-measurement Clifford synthesis:
    # Total nontrivial logical Paulis on k=12 qubits is 4^12 - 1 = 16,777,215.
    total_nontrivial_paulis = (1 << (2 * k)) - 1
    single_shot_fraction = Fraction(orb_whole_all["orbit_size"], total_nontrivial_paulis)

    # Check exact orbit pricing rows for n_u_per_side in {0, 1, 2} (so n_u_total in {0, 2, 4}).
    pricing_rows = [
        price_lpu_plus_shifts(n_u_total=2 * side, code_name=code_name)
        for side in (0, 1, 2)
    ]

    # Sample group elements summary (omit full 12x12 matrices from summary bloat, keep A1 and check flag)
    group_summary = [
        {
            "rep_label": g["rep_label"],
            "rep_shift": g["rep_shift"],
            "kernel_size": len(g["kernel_shifts"]),
            "word_len": g["word_len"],
            "word": g["word"],
        }
        for g in group_elems
    ]

    return {
        "code": code_name,
        "ell": ell,
        "m": m,
        "n": data["n"],
        "k": k,
        "d": data["d"],
        "polynomials": {"A": "1 + y + x^3 y^-1", "B": "1 + x + x^-1 y^-3"},
        "shift_group": {
            "total_torus_shifts": total_shifts,
            "distinct_logical_actions": n_distinct,
            "kernel_size": total_shifts // n_distinct,
            "generating_shifts": [name for name, _ in GENERATING_SHIFTS],
            "bfs_word_length_histogram": {str(wl): cnt for wl, cnt in len_hist.items()},
            "max_word_length": max_word_len,
            "verified_block_form": "A_1 (+) A_1^T",
            "a1_oplus_a1T_matches": a1_oplus_a1T_matches,
            "mz_equals_mx_matches": mz_equals_mx_matches,
            "mx_mzT_equals_id_matches": mx_mzT_is_id_matches,
            "yoder_p47_printed_form_note": (
                "Yoder et al. (2506.03094v1) p. 47 prints A (x) A (which would be 36x36 for 6x6 A); "
                "direct computation on Eqs. (34)-(36) proves the exact 12x12 action is A_1 (+) A_1^T "
                "on all 72/72 gross shifts and all 144/144 two-gross shifts, with kernel size 2 (gross) "
                "and 4 (two-gross), giving 36 distinct logical actions."
            ),
            "elements": group_summary,
        },
        "orbits": {
            "half_lpu_l": orb_half_l,
            "half_lpu_r": orb_half_r,
            "half_lpu_union": orb_half_union,
            "whole_lpu_all_15": orb_whole_all,
            "total_nontrivial_paulis_on_k12": total_nontrivial_paulis,
            "whole_lpu_single_shot_fraction_rat": f"{single_shot_fraction.numerator}/{single_shot_fraction.denominator}",
            "note_multi_measurement": (
                "Any logical Pauli outside the 1-shot LPU+shift orbit requires multi-measurement "
                "or multi-step Clifford synthesis (Yoder et al. Sec. 2.3)."
            ),
        },
        "pricing_table2_crosscheck": pricing_rows,
    }


def _fmt_frac_sci(fr: Fraction, sig_digits: int = 4) -> str:
    """Format a non-negative exact Fraction as a scientific-notation decimal string using integer math."""
    if fr == 0:
        return "0"
    num = fr.numerator
    den = fr.denominator
    # Find exponent e such that 10^e <= num/den < 10^(e+1)
    exp = 0
    if num >= den:
        tmp = num
        while tmp >= den * 10:
            tmp //= 10
            exp += 1
    else:
        tmp = num
        while tmp < den:
            tmp *= 10
            exp -= 1
    scale_pow = sig_digits - 1 - exp
    if scale_pow >= 0:
        scaled = (num * (10 ** scale_pow) + (den // 2)) // den
    else:
        div = den * (10 ** (-scale_pow))
        scaled = (num + (div // 2)) // div
    s = str(scaled)
    if len(s) > sig_digits:
        s = s[:sig_digits]
        exp += 1
    if sig_digits == 1:
        return f"{s}e{exp:+d}"
    return f"{s[0]}.{s[1:]}e{exp:+d}"


def price_lpu_plus_shifts(
    n_u_total: int,
    code_name: str,
    *,
    p_m_override: Optional[Fraction] = None,
    t_m_override: Optional[int] = None,
    p_u_override: Optional[Fraction] = None,
    t_u_override: Optional[int] = None,
) -> Dict[str, Any]:
    """Price M + n_u_total * U using exact union-bound rational arithmetic (zero floats).

    Union bound: p_tot = 1 - (1 - p_M) * (1 - p_U)^(n_u_total) <= p_M + n_u_total * p_U.
    Returns both the exact composed error probability and the linear union bound as
    rational strings and formatted scientific strings.
    """
    if code_name not in TABLE2_PRICES:
        raise KeyError(f"Unknown code_name {code_name!r}")
    if n_u_total < 0:
        raise ValueError("n_u_total must be >= 0")

    t2 = TABLE2_PRICES[code_name]
    p_m = p_m_override if p_m_override is not None else Fraction(t2["M"]["error_rat"])
    t_m = t_m_override if t_m_override is not None else int(t2["M"]["ticks"])
    p_u = p_u_override if p_u_override is not None else Fraction(t2["U"]["error_rat"])
    t_u = t_u_override if t_u_override is not None else int(t2["U"]["ticks"])

    union_bound = p_m + n_u_total * p_u
    exact_comp = Fraction(1, 1) - (Fraction(1, 1) - p_m) * ((Fraction(1, 1) - p_u) ** n_u_total)
    total_ticks = t_m + n_u_total * t_u
    shift_overhead_frac = Fraction(n_u_total * p_u, p_m) if p_m > 0 else Fraction(0, 1)
    return {
        "code": code_name,
        "n_u_total": n_u_total,
        "n_u_per_side": n_u_total // 2,
        "p_m_rat": f"{p_m.numerator}/{p_m.denominator}",
        "p_m_sci": _fmt_frac_sci(p_m),
        "p_u_rat": f"{p_u.numerator}/{p_u.denominator}",
        "p_u_sci": _fmt_frac_sci(p_u),
        "t_m_ticks": t_m,
        "t_u_ticks": t_u,
        "total_ticks": total_ticks,
        "union_bound_rat": f"{union_bound.numerator}/{union_bound.denominator}",
        "union_bound_sci": _fmt_frac_sci(union_bound),
        "exact_independent_rat": f"{exact_comp.numerator}/{exact_comp.denominator}",
        "exact_independent_sci": _fmt_frac_sci(exact_comp),
        "shift_to_meas_error_ratio_sci": _fmt_frac_sci(shift_overhead_frac),
        "source": "Yoder et al. (2506.03094v1) Table 2, p. 7 (p=1e-3)",
    }


def john_blue_weight_scaling(
    entries: Sequence[Dict[str, Any]],
) -> Dict[str, Any]:
    """Compare gadget ancilla counts against John Blue's rule A = |E| + |V| + |C|.

    Each entry dict expects:
      - ``label`` (str)
      - ``logical_weight`` (int)
      - ``n_edges`` (int, |E|)
      - ``n_vertices`` (int, |V|)
      - ``n_checks`` (int, |C|)
      - ``actual_added_qubits`` (int, optional; defaults to |E|+|V|+|C|)
    Returns exact integer deltas and rational ratios (zero floats).
    """
    rows: List[Dict[str, Any]] = []
    for ent in entries:
        w = int(ent["logical_weight"])
        ne = int(ent["n_edges"])
        nv = int(ent["n_vertices"])
        nc = int(ent["n_checks"])
        rule_a = ne + nv + nc
        actual = int(ent.get("actual_added_qubits", rule_a))
        ratio_to_w = Fraction(actual, w) if w > 0 else Fraction(0, 1)
        ratio_to_rule = Fraction(actual, rule_a) if rule_a > 0 else Fraction(0, 1)
        rows.append({
            "label": str(ent["label"]),
            "logical_weight": w,
            "n_edges": ne,
            "n_vertices": nv,
            "n_checks": nc,
            "rule_A_E_plus_V_plus_C": rule_a,
            "actual_added_qubits": actual,
            "delta_actual_minus_rule_A": actual - rule_a,
            "actual_over_rule_A_rat": f"{ratio_to_rule.numerator}/{ratio_to_rule.denominator}",
            "actual_over_weight_rat": f"{ratio_to_w.numerator}/{ratio_to_w.denominator}",
            "actual_over_weight_dec": _fmt_frac_sci(ratio_to_w, sig_digits=3),
        })
    return {
        "formula": "A = |E| + |V| + |C|",
        "reference": "COMMENTS-uhr-competition-price-cards-2026-12-18/johnb-2026-12-18-measurement-size-and-error-scaling.md",
        "rows": rows,
    }


def build_default_coverage_receipt() -> Dict[str, Any]:
    gross = analyze_code_coverage("gross")
    two_gross = analyze_code_coverage("two_gross")

    # Published reference rows for John Blue's A = |E| + |V| + |C| comparison.
    # Gross LPU (Yoder App. A.3): V_l+V_r=22 (after Bell ID), E_l+E_r=36, B=11, v_Bell=2, U_l+U_r+U_B=5+3+11=19 -> total 90.
    # Two-gross LPU (Yoder App. A.3): V_l+V_r=38, E_l+E_r=64, B=17, v_Bell=2, U_l+U_r+U_B=11+9+17=37 -> total 158.
    jb = john_blue_weight_scaling([
        {"label": "gross_lpu_full_yoder", "logical_weight": 12, "n_edges": 36 + 11, "n_vertices": 22 + 2, "n_checks": 19, "actual_added_qubits": 90},
        {"label": "two_gross_lpu_full_yoder", "logical_weight": 20, "n_edges": 64 + 17, "n_vertices": 38 + 2, "n_checks": 37, "actual_added_qubits": 158},
        {"label": "gross_genecs_ref_zhou_t2", "logical_weight": 12, "n_edges": 0, "n_vertices": 0, "n_checks": 25, "actual_added_qubits": 24},
        {"label": "bb288_genecs_ref_zhou_t3", "logical_weight": 20, "n_edges": 0, "n_vertices": 0, "n_checks": 46, "actual_added_qubits": 45},
    ])

    receipt: Dict[str, Any] = {
        "schema": SCHEMA_COVERAGE,
        "source": "Yoder et al. arXiv:2506.03094v1 Eq. (27), Eqs. (31)-(36), App. A.2-A.3, Table 2",
        "codes": {
            "gross": gross,
            "two_gross": two_gross,
        },
        "table2_reference": TABLE2_PRICES,
        "john_blue_weight_scaling": jb,
    }
    payload_sha = hashlib.sha256(
        json.dumps(receipt, sort_keys=True, separators=(",", ":"), allow_nan=False).encode("utf-8")
    ).hexdigest()
    receipt["content_sha256"] = payload_sha
    assert_no_floats(receipt)
    return receipt


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Compute W4 LPU shift-group coverage receipt (zero-float).")
    parser.add_argument("--out", required=True, help="Output JSON path")
    args = parser.parse_args(argv)
    rec = build_default_coverage_receipt()
    dump_json_strict(rec, Path(args.out))
    print(f"Wrote {args.out} (sha256={rec['content_sha256'][:16]})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
