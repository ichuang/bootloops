"""Exact arithmetic over R_l = F_2[x]/(x^l + 1) using Python int bitmasks."""
from __future__ import annotations

from typing import List, Sequence, Tuple


def poly_from_exps(exps: Sequence[int], l: int) -> int:
    v = 0
    for e in exps:
        v ^= 1 << (int(e) % l)
    return v


def poly_exps(p: int, l: int) -> List[int]:
    out: List[int] = []
    x = int(p)
    i = 0
    while x and i < l:
        if x & 1:
            out.append(i)
        x >>= 1
        i += 1
    return out


def poly_wt(p: int) -> int:
    return int(p).bit_count()


def poly_mul(a: int, b: int, l: int) -> int:
    res = 0
    mask = (1 << l) - 1
    bb = int(b) & mask
    aa = int(a) & mask
    for i in range(l):
        if (aa >> i) & 1:
            shifted = ((bb << i) | (bb >> (l - i))) & mask if i else bb
            res ^= shifted
    return res


def poly_conj(p: int, l: int) -> int:
    """Involution f(x) -> f(x^{l-1}) mod (x^l + 1)."""
    out = 0
    for e in poly_exps(p, l):
        out ^= 1 << ((-e) % l)
    return out


def mat_mul_R(A: Sequence[Sequence[int]], B: Sequence[Sequence[int]], l: int) -> List[List[int]]:
    m = len(A)
    k = len(A[0]) if m else 0
    n = len(B[0]) if B else 0
    out = [[0] * n for _ in range(m)]
    for i in range(m):
        for t in range(k):
            a_it = A[i][t]
            if not a_it:
                continue
            for j in range(n):
                b_tj = B[t][j]
                if b_tj:
                    out[i][j] ^= poly_mul(a_it, b_tj, l)
    return out


def mat_conj_transpose_R(A: Sequence[Sequence[int]], l: int) -> List[List[int]]:
    m = len(A)
    n = len(A[0]) if m else 0
    return [[poly_conj(A[i][j], l) for i in range(m)] for j in range(n)]


def chain_mul(d0: Sequence[Sequence[int]], d1: Sequence[Sequence[int]], l: int) -> List[List[int]]:
    return mat_mul_R(d0, d1, l)


def binarize_matrix(M: Sequence[Sequence[int]], l: int) -> List[int]:
    """Binarize R_l^{m x n} -> GF(2)^{(m*l) x (n*l)} as list of row int bitmasks.

    Matches ZZJX Eq. (A5)/B(Au)=B(A)B(u) and step0_code_identity.py:
    entry x^e at (r, c) maps column (c*l + m) to row (r*l + (m+e)%l).
    """
    m_rows = len(M)
    rows = [0] * (m_rows * l)
    for r in range(m_rows):
        for c, poly in enumerate(M[r]):
            if not poly:
                continue
            for e in poly_exps(poly, l):
                for m in range(l):
                    rows[r * l + ((m + e) % l)] ^= 1 << (c * l + m)
    return rows


def binarize_transpose(M: Sequence[Sequence[int]], l: int) -> List[int]:
    """Rows of B(M)^T as list of (n*l) int bitmasks of length (m*l)."""
    n_cols = len(M[0]) if M else 0
    rows = [0] * (n_cols * l)
    for r, row in enumerate(M):
        for c, poly in enumerate(row):
            if not poly:
                continue
            for e in poly_exps(poly, l):
                for m in range(l):
                    rows[c * l + m] ^= 1 << (r * l + ((m + e) % l))
    return rows


def poly_shift(p: int, shift: int, l: int) -> int:
    s = shift % l
    if s == 0:
        return p
    mask = (1 << l) - 1
    p &= mask
    return ((p << s) | (p >> (l - s))) & mask


def row_canonical_shift(row: Sequence[int], l: int) -> Tuple[int, ...]:
    """Return lexicographically smallest cyclic shift x^s * row (for orbit deduplication)."""
    best = tuple(row)
    for s in range(1, l):
        cand = tuple(poly_shift(x, s, l) for x in row)
        if cand < best:
            best = cand
    return best
