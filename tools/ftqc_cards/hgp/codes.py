"""Cyclic HGP codes from arXiv:2606.03507v2 Table 2 and canonical logical basis (App. D.3).

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from ftqc_codes import constructions, gf2

# Table 2 of Blue, He, Zhou, Chuang, arXiv:2606.03507v2.
# Polynomials are given as lists of exponents of h(x); h*(x) reverses degrees.
CYCLIC_HGP_SPECS: dict[str, dict[str, Any]] = {
    "hgp450": {
        "name": "HGP_450_32_8",
        "n_c": 15,
        "k_c": 4,
        "d_c": 8,
        "h_exps": (0, 3, 4),
        "h_str": "1+x^3+x^4",
        "table1_ntot": 1605,
        "table6_v": 15,
        "table6_e": 30,
        "table6_lambda": 3,
        "table6_degrees": {3: 4, 4: 201, 5: 86, 6: 664, 7: 294, 8: 265, 9: 52, 10: 39},
        "eq88_extractor_qubits": 693,
        "bell_ancillas": 12,
    },
    "hgp882": {
        "name": "HGP_882_50_10",
        "n_c": 21,
        "k_c": 5,
        "d_c": 10,
        "h_exps": (0, 1, 5),
        "h_str": "1+x+x^5",
        "table1_ntot": 3011,
        "table6_v": 21,
        "table6_e": 42,
        "table6_lambda": 4,
        "table6_degrees": {3: 0, 4: 402, 5: 89, 6: 1414, 7: 473, 8: 504, 9: 90, 10: 39},
        "eq88_extractor_qubits": 1227,
        "bell_ancillas": 20,
    },
    "hgp1922": {
        "name": "HGP_1922_50_16",
        "n_c": 31,
        "k_c": 5,
        "d_c": 16,
        "h_exps": (0, 2, 5),
        "h_str": "1+x^2+x^5",
        "table1_ntot": 5651,
        "table6_v": 31,
        "table6_e": 62,
        "table6_lambda": 4,
        "table6_degrees": {3: 0, 4: 557, 5: 117, 6: 3309, 7: 761, 8: 774, 9: 82, 10: 51},
        "eq88_extractor_qubits": 1787,
        "bell_ancillas": 20,
    },
}

# Equation (89) of arXiv:2606.03507v2: logical operator P1 on [[882,50,10]].
P1_EQ89_TERMS: dict[int, str] = {
    0: "X", 1: "X", 3: "Y", 5: "X", 8: "Y", 9: "Z", 10: "Y", 12: "Y",
    13: "Y", 14: "Y", 16: "Z", 18: "Z", 19: "Y", 21: "Z", 22: "Z", 23: "Z",
    24: "X", 25: "Z", 26: "Y", 28: "Z", 29: "Z", 30: "Z", 32: "Z", 33: "X",
    34: "Z", 35: "Z", 36: "X", 37: "Y", 38: "Y", 39: "Y", 42: "Z", 43: "Z",
    44: "Y", 46: "Y", 47: "X", 48: "Z", 49: "Z",
}


def poly_mask(exps: tuple[int, ...]) -> int:
    mask = 0
    for e in exps:
        mask |= 1 << e
    return mask


def reciprocal_mask(exps: tuple[int, ...]) -> int:
    deg = max(exps)
    mask = 0
    for e in exps:
        mask |= 1 << (deg - e)
    return mask


def sigma_perm(n: int, idx: int) -> int:
    """0-indexed permutation sigma: sigma(0)=0, sigma(j)=n-j for j != 0."""
    if idx < 0 or idx >= n:
        raise ValueError(f"index {idx} out of range [0, {n})")
    return 0 if idx == 0 else n - idx


def cyclic_rows(n: int, mask: int) -> list[int]:
    """All n cyclic right-shifts of `mask` modulo x^n - 1."""
    full = (1 << n) - 1
    return [((mask << i) | (mask >> (n - i))) & full for i in range(n)]


def bits(mask: int) -> list[int]:
    out: list[int] = []
    cur = int(mask)
    while cur:
        lsb = cur & -cur
        out.append(lsb.bit_length() - 1)
        cur ^= lsb
    return out


def _bit_str(mask: int, width: int) -> str:
    return "".join("1" if (mask >> j) & 1 else "0" for j in range(width))


def systematic_codewords(check_rows: list[int], n: int, info_set: list[int]) -> list[int]:
    """Compute basis {c_i} of ker(check_rows) satisfying (c_i)_{info_set[j]} == delta_{i,j}."""
    ker = gf2.nullspace(check_rows, n)
    k = len(info_set)
    if len(ker) != k:
        raise ValueError(f"Expected nullity {k}, got {len(ker)}")
    basis = list(ker)
    # Row-reduce basis on columns info_set to identity matrix
    for col_idx, col in enumerate(info_set):
        piv = next((r for r in range(col_idx, k) if (basis[r] >> col) & 1), None)
        if piv is None:
            raise ValueError(f"info_set {info_set} is not linearly independent for ker(H)")
        if piv != col_idx:
            basis[col_idx], basis[piv] = basis[piv], basis[col_idx]
        for r in range(k):
            if r != col_idx and ((basis[r] >> col) & 1):
                basis[r] ^= basis[col_idx]
    return basis


@dataclass(frozen=True)
class CyclicHGPCode:
    key: str
    name: str
    n_c: int
    k_c: int
    d_c: int
    h_exps: tuple[int, ...]
    h_star_mask: int
    partial_rows: list[int]
    partial_t_rows: list[int]
    n_data: int
    k_log: int
    hx: list[int]
    hz: list[int]
    # Classical systematic codewords c_i in ker(partial) and c_tilde_i in ker(partial^T)
    c_words: list[int]
    c_tilde_words: list[int]
    # Canonical logical pairs: length 2 * k_c^2 (left block first, then right block)
    x_bars: list[int]
    z_bars: list[int]
    info_qubits: list[int]
    code_obj: Any


def _transpose(rows: list[int], width: int) -> list[int]:
    cols = [0] * width
    for i, r in enumerate(rows):
        for j in bits(r):
            cols[j] |= 1 << i
    return cols


def apply_sigma_word(n: int, word: int) -> int:
    out = 0
    for j in bits(word):
        out |= 1 << sigma_perm(n, j)
    return out


def build_cyclic_hgp(key: str, *, ordering: str = "left_row_major") -> CyclicHGPCode:
    """Build cyclic HGP(partial, partial) matching arXiv:2606.03507v2 App. D.2-D.3."""
    if key not in CYCLIC_HGP_SPECS:
        raise ValueError(f"Unknown code key {key!r}; expected one of {sorted(CYCLIC_HGP_SPECS)}")
    spec = CYCLIC_HGP_SPECS[key]
    n_c = int(spec["n_c"])
    k_c = int(spec["k_c"])
    d_c = int(spec["d_c"])
    h_exps = tuple(spec["h_exps"])
    h_star = reciprocal_mask(h_exps)
    partial_rows = cyclic_rows(n_c, h_star)
    partial_t_rows = _transpose(partial_rows, n_c)

    # Verify P(sigma) partial P(sigma) == partial^T
    for i in range(n_c):
        si = sigma_perm(n_c, i)
        lhs = apply_sigma_word(n_c, partial_rows[si])
        if lhs != partial_t_rows[i]:
            raise AssertionError("P(sigma) partial P(sigma) != partial^T")

    seed_strs = [_bit_str(r, n_c) for r in partial_rows]
    code_obj = constructions.hgp(
        seed_strs,
        n_c,
        seed_strs,
        n_c,
        name=str(spec["name"]),
        max_n=10000,
        max_rows=10000,
        max_nnz=100000,
    )
    n_data = int(code_obj.n)
    hx = [int(r) for r in code_obj.hx]
    hz = [int(r) for r in code_obj.hz]
    ex = gf2.Echelon(hx)
    ez = gf2.Echelon(hz)
    k_log = n_data - ex.rank - ez.rank
    if n_data != 2 * n_c * n_c or k_log != 2 * k_c * k_c:
        raise ValueError(f"Parameter mismatch: got [[{n_data},{k_log}]]")

    info_h = list(range(k_c))
    info_ht = [sigma_perm(n_c, i) for i in range(k_c)]
    c_words = systematic_codewords(partial_rows, n_c, info_h)
    c_tilde_words = [apply_sigma_word(n_c, w) for w in c_words]
    # Verify c_tilde_words are systematic on info_ht and in ker(partial^T)
    for i, tw in enumerate(c_tilde_words):
        if any(gf2.dot(tw, r) for r in partial_t_rows):
            raise AssertionError("c_tilde not in ker(partial^T)")
        for j, col in enumerate(info_ht):
            if ((tw >> col) & 1) != (1 if i == j else 0):
                raise AssertionError("c_tilde not systematic on I_{H^T}")

    left_offset = 0
    right_offset = n_c * n_c
    x_bars: list[int] = []
    z_bars: list[int] = []
    info_qubits: list[int] = []

    if ordering == "left_row_major":
        pairs = [(i, j) for i in range(k_c) for j in range(k_c)]
    elif ordering == "left_col_major":
        pairs = [(i, j) for j in range(k_c) for i in range(k_c)]
    else:
        raise ValueError(f"Unknown ordering {ordering!r}")

    # Left block logicals: Z^L_{i,j} = Z(c_i * e_j^T, 0), X^L_{i,j} = X(e_i * c_j^T, 0)
    for i, j in pairs:
        zl = 0
        for row_u in bits(c_words[i]):
            zl |= 1 << (left_offset + row_u * n_c + j)
        xl = 0
        for col_v in bits(c_words[j]):
            xl |= 1 << (left_offset + i * n_c + col_v)
        x_bars.append(xl)
        z_bars.append(zl)
        info_qubits.append(left_offset + i * n_c + j)

    # Right block logicals: Z^R_{i,j} = Z(0, e_{sigma(i)} * c_tilde_j^T), X^R_{i,j} = X(0, c_tilde_i * e_{sigma(j)}^T)
    for i, j in pairs:
        si = sigma_perm(n_c, i)
        sj = sigma_perm(n_c, j)
        zr = 0
        for col_v in bits(c_tilde_words[j]):
            zr |= 1 << (right_offset + si * n_c + col_v)
        xr = 0
        for row_u in bits(c_tilde_words[i]):
            xr |= 1 << (right_offset + row_u * n_c + sj)
        x_bars.append(xr)
        z_bars.append(zr)
        info_qubits.append(right_offset + si * n_c + sj)

    verify_canonical_basis(hx, hz, x_bars, z_bars, info_qubits)
    return CyclicHGPCode(
        key=key,
        name=str(spec["name"]),
        n_c=n_c,
        k_c=k_c,
        d_c=d_c,
        h_exps=h_exps,
        h_star_mask=h_star,
        partial_rows=partial_rows,
        partial_t_rows=partial_t_rows,
        n_data=n_data,
        k_log=k_log,
        hx=hx,
        hz=hz,
        c_words=c_words,
        c_tilde_words=c_tilde_words,
        x_bars=x_bars,
        z_bars=z_bars,
        info_qubits=info_qubits,
        code_obj=code_obj,
    )


def verify_canonical_basis(
    hx: list[int],
    hz: list[int],
    x_bars: list[int],
    z_bars: list[int],
    info_qubits: list[int],
) -> None:
    """Verify CSS commutation and exact canonical symplectic pairing."""
    k = len(x_bars)
    if len(z_bars) != k or len(info_qubits) != k:
        raise AssertionError("Logical basis length mismatch")
    for i in range(k):
        xb = x_bars[i]
        zb = z_bars[i]
        if any(gf2.dot(xb, r) for r in hz):
            raise AssertionError(f"X_bar[{i}] anticommutes with HZ")
        if any(gf2.dot(zb, r) for r in hx):
            raise AssertionError(f"Z_bar[{i}] anticommutes with HX")
        if (xb & zb) != (1 << info_qubits[i]):
            raise AssertionError(f"Logical[{i}] overlap is not unique info qubit {info_qubits[i]}")
        for j in range(k):
            want = 1 if i == j else 0
            if gf2.dot(xb, z_bars[j]) != want:
                raise AssertionError(f"Pairing mismatch X[{i}] . Z[{j}]")
            if i != j and (xb & z_bars[j]) != 0:
                raise AssertionError(f"Non-disjoint support X[{i}] & Z[{j}]")


def logical_pauli_masks(
    code: CyclicHGPCode, terms: dict[int, str]
) -> tuple[int, int]:
    """Convert `{logical_idx: 'X'|'Y'|'Z'}` into physical `(x_mask, z_mask)`."""
    xm = 0
    zm = 0
    for q_idx, p in sorted(terms.items()):
        if not 0 <= q_idx < code.k_log:
            raise ValueError(f"Logical index {q_idx} out of range")
        if p == "X":
            xm ^= code.x_bars[q_idx]
        elif p == "Z":
            zm ^= code.z_bars[q_idx]
        elif p == "Y":
            xm ^= code.x_bars[q_idx]
            zm ^= code.z_bars[q_idx]
        else:
            raise ValueError(f"Invalid Pauli {p!r}")
    return xm, zm


def pauli_weight(xm: int, zm: int) -> int:
    return (xm | zm).bit_count()


def full_symplectic_basis_for_p(
    code: CyclicHGPCode, terms: dict[int, str]
) -> list[tuple[int, int]]:
    """Return `[(xm, zm), ...]` for P1=terms and commuting surviving basis P2..Pk (ignoring signs)."""
    # Build canonical generators (X_i, Z_i) and extend P1 into a symplectic basis via Clifford swaps.
    k = code.k_log
    if not terms:
        raise ValueError("Empty logical Pauli")
    # Order-1 representation on logical space: list of (lx_mask, lz_mask)
    p1_x = 0
    p1_z = 0
    for q, p in terms.items():
        if p in ("X", "Y"):
            p1_x |= 1 << q
        if p in ("Z", "Y"):
            p1_z |= 1 << q

    # Pick first qubit in support as pivot for partner Q1
    piv = next(iter(sorted(terms)))
    if terms[piv] == "X":
        q1_x, q1_z = 0, 1 << piv
    elif terms[piv] == "Z":
        q1_x, q1_z = 1 << piv, 0
    else:
        q1_x, q1_z = 1 << piv, 0

    def symp_dot(ax: int, az: int, bx: int, bz: int) -> int:
        return ((ax & bz) ^ (az & bx)).bit_count() & 1

    # Symplectic Gram-Schmidt: start from (p1, q1), clean all other generators
    pairs: list[tuple[tuple[int, int], tuple[int, int]]] = [((p1_x, p1_z), (q1_x, q1_z))]
    cands: list[tuple[int, int]] = []
    for q in range(k):
        if q == piv:
            continue
        cands.append((1 << q, 0))
        cands.append((0, 1 << q))

    def clean(vx: int, vz: int) -> tuple[int, int]:
        for (px, pz), (qx, qz) in pairs:
            if symp_dot(vx, vz, qx, qz):
                vx ^= px
                vz ^= pz
            if symp_dot(vx, vz, px, pz):
                vx ^= qx
                vz ^= qz
        return vx, vz

    while len(pairs) < k:
        found = False
        for i in range(len(cands)):
            ax, az = clean(*cands[i])
            if ax == 0 and az == 0:
                continue
            for j in range(i + 1, len(cands)):
                bx, bz = clean(*cands[j])
                if symp_dot(ax, az, bx, bz):
                    pairs.append(((ax, az), (bx, bz)))
                    found = True
                    break
            if found:
                break
        if not found:
            raise AssertionError("Failed to complete symplectic basis")

    # Convert logical masks to physical (xm, zm)
    def to_phys(lx: int, lz: int) -> tuple[int, int]:
        xm = 0
        zm = 0
        for q in bits(lx):
            xm ^= code.x_bars[q]
        for q in bits(lz):
            zm ^= code.z_bars[q]
        return xm, zm

    # Return P1 plus P2..Pk (first element of each pair, which all commute!)
    return [to_phys(px, pz) for (px, pz), _ in pairs]
