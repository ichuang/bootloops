"""Exact code-capacity screen of a CSS block with a transversal T layer (TS1, step S1).

What it does.  A block is a binary matrix G = (G1; G0): G0 generates the X
stabilizers, G1 holds one X logical per output, and the Z stabilizers are the
null space of G.  The block holds |+>^k, every qubit c receives T^w_c with w_c
odd, every stabilizer is measured once without error, and the block is kept if
no check fires.  This module computes, in integers and Fractions only:

  logical_action        the diagonal logical gate, and a T / T^dagger pattern
                        (if one exists) that leaves all X checks untwisted
  distances             dZ (meet in the middle) and dX (enumeration)
  min_max_x_checks,     generating sets whose sorted weight list is minimal
  min_max_z_checks      (matroid greedy, so the maximum weight is proved minimal)
  depolarizing_screen,  acceptance, block error and error per output as exact
  z_only_screen         count tables, from which any p is evaluated exactly

When to use it.  To rank codes as physical transversal-T sources, where check
weight and X distance matter.  `matrix.BinaryFactory` is the neighbour for
distillation protocols: it has no Z stabilizers, X errors or check weights.

Protocol behind the numbers.  A diagonal T layer commutes with every Z
stabilizer.  An X stabilizer X(s) becomes X(s) times a Z-type Pauli, up to
sign, so the state after the layer always has a full set of Pauli stabilizers.
If the pattern of `logical_action` exists, these are the original X(s) and
Z checks.  Otherwise the X checks are measured in the twisted form.  For
faults after the T layer the twist changes nothing in the counts used here:
its sign on a pair (x, y) of rows is (-1)^(|x & y|_w / 2), and only pairs with
disjoint supports contribute.  Twisted blocks are accepted by
`depolarizing_screen` only when the logical gate has no CCZ.

"Wrong" means that the undetected fault acts as a non-identity logical Pauli
on the block (block error) or on that output wire (error per output).  An X
logical on a T state has overlap 1/2 with the ideal state, so this is an upper
bound on the infidelity; it differs only at order p^dX.

Believe it when: [[15,1,3]] under Z errors gives 35 p^3, the Bravyi-Haah
49-qubit matrix gives 1411 p^5, and direct enumeration of the normalizer of
[[8,3,2]] and [[15,1,3]] gives the same polynomials
(test_transversal_block.py).
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import comb
import random
from typing import Any, Iterator, Sequence

import numpy as np

from ftqc_codes import gf2 as _gf2

_CHUNK_BITS = 18


class BlockRefusal(ValueError):
    """The matrix is not a valid transversal-T block."""


# --------------------------------------------------------------------------
# blocks


@dataclass(frozen=True)
class TBlock:
    """G1 (X logicals) and G0 (X stabilizers) as integer row masks, bit c = qubit c."""

    name: str
    n: int
    g1: tuple[int, ...]
    g0: tuple[int, ...]
    source: str = ""

    def __post_init__(self) -> None:
        full = (1 << self.n) - 1
        for row in self.g1 + self.g0:
            if type(row) is not int or not 0 < row <= full:
                raise BlockRefusal(f"{self.name}: zero, out of range or non-integer row")
        if rank(self.g1 + self.g0) != len(self.g1) + len(self.g0):
            raise BlockRefusal(f"{self.name}: rows of (G1; G0) are dependent")

    @property
    def k(self) -> int:
        return len(self.g1)

    @property
    def r(self) -> int:
        return len(self.g0)

    @property
    def rows(self) -> tuple[int, ...]:
        return self.g1 + self.g0

    def hz(self) -> list[int]:
        """A basis of the Z stabilizers."""
        return nullspace(self.rows, self.n)


def block_from_columns(name: str, k: int, r: int, columns: Sequence[Sequence[int]], source: str = "") -> TBlock:
    """Columns list the wires meeting each qubit: 0..k-1 are outputs, k..k+r-1 are checks."""
    rows = [0] * (k + r)
    for c, wires in enumerate(columns):
        if len(set(wires)) != len(wires):
            raise BlockRefusal(f"{name}: repeated wire in column {c}")
        for w in wires:
            if not 0 <= w < k + r:
                raise BlockRefusal(f"{name}: wire {w} out of range in column {c}")
            rows[w] |= 1 << c
    return TBlock(name, len(columns), tuple(rows[:k]), tuple(rows[k:]), source)


def block_from_row_strings(name: str, g1: Sequence[str], g0: Sequence[str], source: str = "") -> TBlock:
    n = len(g0[0])
    if any(len(s) != n or set(s) - {"0", "1"} for s in (*g1, *g0)):
        raise BlockRefusal(f"{name}: row strings must be binary and of equal length")
    parse = lambda s: sum(1 << c for c, ch in enumerate(s) if ch == "1")
    return TBlock(name, n, tuple(map(parse, g1)), tuple(map(parse, g0)), source)


def reed_muller_64_15_4() -> TBlock:
    """RM(2,6) / RM(1,6): 15 quadratic monomials as logicals, degree <= 1 as X checks."""
    var = [sum(1 << p for p in range(64) if p >> i & 1) for i in range(6)]
    g1 = tuple(var[i] & var[j] for i, j in combinations(range(6), 2))
    return TBlock("rm_64_15_4", 64, g1, ((1 << 64) - 1, *var), "evaluation code of RM(2,6)/RM(1,6)")


def cube_8_3_2() -> TBlock:
    """Vertices of the cube: X check on all vertices, X logicals on three faces."""
    var = [sum(1 << p for p in range(8) if p >> i & 1) for i in range(3)]
    return TBlock("cube_8_3_2", 8, tuple(var), (255,), "RM(1,3)/RM(0,3)")


def punctured_rm_15_1_3() -> TBlock:
    """Points of F_2^4 without the origin: X checks are the four coordinates, X logical all ones."""
    var = [sum(1 << (p - 1) for p in range(1, 16) if p >> i & 1) for i in range(4)]
    return TBlock("rm_15_1_3", 15, ((1 << 15) - 1,), tuple(var), "punctured RM(1,4)")


def lifted_cube(name: str, ell: int, g: Sequence[Sequence[int]], triples, xx=None) -> TBlock:
    """Internal lifted cube code of arXiv:2612.37575 (App. D3 and F, Tables XII and XV).

    Base: tricycle code over F2[x]/(x^ell - 1); g[i] lists the exponents of g_i.
    Qubit (i, h) is sector i (A, B, C), label h.  X stabilizers are the images
    (g_1, g_2, g_3) x^h; Z checks are the rows of the next coboundary map.
    triples(h) gives the native CCZs of label h as qubit triples.  xx maps a
    qubit to its X-repetition length.  Every resulting CCZ becomes one
    [[8,3,2]] cell; the Z repetition only copies bit values into the cells.
    """
    idx = lambda q: q[0] * ell + q[1] % ell
    base = 3 * ell
    sx = [sum(1 << idx((i, h + t)) for i in range(3) for t in g[i]) for h in range(ell)]
    hz = [sum(1 << idx((i, h - t)) for t in g[j]) ^ sum(1 << idx((j, h - t)) for t in g[i])
          for i, j in combinations(range(3), 2) for h in range(ell)]
    if any((a & b).bit_count() & 1 for a in sx for b in hz):
        raise BlockRefusal(f"{name}: base checks do not commute")
    length = {q: (xx or {}).get(q, 1) for q in ((i, h) for i in range(3) for h in range(ell))}
    # cells: which expanded bit (qubit, copy) sits on each of the three cube directions
    cells = []
    for h in range(ell):
        for tri in triples(h):
            tri = [(i, l % ell) for i, l in tri]
            for a in range(length[tri[0]]):
                for b in range(length[tri[1]]):
                    for c in range(length[tri[2]]):
                        cells.append(list(zip(tri, (a, b, c))))
    used = {q for cell in cells for q, _ in cell}
    if len(used) != base:
        raise BlockRefusal(f"{name}: a base qubit lies in no CCZ")

    def physical(bits) -> int:
        """X-type word of the cube cells for a set of flipped expanded bits."""
        word = 0
        for m, cell in enumerate(cells):
            dirs = [d for d, bit in enumerate(cell) if bit in bits]
            for u in range(8):
                word |= (sum(u >> d & 1 for d in dirs) & 1) << (8 * m + u)
        return word

    first = lambda row: {((q // ell, q % ell), 0) for q in range(base) if row >> q & 1}
    span, stab = _Span(), []
    for row in sx:
        if span.add(row):
            stab.append(row)
    logicals = [v for v in nullspace(hz, base) if span.add(v)]
    g0 = [physical(first(v)) for v in stab]
    g0 += [physical({(q, 0), (q, a)}) for q, r in length.items() for a in range(1, r)]
    g0 += [255 << (8 * m) for m in range(len(cells))]
    return TBlock(name, 8 * len(cells), tuple(physical(first(v)) for v in logicals), tuple(g0),
                  "arXiv:2612.37575 Tables XII and XV, rebuilt")


_LIFTED_S1 = (5, ((0, 1), (0, 2), (0, 1, 2, 3)))


def lifted_cube_80_3_4() -> TBlock:
    return lifted_cube("lifted_cube_80_3_4", *_LIFTED_S1,
                       lambda h: [((0, h), (0, h + 1), (2, h + 1)), ((0, h), (1, h), (2, h + 1))])


def lifted_cube_120_3_6() -> TBlock:
    e = {(0, 0): 3, (0, 1): 3, (0, 2): 3, (0, 3): 3, (1, 2): 3}
    return lifted_cube("lifted_cube_120_3_6", *_LIFTED_S1, lambda h: [((0, h), (1, h + 3), (2, h + 1))], e)


def lifted_cube_160_3_6() -> TBlock:
    return lifted_cube("lifted_cube_160_3_6", 10, ((0, 1, 2, 4), (0, 1, 3, 6), (0, 1, 5, 6)),
                       lambda h: [((0, h), (0, h + 3), (2, h)), ((0, h), (1, h + 5), (2, h))])


def lifted_cube_168_3_6() -> TBlock:
    xx = dict(zip([(i, h) for i in range(3) for h in range(3)], (3, 3, 3, 1, 1, 1, 3, 2, 2)))
    return lifted_cube("lifted_cube_168_3_6", 3, ((0, 1),) * 3, lambda h: [((0, h), (1, h), (2, 2 * h))], xx)


def lifted_cube_216_3_6() -> TBlock:
    return lifted_cube("lifted_cube_216_3_6", 9, ((0, 1), (0, 2), (0, 1, 3, 4)),
                       lambda h: [((0, h), (1, h + 2 + 3 * j), (2, h + 1 - 3 * j)) for j in range(3)])


# --------------------------------------------------------------------------
# GF(2)


def rank(rows: Sequence[int]) -> int:
    basis: dict[int, int] = {}
    for v in rows:
        while v:
            h = v.bit_length()
            if h not in basis:
                basis[h] = v
                break
            v ^= basis[h]
    return len(basis)


def nullspace(rows: Sequence[int], n: int) -> list[int]:
    return [int(v) for v in _gf2.nullspace(list(rows), n)]


class _Span:
    """Incremental echelon basis; add() returns True when the vector is new."""

    def __init__(self, rows: Sequence[int] = ()) -> None:
        self.basis: dict[int, int] = {}
        for v in rows:
            self.add(v)

    def residue(self, v: int) -> int:
        while v:
            h = v.bit_length()
            if h not in self.basis:
                return v
            v ^= self.basis[h]
        return 0

    def add(self, v: int) -> bool:
        v = self.residue(v)
        if v:
            self.basis[v.bit_length()] = v
        return bool(v)


def solve(eqs: Sequence[tuple[int, int]]) -> int | None:
    """One solution x (bit mask) of parity(mask & x) = rhs for all equations, or None."""
    piv: dict[int, tuple[int, int]] = {}
    for mask, rhs in eqs:
        rhs &= 1
        while mask:
            h = mask.bit_length() - 1
            if h not in piv:
                piv[h] = (mask, rhs)
                break
            m2, r2 = piv[h]
            mask, rhs = mask ^ m2, rhs ^ r2
        else:
            if rhs:
                return None
    x = 0
    for h in sorted(piv):  # each row involves only bits <= h
        mask, rhs = piv[h]
        if ((mask & x).bit_count() ^ rhs) & 1:
            x |= 1 << h
    return x


def subcode_vanishing_on(rows: Sequence[int], support: int) -> list[int]:
    """Basis of the words of span(rows) that are zero on `support`."""
    piv: dict[int, int] = {}
    out = []
    for v in rows:
        while v & support:
            h = (v & support).bit_length()
            if h not in piv:
                piv[h] = v
                break
            v ^= piv[h]
        else:
            if v:
                out.append(v)
    return out


# --------------------------------------------------------------------------
# logical action


def _wsum(mask: int, powers: Sequence[int]) -> int:
    if all(w == 1 for w in powers):
        return mask.bit_count() % 8
    total = 0
    while mask:
        low = mask & -mask
        total += powers[low.bit_length() - 1]
        mask ^= low
    return total % 8


def phase_polynomial(block: TBlock, powers: Sequence[int]) -> dict[str, Any]:
    """Exact coefficients of sum_c w_c * (parity of the rows hitting c), mod 8.

    f(x) = sum_i lin_i x_i + sum_{i<j} quad_ij x_i x_j + 4 sum_{i<j<l} cub_ijl x_i x_j x_l,
    the phase being exp(i pi f / 4).  The identity is exact for every x.
    """
    if len(powers) != block.n or any(w not in (1, 3, 5, 7) for w in powers):
        raise BlockRefusal("powers must be n odd integers in 1..7")
    rows = block.rows
    lin = [_wsum(v, powers) for v in rows]
    quad, cubic = {}, []
    for i, j in combinations(range(len(rows)), 2):
        ov = rows[i] & rows[j]
        q = -2 * _wsum(ov, powers) % 8
        if q:
            quad[(i, j)] = q
        if ov:
            for l in range(j + 1, len(rows)):
                if (ov & rows[l]).bit_count() & 1:
                    cubic.append((i, j, l))
    return {"lin": lin, "quad": quad, "cubic": cubic}


def _check_generalized_triorthogonal(block: TBlock) -> None:
    """Every overlap of degree 1..3 that includes a check row must be even."""
    k, rows = block.k, block.rows
    for a in range(k, len(rows)):
        if rows[a].bit_count() & 1:
            raise BlockRefusal(f"{block.name}: check row {a - k} has odd weight")
        for i in range(len(rows)):
            ov = rows[a] & rows[i]
            if i != a and ov.bit_count() & 1:
                raise BlockRefusal(f"{block.name}: odd overlap of rows {i} and check {a - k}")
            for j in range(i + 1, len(rows)):
                if a not in (i, j) and (ov & rows[j]).bit_count() & 1:
                    raise BlockRefusal(f"{block.name}: odd triple overlap ({i}, {j}, check {a - k})")


def untwisting_powers(block: TBlock, *, clean_outputs: bool = False) -> list[int] | None:
    """T powers in {1, 3, 5, 7} for which the T layer maps the codespace to itself.

    The powers solve two linear systems: all quadratic terms with a check row
    vanish mod 8, then all linear terms of check rows vanish mod 8.  None means
    that no pattern exists (the first system is linear, so this is a proof).
    clean_outputs also asks for no S or CZ between outputs (T or T^dagger kept).
    """
    k, rows = block.k, block.rows
    eqs = []
    for j in range(len(rows)):
        for i in range(j):
            if j >= k or clean_outputs:
                ov = rows[i] & rows[j]
                if ov.bit_count() & 1:
                    return None
                eqs.append((ov, ov.bit_count() // 2))
        if j >= k:
            eqs.append((rows[j], rows[j].bit_count() // 2))
    b = solve(eqs)
    if b is None:
        return None
    base = [1 + 2 * (b >> c & 1) for c in range(block.n)]
    c4 = solve([(row, _wsum(row, base) // 4) for row in rows[k:]])
    if c4 is None:  # independent rows always admit a solution
        raise AssertionError("linear terms not solvable")
    return [base[c] + 4 * (c4 >> c & 1) for c in range(block.n)]


def logical_action(block: TBlock) -> dict[str, Any]:
    """Verify the transversal T layer and return the logical gate it applies."""
    _check_generalized_triorthogonal(block)
    k = block.k
    clean = untwisting_powers(block, clean_outputs=True)
    powers = clean if clean is not None else untwisting_powers(block)
    untwisted = powers is not None
    if powers is None:
        powers = [1] * block.n
    pp = phase_polynomial(block, powers)
    if any(l >= k for _, _, l in pp["cubic"]):
        raise BlockRefusal("cubic term on a check row")
    if untwisted and (any(pp["lin"][k:]) or any(j >= k for _, j in pp["quad"])):
        raise BlockRefusal("pattern does not decouple the checks")
    t_wires = [i for i in range(k) if pp["lin"][i] & 1]
    cs = [(i, j) for (i, j), q in pp["quad"].items() if q % 4]
    if any(j >= k for _, j in cs):
        raise BlockRefusal("CS term on a check row")
    return {
        "powers": powers,
        "untwisted_checks": untwisted,
        "clean_outputs": clean is not None,
        "n_T": sum(w in (1, 5) for w in powers),
        "n_Tdag": sum(w in (3, 7) for w in powers),
        "T_wires": t_wires,
        "CS_pairs": cs,
        "CCZ_triples": [t for t in pp["cubic"]],
        "output_linear_mod8": pp["lin"][:k],
        "output_quadratic_mod8": {f"{i},{j}": q for (i, j), q in pp["quad"].items() if j < k},
        "check_linear_mod8": pp["lin"][k:],
        "check_quadratic_mod8": {f"{i},{j}": q for (i, j), q in pp["quad"].items() if j >= k},
        "pure_T": len(t_wires) == k and not cs and not pp["cubic"],
    }


def verify_action_by_evaluation(block: TBlock, act: dict[str, Any], max_bits: int = 22) -> dict[str, Any]:
    """Second route: evaluate the phase of basis states directly and compare.

    The physical phase sum_c w_c x_c mod 8 of the word x = u G1 + v G0 is
    counted qubit by qubit; the claimed phase is built from the reported gates.
    All 2^(k+r) words are compared when k + r <= max_bits.  Otherwise all
    words made of at most 3 rows and 4096 random words are compared, which
    determines a polynomial of degree 3.
    """
    m, k = block.k + block.r, block.k
    cols = np.array([sum((row >> c & 1) << i for i, row in enumerate(block.rows)) for c in range(block.n)], dtype=object)
    if m <= max_bits:
        xs = np.arange(1 << m, dtype=np.uint64)
        mode = "all"
    else:
        rng = random.Random(7)
        pts = [sum(1 << i for i in t) for w in range(4) for t in combinations(range(m), w)]
        pts += [rng.getrandbits(m) for _ in range(4096)]
        if m > 63:
            return _verify_action_python(block, act, pts, cols)
        xs = np.array(pts, dtype=np.uint64)
        mode = "weight<=3 and 4096 random"
    phys = np.zeros(len(xs), dtype=np.uint8)
    for c in range(block.n):
        phys += (np.bitwise_count(xs & np.uint64(cols[c])) & 1).astype(np.uint8) * np.uint8(act["powers"][c])
        phys &= 7
    claim = np.zeros(len(xs), dtype=np.uint8)
    bit = lambda i: ((xs >> np.uint64(i)) & np.uint64(1)).astype(np.uint8)
    for i, a in enumerate(act["output_linear_mod8"] + act["check_linear_mod8"]):
        claim += np.uint8(a) * bit(i)
    for d in (act["output_quadratic_mod8"], act["check_quadratic_mod8"]):
        for key, q in d.items():
            i, j = map(int, key.split(","))
            claim += np.uint8(q) * (bit(i) & bit(j))
            claim &= 7
    for i, j, l in act["CCZ_triples"]:
        claim += np.uint8(4) * (bit(i) & bit(j) & bit(l))
        claim &= 7
    bad = int(np.count_nonzero((phys ^ claim) & 7))
    if bad:
        raise BlockRefusal(f"{block.name}: logical action wrong on {bad} of {len(xs)} words")
    return {"words_compared": len(xs), "of": 1 << m if m < 63 else f"2^{m}", "mode": mode, "mismatches": 0}


def _verify_action_python(block, act, pts, cols):
    quads = [(tuple(map(int, key.split(","))), q)
             for d in (act["output_quadratic_mod8"], act["check_quadratic_mod8"]) for key, q in d.items()]
    masks2 = [((1 << i) | (1 << j), q) for (i, j), q in quads]
    masks3 = [(1 << i) | (1 << j) | (1 << l) for i, j, l in act["CCZ_triples"]]
    lin = act["output_linear_mod8"] + act["check_linear_mod8"]
    rng = random.Random(8)
    pts = rng.sample(pts, min(len(pts), 20000)) if len(pts) > 20000 else pts
    for x in pts:
        phys = sum(w for w, c in zip(act["powers"], cols) if (c & x).bit_count() & 1) % 8
        claim = sum(a for i, a in enumerate(lin) if x >> i & 1)
        claim += sum(q for mk, q in masks2 if mk & x == mk) + 4 * sum(mk & x == mk for mk in masks3)
        if (phys - claim) % 8:
            raise BlockRefusal(f"{block.name}: logical action wrong")
    return {"words_compared": len(pts), "of": f"2^{block.k + block.r}", "mode": "random sample", "mismatches": 0}


def twisted_check_zpart(block: TBlock, powers: Sequence[int], s: int) -> int | None:
    """Z part, supported inside s, of the stabilizer that X(s) becomes; None if it must leave s."""
    eqs = [(y & s, _wsum(y & s, powers) // 2) for y in block.rows]
    return solve(eqs)


def verify_check_stabilizes(block: TBlock, powers: Sequence[int], s: int, z: int, words: Sequence[int]) -> bool:
    """Direct test that X(s) Z(z) stabilizes the state after the T layer, up to sign.

    The amplitude of the word x is exp(i pi f(x) / 4) with f counted qubit by
    qubit, so f(x + s) - f(x) - 4 |z & x| must be the same number c0 for every
    word, and c0 must match the i^|s & z| that makes X(s) Z(z) Hermitian.
    """
    f = lambda x: _wsum(x, powers)
    consts = {(f(x ^ s) - f(x) - 4 * (z & x).bit_count()) % 8 for x in words}
    return len(consts) == 1 and (consts.pop() - 2 * (s & z).bit_count()) % 4 == 0


# --------------------------------------------------------------------------
# enumeration


def _words(rows: Sequence[int], nwords: int) -> np.ndarray:
    return np.array([[(v >> (64 * w)) & 0xFFFFFFFFFFFFFFFF for w in range(nwords)] for v in rows],
                    dtype=np.uint64).reshape(len(rows), nwords)


def _span_table(rows: Sequence[int], nwords: int) -> np.ndarray:
    t = np.zeros((1, nwords), dtype=np.uint64)
    for v in _words(rows, nwords):
        t = np.concatenate([t, t ^ v])
    return t


def _chunks(rows: Sequence[int], n: int, part: tuple[int, int] = (0, 1)) -> Iterator[np.ndarray]:
    """All words of span(rows), in arrays of at most 2^_CHUNK_BITS; part = (index, of) shards."""
    nw = (n + 63) // 64
    lo = _span_table(rows[:_CHUNK_BITS], nw)
    hi = _words(rows[_CHUNK_BITS:], nw)
    cur, last = np.zeros(nw, dtype=np.uint64), 0
    total = 1 << len(hi)
    first, stop = total * part[0] // part[1], total * (part[0] + 1) // part[1]
    for i in range(first, stop):
        gray = i ^ (i >> 1)
        diff = gray ^ last
        while diff:
            b = (diff & -diff).bit_length() - 1
            cur = cur ^ hi[b]
            diff &= diff - 1
        last = gray
        yield lo ^ cur


def weight_enumerator(rows: Sequence[int], n: int, part: tuple[int, int] = (0, 1)) -> list[int]:
    """Counts by weight of span(rows), by enumeration of every word."""
    out = np.zeros(n + 1, dtype=np.int64)
    for block in _chunks(rows, n, part):
        w = np.bitwise_count(block).sum(axis=1, dtype=np.int64)
        out += np.bincount(w, minlength=n + 1)
    return [int(v) for v in out]


def words_up_to(rows: Sequence[int], n: int, wmax: int, part: tuple[int, int] = (0, 1)) -> list[int]:
    out = []
    for block in _chunks(rows, n, part):
        w = np.bitwise_count(block).sum(axis=1, dtype=np.int64)
        for rec in block[(w <= wmax) & (w > 0)]:
            out.append(sum(int(x) << (64 * i) for i, x in enumerate(rec)))
    return out


def disjoint_pair_counts(big: Sequence[int], small: Sequence[int], n: int) -> dict[tuple[int, int], int]:
    """{(|x|, |y|): number of pairs, x in span(big), y in span(small), disjoint supports}."""
    out: dict[tuple[int, int], int] = defaultdict(int)
    nw = (n + 63) // 64
    for rec in _span_table(small, nw):
        y = sum(int(v) << (64 * i) for i, v in enumerate(rec))
        sub = subcode_vanishing_on(big, y)
        for a, cnt in enumerate(weight_enumerator(sub, n)):
            if cnt:
                out[(a, y.bit_count())] += cnt
    return dict(out)


# --------------------------------------------------------------------------
# probabilities


def dep_probability(table: dict[tuple[int, int], int], dim_y: int, n: int, p: Fraction) -> Fraction:
    """2^-dim_y sum N[a,b] (2p/3)^a (1-2p/3)^(n-a-b) (1-4p/3)^b.

    The probability, under D1(p) on each qubit, of a fault whose X part lies in
    the x code and whose Z part is orthogonal to the y code (MacWilliams on Z).
    """
    a1, a2, a3 = 2 * p / 3, 1 - 2 * p / 3, 1 - 4 * p / 3
    total = sum((c * a1**a * a2 ** (n - a - b) * a3**b for (a, b), c in table.items()), Fraction(0))
    return total / 2**dim_y


def z_probability(weights: Sequence[int], dim_y: int, p: Fraction) -> Fraction:
    """2^-dim sum_y (1-2p)^|y|: probability that Z noise of rate p is orthogonal to the y code."""
    return sum((c * (1 - 2 * p) ** w for w, c in enumerate(weights) if c), Fraction(0)) / 2**dim_y


def macwilliams(weights: Sequence[int], dim: int, n: int, wmax: int) -> list[int]:
    """Number of words of weight 0..wmax in the dual of a code with the given enumerator."""
    out = []
    for j in range(wmax + 1):
        s = sum(c * sum((-1) ** i * comb(w, i) * comb(n - w, j - i) for i in range(j + 1))
                for w, c in enumerate(weights) if c)
        if s % 2**dim:
            raise AssertionError("MacWilliams transform is not integral")
        out.append(s // 2**dim)
    return out


def z_only_screen(block: TBlock) -> dict[str, Any]:
    """Enumerators for Z noise.  Orthogonal to G0: accepted.  Orthogonal to G: accepted and correct."""
    n = block.n
    return {
        "check_span": weight_enumerator(block.g0, n),
        "full_span": weight_enumerator(block.rows, n),
        "output_spans": [weight_enumerator(block.g0 + (g,), n) for g in block.g1],
    }


def depolarizing_screen(block: TBlock, act: dict[str, Any], marginals: bool = True) -> dict[str, Any]:
    """Pair-count tables for D1(p) after the T layer; evaluate with `evaluate_screen`."""
    if not act["untwisted_checks"] and act["CCZ_triples"]:
        raise BlockRefusal("twisted checks with a CCZ logical gate are not covered")
    n = block.n
    acc = disjoint_pair_counts(block.rows, block.g0, n)
    out = {"accept": acc, "good": {(b, a): c for (a, b), c in acc.items()}, "good_output": []}
    if marginals:
        for i, g in enumerate(block.g1):
            rest = block.g1[:i] + block.g1[i + 1:] + block.g0
            out["good_output"].append(disjoint_pair_counts(rest, block.g0 + (g,), n))
    return out


def evaluate_screen(block: TBlock, zs: dict[str, Any], ds: dict[str, Any], p: Fraction) -> dict[str, Any]:
    """Exact conditional error rates at rate p for the Z-only and D1 channels."""
    k, r, n = block.k, block.r, block.n
    res = {}
    acc = z_probability(zs["check_span"], r, p)
    good = z_probability(zs["full_span"], k + r, p)
    res["z_only"] = _rates(acc, good, [z_probability(w, r + 1, p) for w in zs["output_spans"]])
    acc = dep_probability(ds["accept"], r, n, p)
    good = dep_probability(ds["good"], k + r, n, p)
    res["depolarizing"] = _rates(acc, good, [dep_probability(t, r + 1, n, p) for t in ds["good_output"]])
    return res


def _rates(acc: Fraction, good: Fraction, outs: Sequence[Fraction]) -> dict[str, Any]:
    if not 0 <= good <= acc <= 1 or any(not good <= g <= acc for g in outs):
        raise AssertionError("probabilities out of order")
    return {
        "acceptance": acc,
        "block_error": (acc - good) / acc,
        "output_errors": [(acc - g) / acc for g in outs],
    }


def expand_in_p(table: dict[tuple[int, int], int], dim_y: int, n: int, order: int) -> list[Fraction]:
    """Coefficients of p^0..p^order of `dep_probability`; exact polynomial when order >= n."""
    acc = [Fraction(0)] * (order + 1)
    for (a, b), c in table.items():
        if a > order:
            continue
        u = [comb(n - a - b, i) * Fraction(-2, 3) ** i for i in range(order - a + 1)]
        v = [comb(b, i) * Fraction(-4, 3) ** i for i in range(order - a + 1)]
        lead = c * Fraction(2, 3) ** a
        for i, ui in enumerate(u):
            if ui:
                for j in range(order - a - i + 1):
                    if v[j]:
                        acc[a + i + j] += lead * ui * v[j]
    return [x / 2**dim_y for x in acc]


# --------------------------------------------------------------------------
# distances and low-weight checks


def _column_syndromes(rows: Sequence[int], n: int) -> list[int]:
    return [sum((row >> c & 1) << i for i, row in enumerate(rows)) for c in range(n)]


def dual_words(rows: Sequence[int], n: int, w: int) -> Iterator[int]:
    """Words of weight <= w orthogonal to `rows` that, with lighter ones, span all of them.

    Sets of ceil(w/2) and floor(w/2) columns with equal sums are paired, one
    fixed representative per sum against every other set of that sum.
    """
    syn = _column_syndromes(rows, n)
    hi, lo = (w + 1) // 2, w // 2
    rep: dict[int, int] = {}

    def sums(size):
        for t in combinations(range(n), size):
            s = m = 0
            for c in t:
                s ^= syn[c]
                m |= 1 << c
            yield s, m

    for s, m in sums(lo):
        if s in rep:
            yield rep[s] ^ m
        else:
            rep[s] = m
    if hi != lo:
        for s, m in sums(hi):
            if s in rep and rep[s] != m:
                yield rep[s] ^ m


def z_distance(block: TBlock, wmax: int = 8) -> dict[str, Any]:
    """Least weight of a word orthogonal to G0 but not to G1, with a witness."""
    for w in range(1, wmax + 1):
        for v in dual_words(block.g0, block.n, w):
            if v and any((v & g).bit_count() & 1 for g in block.g1):
                return {"dZ": v.bit_count(), "witness": [c for c in range(block.n) if v >> c & 1],
                        "method": "meet in the middle over all column sets, weights tried in order"}
    return {"dZ_lower": wmax + 1, "method": "meet in the middle"}


def x_distance_from_enumerators(full: Sequence[int], checks: Sequence[int]) -> int:
    return next(w for w in range(1, len(full)) if full[w] > checks[w])


def greedy_basis(words: Sequence[int], dim: int, n: int, tries: int = 200, seed: int = 1) -> list[int]:
    """Matroid greedy: the sorted weight list is the least possible if `words`
    holds every word up to the largest weight used.  Random orders inside a
    weight class are tried to lower the qubit degree (heuristic)."""
    by_w: dict[int, list[int]] = defaultdict(list)
    for v in set(words):
        by_w[v.bit_count()].append(v)
    rng, best = random.Random(seed), None
    for _ in range(tries):
        span, out, deg = _Span(), [], [0] * n
        for w in sorted(by_w):
            pool = by_w[w][:]
            rng.shuffle(pool)
            if len(pool) <= 400:
                while pool:  # prefer words on qubits with low degree so far
                    pool = [v for v in pool if span.residue(v)]
                    if not pool:
                        break
                    v = min(pool, key=lambda v: sorted((deg[c] for c in range(n) if v >> c & 1), reverse=True))
                    span.add(v)
                    out.append(v)
                    for c in range(n):
                        deg[c] += v >> c & 1
            else:
                for v in pool:
                    if len(out) == dim:
                        break
                    if span.add(v):
                        out.append(v)
                        for c in range(n):
                            deg[c] += v >> c & 1
            if len(out) == dim:
                break
        if len(out) != dim:
            raise BlockRefusal("words do not span the check space")
        key = (max(deg), sum(d * d for d in deg))
        if best is None or key < best[0]:
            best = (key, out)
    return best[1]


def min_max_x_checks(block: TBlock, tries: int = 200) -> list[int]:
    """X check generators of least sorted weight (every word of span(G0) is seen; r <= 20)."""
    if block.r > 20:
        raise ValueError("use words_up_to with shards for r > 20")
    return greedy_basis(words_up_to(block.g0, block.n, block.n), block.r, block.n, tries)


def min_max_z_checks(block: TBlock, wmax: int = 8, tries: int = 50) -> list[int]:
    """Z check generators of least maximum weight.

    Weights are raised until the words found span the dual of G, so the
    largest weight used is proved minimal.
    """
    dim = block.n - block.k - block.r
    span, pool = _Span(), []
    for w in range(1, wmax + 1):
        for v in dual_words(block.rows, block.n, w):
            if v:
                pool.append(v)
                span.add(v)
        if len(span.basis) == dim:
            if dim == 0:
                return []
            return greedy_basis(pool, dim, block.n, tries)
    raise BlockRefusal(f"Z checks of weight <= {wmax} do not generate")


def check_stats(checks: Sequence[int], n: int) -> dict[str, Any]:
    hist: dict[int, int] = defaultdict(int)
    for v in checks:
        hist[v.bit_count()] += 1
    deg = [sum(v >> c & 1 for v in checks) for c in range(n)]
    return {
        "count": len(checks),
        "max_weight": max(hist, default=0),
        "weight_distribution": {str(w): hist[w] for w in sorted(hist)},
        "max_qubit_degree": max(deg, default=0),
        "qubit_degree_distribution": {str(d): deg.count(d) for d in sorted(set(deg))},
    }


# --------------------------------------------------------------------------
# direct enumeration (the independent route for small blocks)


def normalizer_brute(block: TBlock) -> dict[str, Any]:
    """Weight counts of undetected Paulis found by testing every Pauli (n <= 8) or
    every pair (x in null(HZ), z in null(HX)) with n + k <= 22.  No MacWilliams step."""
    n = block.n
    hz = block.hz()
    if n <= 8:
        xs = [x for x in range(1 << n) if all(not (x & h).bit_count() & 1 for h in hz)]
        zs = [z for z in range(1 << n) if all(not (z & h).bit_count() & 1 for h in block.g0)]
    elif n + block.k <= 22:
        xs = [int(v) for v in _span_table(nullspace(hz, n), 1)[:, 0]]
        zs = [int(v) for v in _span_table(nullspace(block.g0, n), 1)[:, 0]]
    else:
        raise ValueError("too large")
    lz = _paired_z_logicals(block, hz)
    accept, good = [0] * (n + 1), [0] * (n + 1)
    outs = [[0] * (n + 1) for _ in range(block.k)]
    for x in xs:
        xl = [(x & h).bit_count() & 1 for h in lz]
        for z in zs:
            w = (x | z).bit_count()
            accept[w] += 1
            act = [xl[i] | ((z & g).bit_count() & 1) for i, g in enumerate(block.g1)]
            good[w] += not any(act)
            for i, a in enumerate(act):
                outs[i][w] += not a
    return {"accept": accept, "good": good, "good_output": outs}


def _paired_z_logicals(block: TBlock, hz: Sequence[int]) -> list[int]:
    out = []
    for i in range(block.k):
        v = solve([(row, int(j == i)) for j, row in enumerate(block.rows)])
        assert v is not None
        out.append(v)
    return out


def poly_from_weights(weights: Sequence[int], n: int, p: Fraction) -> Fraction:
    """sum_w A_w (p/3)^w (1-p)^(n-w)."""
    return sum((c * (p / 3) ** w * (1 - p) ** (n - w) for w, c in enumerate(weights)), Fraction(0))
