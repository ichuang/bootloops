"""Zero-float RM(2,9) & non-uniform RM(2,8) exterior-algebra factory packer.

Embeds single and multi-copy custom cubic magic states (`PP_aXb`, `CCZ_kSTAR`,
`TOF#_H0`, `SYM_PP_k`, `CHI_k`, `FFM_k`, `MM_*`, `TOF`, `CCZ`) into:
  - `RM(2, 9)` (n=512, r=46, d_Z=8, p_acc=0.599142, P_blk <= 5.084e-17, w_j=1)
    via monomials, pure-part (A,B,C) 3-forms, and general c_3-isotropic 3-forms;
  - `RM(2, 8)` (n=256, r=37, d_Z=8, p_acc=0.774043, P_blk <= 3.134e-18)
    via non-uniform raw-T powers w_j in {1,3,5,7} cancelling gamma_2(f_i).

Includes an independent 2^m-bit ANF polynomial cross-checker and Plucker-clique /
rank(H_8 cap C^perp) diagnostics. Pure Python stdlib; zero floats or ast.Div.
"""
from __future__ import annotations

from dataclasses import dataclass
from itertools import combinations
import random
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

from ftqc_qldpc_msd.sparse_lppm_compiler import (
    gf2_rank,
    gf2_rref_rows,
    gf2_solve,
    popcount,
    solve_cz_free_powers,
)


@dataclass(frozen=True)
class TargetSpec:
    name: str
    width: int
    triples: Tuple[Tuple[int, int, int], ...]
    hadamard_indices: Tuple[int, ...] = ()
    reviewed: bool = True
    ccz_ref: int = 0


_FIELD_PRODUCTS: Dict[int, Tuple[Tuple[int, int], ...]] = {
    3: ((1, 7), (2, 5), (4, 1), (3, 2), (5, 4), (6, 3)),
    4: ((1, 9), (12, 3), (13, 10), (14, 1), (8, 6), (6, 7), (15, 14), (4, 2), (11, 12)),
    # GF(2^5) irreducible x^5 + x^2 + 1: Karatsuba / bilinear basis
    5: (
        (1, 1), (2, 2), (4, 4), (8, 8), (16, 16),
        (3, 3), (6, 6), (12, 12), (24, 24), (5, 5),
        (10, 10), (20, 20), (9, 9), (18, 18), (17, 17),
    ),
}


def _field_triples(k: int, copies: int, prods: Tuple[Tuple[int, int], ...]) -> Tuple[Tuple[int, int, int], ...]:
    terms: Set[Tuple[int, int, int]] = set()
    for c in range(copies):
        for mask, out in prods:
            active = [i for i in range(k) if (mask >> i) & 1]
            for i in active:
                for j in active:
                    for h in range(k):
                        if (out >> h) & 1:
                            t = tuple(sorted((i, (1 + c) * k + j, (1 + copies + c) * k + h)))
                            if len(set(t)) == 3:
                                terms ^= {t}  # type: ignore[arg-type]
    return tuple(sorted(terms))


def build_target_catalog() -> Dict[str, TargetSpec]:
    """Canonical target definitions matching `scripts/factory_credit.py` + dense new targets."""
    cat: Dict[str, TargetSpec] = {
        "T": TargetSpec("T", 1, (), (), True, 0),
        "CCZ": TargetSpec("CCZ", 3, ((0, 1, 2),), (), True, 1),
        "TOF": TargetSpec("TOF", 3, ((0, 1, 2),), (2,), True, 1),
        "TOF#_H0": TargetSpec("TOF#_H0", 5, ((0, 1, 2), (0, 3, 4)), (), True, 2),
        "CHI_5": TargetSpec(
            "CHI_5", 10, tuple(sorted(tuple(sorted(((i + 1) % 5, (i + 2) % 5, 5 + i))) for i in range(5))), (), True, 5  # type: ignore[arg-type]
        ),
        "SYM_PP_4": TargetSpec(
            "SYM_PP_4", 10, tuple((i, j, 4 + t) for t, (i, j) in enumerate(combinations(range(4), 2))), (), True, 6
        ),
        "MM_2X2X6": TargetSpec(
            "MM_2X2X6",
            28,
            tuple(sorted((2 * i + k, 4 + 6 * k + j, 16 + 6 * i + j) for i in range(2) for k in range(2) for j in range(6))),
            (),
            True,
            21,
        ),
    }
    for m in (3, 4, 6, 8, 16):
        cat[f"CCZ_{m}STAR"] = TargetSpec(
            f"CCZ_{m}STAR", 1 + 2 * m, tuple((0, 1 + 2 * i, 2 + 2 * i) for i in range(m)), (), True, m
        )
    for a, b in ((2, 2), (2, 3), (2, 4), (3, 3), (3, 4), (3, 6), (4, 10)):
        cat[f"PP_{a}X{b}"] = TargetSpec(
            f"PP_{a}X{b}",
            a + b + a * b,
            tuple((i, a + j, a + b + b * i + j) for i in range(a) for j in range(b)),
            (),
            True,
            a * b,
        )
    for k in (3, 4):
        cat[f"FFM_{k}"] = TargetSpec(f"FFM_{k}", 3 * k, _field_triples(k, 1, _FIELD_PRODUCTS[k]), (), True, len(_FIELD_PRODUCTS[k]))
        cat[f"FFM_{k}_FAN2"] = TargetSpec(
            f"FFM_{k}_FAN2", 5 * k, _field_triples(k, 2, _FIELD_PRODUCTS[k]), (), True, 2 * len(_FIELD_PRODUCTS[k])
        )

    # Dense new single-state arithmetic targets (> 40..66 CCZ-eq)
    for a, b in ((5, 8), (4, 12), (5, 10), (6, 8), (6, 9), (6, 10), (7, 8), (4, 13), (6, 6)):
        cat[f"PP_{a}X{b}"] = TargetSpec(
            f"PP_{a}X{b}",
            a + b + a * b,
            tuple((i, a + j, a + b + b * i + j) for i in range(a) for j in range(b)),
            (),
            False,
            a * b,
        )
    for m in (8, 9, 10, 11, 12):
        cat[f"SYM_PP_{m}"] = TargetSpec(
            f"SYM_PP_{m}",
            m + (m * (m - 1)) // 2,
            tuple((i, j, m + t) for t, (i, j) in enumerate(combinations(range(m), 2))),
            (),
            False,
            (m * (m - 1)) // 2,
        )
    for n_c in (8, 12, 20, 30, 40):
        cat[f"CHI_{n_c}"] = TargetSpec(
            f"CHI_{n_c}",
            2 * n_c,
            tuple(sorted(tuple(sorted(((i + 1) % n_c, (i + 2) % n_c, n_c + i))) for i in range(n_c))),  # type: ignore[arg-type]
            (),
            False,
            n_c,
        )
    # 3x3x6 rectangular matrix multiply (54 naive / 45-48 products): 3x3 * 3x6
    cat["MM_3X3X6"] = TargetSpec(
        "MM_3X3X6",
        9 + 18 + 18,
        tuple(sorted((3 * i + k, 9 + 6 * k + j, 27 + 6 * i + j) for i in range(3) for k in range(3) for j in range(6))),
        (),
        False,
        54,
    )
    # 2x4x6 matrix multiply (48 products, 44 wires)
    cat["MM_2X4X6"] = TargetSpec(
        "MM_2X4X6",
        8 + 24 + 12,
        tuple(sorted((4 * i + k, 8 + 6 * k + j, 32 + 6 * i + j) for i in range(2) for k in range(4) for j in range(6))),
        (),
        False,
        48,
    )
    # 3x3x3 matrix multiply (27 products, 27 wires)
    cat["MM_3X3X3"] = TargetSpec(
        "MM_3X3X3",
        27,
        tuple(sorted((3 * i + k, 9 + 3 * k + j, 18 + 3 * i + j) for i in range(3) for k in range(3) for j in range(3))),
        (),
        False,
        27,
    )
    # 2x3x6 matrix multiply (36 products, 36 wires)
    cat["MM_2X3X6"] = TargetSpec(
        "MM_2X3X6",
        36,
        tuple(sorted((3 * i + k, 6 + 6 * k + j, 24 + 6 * i + j) for i in range(2) for k in range(3) for j in range(6))),
        (),
        False,
        36,
    )
    return cat


TARGETS = build_target_catalog()


def multi_copy_spec(target_name: str, copies: int) -> TargetSpec:
    """Create a disjoint `copies`-batch TargetSpec preserving exact wire order."""
    base = TARGETS[target_name]
    triples: List[Tuple[int, int, int]] = []
    hads: List[int] = []
    for c in range(copies):
        off = c * base.width
        for a, b, d in base.triples:
            triples.append((off + a, off + b, off + d))
        for h in base.hadamard_indices:
            hads.append(off + h)
    return TargetSpec(
        name=f"{copies}x{base.name}" if copies > 1 else base.name,
        width=copies * base.width,
        triples=tuple(triples),
        hadamard_indices=tuple(hads),
        reviewed=base.reviewed,
        ccz_ref=copies * base.ccz_ref,
    )


def make_ideal_state_json(spec: TargetSpec, copy_idx: Optional[int] = None) -> Dict[str, Any]:
    """Build exact competition `ideal_state` JSON for a single target state."""
    if spec.name == "T" or spec.name.endswith("xT"):
        return {
            "kind": "phase_poly",
            "denom_power": 3,
            "terms": [{"qubits": [0], "coeff": 1}],
            "post_local_cliffords": {},
        }
    if copy_idx is None:
        triples = spec.triples
        hads = spec.hadamard_indices
    else:
        base = TARGETS[spec.name] if spec.name in TARGETS else spec
        triples = base.triples
        hads = base.hadamard_indices
    terms = [{"qubits": [a, b, c], "coeff": 1} for a, b, c in triples]
    post: Dict[str, str] = {str(h): "H" for h in hads}
    return {"kind": "phase_poly", "denom_power": 1, "terms": terms, "post_local_cliffords": post}


class RMExteriorEngine:
    """Exact bitwise exterior-algebra engine on Lambda^3(F_2^m) for m in {8, 9}."""

    def __init__(self, m: int) -> None:
        if m not in (8, 9):
            raise ValueError(f"RMExteriorEngine supports m in (8, 9), got {m}")
        self.m = m
        self.n = 1 << m
        self.rm2_mons = [c for deg in range(3) for c in combinations(range(m), deg)]
        self.rm2_vecs = [self._eval_mon(c) for c in self.rm2_mons]
        self.rm3_mons = list(combinations(range(m), 3))
        self.dim3 = len(self.rm3_mons)
        self.rm3_vecs = [self._eval_mon(c) for c in self.rm3_mons]
        self.mon_idx = {c: i for i, c in enumerate(self.rm3_mons)}

        # Precompute symmetric/wedge contraction tables.
        # For m=9: u^v^w in Lambda^9 = F_2 <=> complement(u|v) == w.
        # For m=8: |S_u & S_v & S_w| mod 2? Wait: on F_2^8, sum_{x} x_A x_B x_C mod 2 == 1 iff A | B | C == {0..7}!
        if m == 9:
            self.full_mask = (1 << 9) - 1
            self.pair_dual = [[0] * self.dim3 for _ in range(self.dim3)]
            for i, si in enumerate(self.rm3_mons):
                set_i = set(si)
                for j, sj in enumerate(self.rm3_mons):
                    set_j = set(sj)
                    if not (set_i & set_j):
                        comp = tuple(sorted(set(range(9)) - (set_i | set_j)))
                        self.pair_dual[i][j] = 1 << self.mon_idx[comp]
            # Triple-partition pairs (for c_3(f) = number of 3-monomial partitions in f mod 2)
            self._c3_triples: List[Tuple[int, int, int]] = []
            for i in range(self.dim3):
                for j in range(i + 1, self.dim3):
                    d_ij = self.pair_dual[i][j]
                    if d_ij:
                        k_idx = d_ij.bit_length() - 1
                        if j < k_idx:
                            self._c3_triples.append((i, j, k_idx))
            # For fast c_3(mask) evaluation: group by smallest index
            self._c3_by_i: List[List[Tuple[int, int]]] = [[] for _ in range(self.dim3)]
            for i, j, k_idx in self._c3_triples:
                self._c3_by_i[i].append((j, k_idx))
            # Pure (A, B, C) basis partitions: A = x1 ^ L^2(2..8), B = L^3(2..8), C = x0 ^ L^2(2..8)
            self.abc_A = [i for i, c in enumerate(self.rm3_mons) if (1 in c) and (0 not in c)]
            self.abc_B = [i for i, c in enumerate(self.rm3_mons) if (0 not in c) and (1 not in c)]
            self.abc_C = [i for i, c in enumerate(self.rm3_mons) if (0 in c) and (1 not in c)]
            self.abc_A_mask = sum(1 << i for i in self.abc_A)
            self.abc_B_mask = sum(1 << i for i in self.abc_B)
            self.abc_C_mask = sum(1 << i for i in self.abc_C)
        else:
            # m == 8: cubic triple intersection |f_a & f_b & f_c| mod 2 (S_a | S_b | S_c == {0..7})
            # and Lambda^6 wedge (S_a & S_b == empty)
            self.b6_mons = list(combinations(range(8), 6))
            self.b6_idx = {c: i for i, c in enumerate(self.b6_mons)}
            self.w33_6 = [[0] * self.dim3 for _ in range(self.dim3)]
            self.pair_dual = [[0] * self.dim3 for _ in range(self.dim3)]
            for i, si in enumerate(self.rm3_mons):
                set_i = set(si)
                for j, sj in enumerate(self.rm3_mons):
                    set_j = set(sj)
                    if not (set_i & set_j):
                        self.w33_6[i][j] = 1 << self.b6_idx[tuple(sorted(set_i | set_j))]
                    union_ij = set_i | set_j
                    rem = set(range(8)) - union_ij
                    # Monomials S_k such that union_ij | S_k == {0..7}: S_k must contain `rem`
                    if len(rem) <= 3:
                        d_mask = 0
                        for k_idx, sk in enumerate(self.rm3_mons):
                            if rem <= set(sk):
                                d_mask |= 1 << k_idx
                        self.pair_dual[i][j] = d_mask

    def _eval_mon(self, vars_idx: Tuple[int, ...]) -> int:
        vec = 0
        for x in range(self.n):
            if all((x >> i) & 1 for i in vars_idx):
                vec |= 1 << x
        return vec

    def mask_to_vec(self, mask: int) -> int:
        v = 0
        cur = int(mask)
        while cur:
            b = cur & -cur
            v ^= self.rm3_vecs[b.bit_length() - 1]
            cur ^= b
        return v

    def pair_constraint_row(self, mask_a: int, mask_b: int) -> int:
        """Return dim3-bit row `r` such that `<r, mask_c> == triple_parity(a, b, c)`."""
        res = 0
        ta = int(mask_a)
        while ta:
            ba = ta & -ta
            row_a = self.pair_dual[ba.bit_length() - 1]
            tb = int(mask_b)
            while tb:
                bb = tb & -tb
                res ^= row_a[bb.bit_length() - 1]
                tb ^= bb
            ta ^= ba
        return res

    def triple_parity(self, mask_a: int, mask_b: int, mask_c: int) -> int:
        return popcount(self.pair_constraint_row(mask_a, mask_b) & mask_c) & 1

    def c3_m9(self, mask: int) -> int:
        """Return (|vec(mask)| / 4) mod 2 for m == 9."""
        if self.m != 9:
            raise ValueError("c3_m9 is defined only for m == 9")
        parity = 0
        cur = int(mask)
        while cur:
            b = cur & -cur
            i = b.bit_length() - 1
            for j, k_idx in self._c3_by_i[i]:
                if ((mask >> j) & 1) and ((mask >> k_idx) & 1):
                    parity ^= 1
            cur ^= b
        return parity

    def wedge_lambda6_m8(self, mask_a: int, mask_b: int) -> int:
        """Return 28-bit Lambda^6(F_2^8) wedge f_a ^ f_b for m == 8."""
        res = 0
        ta = int(mask_a)
        while ta:
            ba = ta & -ta
            row_a = self.w33_6[ba.bit_length() - 1]
            tb = int(mask_b)
            while tb:
                bb = tb & -tb
                res ^= row_a[bb.bit_length() - 1]
                tb ^= bb
            ta ^= ba
        return res

    def gamma2_m8(self, mask: int) -> int:
        """Return f^[2] in Lambda^6(F_2^8) for m == 8."""
        res = 0
        bits: List[int] = []
        cur = int(mask)
        while cur:
            b = cur & -cur
            bits.append(b.bit_length() - 1)
            cur ^= b
        for ia in range(len(bits)):
            row = self.w33_6[bits[ia]]
            for ib in range(ia + 1, len(bits)):
                res ^= row[bits[ib]]
        return res

    def solve_nonuniform_powers_m8(self, g1_masks: Sequence[int]) -> Optional[Tuple[int, ...]]:
        """Solve non-uniform powers w_j in {1,3,5,7} for m=8 RM(2,8) via a in Lambda^3 + b in F_2^256."""
        if self.m != 8:
            raise ValueError("m8 power solver requires m == 8")
        # 1. All pairwise wedges f_i ^ f_j must vanish in Lambda^6(F_2^8) (28-bit)
        for a_idx in range(len(g1_masks)):
            for b_idx in range(a_idx + 1, len(g1_masks)):
                if self.wedge_lambda6_m8(g1_masks[a_idx], g1_masks[b_idx]) != 0:
                    return None
        g1_vecs = [self.mask_to_vec(mk) for mk in g1_masks]
        res = solve_cz_free_powers(g1_vecs, self.rm2_vecs, self.n)
        return res[0] if res is not None else None

    def verify_embedding_anf(
        self,
        g1_masks: Sequence[int],
        spec: TargetSpec,
        powers: Optional[Sequence[int]] = None,
    ) -> Tuple[bool, str]:
        """Independent 2^m-bit ANF & mod-8 coset check against canonical TargetSpec."""
        k = len(g1_masks)
        if k != spec.width:
            return False, f"width mismatch {k} != {spec.width}"
        g1_vecs = [self.mask_to_vec(mk) for mk in g1_masks]
        if gf2_rank(self.rm2_vecs + g1_vecs) != len(self.rm2_vecs) + k:
            return False, "G1 is not linearly independent modulo RM(2,m)"
        w = tuple(1 for _ in range(self.n)) if powers is None else tuple(powers)
        if len(w) != self.n or any((x & 1) == 0 for x in w):
            return False, "invalid odd powers"

        # Check check rows mod 8 and pairwise mod 4
        all_rows = self.rm2_vecs + g1_vecs
        for a_idx, ra in enumerate(self.rm2_vecs):
            s = sum(w[j] for j in range(self.n) if (ra >> j) & 1) & 7
            if s != 0:
                return False, f"check row {a_idx} sum={s} != 0 mod 8"
        for i in range(k):
            s = sum(w[j] for j in range(self.n) if (g1_vecs[i] >> j) & 1) & 7
            if s != 0:
                return False, f"logical row {i} sum={s} != 0 mod 8"
        for i in range(len(all_rows)):
            for j in range(i + 1, len(all_rows)):
                ov = all_rows[i] & all_rows[j]
                s = sum(w[q] for q in range(self.n) if (ov >> q) & 1) & 3
                if s != 0:
                    return False, f"pair ({i},{j}) overlap sum={s} != 0 mod 4"

        # Triple overlaps of G1 with checks (must be even) and among G1 (must match spec.triples)
        for i in range(k):
            for j in range(i + 1, k):
                ov = g1_vecs[i] & g1_vecs[j]
                for c_row in self.rm2_vecs:
                    if popcount(ov & c_row) & 1:
                        return False, "logical-logical-check triple has odd overlap"
        for i in range(k):
            for c_row in self.rm2_vecs:
                ov = g1_vecs[i] & c_row
                for c2 in self.rm2_vecs:
                    if popcount(ov & c2) & 1:
                        return False, "logical-check-check triple has odd overlap"

        want = {tuple(sorted(t)) for t in spec.triples}
        got: Set[Tuple[int, int, int]] = set()
        for a, b, c in combinations(range(k), 3):
            if popcount(g1_vecs[a] & g1_vecs[b] & g1_vecs[c]) & 1:
                got.add((a, b, c))
        if got != want:
            return False, f"hypergraph mismatch: got {len(got)} triples, want {len(want)} (symdiff={len(got ^ want)})"
        return True, "ok"

    def plucker_diagnostics(self, g1_masks: Sequence[int]) -> Dict[str, int]:
        """Compute rank(H_8 cap C^perp) and Plucker clique count for m=9 (or m=8)."""
        g1_vecs = [self.mask_to_vec(mk) for mk in g1_masks]
        r = len(self.rm2_vecs)
        k = len(g1_vecs)
        full = self.rm2_vecs + g1_vecs
        cols = [sum(((row >> x) & 1) << i for i, row in enumerate(full)) for x in range(self.n)]
        chk_mask = (1 << r) - 1
        h8_basis: List[int] = []
        pivs: Dict[int, int] = {}
        h8_count = 0
        for pivots in combinations(range(self.m), 3):
            choices = [
                [v for v in range(1 << p, self.n, 2 << p) if all(q == p or not (v & (1 << q)) for q in pivots)]
                for p in pivots
            ]
            for u, v, w in combinations_or_prod(choices):
                syn = (
                    cols[0] ^ cols[u] ^ cols[v] ^ cols[u ^ v]
                    ^ cols[w] ^ cols[u ^ w] ^ cols[v ^ w] ^ cols[u ^ v ^ w]
                )
                if syn == 0:
                    h8_count += 1
                    pts = (0, u, v, u ^ v, w, u ^ w, v ^ w, u ^ v ^ w)
                    vec = 0
                    for pt in pts:
                        vec |= 1 << pt
                    cur = vec
                    while cur:
                        lsb = (cur & -cur).bit_length() - 1
                        if lsb in pivs:
                            cur ^= pivs[lsb]
                        else:
                            pivs[lsb] = cur
                            h8_basis.append(vec)
                            break
        c_perp_dim = self.n - r - k
        return {
            "c_perp_dim": c_perp_dim,
            "h8_rank": len(h8_basis),
            "obstruction_dim": c_perp_dim - len(h8_basis),
            "h8_through_0": h8_count,
        }


def combinations_or_prod(choices: Sequence[Sequence[int]]) -> Iterable[Tuple[int, int, int]]:
    for u in choices[0]:
        for v in choices[1]:
            for w in choices[2]:
                yield u, v, w


def _build_adj(spec: TargetSpec) -> Tuple[List[Set[Tuple[int, int]]], List[Dict[int, Set[int]]]]:
    """For wire i, pairs (a, b) with a < b < i forming a hyperedge, plus partial-edge neighbors."""
    k = spec.width
    earlier_pairs: List[Set[Tuple[int, int]]] = [set() for _ in range(k)]
    for a, b, c in spec.triples:
        s = sorted((a, b, c))
        earlier_pairs[s[2]].add((s[0], s[1]))
    # Also map pair -> third wires
    adj_pair: List[Dict[int, Set[int]]] = [{} for _ in range(k)]
    for a, b, c in spec.triples:
        for x, y, z in ((a, b, c), (a, c, b), (b, c, a)):
            adj_pair[x].setdefault(y, set()).add(z)
    return earlier_pairs, adj_pair


def pack_target_m9(
    eng: RMExteriorEngine,
    spec: TargetSpec,
    *,
    mode: str = "auto",
    restarts: int = 32,
    seed: int = 42,
    node_budget: int = 12000,
) -> Optional[Tuple[List[int], Dict[str, Any]]]:
    """Pack `spec` into Lambda^3(F_2^9) with w_j=1 (`monomial`, `abc`, `general`, or `auto`).

    Returns `(g1_masks, info)` or `None`.
    """
    if eng.m != 9:
        raise ValueError("pack_target_m9 requires m == 9")
    k = spec.width
    if k > 84:
        return None
    rng = random.Random(seed)
    earlier_pairs, _ = _build_adj(spec)

    if mode == "auto":
        # Check if any pair of triples shares two wires (impossible for pure monomials)
        pair_counts: Dict[Tuple[int, int], int] = {}
        for a, b, c in spec.triples:
            for p in ((a, b), (a, c), (b, c)):
                pair_counts[p] = pair_counts.get(p, 0) + 1
        has_shared_pair = any(v >= 2 for v in pair_counts.values())
        modes = ("abc", "general") if has_shared_pair else ("monomial", "abc", "general")
    else:
        modes = (mode,)

    # First check exact graded-partition algebraic constructions (0.001s)
    if "monomial" in modes:
        part_res = _try_graded_partition_monomial(eng, spec)
        if part_res is not None:
            ok, _ = eng.verify_embedding_anf(part_res, spec)
            if ok:
                return part_res, {"mode": "monomial_partition", "restart": 0, "m": 9}
        sf = _try_sunflower_bipartite_monomial(eng, spec)
        if sf is not None:
            ok, _ = eng.verify_embedding_anf(sf, spec)
            if ok:
                return sf, {"mode": "monomial_sunflower", "restart": 0, "m": 9}

    deg = [0] * k
    adj_w: List[Set[int]] = [set() for _ in range(k)]
    for a, b, c in spec.triples:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
        adj_w[a].update((b, c))
        adj_w[b].update((a, c))
        adj_w[c].update((a, b))
    # Keep connected components contiguous while ordering wires by descending degree inside each component
    seen_w = [False] * k
    comps_w: List[List[int]] = []
    for u0 in sorted(range(k), key=lambda i: (-deg[i], i)):
        if not seen_w[u0]:
            comp_u: List[int] = []
            q = [u0]
            seen_w[u0] = True
            while q:
                cur_u = q.pop()
                comp_u.append(cur_u)
                for nxt in adj_w[cur_u]:
                    if not seen_w[nxt]:
                        seen_w[nxt] = True
                        q.append(nxt)
            comp_u.sort(key=lambda i: (-deg[i], i))
            comps_w.append(comp_u)
    order = [w for comp_u in comps_w for w in comp_u]
    pos_of = [0] * k
    for idx_o, w in enumerate(order):
        pos_of[w] = idx_o

    # Precompute ordered earlier pairs in `order`
    ord_pairs: List[Set[Tuple[int, int]]] = [set() for _ in range(k)]
    for a, b, c in spec.triples:
        pts = sorted((pos_of[a], pos_of[b], pos_of[c]))
        ord_pairs[pts[2]].add((pts[0], pts[1]))

    for cur_mode in modes:
        if cur_mode == "monomial":
            ils_res = _try_h84_ils_pack(eng, spec, rng, restarts=min(16, max(4, restarts // 4)), iters=max(300, node_budget // 8))
            if ils_res is not None:
                ok, _ = eng.verify_embedding_anf(ils_res, spec)
                if ok:
                    return ils_res, {"mode": "monomial_ils", "restart": 0, "m": 9}
        elif cur_mode == "abc":
            ab_res = _try_ab_bilinear_pack(eng, spec, rng, restarts=max(48, restarts))
            if ab_res is not None:
                ok, _ = eng.verify_embedding_anf(ab_res, spec)
                if ok:
                    return ab_res, {"mode": "ab_bilinear", "restart": 0, "m": 9}
        for r_idx in range(restarts):
            if cur_mode == "monomial":
                res = _try_monomial_pack(eng, k, ord_pairs, order, rng, node_budget=node_budget)
            elif cur_mode == "abc":
                res = _try_abc_pack(eng, k, ord_pairs, order, rng, r_idx)
            else:
                res = _try_general_pack(eng, k, ord_pairs, order, rng)
            if res is not None:
                # Reorder back to original 0..k-1 wire indexing
                out_masks = [0] * k
                for o_idx, w_idx in enumerate(order):
                    out_masks[w_idx] = res[o_idx]
                ok, msg = eng.verify_embedding_anf(out_masks, spec)
                if ok:
                    return out_masks, {"mode": cur_mode, "restart": r_idx, "m": 9}
    return None


def _try_sunflower_bipartite_monomial(eng: RMExteriorEngine, spec: TargetSpec) -> Optional[List[int]]:
    """Fast exact {0..3} | {4..8} intersecting-monomial packer for PP_aXb (a<=4, b<=10)."""
    triples = spec.triples
    if not triples:
        return None
    left_set: Set[int] = set()
    right_set: Set[int] = set()
    mid_map: Dict[Tuple[int, int], int] = {}
    for a, b, c in triples:
        # Check consistent orientation (u in L, v in R, w unique output)
        left_set.add(a)
        right_set.add(b)
        key = (a, b)
        if key in mid_map or c in left_set or c in right_set:
            return None
        mid_map[key] = c
    if left_set & right_set:
        return None
    l_list = sorted(left_set)
    r_list = sorted(right_set)
    if len(l_list) > 4 or len(r_list) > 10 or len(l_list) + len(r_list) + len(mid_map) != spec.width:
        return None
    a_mons = list(combinations(range(4), 3))[: len(l_list)]
    b_mons = list(combinations(range(4, 9), 3))[: len(r_list)]
    all9 = set(range(9))
    placed = [0] * spec.width
    for idx_l, wl in enumerate(l_list):
        placed[wl] = 1 << eng.mon_idx[a_mons[idx_l]]
    for idx_r, wr in enumerate(r_list):
        placed[wr] = 1 << eng.mon_idx[b_mons[idx_r]]
    for idx_l, wl in enumerate(l_list):
        for idx_r, wr in enumerate(r_list):
            wo = mid_map.get((wl, wr))
            if wo is None:
                continue
            comp = tuple(sorted(all9 - set(a_mons[idx_l]) - set(b_mons[idx_r])))
            placed[wo] = 1 << eng.mon_idx[comp]
    return placed


def _try_monomial_pack(
    eng: RMExteriorEngine,
    k: int,
    ord_pairs: Sequence[Set[Tuple[int, int]]],
    order: Sequence[int],
    rng: random.Random,
    *,
    node_budget: int = 12000,
) -> Optional[List[int]]:
    """Fast 84-bit induced-subhypergraph H_84 monomial packer with forward check."""
    # Precompute pair_third[u][v] in {-1, 0..83}
    pair_third = [[-1] * 84 for _ in range(84)]
    for u in range(84):
        row = eng.pair_dual[u]
        for v in range(u + 1, 84):
            d = row[v]
            if d:
                idx = d.bit_length() - 1
                pair_third[u][v] = idx
                pair_third[v][u] = idx

    # For each step, earlier wires `i < step` that form a triple with `step` and some `fut > step`
    fut_partners: List[List[int]] = [[] for _ in range(k)]
    for fut in range(k):
        for i, s in ord_pairs[fut]:
            fut_partners[s].append(i)

    placed: List[int] = []
    budget = [node_budget]

    def _dfs_step(step: int, used_m: int) -> bool:
        if step == k:
            return True
        if budget[0] <= 0:
            return False
        budget[0] -= 1
        req_edges = ord_pairs[step]
        forced = -1
        forb_m = used_m
        for i in range(step):
            row_i = pair_third[placed[i]]
            for j in range(i + 1, step):
                t = row_i[placed[j]]
                want = (i, j) in req_edges
                if t < 0:
                    if want:
                        return False
                    continue
                if want:
                    if (used_m >> t) & 1:
                        return False
                    if forced == -1:
                        forced = t
                    elif forced != t:
                        return False
                else:
                    forb_m |= 1 << t
        if forced != -1:
            if (forb_m >> forced) & 1:
                return False
            cands = [forced]
        else:
            cands = [m_idx for m_idx in range(84) if not ((forb_m >> m_idx) & 1)]
            rng.shuffle(cands)
        partners = fut_partners[step]
        tried = 0
        for m_idx in cands:
            ok_fwd = True
            for p_step in partners:
                t = pair_third[placed[p_step]][m_idx]
                if t < 0 or ((used_m >> t) & 1) or t == m_idx:
                    ok_fwd = False
                    break
            if not ok_fwd:
                continue
            placed.append(m_idx)
            if _dfs_step(step + 1, used_m | (1 << m_idx)):
                return True
            placed.pop()
            tried += 1
            if tried >= 20:
                break
        return False

    return [1 << m_idx for m_idx in placed] if _dfs_step(0, 0) else None


def _find_hypergraph_3coloring(
    k: int, ord_pairs: Sequence[Set[Tuple[int, int]]], rng: random.Random
) -> Optional[List[int]]:
    """Find a valid 3-coloring of the primal interaction graph (every triple has colors {0,1,2})."""
    adj: List[Set[int]] = [set() for _ in range(k)]
    for step in range(k):
        for i, j in ord_pairs[step]:
            adj[i].add(j)
            adj[j].add(i)
            adj[i].add(step)
            adj[step].add(i)
            adj[j].add(step)
            adj[step].add(j)
    # Order nodes by descending degree for fast backtracking
    nodes = sorted(range(k), key=lambda u: (-len(adj[u]), u))
    colors = [-1] * k
    budget = [20000]

    def bt(idx: int) -> bool:
        if idx == k:
            return True
        if budget[0] <= 0:
            return False
        budget[0] -= 1
        u = nodes[idx]
        used_c = {colors[v] for v in adj[u] if colors[v] != -1}
        avail = [c for c in (0, 1, 2) if c not in used_c]
        if not avail:
            return False
        if len(avail) > 1:
            rng.shuffle(avail)
        for c in avail:
            colors[u] = c
            if bt(idx + 1):
                return True
            colors[u] = -1
        return False

    return colors if bt(0) else None


def _try_abc_pack(
    eng: RMExteriorEngine,
    k: int,
    ord_pairs: Sequence[Set[Tuple[int, int]]],
    order: Sequence[int],
    rng: random.Random,
    restart_idx: int,
) -> Optional[List[int]]:
    """Component-aware 3-partite (A, B, C) packing with annihilator-subspace solving."""
    parts = [eng.abc_A, eng.abc_B, eng.abc_C]
    tset: Set[Tuple[int, int, int]] = set()
    adj: List[Set[int]] = [set() for _ in range(k)]
    for step in range(k):
        for i, j in ord_pairs[step]:
            t = tuple(sorted((i, j, step)))
            tset.add(t)  # type: ignore[arg-type]
            a, b, c = t
            adj[a].update((b, c))
            adj[b].update((a, c))
            adj[c].update((a, b))
    seen = [False] * k
    comps: List[List[int]] = []
    for i in range(k):
        if not seen[i]:
            comp: List[int] = []
            q = [i]
            seen[i] = True
            while q:
                u = q.pop()
                comp.append(u)
                for v in adj[u]:
                    if not seen[v]:
                        seen[v] = True
                        q.append(v)
            comps.append(sorted(comp))

    if len(comps) <= 1:
        wire_part = _find_hypergraph_3coloring(k, ord_pairs, rng)
        if wire_part is None:
            return None
        counts = [sum(1 for c in wire_part if c == p) for p in (0, 1, 2)]
        max_col = max(range(3), key=lambda c: counts[c])
        other_cols = [c for c in (0, 1, 2) if c != max_col]
        if restart_idx % 2 == 1:
            other_cols.reverse()
        remap = {max_col: 1, other_cols[0]: 0, other_cols[1]: 2}
        wire_part = [remap[c] for c in wire_part]
        a_wires = [w for w in range(k) if wire_part[w] == 0]
        b_wires = [w for w in range(k) if wire_part[w] == 1]
        c_wires = [w for w in range(k) if wire_part[w] == 2]
        return _try_abc_batch_b(eng, k, a_wires, b_wires, c_wires, tset, parts, rng, restart_idx)

    # Sequential per-component annihilator solving for disconnected copies
    placed = [0] * k
    a_done: List[int] = []
    b_done: List[int] = []
    c_done: List[int] = []
    a_w: List[int] = []
    c_w: List[int] = []
    for comp in comps:
        cmap = {u: idx for idx, u in enumerate(comp)}
        op: List[Set[Tuple[int, int]]] = [set() for _ in comp]
        for a, b, c in tset:
            if a in cmap:
                pts = sorted((cmap[a], cmap[b], cmap[c]))
                op[pts[2]].add((pts[0], pts[1]))
        col = _find_hypergraph_3coloring(len(comp), op, rng)
        if col is None:
            return None
        cnts = [sum(1 for x in col if x == p) for p in (0, 1, 2)]
        mc = max(range(3), key=lambda p: cnts[p])
        oc = [p for p in (0, 1, 2) if p != mc]
        if restart_idx % 2 == 1:
            oc.reverse()
        remap = {mc: 1, oc[0]: 0, oc[1]: 2}
        la = [comp[idx] for idx, x in enumerate(col) if remap[x] == 0]
        lb = [comp[idx] for idx, x in enumerate(col) if remap[x] == 1]
        lc = [comp[idx] for idx, x in enumerate(col) if remap[x] == 2]
        for w in la:
            eqs: List[Tuple[int, int]] = []
            for vb in b_done:
                for vc in c_done:
                    r84 = eng.pair_constraint_row(vb, vc)
                    ra = sum((1 << idx) for idx, col84 in enumerate(parts[0]) if (r84 >> col84) & 1)
                    if ra:
                        eqs.append((ra, 0))
            sol0, nvs = _gf2_solve_with_nullspace(eqs, len(parts[0]))
            if sol0 is None:
                return None
            cand = None
            for _ in range(32):
                val = sol0
                for nv in nvs:
                    if rng.randrange(4) == 0:
                        val ^= nv
                v84 = sum((1 << parts[0][idx]) for idx in range(len(parts[0])) if (val >> idx) & 1)
                if v84 and gf2_rank(a_done + [v84]) == len(a_done) + 1:
                    cand = v84
                    break
            if cand is None:
                return None
            placed[w] = cand
            a_done.append(cand)
            a_w.append(w)
        for w in lc:
            eqs = []
            for va in a_done:
                for vb in b_done:
                    r84 = eng.pair_constraint_row(va, vb)
                    rc = sum((1 << idx) for idx, col84 in enumerate(parts[2]) if (r84 >> col84) & 1)
                    if rc:
                        eqs.append((rc, 0))
            sol0, nvs = _gf2_solve_with_nullspace(eqs, len(parts[2]))
            if sol0 is None:
                return None
            cand = None
            for _ in range(32):
                val = sol0
                for nv in nvs:
                    if rng.randrange(4) == 0:
                        val ^= nv
                v84 = sum((1 << parts[2][idx]) for idx in range(len(parts[2])) if (val >> idx) & 1)
                if v84 and gf2_rank(c_done + [v84]) == len(c_done) + 1:
                    cand = v84
                    break
            if cand is None:
                return None
            placed[w] = cand
            c_done.append(cand)
            c_w.append(w)
        pair_rows: List[Tuple[int, int, int]] = []
        for wa in a_w:
            for wc in c_w:
                r84 = eng.pair_constraint_row(placed[wa], placed[wc])
                rb = sum((1 << idx) for idx, col84 in enumerate(parts[1]) if (r84 >> col84) & 1)
                pair_rows.append((wa, wc, rb))
        for w in lb:
            eqs = []
            for wa, wc, rb in pair_rows:
                want = 1 if tuple(sorted((wa, w, wc))) in tset else 0
                if rb == 0:
                    if want:
                        return None
                    continue
                eqs.append((rb, want))
            sol0, nvs = _gf2_solve_with_nullspace(eqs, len(parts[1]))
            if sol0 is None:
                return None
            cand = None
            for _ in range(32):
                val = sol0
                for nv in nvs:
                    if rng.getrandbits(1):
                        val ^= nv
                v84 = sum((1 << parts[1][idx]) for idx in range(len(parts[1])) if (val >> idx) & 1)
                if v84 and gf2_rank(b_done + [v84]) == len(b_done) + 1:
                    cand = v84
                    break
            if cand is None:
                return None
            placed[w] = cand
            b_done.append(cand)
    return placed


def _try_abc_batch_b(
    eng: RMExteriorEngine,
    k: int,
    a_wires: Sequence[int],
    b_wires: Sequence[int],
    c_wires: Sequence[int],
    triples_ord: Set[Tuple[int, int, int]],
    parts: Sequence[Sequence[int]],
    rng: random.Random,
    restart_idx: int,
) -> Optional[List[int]]:
    """Zero-float sparse-(A, C) sampling + batch GF(2) solve for B."""
    for attempt in range(24):
        a_vecs: List[int] = []
        for idx_a in range(len(a_wires)):
            for _ in range(32):
                n_bits = 1 if (attempt < 4 and rng.randrange(4) != 0) else (1 + rng.randrange(3))
                v84 = 0
                for _b in range(n_bits):
                    v84 ^= 1 << parts[0][rng.randrange(len(parts[0]))]
                if v84 and gf2_rank(a_vecs + [v84]) == len(a_vecs) + 1:
                    a_vecs.append(v84)
                    break
            else:
                a_vecs = []
                break
        if len(a_vecs) != len(a_wires):
            continue

        c_vecs: List[int] = []
        for idx_c in range(len(c_wires)):
            for _ in range(32):
                n_bits = 1 if (attempt < 4 and rng.randrange(4) != 0) else (1 + rng.randrange(3))
                v84 = 0
                for _b in range(n_bits):
                    v84 ^= 1 << parts[2][rng.randrange(len(parts[2]))]
                if v84 and gf2_rank(c_vecs + [v84]) == len(c_vecs) + 1:
                    c_vecs.append(v84)
                    break
            else:
                c_vecs = []
                break
        if len(c_vecs) != len(c_wires):
            continue

        # Precompute (a_idx, c_idx) -> 35-bit dual row in part B
        pair_rows_b: List[Tuple[int, int, int]] = []
        b_cols = parts[1]
        for ia, va in enumerate(a_vecs):
            for ic, vc in enumerate(c_vecs):
                r84 = eng.pair_constraint_row(va, vc)
                rb = 0
                for b_idx, col84 in enumerate(b_cols):
                    if (r84 >> col84) & 1:
                        rb |= 1 << b_idx
                pair_rows_b.append((a_wires[ia], c_wires[ic], rb))

        b_vecs: List[int] = []
        ok_b = True
        for bw in b_wires:
            eqs: List[Tuple[int, int]] = []
            for aw, cw, rb in pair_rows_b:
                want = 1 if tuple(sorted((aw, bw, cw))) in triples_ord else 0
                if rb == 0:
                    if want:
                        ok_b = False
                        break
                    continue
                eqs.append((rb, want))
            if not ok_b:
                break
            sol0, null_vecs = _gf2_solve_with_nullspace(eqs, len(b_cols))
            if sol0 is None:
                ok_b = False
                break
            found_b = None
            for _ in range(16):
                cand_b = sol0
                for nv in null_vecs:
                    if rng.randrange(2):
                        cand_b ^= nv
                if cand_b == 0:
                    continue
                v84 = 0
                for b_idx, col84 in enumerate(b_cols):
                    if (cand_b >> b_idx) & 1:
                        v84 |= 1 << col84
                if gf2_rank(b_vecs + [v84]) == len(b_vecs) + 1:
                    found_b = v84
                    break
            if found_b is None:
                ok_b = False
                break
            b_vecs.append(found_b)
        if ok_b:
            placed = [0] * k
            for w_idx, val in zip(a_wires, a_vecs):
                placed[w_idx] = val
            for w_idx, val in zip(b_wires, b_vecs):
                placed[w_idx] = val
            for w_idx, val in zip(c_wires, c_vecs):
                placed[w_idx] = val
            return placed
    return None


def _try_general_pack(
    eng: RMExteriorEngine,
    k: int,
    ord_pairs: Sequence[Set[Tuple[int, int]]],
    order: Sequence[int],
    rng: random.Random,
) -> Optional[List[int]]:
    """Sequential GF(2) solve over full 84-dim Lambda^3(F_2^9) with c_3 isotropy checks."""
    placed: List[int] = []
    for step in range(k):
        eqs: List[Tuple[int, int]] = []
        req = ord_pairs[step]
        for i in range(step):
            for j in range(i + 1, step):
                row84 = eng.pair_constraint_row(placed[i], placed[j])
                want = 1 if (i, j) in req else 0
                if row84 == 0:
                    if want:
                        return None
                    continue
                eqs.append((row84, want))
        sol0, null_vecs = _gf2_solve_with_nullspace(eqs, 84)
        if sol0 is None:
            return None
        found = None
        for _ in range(64):
            cand = sol0
            for nv in null_vecs:
                if rng.getrandbits(1):
                    cand ^= nv
            if cand == 0 or gf2_rank(placed + [cand]) != len(placed) + 1:
                continue
            if eng.c3_m9(cand) != 0:
                continue
            if any(eng.c3_m9(p_vec ^ cand) != 0 for p_vec in placed):
                continue
            found = cand
            break
        if found is None:
            return None
        placed.append(found)
    return placed


def _gf2_solve_with_nullspace(
    eqs: Sequence[Tuple[int, int]], n_vars: int
) -> Tuple[Optional[int], List[int]]:
    """Return `(particular_sol_mask, nullspace_basis_masks)` over `n_vars` bits."""
    pivs: Dict[int, Tuple[int, int]] = {}
    for row, rhs in eqs:
        x = int(row)
        r = int(rhs) & 1
        while x:
            p = x.bit_length() - 1
            if p in pivs:
                px, pr = pivs[p]
                x ^= px
                r ^= pr
            else:
                pivs[p] = (x, r)
                break
        else:
            if r:
                return None, []
    # Back-substitute pivots into RREF
    piv_cols = sorted(pivs.keys(), reverse=True)
    for i, p in enumerate(piv_cols):
        for q in piv_cols[:i]:
            qx, qr = pivs[q]
            if (qx >> p) & 1:
                px, pr = pivs[p]
                pivs[q] = (qx ^ px, qr ^ pr)
    sol = 0
    for p, (px, pr) in pivs.items():
        if pr:
            sol |= 1 << p
    free_cols = [c for c in range(n_vars) if c not in pivs]
    null_vecs = [
        (1 << fc) | sum((1 << p) for p, (px, _) in pivs.items() if (px >> fc) & 1)
        for fc in free_cols
    ]
    return sol, null_vecs


def _check_a_exists_m8(eng: RMExteriorEngine, masks: Sequence[int]) -> bool:
    """Fast 56-var check whether there exists `a` in Lambda^3(F_2^8) with `a ^ f_i == gamma2(f_i)`."""
    eqs: List[Tuple[int, int]] = []
    for f in masks:
        g2 = eng.gamma2_m8(f)
        cols = [0] * 28
        for b in range(56):
            img = eng.wedge_lambda6_m8(1 << b, f)
            while img:
                pb = img & -img
                cols[pb.bit_length() - 1] |= 1 << b
                img ^= pb
        for r_i in range(28):
            row_c = cols[r_i]
            want = (g2 >> r_i) & 1
            if row_c == 0:
                if want:
                    return False
                continue
            eqs.append((row_c, want))
    sol_a, _ = _gf2_solve_with_nullspace(eqs, 56)
    return sol_a is not None


def pack_target_m8_nonuniform(
    eng: RMExteriorEngine,
    spec: TargetSpec,
    *,
    restarts: int = 32,
    seed: int = 42,
) -> Optional[Tuple[List[int], Tuple[int, ...], Dict[str, Any]]]:
    """Pack `spec` into Lambda^3(F_2^8) with non-uniform w_j in {1,3,5,7} on RM(2,8)."""
    if eng.m != 8:
        raise ValueError("pack_target_m8_nonuniform requires m == 8")
    k = spec.width
    if k > 56:
        return None
    rng = random.Random(seed)
    deg = [0] * k
    for a, b, c in spec.triples:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    order = sorted(range(k), key=lambda i: (-deg[i], i))
    pos_of = [0] * k
    for idx_o, w in enumerate(order):
        pos_of[w] = idx_o
    ord_pairs: List[Set[Tuple[int, int]]] = [set() for _ in range(k)]
    for a, b, c in spec.triples:
        pts = sorted((pos_of[a], pos_of[b], pos_of[c]))
        ord_pairs[pts[2]].add((pts[0], pts[1]))

    for r_idx in range(restarts):
        placed: List[int] = []
        ok_place = True
        for step in range(k):
            eqs: List[Tuple[int, int]] = []
            # 1. Wedge f_i ^ f_step == 0 in Lambda^6(F_2^8) (28 linear equations per i < step)
            for prev in placed:
                cols_p = [0] * 28
                for b_idx in range(56):
                    img = eng.wedge_lambda6_m8(1 << b_idx, prev)
                    while img:
                        pb = img & -img
                        cols_p[pb.bit_length() - 1] |= 1 << b_idx
                        img ^= pb
                for row_c in cols_p:
                    if row_c:
                        eqs.append((row_c, 0))
            # 2. Triple parity constraints with all pairs (i, j) < step
            req = ord_pairs[step]
            for i in range(step):
                for j in range(i + 1, step):
                    row56 = eng.pair_constraint_row(placed[i], placed[j])
                    want = 1 if (i, j) in req else 0
                    if row56 == 0:
                        if want:
                            ok_place = False
                            break
                        continue
                    eqs.append((row56, want))
                if not ok_place:
                    break
            if not ok_place:
                break
            sol0, null_vecs = _gf2_solve_with_nullspace(eqs, 56)
            if sol0 is None:
                ok_place = False
                break
            found = None
            for att in range(64):
                cand = sol0
                for nv in null_vecs:
                    if att < 16:
                        if rng.getrandbits(1):
                            cand ^= nv
                    elif att < 40:
                        if rng.randrange(4) == 0:
                            cand ^= nv
                    elif rng.randrange(8) == 0:
                        cand ^= nv
                if cand != 0 and gf2_rank(placed + [cand]) == len(placed) + 1:
                    if _check_a_exists_m8(eng, placed + [cand]):
                        found = cand
                        break
            if found is None:
                ok_place = False
                break
            placed.append(found)
        if not ok_place:
            continue
        out_masks = [0] * k
        for o_idx, w_idx in enumerate(order):
            out_masks[w_idx] = placed[o_idx]
        powers = eng.solve_nonuniform_powers_m8(out_masks)
        if powers is None:
            continue
        ok_anf, _ = eng.verify_embedding_anf(out_masks, spec, powers=powers)
        if ok_anf:
            return out_masks, powers, {"mode": "m8_nonuniform", "restart": r_idx, "m": 8}
    return None


def _try_graded_partition_monomial(eng: RMExteriorEngine, spec: TargetSpec) -> Optional[List[int]]:
    """Exact graded-partition constructions in Lambda^3(F_2^9) for (3,3,3) and (2,3,4)."""
    name = spec.name
    if name in ("MM_3X3X3", "2xMM_3X3X3"):
        copies = 1 if name == "MM_3X3X3" else 2
        X = (0, 1, 2)
        Y = (3, 4, 5)
        Z = (6, 7, 8)
        masks: List[int] = []
        for c in range(copies):
            px, py = (X, Y) if c == 0 else (Y, X)
            for i in range(3):
                for k in range(3):
                    t = tuple(sorted((px[(i + 1) % 3], px[(i + 2) % 3], py[k])))
                    masks.append(1 << eng.mon_idx[t])
            for k in range(3):
                for j in range(3):
                    t = tuple(sorted((py[(k + 1) % 3], py[(k + 2) % 3], Z[j])))
                    masks.append(1 << eng.mon_idx[t])
            for i in range(3):
                for j in range(3):
                    t = tuple(sorted((px[i], Z[(j + 1) % 3], Z[(j + 2) % 3])))
                    masks.append(1 << eng.mon_idx[t])
        return masks

    if name == "6xCCZ_3STAR":
        X = (0, 1, 2)
        Y = (3, 4, 5)
        Z = (6, 7, 8)
        masks = []
        for c in range(2):
            px, py = (X, Y) if c == 0 else (Y, X)
            for r in range(3):
                center = tuple(sorted((px[(r + 1) % 3], px[(r + 2) % 3], py[r])))
                masks.append(1 << eng.mon_idx[center])
                for j in range(3):
                    b_t = tuple(sorted((py[(r + 1) % 3], py[(r + 2) % 3], Z[j])))
                    c_t = tuple(sorted((px[r], Z[(j + 1) % 3], Z[(j + 2) % 3])))
                    masks.append(1 << eng.mon_idx[b_t])
                    masks.append(1 << eng.mon_idx[c_t])
        return masks

    if name in ("MM_2X2X6", "MM_2X3X6"):
        X = (0, 1)
        Y = (2, 3, 4)
        Z = (5, 6, 7, 8)
        z_pairs = list(combinations(Z, 2))
        z_set = set(Z)
        k_lim = 2 if name == "MM_2X2X6" else 3
        masks = []
        for i in range(2):
            for k in range(k_lim):
                y_comp = tuple(y for idx_y, y in enumerate(Y) if idx_y != k)
                masks.append(1 << eng.mon_idx[tuple(sorted((X[i], y_comp[0], y_comp[1])))])
        for k in range(k_lim):
            for zp in z_pairs:
                masks.append(1 << eng.mon_idx[tuple(sorted((Y[k], zp[0], zp[1])))])
        for i in range(2):
            for zp in z_pairs:
                zc = tuple(sorted(z_set - set(zp)))
                masks.append(1 << eng.mon_idx[tuple(sorted((X[1 - i], zc[0], zc[1])))])
        return masks

    return None


def _try_ab_bilinear_pack(
    eng: RMExteriorEngine,
    spec: TargetSpec,
    rng: random.Random,
    *,
    restarts: int = 32,
) -> Optional[List[int]]:
    """(4,5) bilinear-dual algebraic packer: B = U_4 x L^2(W_5) inputs, A = L^2(U_4) x W_5 linear outputs."""
    k = spec.width
    if not spec.triples or len(spec.triples) > 30:
        return None
    # Identify bipartite (L, R) output wires where each triple has two input wires and one degree-1 output wire!
    deg = [0] * k
    for a, b, c in spec.triples:
        deg[a] += 1
        deg[b] += 1
        deg[c] += 1
    out_of_pair: Dict[Tuple[int, int], int] = {}
    out_wires: Set[int] = set()
    for a, b, c in spec.triples:
        cand_out = [w for w in (a, b, c) if deg[w] == 1]
        if len(cand_out) != 1:
            return None
        ow = cand_out[0]
        in_p = tuple(sorted(w for w in (a, b, c) if w != ow))
        if in_p in out_of_pair:  # type: ignore[operator]
            return None
        out_of_pair[in_p] = ow  # type: ignore[index]
        out_wires.add(ow)
    in_wires = [w for w in range(k) if w not in out_wires]
    if len(in_wires) > 40 or len(out_wires) != len(spec.triples) or len(out_wires) > 30:
        return None

    in_pos = {w: idx for idx, w in enumerate(in_wires)}
    req_pairs = [(in_pos[a], in_pos[b]) for a, b in out_of_pair]
    req_set = set(req_pairs)

    U4 = (0, 1, 2, 3)
    W5 = (4, 5, 6, 7, 8)
    w_pairs = list(combinations(W5, 2))
    u_pairs = list(combinations(U4, 2))
    A_mons = [eng.mon_idx[tuple(sorted((u1, u2, w)))] for u1, u2 in u_pairs for w in W5]
    # Decomposable lookup: (u_4bit, w_10bit) -> 84-bit mask in B = U4 x L^2(W5)
    # And b_i ^ b_j in L^2(U4) x L^4(W5) dualized into 30-bit vector over A_mons!
    # Wait: precompute pair_v30 directly from b_i and b_j!
    A_map_bits = [(1 << m) for m in A_mons]

    def make_decomposable(u_bits: int, w_bits: int) -> int:
        mask = 0
        for ui, u in enumerate(U4):
            if (u_bits >> ui) & 1:
                for wi, (w1, w2) in enumerate(w_pairs):
                    if (w_bits >> wi) & 1:
                        mask |= 1 << eng.mon_idx[(u, w1, w2)]
        return mask

    def wedge_to_A30(b1: int, b2: int) -> int:
        acc = eng.pair_constraint_row(b1, b2)
        res = 0
        for ai, am in enumerate(A_mons):
            if (acc >> am) & 1:
                res |= 1 << ai
        return res

    p_in = len(in_wires)
    for _att in range(restarts):
        b_masks = [make_decomposable(rng.randrange(1, 16), rng.randrange(1, 1024)) for _ in range(p_in)]
        if gf2_rank(b_masks) != p_in:
            continue
        unwanted: List[int] = []
        wanted_v: List[int] = []
        ok_vecs = True
        for ia in range(p_in):
            for ib in range(ia + 1, p_in):
                v30 = wedge_to_A30(b_masks[ia], b_masks[ib])
                if (ia, ib) in req_set:
                    wanted_v.append(v30)
                elif v30:
                    cur = v30
                    for bv in unwanted:
                        hb = bv.bit_length() - 1
                        if (cur >> hb) & 1:
                            cur ^= bv
                    if cur:
                        unwanted.append(cur)
                        unwanted.sort(reverse=True)
        # Map req_pairs order to wanted_v
        pair_to_v = {(ia, ib): wedge_to_A30(b_masks[ia], b_masks[ib]) for ia, ib in req_pairs}
        all_b = list(unwanted)
        for pair in req_pairs:
            cur = pair_to_v[pair]
            for bv in all_b:
                hb = bv.bit_length() - 1
                if (cur >> hb) & 1:
                    cur ^= bv
            if cur == 0:
                ok_vecs = False
                break
            all_b.append(cur)
            all_b.sort(reverse=True)
        if not ok_vecs:
            continue
        eqs_unw = [(bv, 0) for bv in unwanted]
        placed = [0] * k
        for wi_idx, w in enumerate(in_wires):
            placed[w] = b_masks[wi_idx]
        ok_solve = True
        for p_idx, pair in enumerate(req_pairs):
            ow = out_of_pair[(in_wires[pair[0]], in_wires[pair[1]]) if in_wires[pair[0]] < in_wires[pair[1]] else (in_wires[pair[1]], in_wires[pair[0]])]
            eqs = eqs_unw + [(pair_to_v[p2], 1 if idx2 == p_idx else 0) for idx2, p2 in enumerate(req_pairs)]
            sol0, _ = _gf2_solve_with_nullspace(eqs, 30)
            if sol0 is None:
                ok_solve = False
                break
            v84 = 0
            for ai, am in enumerate(A_mons):
                if (sol0 >> ai) & 1:
                    v84 |= 1 << am
            placed[ow] = v84
        if ok_solve:
            return placed
    return None


def _try_h84_ils_pack(
    eng: RMExteriorEngine,
    spec: TargetSpec,
    rng: random.Random,
    *,
    restarts: int = 8,
    iters: int = 500,
) -> Optional[List[int]]:
    """84-bitmask ILS ruin-and-recreate multi-copy H_84 packer."""
    # Only activate when spec consists of >= 2 identical disjoint components
    k = spec.width
    if k < 10 or not spec.triples:
        return None
    adj: List[Set[int]] = [set() for _ in range(k)]
    tset = set(tuple(sorted(t)) for t in spec.triples)
    for a, b, c in tset:
        adj[a].update((b, c))
        adj[b].update((a, c))
        adj[c].update((a, b))
    seen = [False] * k
    comps: List[List[int]] = []
    for i in range(k):
        if not seen[i]:
            comp: List[int] = []
            q = [i]
            seen[i] = True
            while q:
                u = q.pop()
                comp.append(u)
                for v in adj[u]:
                    if not seen[v]:
                        seen[v] = True
                        q.append(v)
            comps.append(sorted(comp))
    if len(comps) < 2:
        return None
    uw = len(comps[0])
    if any(len(c) != uw for c in comps):
        return None
    # Check all components have identical canonical edge pattern
    base_map = {w: idx for idx, w in enumerate(comps[0])}
    unit_triples = sorted(tuple(sorted((base_map[a], base_map[b], base_map[c]))) for a, b, c in tset if a in base_map)
    for comp in comps[1:]:
        cm = {w: idx for idx, w in enumerate(comp)}
        ct = sorted(tuple(sorted((cm[a], cm[b], cm[c]))) for a, b, c in tset if a in cm)
        if ct != unit_triples:
            return None

    # Precompute pair_third & v_edges over H_84
    pair_third = [[-1] * 84 for _ in range(84)]
    v_edges: List[List[Tuple[int, int]]] = [[] for _ in range(84)]
    for i in range(84):
        for j in range(i + 1, 84):
            d = eng.pair_dual[i][j]
            if d:
                kv = d.bit_length() - 1
                if kv > j:
                    pair_third[i][j] = pair_third[j][i] = kv
                    pair_third[i][kv] = pair_third[kv][i] = j
                    pair_third[j][kv] = pair_third[kv][j] = i
                    v_edges[i].append((j, kv))
                    v_edges[j].append((i, kv))
                    v_edges[kv].append((i, j))

    deg_u = [0] * uw
    for a, b, c in unit_triples:
        deg_u[a] += 1
        deg_u[b] += 1
        deg_u[c] += 1
    order_u = sorted(range(uw), key=lambda i: (-deg_u[i], i))
    pos_u = {w: i for i, w in enumerate(order_u)}
    ord_pairs_u: List[Set[Tuple[int, int]]] = [set() for _ in range(uw)]
    for a, b, c in unit_triples:
        pts = sorted((pos_u[a], pos_u[b], pos_u[c]))
        ord_pairs_u[pts[2]].add((pts[0], pts[1]))  # type: ignore[arg-type]
    fut_p_u: List[List[int]] = [[] for _ in range(uw)]
    for fut in range(uw):
        for i, s in ord_pairs_u[fut]:
            fut_p_u[s].append(i)

    def compute_forb(used_m: int) -> int:
        forb = used_m
        us = [idx for idx in range(84) if (used_m >> idx) & 1]
        for ia in range(len(us)):
            ra = pair_third[us[ia]]
            for ib in range(ia + 1, len(us)):
                t = ra[us[ib]]
                if t >= 0:
                    forb |= 1 << t
        return forb

    def find_one(used_m: int, forb_m: int, b_lim: int = 300) -> Optional[List[int]]:
        placed_c: List[int] = []
        b = [b_lim]

        def dfs(step: int, loc_u: int) -> Optional[List[int]]:
            if step == uw:
                out = [0] * uw
                for oi, wi in enumerate(order_u):
                    out[wi] = placed_c[oi]
                return out
            if b[0] <= 0:
                return None
            b[0] -= 1
            req = ord_pairs_u[step]
            forced = -1
            forb = forb_m | loc_u
            for i in range(step):
                ri = pair_third[placed_c[i]]
                for j in range(i + 1, step):
                    t = ri[placed_c[j]]
                    want = (i, j) in req
                    if t < 0:
                        if want:
                            return None
                        continue
                    if want:
                        if ((forb_m | loc_u) >> t) & 1:
                            return None
                        if forced == -1:
                            forced = t
                        elif forced != t:
                            return None
                    else:
                        forb |= 1 << t
            for pi in placed_c:
                for ev, ew in v_edges[pi]:
                    if (used_m >> ev) & 1:
                        forb |= 1 << ew
                    if (used_m >> ew) & 1:
                        forb |= 1 << ev
            if forced != -1:
                if (forb >> forced) & 1:
                    return None
                cands = [forced]
            else:
                cands = [m_i for m_i in range(84) if not ((forb >> m_i) & 1)]
                rng.shuffle(cands)
            ps = fut_p_u[step]
            tried = 0
            for m_i in cands:
                ok_f = True
                for p_s in ps:
                    t = pair_third[placed_c[p_s]][m_i]
                    if t < 0 or (((forb_m | loc_u) >> t) & 1) or t == m_i:
                        ok_f = False
                        break
                if not ok_f:
                    continue
                placed_c.append(m_i)
                res_c = dfs(step + 1, loc_u | (1 << m_i))
                if res_c is not None:
                    return res_c
                placed_c.pop()
                tried += 1
                if tried >= 6:
                    break
            return None

        return dfs(0, 0)

    n_target = len(comps)
    for _r in range(restarts):
        cur_copies: List[List[int]] = []
        cur_used = 0
        for _it in range(iters):
            while len(cur_copies) < n_target:
                forb = compute_forb(cur_used)
                if 84 - popcount(forb) < uw:
                    break
                c = find_one(cur_used, forb, b_lim=300)
                if c is None:
                    break
                cur_copies.append(c)
                for m_i in c:
                    cur_used |= 1 << m_i
            if len(cur_copies) == n_target:
                out_masks = [0] * k
                for c_idx, comp in enumerate(comps):
                    for l_idx, w in enumerate(comp):
                        out_masks[w] = 1 << cur_copies[c_idx][l_idx]
                return out_masks
            if not cur_copies or rng.randrange(12) == 0:
                cur_copies = []
                cur_used = 0
            else:
                drop = min(len(cur_copies), 1 if rng.randrange(3) else 2)
                for _d in range(drop):
                    rem = cur_copies.pop(rng.randrange(len(cur_copies)))
                    for m_i in rem:
                        cur_used ^= 1 << m_i
    return None


def make_hetero_bundle_spec(
    name: str,
    components: Sequence[Tuple[TargetSpec, int]],
) -> Tuple[TargetSpec, List[Dict[str, Any]]]:
    """Build a joint `TargetSpec` and ordered slot specs for heterogeneous multi-state RM(2,9) factories.

    `components` is a list of `(base_TargetSpec, count)`.
    Returns `(joint_spec, slot_descriptors)` where each slot descriptor carries exact wire indices.
    """
    triples: List[Tuple[int, int, int]] = []
    hads: List[int] = []
    slots: List[Dict[str, Any]] = []
    off = 0
    for base, cnt in components:
        for _ in range(int(cnt)):
            q_list = list(range(off, off + base.width))
            for a, b, c in base.triples:
                triples.append((off + a, off + b, off + c))
            for h in base.hadamard_indices:
                hads.append(off + h)
            slots.append({
                "state_type": base.name,
                "qubits": q_list,
                "ideal_state": make_ideal_state_json(base),
            })
            off += base.width
    joint = TargetSpec(
        name=name,
        width=off,
        triples=tuple(triples),
        hadamard_indices=tuple(hads),
        reviewed=False,
        ccz_ref=sum(int(cnt) * base.ccz_ref for base, cnt in components),
    )
    return joint, slots
