"""Zero-float extended BCH (eBCH) triorthogonal factory & symmetry-cert builder.

Exploits the GF(2^m) cyclotomic-coset hierarchy inside RM(3, m):
  - Any coset j with binary weight wt_2(j) <= 2 lies in RM(2, m) under the
    canonical point-to-field coordinate map coord_map[i] = alpha^i (coord_map[n-1] = 0).
  - Any coset j with binary weight wt_2(j) <= 3 lies in RM(3, m).
  - Consequently eBCH(256, 25) (J0={0,1,3,5}, r=25, d_Z=8, P_block(1e-3)=2.763e-17),
    eBCH(256, 17) (J0={0,1,3}, r=17, d_Z=6), and eBCH(512, 28) (J0={0,1,3,5}, r=28, d_Z=8)
    admit full RM-style weight-8 3-flat and weight-16 4-flat Pure-Z projection schedules
    AND fast Z_{2^m-1} `regular_summand` symmetry certificates verified by `symmetry.py`.

Pure Python stdlib; zero IEEE-754 float literals or `ast.Div` (`/`).
"""
from __future__ import annotations

from itertools import combinations
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ftqc_qldpc_msd.rm2_exterior_packer import RMExteriorEngine, TARGETS, TargetSpec
from ftqc_qldpc_msd.sparse_lppm_compiler import gf2_rank, gf2_rref_rows, popcount
from ftqc_qldpc_msd.sym_cert_builder import apply_perm_to_row, check_regular_complement


# Primitive polynomials matching standard GF(2^m) fields (n = 2^m - 1)
PRIM_POLYS: Dict[int, int] = {
    4: 0x13,    # x^4 + x + 1
    6: 0x43,    # x^6 + x + 1
    7: 0x89,    # x^7 + x^3 + 1
    8: 0x11D,   # x^8 + x^4 + x^3 + x^2 + 1
    9: 0x211,   # x^9 + x^4 + 1
}


class GF2Field:
    """Exact GF(2^m) lookup tables (exp, log, trace, coord_map)."""

    def __init__(self, m: int, prim_poly: Optional[int] = None) -> None:
        if prim_poly is None:
            if m not in PRIM_POLYS:
                raise ValueError(f"Unsupported GF(2^{m}) degree without explicit prim_poly")
            prim_poly = PRIM_POLYS[m]
        self.m = m
        self.prim_poly = prim_poly
        self.n_cyc = (1 << m) - 1
        self.n_ext = 1 << m

        exp = [0] * (2 * self.n_cyc)
        log = [0] * self.n_ext
        x = 1
        for i in range(self.n_cyc):
            exp[i] = x
            exp[i + self.n_cyc] = x
            log[x] = i
            x <<= 1
            if x & (1 << m):
                x ^= prim_poly
        self.exp = exp
        self.log = log

        tr = [0] * self.n_ext
        for a in range(self.n_ext):
            s = 0
            v = a
            for _ in range(m):
                s ^= v
                v = 0 if v == 0 else exp[(2 * log[v]) % self.n_cyc]
            tr[a] = s & 1
        self.tr = tr

        # coord_map[q] = x in 0..2^m-1 (for q < n_cyc, alpha^q; for q == n_cyc, 0)
        self.coord_map = [exp[i] for i in range(self.n_cyc)] + [0]
        inv_map = [0] * self.n_ext
        for q, pt in enumerate(self.coord_map):
            inv_map[pt] = q
        self.inv_coord_map = inv_map

    def mul(self, a: int, b: int) -> int:
        if a == 0 or b == 0:
            return 0
        return self.exp[(self.log[a] + self.log[b]) % self.n_cyc]

    def pow(self, a: int, e: int) -> int:
        if a == 0:
            return 1 if e == 0 else 0
        return self.exp[(self.log[a] * e) % self.n_cyc]

    def eval_row(self, coeff: int, j_exp: int, *, extend: bool = True) -> int:
        """Evaluate Tr_{F_{2^m}/F_2}(coeff * x^{j_exp}) over F_{2^m} in standard qubit order."""
        r = 0
        nc = self.n_cyc
        tr = self.tr
        exp = self.exp
        if coeff == 0:
            return 0
        lc = self.log[coeff]
        for q in range(nc):
            if tr[exp[(lc + q * j_exp) % nc]]:
                r |= 1 << q
        if extend and j_exp % nc == 0 and tr[coeff]:
            r |= 1 << nc
        return r

    def coset_rows(self, j_rep: int, *, extend: bool = True) -> List[int]:
        """Return linearly independent binary basis rows for the cyclotomic coset of `j_rep`."""
        j_mod = j_rep % self.n_cyc
        coset: List[int] = []
        x = j_mod
        while x not in coset:
            coset.append(x)
            x = (2 * x) % self.n_cyc
        dim = len(coset)
        if j_mod == 0:
            mask = (1 << (self.n_ext if extend else self.n_cyc)) - 1
            return [mask]
        rows: List[int] = []
        piv: Dict[int, int] = {}
        for k in range(self.m):
            r = self.eval_row(self.exp[k], j_mod, extend=extend)
            cur = r
            while cur:
                lsb = (cur & -cur).bit_length() - 1
                if lsb in piv:
                    cur ^= piv[lsb]
                else:
                    piv[lsb] = cur
                    rows.append(r)
                    break
            if len(rows) == dim:
                break
        return rows

    def extended_cyclic_perm(self) -> List[int]:
        """Input permutation q -> (q + 1) mod n_cyc for q < n_cyc, fixed at n_cyc."""
        return [((q + 1) % self.n_cyc) if q < self.n_cyc else self.n_cyc for q in range(self.n_ext)]


def verify_ebch_triorthogonal(g1: Sequence[int], g0: Sequence[int], triples: Sequence[Tuple[int, int, int]]) -> bool:
    """Independent binary orthogonality and cubic-tensor verification for `(g1, g0)`."""
    tset = {tuple(sorted(t)) for t in triples}
    for a in g0:
        if popcount(a) % 2 != 0:
            return False
    for ia, a in enumerate(g0):
        for b in g0[ia:]:
            if popcount(a & b) % 2 != 0:
                return False
            for c in g0[ia:]:
                if popcount(a & b & c) % 2 != 0:
                    return False
    for a in g0:
        for b in g1:
            if popcount(a & b) % 2 != 0:
                return False
            for c in g0:
                if popcount(a & b & c) % 2 != 0:
                    return False
            for c2 in g1:
                if popcount(a & b & c2) % 2 != 0:
                    return False
    k = len(g1)
    for i in range(k):
        if popcount(g1[i]) % 2 != 0:
            return False
        for j in range(i + 1, k):
            if popcount(g1[i] & g1[j]) % 2 != 0:
                return False
            for l in range(j + 1, k):
                got = popcount(g1[i] & g1[j] & g1[l]) & 1
                want = 1 if (i, j, l) in tset else 0
                if got != want:
                    return False
    return True


def build_ebch_symmetry_cert(
    gf: GF2Field,
    g1: Sequence[int],
    g0: Sequence[int],
    summand_coset_rep: int = 1,
    *,
    method: str = "symmetric_tail_upper_bound",
    max_d: int = 6,
) -> Dict[str, Any]:
    """Build exact `regular_summand` + `symmetric_tail_upper_bound` certificate for extended BCH codes."""
    n = gf.n_ext
    perm = gf.extended_cyclic_perm()
    reg_rows = gf.coset_rows(summand_coset_rep, extend=True)
    # Check both generators preserve G0 and G0 + G1, and regular_summand passes direct complement!
    chk = check_regular_complement(g0, n, perm, reg_rows)
    if chk is None:
        raise ValueError("eBCH G0 failed regular_summand direct complement check")
    full = list(gf2_rref_rows(list(g0) + list(g1)))
    if gf2_rank(full + [apply_perm_to_row(v, perm) for v in full]) != len(full):
        raise ValueError("extended_cyclic_perm does not preserve G0 + G1")
    reg_bin = ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in reg_rows]
    em: Dict[str, Any] = {
        "method": method,
        "symmetry": {
            "generators": [perm],
            "transitivity": 0,
            "regular_summand": {"generator": 0, "basis": reg_bin},
            "slot_marginals": False,
        },
    }
    if method == "symmetric_tail_upper_bound":
        em["max_d"] = max_d
    return em


def build_ebch256_ffm4() -> Tuple[GF2Field, List[int], List[int], TargetSpec, Dict[str, Any]]:
    """Construct exact `eBCH(256, 25)` -> `FFM_4` (12 logicals, r=25, d_Z=8, P_block=2.763e-17)."""
    gf = GF2Field(8)
    g0 = (
        gf.coset_rows(0, extend=True)
        + gf.coset_rows(1, extend=True)
        + gf.coset_rows(3, extend=True)
        + gf.coset_rows(5, extend=True)
    )
    beta = gf.exp[17]
    b16 = 0
    for k in range(1, 15):
        cand = gf.pow(beta, k)
        if (gf.pow(cand, 4) ^ cand ^ 1) == 0:
            b16 = cand
            break
    if b16 == 0:
        raise RuntimeError("Failed to find GF(16) root of x^4 + x + 1")

    w0 = 0
    for w in range(1, 256):
        if (gf.pow(w, 16) ^ w) == 1:
            w0 = w
            break
    if w0 == 0:
        raise RuntimeError("Failed to find Tr_{F_256/F_16}(w0) == 1")

    e16 = [gf.pow(b16, i) for i in range(4)]
    a_rows = [gf.eval_row(e, 11, extend=True) for e in e16]
    b_rows = [gf.eval_row(gf.mul(w0, e), 11, extend=True) for e in e16]
    c_raw = [gf.eval_row(gf.mul(w0, e), 17, extend=True) for e in e16]

    sp4 = TARGETS["FFM_4"]
    tset4 = set(sp4.triples)
    m_cur = [[popcount(a_rows[i] & b_rows[j] & c_raw[l]) & 1 for l in range(4)] for i in range(4) for j in range(4)]
    m_tgt = [[1 if (i, 4 + j, 8 + kk) in tset4 else 0 for kk in range(4)] for i in range(4) for j in range(4)]

    c_rows: List[int] = []
    for kk in range(4):
        found = None
        for t in range(16):
            if all(
                (sum(m_cur[r_idx][l] & ((t >> l) & 1) for l in range(4)) & 1) == m_tgt[r_idx][kk]
                for r_idx in range(16)
            ):
                found = t
                break
        if found is None:
            raise RuntimeError("Failed to transform eBCH(256) coset 17 to FFM_4")
        vec = 0
        for l in range(4):
            if (found >> l) & 1:
                vec ^= c_raw[l]
        c_rows.append(vec)

    g1 = a_rows + b_rows + c_rows
    if not verify_ebch_triorthogonal(g1, g0, sp4.triples):
        raise RuntimeError("eBCH(256, 25) FFM_4 failed independent triple verification")
    em = build_ebch_symmetry_cert(gf, g1, g0, summand_coset_rep=1, method="symmetric_tail_upper_bound", max_d=6)
    return gf, g1, g0, sp4, em
