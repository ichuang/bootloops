"""Exact binary extension fields GF(2^s) and trace-dual basis algebra for RS-over-BB codes.

Implements RSBB-1 (arXiv:2605.21898v2 hardening / ERRATUM-1) using integer bitmask
arithmetic only — zero IEEE-754 floats. Supports arbitrary s >= 1 (including s=11
Wills' f(t) = t^11 + t^2 + 1 self-dual normal basis and s=12 BB72/BB144 constructive
non-normal self-dual basis).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence

from . import gf2

DEFAULT_IRREDUCIBLE_POLYS: dict[int, int] = {
    1: 0b11,             # t + 1
    2: 0b111,            # t^2 + t + 1
    3: 0b1011,           # t^3 + t + 1
    4: 0b10011,          # t^4 + t + 1
    5: 0b100101,         # t^5 + t^2 + 1
    6: 0b1000011,        # t^6 + t + 1
    7: 0b10000011,       # t^7 + t + 1
    8: 0b100011101,      # t^8 + t^4 + t^3 + t + 1
    9: 0b1000010001,     # t^9 + t^4 + 1
    10: 0b10000001001,   # t^10 + t^3 + 1
    11: 0b100000000101,  # t^11 + t^2 + 1 (Wills Tour-de-Gross Appendix G)
    12: 0b1000000001001, # t^12 + t^3 + 1 (BB72 / BB144 k=12)
}

WILLS_S11_POLY = DEFAULT_IRREDUCIBLE_POLYS[11]
WILLS_S11_NORMAL_GEN = 97  # 1 + t^5 + t^6 in F_2[t]/(t^11 + t^2 + 1)
BB_S12_POLY = DEFAULT_IRREDUCIBLE_POLYS[12]


@dataclass(frozen=True)
class GF2sField:
    """Exact finite field GF(2^s) = F_2[t] / (mod_poly)."""

    s: int
    mod_poly: int

    def __post_init__(self) -> None:
        if not isinstance(self.s, int) or isinstance(self.s, bool) or self.s < 1:
            raise ValueError(f"GF2sField degree s must be positive int, got {self.s!r}")
        if not isinstance(self.mod_poly, int) or (self.mod_poly >> self.s) != 1:
            raise ValueError(f"mod_poly must have exact degree s={self.s}, got {bin(self.mod_poly)}")
        if (self.mod_poly & 1) == 0:
            raise ValueError(f"mod_poly must be irreducible (nonzero constant term), got {bin(self.mod_poly)}")

    @property
    def q(self) -> int:
        return 1 << self.s

    @property
    def mask(self) -> int:
        return (1 << self.s) - 1

    def add(self, a: int, b: int) -> int:
        return (a ^ b) & self.mask

    def sub(self, a: int, b: int) -> int:
        return (a ^ b) & self.mask

    def mul(self, a: int, b: int) -> int:
        res = 0
        aa = a & self.mask
        bb = b & self.mask
        top = self.q
        mp = self.mod_poly
        while bb:
            if bb & 1:
                res ^= aa
            bb >>= 1
            aa <<= 1
            if aa & top:
                aa ^= mp
        return res & self.mask

    def sq(self, a: int) -> int:
        return self.mul(a, a)

    def pow(self, a: int, exp: int) -> int:
        if exp < 0:
            a = self.inv(a)
            exp = -exp
        res = 1
        base = a & self.mask
        e = exp
        while e > 0:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def inv(self, a: int) -> int:
        aa = a & self.mask
        if aa == 0:
            raise ZeroDivisionError("0 has no multiplicative inverse in GF(2^s)")
        return self.pow(aa, self.q - 2)

    def trace(self, a: int) -> int:
        tr = 0
        cur = a & self.mask
        for _ in range(self.s):
            tr ^= cur
            cur = self.sq(cur)
        if tr not in (0, 1):
            raise ValueError("mod_poly is reducible (Frobenius trace did not land in F_2)")
        return tr

    def frobenius(self, a: int, k: int = 1) -> int:
        cur = a & self.mask
        for _ in range(k % self.s):
            cur = self.sq(cur)
        return cur

    def poly_basis(self) -> list[int]:
        return [1 << j for j in range(self.s)]

    def gram_matrix(self, basis: Sequence[int]) -> list[int]:
        if len(basis) != self.s:
            raise ValueError(f"Expected basis of length {self.s}, got {len(basis)}")
        rows = []
        for mu in range(self.s):
            r = 0
            for nu in range(self.s):
                if self.trace(self.mul(basis[mu], basis[nu])):
                    r |= 1 << nu
            rows.append(r)
        return rows

    def is_basis(self, basis: Sequence[int]) -> bool:
        if len(basis) != self.s:
            return False
        return gf2.rank([b & self.mask for b in basis]) == self.s

    def trace_dual_basis(self, basis: Sequence[int]) -> list[int]:
        """Return unique trace-dual basis B~ satisfying Tr(b_mu * b~_nu) = delta_{mu,nu}."""
        s = self.s
        if len(basis) != s or not self.is_basis(basis):
            raise ValueError("Input vectors do not form an F_2-basis of GF(2^s)")
        aug: list[int] = []
        for mu in range(s):
            row = 0
            for nu in range(s):
                if self.trace(self.mul(basis[mu], basis[nu])):
                    row |= 1 << nu
            row |= 1 << (s + mu)
            aug.append(row)
        for col in range(s):
            piv = next((r for r in range(col, s) if (aug[r] >> col) & 1), None)
            if piv is None:
                raise ValueError("Singular trace Gram matrix")
            aug[col], aug[piv] = aug[piv], aug[col]
            for r in range(s):
                if r != col and ((aug[r] >> col) & 1):
                    aug[r] ^= aug[col]
        dual: list[int] = []
        for nu in range(s):
            val = 0
            inv_bits = aug[nu] >> s
            for lam in range(s):
                if (inv_bits >> lam) & 1:
                    val ^= basis[lam]
            dual.append(val)
        for mu in range(s):
            for nu in range(s):
                if self.trace(self.mul(basis[mu], dual[nu])) != (1 if mu == nu else 0):
                    raise RuntimeError("Trace-dual postcondition failed")
        return dual

    def is_self_dual_basis(self, basis: Sequence[int]) -> bool:
        if not self.is_basis(basis):
            return False
        for mu in range(self.s):
            for nu in range(mu, self.s):
                want = 1 if mu == nu else 0
                if self.trace(self.mul(basis[mu], basis[nu])) != want:
                    return False
        return True

    def normal_basis(self, gen: int) -> list[int]:
        orbit: list[int] = []
        cur = gen & self.mask
        for _ in range(self.s):
            orbit.append(cur)
            cur = self.sq(cur)
        if not self.is_basis(orbit):
            raise ValueError(f"Element {gen} does not generate a normal basis of GF(2^{self.s})")
        return orbit

    def is_normal_self_dual(self, gen: int) -> bool:
        if gen == 0:
            return False
        cur = gen & self.mask
        orbit: list[int] = []
        for _ in range(self.s):
            orbit.append(cur)
            cur = self.sq(cur)
        return self.is_self_dual_basis(orbit)

    def find_self_dual_normal_basis(self) -> tuple[int, list[int]]:
        """Find (gen, {gen^{2^k}}) when one exists; refuses unconditionally for 4 | s."""
        if self.s % 4 == 0:
            raise ValueError(
                f"SELF-DUAL-NORMAL-IMPOSSIBLE: GF(2^{self.s}) has 4 | s, so (x+1)^3 | (x^s - 1) "
                "forbids any self-dual normal basis; use build_non_normal_self_dual_basis()"
            )
        if self.s == 11 and self.mod_poly == WILLS_S11_POLY and self.is_normal_self_dual(WILLS_S11_NORMAL_GEN):
            return WILLS_S11_NORMAL_GEN, self.normal_basis(WILLS_S11_NORMAL_GEN)
        for cand in range(1, self.q):
            if self.trace(cand) == 1 and self.is_normal_self_dual(cand):
                return cand, self.normal_basis(cand)
        raise ValueError(f"No self-dual normal basis found for GF(2^{self.s}) with mod_poly={bin(self.mod_poly)}")

    def build_non_normal_self_dual_basis(self) -> list[int]:
        """Constructive non-normal self-dual F_2-basis for every GF(2^s) (PROOF_WORKFILE §1.5.2)."""
        s = self.s
        basis: list[int] = []
        for r in range(s - 1):
            u_w = 1
            for b in basis:
                u_w ^= b
            eqs: list[int] = []
            for b in basis:
                row = 0
                for j in range(s):
                    if self.trace(self.mul(b, 1 << j)):
                        row |= 1 << j
                eqs.append(row)
            w_basis = gf2.nullspace(eqs, s)
            chosen = None
            for w_seed in w_basis:
                if self.trace(self.mul(u_w, w_seed)) == 1 and w_seed != u_w:
                    chosen = w_seed
                    break
            if chosen is None:
                w_base = next(w for w in w_basis if self.trace(self.mul(u_w, w)) == 1)
                for w0 in w_basis:
                    cand = w_base ^ w0
                    if self.trace(self.mul(u_w, cand)) == 1 and cand != u_w:
                        chosen = cand
                        break
            if chosen is None:
                raise RuntimeError(f"Failed inductive step r={r} in self-dual basis construction")
            basis.append(chosen)
        u_last = 1
        for b in basis:
            u_last ^= b
        basis.append(u_last)
        if not self.is_self_dual_basis(basis):
            raise RuntimeError("Self-dual basis verification failed")
        return basis

    def coords(self, elem: int, basis: Sequence[int], *, dual: Sequence[int] | None = None) -> int:
        """Return s-bit coordinate mask of `elem` with respect to `basis`."""
        d_basis = self.trace_dual_basis(basis) if dual is None else dual
        bits = 0
        for mu in range(self.s):
            if self.trace(self.mul(elem, d_basis[mu])):
                bits |= 1 << mu
        return bits

    def from_coords(self, bits: int, basis: Sequence[int]) -> int:
        if len(basis) != self.s:
            raise ValueError(f"Expected basis length {self.s}, got {len(basis)}")
        acc = 0
        for mu in range(self.s):
            if (bits >> mu) & 1:
                acc ^= basis[mu]
        return acc & self.mask

    def mul_matrix_V(
        self,
        elem: int,
        row_basis: Sequence[int],
        col_basis: Sequence[int],
    ) -> list[int]:
        """Return s bitmask rows V_{mu,nu} = Tr(row_basis[mu] * elem * col_basis[nu])."""
        if len(row_basis) != self.s or len(col_basis) != self.s:
            raise ValueError("Row and column bases must have length s")
        rows: list[int] = []
        for mu in range(self.s):
            lhs = self.mul(row_basis[mu], elem)
            r = 0
            for nu in range(self.s):
                if self.trace(self.mul(lhs, col_basis[nu])):
                    r |= 1 << nu
            rows.append(r)
        return rows


def gf2s_field(s: int, mod_poly: int | None = None) -> GF2sField:
    """Return exact `GF2sField` using canonical irreducible polynomial if omitted."""
    if mod_poly is None:
        if s not in DEFAULT_IRREDUCIBLE_POLYS:
            raise ValueError(f"No default irreducible polynomial registered for degree s={s}; pass mod_poly")
        mod_poly = DEFAULT_IRREDUCIBLE_POLYS[s]
    return GF2sField(s=s, mod_poly=mod_poly)


def cross_check_gf2ext(s: int, mod_poly: int | None = None) -> dict[str, int | bool]:
    """Oracle O1 cross-check against `ftqc_magic.galois.GF2Ext` on s <= 6."""
    from ftqc_magic.galois import GF2Ext

    f = gf2s_field(s, mod_poly=mod_poly)
    ext = GF2Ext(s=s, mod_poly=f.mod_poly)
    for a in range(f.q):
        assert f.trace(a) == ext.trace(a)
        if a != 0:
            assert f.inv(a) == ext.inv(a)
        for b in range(f.q):
            assert f.add(a, b) == ext.add(a, b)
            assert f.mul(a, b) == ext.mul(a, b)
    if s % 4 != 0:
        _gen, sd_nb = f.find_self_dual_normal_basis()
        assert f.is_self_dual_basis(sd_nb)
    sd_cons = f.build_non_normal_self_dual_basis()
    assert f.is_self_dual_basis(sd_cons)
    return {"s": s, "q": f.q, "mod_poly": f.mod_poly, "matched_gf2ext": True}
