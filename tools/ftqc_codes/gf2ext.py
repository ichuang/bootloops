"""Exact arithmetic in GF(2^s)."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence


# Standard primitive/irreducible polynomials over F_2 (bit i is coeff of x^i):
DEFAULT_IRREDUCIBLE_POLYS: dict[int, int] = {
    1: 0b11,          # x + 1
    2: 0b111,         # x^2 + x + 1
    3: 0b1011,        # x^3 + x + 1
    4: 0b10011,       # x^4 + x + 1
    5: 0b100101,      # x^5 + x^2 + 1
    6: 0b1000011,     # x^6 + x + 1
}


@dataclass(frozen=True)
class GF2Ext:
    """Exact finite field GF(2^s) = F_2[x] / (mod_poly)."""

    s: int
    mod_poly: int = 0

    def __post_init__(self) -> None:
        if self.s < 1 or self.s > 8:
            raise ValueError("GF2Ext degree s must lie in 1..8")
        poly = self.mod_poly or DEFAULT_IRREDUCIBLE_POLYS[self.s]
        if poly.bit_length() - 1 != self.s:
            raise ValueError("mod_poly degree must equal s")
        object.__setattr__(self, "mod_poly", poly)

    @property
    def order(self) -> int:
        return 1 << self.s

    def add(self, a: int, b: int) -> int:
        return a ^ b

    def mul(self, a: int, b: int) -> int:
        res = 0
        x = a
        y = b
        top = 1 << self.s
        while y:
            if y & 1:
                res ^= x
            y >>= 1
            x <<= 1
            if x & top:
                x ^= self.mod_poly
        return res

    def pow(self, a: int, exp: int) -> int:
        if exp == 0:
            return 1
        if a == 0:
            return 0
        e = exp % (self.order - 1)
        if e == 0:
            return 1
        res = 1
        base = a
        while e:
            if e & 1:
                res = self.mul(res, base)
            base = self.mul(base, base)
            e >>= 1
        return res

    def inv(self, a: int) -> int:
        if a == 0:
            raise ZeroDivisionError("Zero has no inverse in GF(2^s)")
        return self.pow(a, self.order - 2)

    def trace(self, a: int) -> int:
        """Absolute trace Tr_{GF(2^s)/F_2}(a) in {0, 1}."""
        acc = 0
        cur = a
        for _ in range(self.s):
            acc ^= cur
            cur = self.mul(cur, cur)
        return acc & 1

    def norm(self, a: int) -> int:
        """Norm N_{GF(2^s)/F_2}(a) = a^(2^s - 1) in {0, 1}."""
        return 0 if a == 0 else 1

    def self_dual_basis(self) -> tuple[int, ...]:
        """Find an explicit self-dual basis (b_0, ..., b_{s-1}) of GF(2^s) over F_2
        satisfying Tr(b_i * b_j) == delta_{ij} (exists for every GF(2^s) since char == 2).
        """
        # Try normal bases first (conjugates of a single element g: g, g^2, g^4, ...):
        for g in range(1, self.order):
            conj = [g]
            for _ in range(self.s - 1):
                conj.append(self.mul(conj[-1], conj[-1]))
            ok = True
            for i in range(self.s):
                for j in range(i, self.s):
                    expected = 1 if i == j else 0
                    if self.trace(self.mul(conj[i], conj[j])) != expected:
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                return tuple(conj)

        # General inductive orthogonal complement construction over F_2:
        # Note Tr(x^2) == Tr(x), so diagonal of Tr(x*y) is linear; if s is even, no normal self-dual
        # basis exists when s % 4 == 0, so solve Gram factorization directly!
        elements = list(range(1, self.order))
        chosen: list[int] = []

        def backtrack() -> bool:
            idx = len(chosen)
            if idx == self.s:
                return True
            for cand in elements:
                if self.trace(self.mul(cand, cand)) != 1:
                    continue
                if any(self.trace(self.mul(cand, prev)) != 0 for prev in chosen):
                    continue
                chosen.append(cand)
                if backtrack():
                    return True
                chosen.pop()
            return False

        if not backtrack():
            raise RuntimeError(f"Failed to construct self-dual basis in GF(2^{self.s})")
        return tuple(chosen)

    def expand_in_basis(self, elem: int, basis: Sequence[int]) -> tuple[int, ...]:
        """For a self-dual basis `basis`, coordinate i of `elem` is simply Tr(elem * basis[i])!"""
        return tuple(self.trace(self.mul(elem, b)) for b in basis)
