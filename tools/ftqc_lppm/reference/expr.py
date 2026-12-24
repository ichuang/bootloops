"""Algebraic-normal-form Boolean expressions over measurement-bit names.

An expression is an XOR of monomials; a monomial is an AND of bit names
(frozenset). The empty monomial is the constant 1. Renders to the
competition's expression syntax (``^``, ``&``, parentheses, ``0``/``1``).
"""
from __future__ import annotations

from typing import Dict, FrozenSet, Iterable, Optional

Mono = FrozenSet[str]
ONE_MONO: Mono = frozenset()


class Expr:
    __slots__ = ("terms",)

    def __init__(self, terms: Iterable[Mono] = ()) -> None:
        acc: Dict[Mono, int] = {}
        for t in terms:
            acc[t] = acc.get(t, 0) ^ 1
        self.terms: FrozenSet[Mono] = frozenset(t for t, v in acc.items() if v)

    @staticmethod
    def bit(name: str) -> "Expr":
        return Expr([frozenset([name])])

    @staticmethod
    def const(v: int) -> "Expr":
        return Expr([ONE_MONO]) if v & 1 else Expr()

    def __xor__(self, other: "Expr") -> "Expr":
        return Expr(list(self.terms) + list(other.terms))

    def __and__(self, other: "Expr") -> "Expr":
        out = []
        for a in self.terms:
            for b in other.terms:
                out.append(a | b)
        return Expr(out)

    def __or__(self, other: "Expr") -> "Expr":
        return self ^ other ^ (self & other)

    def is_zero(self) -> bool:
        return not self.terms

    def is_one(self) -> bool:
        return self.terms == frozenset([ONE_MONO])

    def bits(self) -> FrozenSet[str]:
        out = set()
        for t in self.terms:
            out |= t
        return frozenset(out)

    def render(self) -> str:
        if not self.terms:
            return "0"
        parts = []
        for t in sorted(self.terms, key=lambda m: (len(m), sorted(m))):
            if not t:
                parts.append("1")
            elif len(t) == 1:
                parts.append(next(iter(t)))
            else:
                parts.append("(" + " & ".join(sorted(t)) + ")")
        return " ^ ".join(parts)

    def __eq__(self, other: object) -> bool:
        return isinstance(other, Expr) and self.terms == other.terms

    def __hash__(self) -> int:
        return hash(self.terms)

    def __repr__(self) -> str:
        return f"Expr({self.render()})"


ZERO = Expr()
ONE = Expr.const(1)


def latest_bit_cycle(e: Expr, bit_cycle: Dict[str, int]) -> Optional[int]:
    """Cycle in which the last bit of ``e`` is produced (None if constant)."""
    cs = [bit_cycle[b] for b in e.bits()]
    return max(cs) if cs else None
