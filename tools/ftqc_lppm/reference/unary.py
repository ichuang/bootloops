"""Unary iteration (Babbush et al., PRX 8, 041015 (2018), Sec. "Unary Iteration").

Each internal node below the root computes w = ctrl AND (NOT b) with one
temporary AND, visits the b=0 subtree, flips w to ctrl AND b with one CNOT from
ctrl, visits the b=1 subtree, then uncomputes w by measurement. Without a top
control the root needs no AND, so L = 2^n leaves cost 2^n - 2 ANDs (Lee et al.,
PRX Quantum 2, 030305 (2021) Sec. III C, "L - 2" for an uncontrolled QROM).
Subtrees with no index < L are skipped.
"""
from __future__ import annotations

from typing import Callable, Optional, Sequence

from .prog import P, Parity, Prog, Q


def unary_iterate(prog: Prog, addr: Sequence[Q], L: int,
                  leaf: Callable[[Parity, int], None], ctrl: Optional[Parity] = None) -> None:
    n = len(addr)
    assert 1 <= L <= 2 ** n

    def node(c: Optional[Parity], j: int, prefix: int) -> None:
        if prefix >= L:
            return
        if j < 0:
            assert c is not None
            leaf(c, prefix)
            return
        b = addr[j]
        hi = prefix | (1 << j)
        if c is None:
            node(P(b, const=1), j - 1, prefix)
            node(P(b), j - 1, hi)
            return
        if hi >= L:  # only the b = 0 branch exists
            w = prog.and_new(c, P(b, const=1))
            node(P(w), j - 1, prefix)
            prog.unand(w, c, P(b, const=1))
            return
        w = prog.and_new(c, P(b, const=1))
        node(P(w), j - 1, prefix)
        prog.xor_into(w, c)
        node(P(w), j - 1, hi)
        prog.unand(w, c, P(b))

    node(ctrl, n - 1, 0)
