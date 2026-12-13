"""Integer-arithmetic helpers for benchmarks 05 (normsq), 10 (kyber dot), 14 (int mul).

Built only on the shared primitives in prog.py / arith.py (Gidney 2018 adders).

* ccopy_into(ctrl, a, dst): dst ^= ctrl*a bitwise (one AND per non-constant bit of a).
  Used when the destination is known to hold 0, so a controlled addition is a copy.
* csub_into(ctrl, a, b): b -= ctrl*a (mod 2^n) via the complement identity
  b - x = ~(~b + x); the bit flips are free Pauli-frame updates, so the cost equals
  cadd_into (2n-1 ANDs).
* ColumnSummer: the bit-level "level summing" of Su et al., PRX Quantum 2, 040332 (2021),
  App. "Complexity of binary squaring" (after Kivlichan et al. 2020 Hamming sums):
  bits of equal weight 2^k are summed three at a time by a full adder (one Toffoli,
  carry = MAJ(x,y,z) = x XOR (x XOR y)(x XOR z), sum = x XOR y XOR z linear) and two
  at a time by a half adder (one Toffoli, carry = xy). Summing m >= 2 bits of one
  level to a single bit costs floor(m/2) Toffolis and emits that many carry bits to
  the next level. Every AND is recorded so it can be uncomputed by measurement
  (prog.unand) in reverse order after the output has been XORed out.
"""
from __future__ import annotations

from collections import deque
from typing import Dict, List, Optional, Sequence, Tuple

from .arith import Bit, add_into, cadd_into, par
from .expr import ONE
from .prog import P, Parity, Prog, Q


def flip(q: Q) -> None:
    q.fx = q.fx ^ ONE


def ccopy_into(prog: Prog, ctrl: Parity, a: Sequence[Bit], dst: Sequence[Q]) -> None:
    """dst[i] ^= ctrl * a[i]."""
    for x, d in zip(a, dst):
        px = par(x)
        if not px.qubits:
            if px.const:
                if ctrl.qubits:
                    prog.xor_into(d, ctrl)
                elif ctrl.const:
                    flip(d)
            continue
        prog.toffoli_into(d, ctrl, px)


def csub_into(prog: Prog, ctrl: Parity, a: Sequence[Bit], b: Sequence[Q]) -> None:
    """b -= ctrl * a (mod 2^n)."""
    for q in b:
        flip(q)
    cadd_into(prog, ctrl, a, b)
    for q in b:
        flip(q)


def sub_into(prog: Prog, a: Sequence[Bit], b: Sequence[Q]) -> None:
    """b -= a (mod 2^n); a may contain Parities/constants."""
    for q in b:
        flip(q)
    add_into(prog, a, b)
    for q in b:
        flip(q)


class ColumnSummer:
    """Sum weighted bits level by level (Su et al. 2021, App. binary squaring)."""

    def __init__(self, prog: Prog) -> None:
        self.prog = prog
        self.ands: List[Tuple[Q, Parity, Parity]] = []
        self.n_sum_tof = 0
        self.n_prod_tof = 0

    def product(self, x: Parity, y: Parity) -> Parity:
        w = self.prog.and_new(x, y)
        self.ands.append((w, x, y))
        self.n_prod_tof += 1
        return P(w)

    def _and(self, x: Parity, y: Parity) -> Q:
        assert x.qubits and y.qubits
        w = self.prog.and_new(x, y)
        self.ands.append((w, x, y))
        self.n_sum_tof += 1
        return w

    def sum_level(self, bits: List[Parity]) -> Tuple[Optional[Parity], List[Parity]]:
        """Completely sum one level's bits to a single bit; return (bit, carries)."""
        qd = deque(bits)
        carries: List[Parity] = []
        while len(qd) >= 3:
            x, y, z = qd.popleft(), qd.popleft(), qd.popleft()
            w = self._and(x ^ y, x ^ z)
            carries.append(P(w) ^ x)  # majority(x, y, z)
            qd.append(x ^ y ^ z)
        if len(qd) == 2:
            x, y = qd.popleft(), qd.popleft()
            carries.append(P(self._and(x, y)))
            qd.append(x ^ y)
        return (qd[0] if qd else None), carries

    def uncompute(self) -> None:
        for w, x, y in reversed(self.ands):
            wait_for_frame(self.prog, w)
            self.prog.unand(w, x, y)
        self.ands = []


def wait_for_frame(prog: Prog, q: Q) -> None:
    """Delay q's next use until every bit in its Z-frame exists.

    Workaround (local, no shared-file edit) for a prog.unand scheduling gap: unand
    gives its a-operand qubits a Z-frame bit from cycle t2 while their free_at is only
    t1+1 <= t2. If such a qubit is later X-measured by its own unand at free_at < t2,
    the outcome r folds a bit that does not exist yet and the conditional PPM at the
    next cycle asserts. Pushing free_at to the latest frame-bit cycle only delays the
    measurement; it changes no gate and no AND count.
    """
    cyc = [prog.bit_cycle[b] for b in q.fz.bits()]
    if cyc:
        q.free_at = max(q.free_at, max(cyc))


def alloc_zero(prog: Prog, near: Sequence[Q], kind: str = "r") -> Q:
    """Fresh |0> qubit, allocated just before the latest of `near` becomes free."""
    t = max([1] + [q.free_at - 1 for q in near])
    return prog.new_qubit(t, "0", kind)


def free_zero(prog: Prog, q: Q) -> None:
    """Measure away a qubit known to be |0> (Z basis, deterministic outcome)."""
    prog.meas(max(q.free_at, q.last_ppm, 1), q, "Z")
