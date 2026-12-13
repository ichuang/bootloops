"""Integer arithmetic primitives from the published literature.

* add_into(a, b): Gidney, "Halving the cost of quantum addition", Quantum 2, 74
  (2018), Fig. 1/3. Carry c_{i+1} = c_i XOR (a_i XOR c_i)(b_i XOR c_i): one
  temporary logical-AND, then a CNOT of c_i into it. Sums are written on the way
  back while the carries are uncomputed by measurement. In-place b += a (mod 2^n)
  costs n-1 ANDs; with a carry-out, n ANDs.
* Addend entries are Parities (a qubit, a negated qubit, a constant, or an XOR of
  qubits). A constant entry makes (a_i XOR c_i) linear, so a carry can stay linear
  and needs no AND (this is how constant addition saves gates).
* carry_into(a, b, out): out ^= carry-out of a + b, with b unchanged (n ANDs,
  measurement uncompute). With a -> NOT a this is the inequality test [b > a],
  n ANDs, the cost stated by Berry et al., Quantum 3, 208 (2019), final appendix.
* cadd_into(ctrl, a, b): b += ctrl*a. ANDs ctrl into each addend bit (uncomputed
  by measurement) then adds: 2n-1 ANDs, matching Gidney (2018)'s 8n + O(1) T.

Bit vectors are little-endian.
"""
from __future__ import annotations

from typing import List, Optional, Sequence, Tuple, Union

from .expr import ONE
from .prog import P, Parity, Prog, Q

Bit = Union[Q, int, Parity]


def par(x: Bit) -> Parity:
    if isinstance(x, Parity):
        return x
    if isinstance(x, Q):
        return P(x)
    return P(const=int(x) & 1)


def neg(x: Bit) -> Parity:
    return par(x).neg()


def _flip(q: Q) -> None:
    q.fx = q.fx ^ ONE


def _xor_parity_into(prog: Prog, tgt: Q, p: Parity) -> None:
    if p.qubits:
        prog.xor_into(tgt, p)
    elif p.const:
        _flip(tgt)


def _forward(prog: Prog, a: List[Parity], b: Sequence[Bit], n_steps: int, cin: Parity):
    """Compute carries c_1..c_{n_steps}. Returns (carries, steps) for uncompute."""
    carries: List[Parity] = [cin]
    steps: List[Optional[Tuple[Q, Parity, Parity, Parity]]] = []
    for i in range(n_steps):
        ci = carries[i]
        pa, pb = a[i] ^ ci, par(b[i]) ^ ci
        if not pa.qubits or not pb.qubits:
            k = pa.const if not pa.qubits else pb.const
            other = pb if not pa.qubits else pa
            carries.append(ci if k == 0 else (ci ^ other))  # linear carry
            steps.append(None)
            continue
        w = prog.and_new(pa, pb)
        _xor_parity_into(prog, w, ci)  # w = c_{i+1}
        carries.append(P(w))
        steps.append((w, pa, pb, ci))
    return carries, steps


def _undo_step(prog: Prog, step) -> None:
    w, pa, pb, ci = step
    _xor_parity_into(prog, w, ci)
    prog.unand(w, pa, pb)


def add_into(prog: Prog, a: Sequence[Bit], b: Sequence[Q], carry_out: Optional[Q] = None,
             carry_in: Bit = 0) -> None:
    """b += a + carry_in (mod 2^n); if carry_out given, carry_out ^= carry out of bit n-1."""
    n = len(b)
    A = [par(x) for x in a] + [P()] * (n - len(a))
    steps_n = n if carry_out is not None else n - 1
    carries, steps = _forward(prog, A, b, steps_n, par(carry_in))
    if carry_out is not None:
        _xor_parity_into(prog, carry_out, carries[n])
    for i in range(n - 1, -1, -1):
        if i < steps_n and steps[i] is not None:
            _undo_step(prog, steps[i])
        _xor_parity_into(prog, b[i], A[i] ^ carries[i])


def carry_into(prog: Prog, a: Sequence[Bit], b: Sequence[Bit], out: Q, carry_in: Bit = 0) -> None:
    """out ^= carry-out of (a + b + carry_in); a and b unchanged."""
    n = len(b)
    A = [par(x) for x in a] + [P()] * (n - len(a))
    carries, steps = _forward(prog, A, b, n, par(carry_in))
    _xor_parity_into(prog, out, carries[n])
    for i in range(n - 1, -1, -1):
        if steps[i] is not None:
            _undo_step(prog, steps[i])


def gt_into(prog: Prog, a: Sequence[Bit], b: Sequence[Bit], out: Q) -> None:
    """out ^= [b > a] (unsigned, equal widths): carry of (NOT a) + b."""
    carry_into(prog, [neg(x) for x in a], b, out)


def cadd_into(prog: Prog, ctrl: Parity, a: Sequence[Bit], b: Sequence[Q],
              carry_out: Optional[Q] = None) -> None:
    """b += ctrl * a (mod 2^n), optional carry_out ^= carry."""
    terms: List[Bit] = []
    held = []
    for x in a:
        px = par(x)
        if not px.qubits:
            terms.append(ctrl if px.const else P())
            continue
        w = prog.and_new(ctrl, px)
        held.append((w, px))
        terms.append(P(w))
    add_into(prog, terms, b, carry_out=carry_out)
    for w, px in held:
        prog.unand(w, ctrl, px)
