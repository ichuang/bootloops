"""Modular arithmetic and table-lookup helpers for benchmarks 11 and 12.

* modadd_into(prog, x, y, p): y <- (y + x) mod p for 0 <= x, y < p, in place.
  Litinski, arXiv:2306.08585 (2023), Fig. 6a and Sec. "Modular arithmetic":
    1. extend y with a fresh |0> MSB and add x (n+1-bit result)    [Gidney adder w/ carry-out]
    2. Add(-p) on the n+1-bit register                              [constant addend 2^(n+1)-p]
    3. Add(+p) on the low n bits, controlled by the MSB             [addend bits = MSB or 0]
    4. reset the MSB with a comparator (MSB ^= [x > y'], then NOT)  [carry chain of ~y' + x]
  Litinski's Fig. 3 counts each of the four pieces as n Toffolis (4n). With the
  Gidney (2018) adder realised in arith.py the pieces cost n, n-1, n-1, n ANDs:
  an add without carry-out needs n-1 ANDs, and bit 0 of 2^(n+1)-p is 1 with a
  zero incoming carry, so that carry is linear (true for any odd p). Total 4n-2.
  Step 2 needs the MSB to start at 0 and step 4 relies on y < p and x < p.
* cmodadd_into(prog, c, x, y, p): y <- (y + c*x) mod p. Litinski: "only the
  first addition and the comparator need to be controlled" (5n). Here the n
  temporary ANDs c AND x_i (Gidney 2018 controlled adder) are kept alive for both
  the first addition and the comparator, then uncomputed by measurement; i.e.
  modadd_into with addend c*x. Total n + 4n-2 = 5n-2 ANDs.
* lookup_new(prog, addr, table, width): fresh register = table[k] by Babbush
  et al. (2018) unary iteration (uncontrolled: L-2 ANDs for L = 2^len(addr)).
  Output qubits are allocated lazily at first use; bits that are 0 in every
  entry are returned as the constant 0 (no qubit).
* unlookup(prog, addr, reg, table): measurement-based uncompute, Gidney,
  "Windowed quantum arithmetic", arXiv:1905.07682 (2019), Fig. 3: X-measure the
  output, then fix the phase (-1)^{m . T[k]} by a binary-to-unary conversion of
  the low half of the address (Fig. 4; Fredkins realised as one AND each on a
  fresh |0>, the first level being a CNOT) and a table lookup addressed by the
  high half whose (measurement-dependent) data conditionally phase the unary
  register; the unary register is cleared by measurement-based uncompute.
"""
from __future__ import annotations

from typing import Dict, List, Optional, Sequence, Tuple

from .arith import add_into, gt_into, par
from .expr import ONE, ZERO, Expr
from .prog import P, Parity, Prog, Q
from .unary import unary_iterate


def _bits(v: int, n: int) -> List[int]:
    return [(v >> i) & 1 for i in range(n)]


def _start_time(qs: Sequence[Q]) -> int:
    return max([1] + [q.free_at for q in qs])


def modadd_into(prog: Prog, x: Sequence, y: Sequence[Q], p: int) -> None:
    """y <- (y + x) mod p, x unchanged. x entries: Q, Parity or 0/1 (Litinski Fig. 6a)."""
    n = len(y)
    assert p % 2 == 1 and (1 << (n - 1)) < p < (1 << n)
    X = [par(b) for b in x]
    assert len(X) == n
    t0 = _start_time([q for b in X for q in b.qubits] + list(y))
    msb = prog.new_qubit(t0, "0", "h")
    msb.free_at = t0
    reg = list(y) + [msb]
    # 1. (y, 0) += x  -> n+1-bit sum
    add_into(prog, X, list(y), carry_out=msb)
    # 2. Add(-p) on n+1 bits (mod 2^(n+1)); MSB = 1 iff x + y < p
    add_into(prog, _bits((1 << (n + 1)) - p, n + 1), reg)
    # 3. Add(+p) on low n bits controlled by MSB
    add_into(prog, [P(msb) if b else 0 for b in _bits(p, n)], list(y))
    # 4. MSB ^= [x > y'] ; then MSB = 1 always -> NOT -> 0
    gt_into(prog, list(y), X, msb)
    msb.fx = msb.fx ^ ONE
    prog.meas(msb.free_at, msb, "Z")


def cmodadd_into(prog: Prog, ctrl: Parity, x: Sequence[Q], y: Sequence[Q], p: int) -> None:
    """y <- (y + ctrl*x) mod p (Litinski Fig. 6a, controlled: first add and comparator controlled)."""
    held: List[Tuple[Q, Parity]] = []
    terms: List[Parity] = []
    for b in x:
        pb = par(b)
        if not pb.qubits:
            terms.append(ctrl if pb.const else P())
            continue
        w = prog.and_new(ctrl, pb)
        held.append((w, pb))
        terms.append(P(w))
    modadd_into(prog, terms, y, p)
    for w, pb in held:
        prog.unand(w, ctrl, pb)


# --- table lookup / unlookup -------------------------------------------------------

def lookup_new(prog: Prog, addr: Sequence[Q], table: Sequence[int], width: int,
               kind: str = "l") -> List[object]:
    """Return a register (list of Q or 0) holding table[k] (Babbush 2018 unary iteration)."""
    reg: List[Optional[Q]] = [None] * width

    def leaf(c: Parity, k: int) -> None:
        v = table[k]
        tg = []
        t = _start_time(list(c.qubits))
        for j in range(width):
            if (v >> j) & 1:
                if reg[j] is None:
                    q = prog.new_qubit(t, "0", kind)
                    reg[j] = q
                tg.append(reg[j])
        prog.cx_multi(c, tg)

    unary_iterate(prog, addr, len(table), leaf)
    return [q if q is not None else 0 for q in reg]


def _cond_cz(prog: Prog, ctrl: Parity, targets: Sequence[Tuple[Q, Expr]]) -> None:
    """Phase (-1)^(ctrl * sum_t f_t * t) with classical (measurement-bit) exponents f_t.

    Same two-PPM gadget as Prog.cz_multi, the target Z's entering the second PPM
    as cond_pauli terms; the constant part of ctrl is a conditional Z frame update.
    """
    targets = [(q, f) for q, f in targets if not f.is_zero()]
    if not targets:
        return
    if ctrl.const:
        for q, f in targets:
            q.fz = q.fz ^ f
    if not ctrl.qubits:
        return
    t = max([q.free_at for q in ctrl.qubits] + [q.free_at - 1 for q, _ in targets] + [1])
    # the conditions must exist before the second PPM (cycle t+1)
    tc = max([prog.bit_cycle[b] for _, f in targets for b in f.bits()] + [0])
    t = max(t, tc)
    anc = prog.new_qubit(t, "+", "z")
    m1 = prog.ppm(t, {anc: "Z", **{q: "Z" for q in ctrl.qubits}})
    m2 = prog.ppm(t + 1, {anc: "X"}, cond_pauli={q: ("Z", f) for q, f in targets})
    m3 = prog.meas(t + 1, anc, "Z")
    for q, f in targets:
        q.fz = q.fz ^ (f & (m1 ^ m3))
    for q in ctrl.qubits:
        q.fz = q.fz ^ m2


def _phase_on_parity(prog: Prog, ctrl: Parity, terms: Sequence[Tuple[Parity, Expr]]) -> None:
    """Phase (-1)^(ctrl * XOR_j f_j * par_j) for parities par_j and classical f_j."""
    acc: Dict[int, Tuple[Q, Expr]] = {}
    kconst = ZERO
    for pj, f in terms:
        for q in pj.qubits:
            if id(q) in acc:
                acc[id(q)] = (q, acc[id(q)][1] ^ f)
            else:
                acc[id(q)] = (q, f)
        if pj.const:
            kconst = kconst ^ f
    tg = list(acc.values())
    # constant part: phase (-1)^(ctrl * kconst) = conditional Z^kconst on ctrl's qubits
    # (plus a global phase when ctrl.const = 1)
    if not kconst.is_zero():
        for q in ctrl.qubits:
            q.fz = q.fz ^ kconst
    _cond_cz(prog, ctrl, tg)


def unlookup(prog: Prog, addr: Sequence[Q], reg: Sequence[object], table: Sequence[int],
             n_low: Optional[int] = None) -> None:
    """Measurement-based erase of reg = table[addr] (Gidney 2019 Fig. 3)."""
    n = len(addr)
    L = len(table)
    assert L == 2 ** n
    m: Dict[int, Expr] = {}
    for j, q in enumerate(reg):
        if isinstance(q, Q):
            m[j] = prog.meas(q.free_at, q, "X")
    # fixup bit f_k = parity(m & T[k])
    f: List[Expr] = []
    for k in range(L):
        e = ZERO
        for j, mj in m.items():
            if (table[k] >> j) & 1:
                e = e ^ mj
        f.append(e)
    if n_low is None:
        n_low = n // 2
    lo, hi = list(addr[:n_low]), list(addr[n_low:])
    # binary-to-unary of the low half (Gidney 2019 Fig. 4): pos[i] = [lo == i]
    pos: List[Parity] = [P(lo[0], const=1), P(lo[0])] if n_low >= 1 else [P(const=1)]
    made: List[Tuple[Q, Parity, Parity]] = []
    for j in range(1, n_low):
        cur = list(pos)
        new_hi: List[Parity] = []
        for i in range(len(cur)):
            w = prog.and_new(P(lo[j]), cur[i])  # Fredkin onto a fresh |0>
            made.append((w, P(lo[j]), cur[i]))
            new_hi.append(P(w))
            cur[i] = cur[i] ^ P(w)
        pos = cur + new_hi
    K = len(pos)

    def leaf(c: Parity, h: int) -> None:
        _phase_on_parity(prog, c, [(pos[i], f[h * K + i]) for i in range(K)])

    if hi:
        unary_iterate(prog, hi, L // K, leaf)
    else:
        _phase_on_parity(prog, P(const=1), [(pos[i], f[i]) for i in range(K)])
    for w, a, b in reversed(made):
        prog.unand(w, a, b)
