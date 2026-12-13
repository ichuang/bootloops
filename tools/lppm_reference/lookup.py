"""Table lookup (QROM / QROAM) and measurement-based unlookup.

Sources (Berry, Gidney, Motta, McClean, Babbush, Quantum 3, 208 (2019), arXiv 1902.02134v4;
"BGMMB19"):

* qroam_clean: App. "Cost of computing table lookups assisted by clean ancillae" (Theorem,
  "clean QROAM"). Registers r_0..r_{k-1} (b qubits each, clean |0>) receive a table lookup on
  the high address bits h (entry for r_l at h is f(h*k + l)); then b(k-1) controlled swaps
  driven by the low log k address bits move r_l into r_0. r_1..r_{k-1} are then measured in the
  X basis right away ("they can be measured now instead of later"); their phase fixup is
  returned (as a classical function of the address) to be applied by the unlookup.
  The inner lookup is Babbush et al. (2018) unary iteration (library `unary_iterate`,
  2^n - 2 ANDs uncontrolled), where the paper's count uses ceil(d/k).
* phase_fixup: App. "Efficient uncomputation of table lookups using measurement based
  uncomputation", Fig. "unlookupc" (clean ancillae): one-hot encode the low log k' address
  bits by controlled swaps (k'-1 Toffolis; here k'-2 because the first swap acts on the
  constant |1> of r_0, which makes it a CNOT), apply the phases with a lookup over the high
  bits targeting the one-hot qubits in the X basis (here: classically conditioned CZ from the
  lookup control onto u_s, which is H.CNOT.H), and erase the one-hot register with
  measurements and Cliffords (paper Figs. qrom -> qromclif; library `unand`).
* cswap: one Toffoli per qubit pair (BGMMB19 clean-QROAM proof, "b(k-1)" controlled swaps):
  w = ctrl AND (a XOR b); a ^= w; b ^= w; w uncomputed by measurement (a XOR b unchanged).
"""
from __future__ import annotations

from typing import Callable, Dict, List, Optional, Sequence, Tuple

from .expr import ONE, Expr
from .prog import P, Parity, Prog, Q
from .unary import unary_iterate


# ----------------------------------------------------------------------------- basic gadgets
def cswap(prog: Prog, ctrl: Parity, a: Q, b: Q) -> None:
    """Swap a, b iff ctrl (1 AND)."""
    pab = P(a, b)
    w = prog.and_new(ctrl, pab)
    prog.cx_multi(P(w), [a, b])
    prog.unand(w, ctrl, pab)


def cswap_regs(prog: Prog, ctrl: Parity, A: Sequence[Q], B: Sequence[Q]) -> None:
    assert len(A) == len(B)
    for a, b in zip(A, B):
        cswap(prog, ctrl, a, b)


def xor_exprs(es: Sequence[Expr]) -> Expr:
    terms = []
    for e in es:
        terms.extend(e.terms)
    return Expr(terms)


def cz_cond(prog: Prog, ctrl: Parity, items: Sequence[Tuple[Q, Expr]]) -> None:
    """Phase (-1)^(ctrl * XOR_s cond_s * u_s): CZ(ctrl, u_s) classically conditioned on cond_s.

    One ancilla, 2 cycles (cz_multi with each target's Z conditioned on its classical bit).
    """
    items = [(u, c) for u, c in items if not c.is_zero()]
    if not items:
        return
    if ctrl.const:
        for u, c in items:
            u.fz = u.fz ^ c
    if not ctrl.qubits:
        return
    t_ready = 0
    for _, c in items:
        for b in c.bits():
            t_ready = max(t_ready, prog.bit_cycle[b])
    t = max([q.free_at for q in ctrl.qubits] + [u.free_at - 1 for u, _ in items] + [1, t_ready])
    anc = prog.new_qubit(t, "+", "z")
    m1 = prog.ppm(t, {anc: "Z", **{q: "Z" for q in ctrl.qubits}})
    m2 = prog.ppm(t + 1, {anc: "X"}, cond_pauli={u: ("Z", c) for u, c in items})
    m3 = prog.meas(t + 1, anc, "Z")
    for u, c in items:
        u.fz = u.fz ^ (c & (m1 ^ m3))
    for q in ctrl.qubits:
        q.fz = q.fz ^ m2


def measure_x(prog: Prog, qs: Sequence[Q]) -> List[Expr]:
    """X-measure qubits (eager measurement for a later phase fixup); returns outcome exprs."""
    out = []
    for q in qs:
        t = max(q.free_at, q.last_ppm, 1)
        out.append(prog.meas(t, q, "X"))
    return out


# ----------------------------------------------------------------------------- lookups
class LazyRegs:
    """Clean |0> output qubits allocated just before their first write."""

    def __init__(self, prog: Prog, k: int, b: int, preset: Optional[List[Q]] = None) -> None:
        self.prog = prog
        self.q: List[List[Optional[Q]]] = [[None] * b for _ in range(k)]
        if preset is not None:
            self.q[0] = list(preset)

    def get(self, i: int, j: int, t: int) -> Q:
        if self.q[i][j] is None:
            self.q[i][j] = self.prog.new_qubit(max(t, 1), "0", "r")
        return self.q[i][j]  # type: ignore[return-value]


def qrom_unary(prog: Prog, addr: Sequence[Q], L: int, table: Callable[[int], int], out: Sequence[Q]) -> None:
    """out ^= table(x) by unary iteration (Babbush et al. 2018): leaf = multi-target CNOT."""
    def leaf(c: Parity, x: int) -> None:
        v = table(x)
        prog.cx_multi(c, [out[j] for j in range(len(out)) if (v >> j) & 1])
    unary_iterate(prog, addr, L, leaf)


def qrom_unary_new(prog: Prog, addr: Sequence[Q], L: int, table: Callable[[int], int], b: int) -> List[Q]:
    """Fresh b-qubit register holding table(x) (unary iteration; qubits allocated at first write)."""
    regs = LazyRegs(prog, 1, b)

    def leaf(c: Parity, x: int) -> None:
        t = max(q.free_at for q in c.qubits)
        v = table(x)
        prog.cx_multi(c, [regs.get(0, j, t) for j in range(b) if (v >> j) & 1])
    unary_iterate(prog, addr, L, leaf)
    t0 = max([q.free_at for q in addr] + [1])
    return [regs.get(0, j, t0) for j in range(b)]


def swap_perm(k: int, l: int) -> List[int]:
    """Position p -> original register index after the BGMMB19 swap network for low bits l."""
    regs = list(range(k))
    lk = k.bit_length() - 1
    for j in range(lk - 1, -1, -1):
        if (l >> j) & 1:
            for i in range(1 << j):
                regs[i], regs[i + (1 << j)] = regs[i + (1 << j)], regs[i]
    return regs


def qroam_clean(prog: Prog, addr: Sequence[Q], d: int, b: int, k: int, table: Callable[[int], int],
                out: Optional[List[Q]] = None) -> Tuple[List[Q], Callable[[int], Expr]]:
    """BGMMB19 clean QROAM: returns (r_0 holding table(x), junk_cond(x)).

    junk_cond(x) is the phase-fixup bit (Expr of measurement outcomes) owed to address x
    after the eager X measurement of r_1..r_{k-1}.
    """
    lk = k.bit_length() - 1
    assert 1 << lk == k and k >= 2
    low, high = list(addr[:lk]), list(addr[lk:])
    Lh = -(-d // k)
    regs = LazyRegs(prog, k, b, out)

    def leaf(c: Parity, h: int) -> None:
        t = max(q.free_at for q in c.qubits)
        tg = []
        for i in range(k):
            x = h * k + i
            if x >= d:
                continue
            v = table(x)
            for j in range(b):
                if (v >> j) & 1:
                    tg.append(regs.get(i, j, t))
        prog.cx_multi(c, tg)

    if high:
        unary_iterate(prog, high, Lh, leaf)
    else:
        raise ValueError("k must be < d")
    # any never-written qubit still needs to exist (clean |0>) for the swaps
    t0 = max([q.free_at for q in addr] + [1])
    R = [[regs.get(i, j, t0) for j in range(b)] for i in range(k)]
    # swap network S (k-1 register swaps): moves r_l to r_0
    for j in range(lk - 1, -1, -1):
        for i in range(1 << j):
            cswap_regs(prog, P(low[j]), R[i], R[i + (1 << j)])
    # eager X measurement of the junk registers r_1..r_{k-1}
    m = [None] + [measure_x(prog, R[p]) for p in range(1, k)]

    def junk_cond(x: int) -> Expr:
        h, l = x >> lk, x & (k - 1)
        perm = swap_perm(k, l)
        es = []
        for p in range(1, k):
            src = h * k + perm[p]
            if src >= d:
                continue
            v = table(src)
            for j in range(b):
                if (v >> j) & 1:
                    es.append(m[p][j])  # type: ignore[index]
        return xor_exprs(es)

    return R[0], junk_cond


def reg_cond(meas: Sequence[Expr], v: int) -> Expr:
    """Phase-fixup bit owed after X-measuring a register that held value v."""
    return xor_exprs([meas[j] for j in range(len(meas)) if (v >> j) & 1])


def phase_fixup(prog: Prog, addr: Sequence[Q], d: int, kp: int, cond: Callable[[int], Expr]) -> None:
    """Apply (-1)^{cond(x)} on address x < d (BGMMB19 unlookup Fig. 'unlookupc', clean ancillae).

    After a QROAM with block size k, pass d = ceil(d_table/k)*k: addresses past the table end
    inside the last block still see junk registers.
    """
    lk = kp.bit_length() - 1
    assert 1 << lk == kp and kp >= 2
    low, high = list(addr[:lk]), list(addr[lk:])
    # one-hot u of the low bits: u_0 = 1 then controlled swaps; level 0 acts on the constant |1>
    u: List[Optional[Q]] = [None] * kp
    u[0] = prog.copy_new(P(low[0], const=1))
    u[1] = prog.copy_new(P(low[0]))
    steps = []
    for j in range(1, lk):
        for i in range(1 << j):
            ui = u[i]
            w = prog.and_new(P(low[j]), P(ui))      # u_{i+2^j} = l_j & u_i  (swap with |0>)
            prog.xor_into(ui, P(w))                 # u_i ^= u_{i+2^j}
            u[i + (1 << j)] = w
            steps.append((i, j))
    U: List[Q] = u  # type: ignore[assignment]
    Lh = -(-d // kp)

    def leaf(c: Parity, h: int) -> None:
        items = []
        for s in range(kp):
            x = h * kp + s
            if x < d:
                items.append((U[s], cond(x)))
        cz_cond(prog, c, items)

    unary_iterate(prog, high, Lh, leaf)
    # erase the one-hot register with Cliffords + measurement (paper Fig. qromclif)
    for (i, j) in reversed(steps):
        w = U[i + (1 << j)]
        prog.xor_into(U[i], P(w))
        prog.unand(w, P(low[j]), P(U[i]))
    prog.uncopy(U[1], P(low[0]))
    prog.uncopy(U[0], P(low[0], const=1))
