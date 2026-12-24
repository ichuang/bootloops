"""Directed checks for boundary behaviour found by the P9 mutation audit.

1. unary_iterate visits exactly the leaves 0..L-1, accepts L = 1, and spends one AND per visited
   internal node (the hi >= L branch matters only when L is not a power of two).
2. parse_slp returns the input and output names of a synthetic straight-line program.
3. The norm-squared column summer's counters add up to the program's AND count.
4. Frame algebra: a Pauli frame that is not yet applicable (its bits are not ready) is carried
   through ppm, cx_multi and modarith._cond_cz by XOR, never by OR (no spurious products).
5. Scheduling floors: work on qubits that are free at cycle 1 starts at cycle 1 (alloc_zero,
   gf2logic._t, qroam_clean's untouched registers), and _cond_cz waits for a late target.
6. Expr equality and the unary_iterate range assertion.
"""
from pathlib import Path

from ftqc_lppm.reference.prog import P, Prog
from ftqc_lppm.reference.unary import unary_iterate
from ftqc_lppm.reference.gf2logic import parse_slp
from ftqc_lppm.reference import gf2logic, modarith
from ftqc_lppm.reference.expr import Expr, ZERO
from ftqc_lppm.reference.intarith import alloc_zero
from ftqc_lppm.reference.lookup import qroam_clean


def unary_counts():
    for n in (1, 2, 3, 4):
        for L in range(1, 2 ** n + 1):
            for ctrl in (False, True):
                names = [f"a{i}" for i in range(n)] + ["c"]
                prog = Prog({"R": names})
                addr = [prog.io[f"a{i}"] for i in range(n)]
                seen = []
                c = P(prog.io["c"]) if ctrl else None
                unary_iterate(prog, addr, L, lambda par, x: seen.append(x), ctrl=c)
                assert seen == list(range(L)), (n, L, seen)
                # one AND per visited internal node: ceil(L / 2^(j+1)) nodes at level j; the
                # uncontrolled root (level n-1) needs none. Equals L-1 (L-2) when L = 2^n.
                lv = [-(-L // 2 ** (j + 1)) for j in range(n)]
                want = sum(lv) if ctrl else sum(lv[:-1])
                assert prog.n_and == want, (n, L, ctrl, prog.n_and, want)


def slp():
    text = "\n".join(["2 inputs", "U0 U1", "1 outputs", "S0", "begin", "T1 = U0 x U1", "S0 = T1 + U0", "end"])
    ins, outs, gates = parse_slp(text)
    assert ins == ["U0", "U1"] and outs == ["S0"] and gates == [("T1", "x", "U0", "U1"), ("S0", "+", "T1", "U0")]


def normsq_counters():
    from ftqc_lppm.reference.benchmarks import b05_normsq
    n = 3
    names = [f"p{i}" for i in range(3 * n)] + [f"y{i}" for i in range(2 * n + 2)]
    prog = Prog({"R": names})
    regs = [[prog.io[f"p{i * n + j}"] for j in range(n)] for i in range(3)]
    Y = [prog.io[f"y{i}"] for i in range(2 * n + 2)]
    cs = b05_normsq.build_normsq(prog, regs, Y, n)
    assert cs.n_sum_tof + cs.n_prod_tof == prog.n_and, (cs.n_sum_tof, cs.n_prod_tof, prog.n_and)
    assert cs.n_sum_tof > 0 and cs.n_prod_tof > 0


def _pending(prog, name, cycle=10 ** 6):
    prog.bit_cycle[name] = cycle  # a bit "measured" far in the future: never ready, never settled
    return Expr.bit(name)


def _linear(e):
    return all(len(t) == 1 for t in e.terms)


def frames():
    prog = Prog({"R": ["a", "b"]})
    a, b = prog.io["a"], prog.io["b"]
    a.fx, b.fx = _pending(prog, "za"), _pending(prog, "zb")
    out = prog.ppm(1, {a: "Z", b: "Z"})
    assert _linear(out) and {frozenset(["za"]), frozenset(["zb"])} <= out.terms, out.render()

    prog = Prog({"R": ["c", "t"]})
    c, t = prog.io["c"], prog.io["t"]
    t.fx = _pending(prog, "zt")
    prog.cx_multi(P(c), [t])
    assert _linear(t.fx) and frozenset(["zt"]) in t.fx.terms and len(t.fx.terms) == 3, t.fx.render()

    prog = Prog({"R": ["c", "t"]})
    c, t = prog.io["c"], prog.io["t"]
    t.fz = _pending(prog, "zt")
    prog.bit_cycle["ff"] = 1
    modarith._cond_cz(prog, P(c), [(t, Expr.bit("ff"))])
    assert frozenset(["zt"]) in t.fz.terms and max(len(m) for m in t.fz.terms) == 2, t.fz.render()


def floors():
    prog = Prog({"R": ["x"]})
    assert alloc_zero(prog, []).free_at == 1
    x = prog.io["x"]
    x.free_at = 5
    assert alloc_zero(prog, [x]).free_at == 4
    assert gf2logic._t(P()) == 1 and gf2logic._t(P(x)) == 5

    prog = Prog({"R": ["a0", "a1"]})
    addr = [prog.io["a0"], prog.io["a1"]]
    qroam_clean(prog, addr, 3, 2, 2, lambda v: 0)  # zero table: the high bit is never touched
    inits = [op for op in prog._c(1)["alloc"] if op["op"] == "INIT"]
    assert len(inits) == 4, inits  # all k*b = 4 registers allocated at cycle 1

    prog = Prog({"R": ["c", "t"]})
    c, t = prog.io["c"], prog.io["t"]
    t.free_at = 6  # target busy until cycle 6, control free at 1
    prog.bit_cycle["ff"] = 1
    modarith._cond_cz(prog, P(c), [(t, Expr.bit("ff"))])  # must schedule its target PPM at cycle >= 6


def expr_and_asserts():
    a, b = Expr.bit("a"), Expr.bit("b")
    assert a ^ b == b ^ a and (a ^ a) == ZERO and not (a == b)
    assert (a | b) == a ^ b ^ (a & b)
    prog = Prog({"R": ["q0", "q1"]})
    try:
        unary_iterate(prog, [prog.io["q0"], prog.io["q1"]], 5, lambda c, x: None)
    except AssertionError:
        pass
    else:
        raise SystemExit("FAIL: unary_iterate accepted L = 5 > 2^2")


unary_counts()
slp()
normsq_counters()
frames()
floors()
expr_and_asserts()
print("directed PASS")
