"""lookup.py gadgets vs the independent simulator (small sizes, exact phase check)."""
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_gadgets import run_check  # noqa: E402
from ftqc_lppm.reference.prog import P  # noqa: E402
from ftqc_lppm.reference import lookup, arith  # noqa: E402


def field(k, off, n):
    return (k >> off) & ((1 << n) - 1)


def t_cswap():
    names = ["c", "a0", "a1", "b0", "b1"]

    def build(p, q):
        lookup.cswap_regs(p, P(q[0], const=1), q[1:3], q[3:5])

    def f(k):
        c, a, b = k & 1, field(k, 1, 2), field(k, 3, 2)
        if c == 0:
            a, b = b, a
        return 1 * c | (a << 1) | (b << 3)
    return run_check(build, names, f, trials=25, seed=3)


def t_qroam(n, b, k, kp, d=None, seed=0):
    """QROAM forward + junk-only phase fixup (benchmark-01 shape): |x>|0> -> |x>|T[x]>."""
    rng = random.Random(seed)
    d = d or (1 << n)
    T = [rng.randrange(1 << b) for _ in range(d)]
    names = [f"x{i}" for i in range(n)] + [f"y{j}" for j in range(b)]

    def build(p, q):
        X, Y = q[:n], q[n:]
        r0, jc = lookup.qroam_clean(p, X, d, b, k, lambda x: T[x], out=list(Y))
        ext = min(1 << n, -(-d // k) * k)  # addresses whose junk may be nonzero
        lookup.phase_fixup(p, X, ext, kp, jc)

    def f(kk):
        x, y = field(kk, 0, n), field(kk, n, b)
        if x >= d:
            return kk
        return x | ((y ^ T[x]) << n)
    # domain: y = 0 (promised); run_check draws random keys, so restrict by forcing y=0 below
    return run_check_y0(build, names, f, n, seed)


def run_check_y0(build, names, f, n, seed, trials=25):
    import random as R
    from ftqc_lppm.reference.prog import Prog
    from ftqc_lppm.reference.sim import Sim, fidelity_up_to_phase
    rng = R.Random(seed)
    worst = 1.0
    for _ in range(trials):
        prog = Prog({"R": list(names)})
        qs = [prog.io[x] for x in names]
        build(prog, qs)
        comp = prog.finish("t", "t")
        keys = rng.sample(range(2 ** n), min(2 ** n, 6))
        amps = {kk: complex(rng.gauss(0, 1), rng.gauss(0, 1)) for kk in keys}
        nrm = sum(abs(a) ** 2 for a in amps.values()) ** 0.5
        amps = {kk: a / nrm for kk, a in amps.items()}
        sim = Sim(R.Random(rng.random()))
        sim.set_io_state(list(names), amps)
        sim.run(comp)
        out = sim.io_state(list(names))
        exp = {f(kk): a for kk, a in amps.items()}
        worst = min(worst, fidelity_up_to_phase(exp, out))
    return worst


def t_qroam_no_fixup(n=4, b=3, k=4, seed=1):
    """Planted corruption: omit the junk phase fixup -> must fail the exact phase check."""
    rng = random.Random(seed)
    d = 1 << n
    T = [rng.randrange(1 << b) for _ in range(d)]
    names = [f"x{i}" for i in range(n)] + [f"y{j}" for j in range(b)]

    def build(p, q):
        lookup.qroam_clean(p, q[:n], d, b, k, lambda x: T[x], out=list(q[n:]))

    def f(kk):
        x = field(kk, 0, n)
        return x | (T[x] << n)
    return run_check_y0(build, names, f, n, seed)


def t_lookup_unlookup(n, b, k, kp, seed=0):
    """QROAM compute, use output (copy to Z ^= T[x] parity bit), then measurement unlookup."""
    rng = random.Random(seed)
    d = 1 << n
    T = [rng.randrange(1 << b) for _ in range(d)]
    names = [f"x{i}" for i in range(n)] + ["z"]

    def build(p, q):
        X, z = q[:n], q[n]
        r0, jc = lookup.qroam_clean(p, X, d, b, k, lambda x: T[x])
        p.xor_into(z, P(*r0))
        m = lookup.measure_x(p, r0)
        lookup.phase_fixup(p, X, d, kp, lambda x: jc(x) ^ lookup.reg_cond(m, T[x]))

    def f(kk):
        x = field(kk, 0, n)
        return kk ^ ((bin(T[x]).count("1") & 1) << n)
    return run_check(build, names, f, trials=25, seed=seed)


def t_qrom_unary_unlookup(n, b, kp, seed=0):
    rng = random.Random(seed)
    d = 1 << n
    T = [rng.randrange(1 << b) for _ in range(d)]
    names = [f"x{i}" for i in range(n)] + [f"z{j}" for j in range(b)]

    def build(p, q):
        X, Z = q[:n], q[n:]
        th = [p.new_qubit(1, "0", "r") for _ in range(b)]
        lookup.qrom_unary(p, X, d, lambda x: T[x], th)
        arith.add_into(p, th, Z)
        m = lookup.measure_x(p, th)
        lookup.phase_fixup(p, X, d, kp, lambda x: lookup.reg_cond(m, T[x]))

    def f(kk):
        x, z = field(kk, 0, n), field(kk, n, b)
        return x | (((z + T[x]) % (1 << b)) << n)
    return run_check(build, names, f, trials=25, seed=seed)


def t_comparator(n=3, seed=2):
    """b06 comparator: r ^= [a > b]; swap(a, b) iff r."""
    names = [f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)] + ["r"]

    def build(p, q):
        A, B, r = q[:n], q[n:2 * n], q[2 * n]
        arith.gt_into(p, B, A, r)
        lookup.cswap_regs(p, P(r), A, B)

    def f(k):
        a, b, r = field(k, 0, n), field(k, n, n), (k >> 2 * n) & 1
        g = 1 if a > b else 0
        if r ^ g:  # swap is controlled by the final r (r = 0 in the benchmark)
            a, b = b, a
        return a | (b << n) | ((r ^ g) << 2 * n)
    return run_check(build, names, f, trials=30, seed=seed)


def t_alias_core(nl=2, nk=2, seed=4):
    """b03 core: keep/alt in registers; f = [keep <= sig] held; swap l<->alt; z ^= l'; undo."""
    from ftqc_lppm.reference.arith import _forward, _undo_step, neg
    names = ([f"l{i}" for i in range(nl)] + [f"k{i}" for i in range(nk)] + [f"t{i}" for i in range(nl)]
             + [f"g{i}" for i in range(nk)] + [f"z{i}" for i in range(nl)])

    def build(p, q):
        l, kq, aq, g, z = (q[:nl], q[nl:nl + nk], q[nl + nk:2 * nl + nk], q[2 * nl + nk:2 * nl + 2 * nk],
                           q[2 * nl + 2 * nk:])
        carries, steps = _forward(p, [neg(x) for x in g], kq, nk, P())
        fle = carries[nk].neg()
        lookup.cswap_regs(p, fle, l, aq)
        for i in range(nl):
            p.xor_into(z[i], P(l[i]))
        lookup.cswap_regs(p, fle, l, aq)
        for i in range(nk - 1, -1, -1):
            if steps[i] is not None:
                _undo_step(p, steps[i])

    def f(k):
        o = 0
        l = field(k, o, nl); o += nl
        kv = field(k, o, nk); o += nk
        a = field(k, o, nl); o += nl
        g = field(k, o, nk); o += nk
        z = field(k, o, nl)
        lp = a if kv <= g else l
        return (k & ((1 << o) - 1)) | ((z ^ lp) << o)
    return run_check(build, names, f, trials=30, seed=seed)


if __name__ == "__main__":
    r = t_comparator(); print("comparator", r); assert r > 1 - 1e-9
    r = t_alias_core(); print("alias core", r); assert r > 1 - 1e-9
    r = t_alias_core(2, 3, 9); print("alias core 2,3", r); assert r > 1 - 1e-9
    r = t_cswap(); print("cswap", r); assert r > 1 - 1e-9
    for (n, b, k, kp) in [(3, 2, 2, 2), (4, 3, 4, 4), (4, 2, 2, 8), (5, 2, 4, 8)]:
        r = t_qroam(n, b, k, kp, seed=n * 10 + k); print("qroam", n, b, k, kp, r); assert r > 1 - 1e-9
    r = t_qroam(4, 2, 4, 2, d=11, seed=5); print("qroam d=11", r); assert r > 1 - 1e-9
    for (n, b, k, kp) in [(3, 2, 2, 4), (4, 3, 4, 4), (5, 2, 8, 4)]:
        r = t_lookup_unlookup(n, b, k, kp, seed=n + k); print("lookup+unlookup", n, b, k, kp, r); assert r > 1 - 1e-9
    for (n, b, kp) in [(3, 2, 2), (4, 3, 4)]:
        r = t_qrom_unary_unlookup(n, b, kp, seed=n); print("qrom_unary+add+unlookup", n, b, kp, r); assert r > 1 - 1e-9
    r = t_qroam_no_fixup(); print("planted: qroam without junk fixup", r); assert r < 0.99
    print("ALL PASS")
