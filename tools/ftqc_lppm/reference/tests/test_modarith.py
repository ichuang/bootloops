"""modarith (Litinski modadd / cmodadd, Gidney lookup + unlookup) vs the independent simulator.

Inputs are random superpositions over the VALID domain (x, y < p), exact phase check.
A planted corruption (wrong modulus) must fail.
"""
from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from ftqc_lppm.reference.prog import P, Prog  # noqa: E402
from ftqc_lppm.reference.sim import Sim, fidelity_up_to_phase  # noqa: E402
from ftqc_lppm.reference import modarith  # noqa: E402


def check(build, names, fn, domain, trials=30, seed=1, nkeys=5):
    rng = random.Random(seed)
    worst = 1.0
    n_and = None
    for _ in range(trials):
        prog = Prog({"R": list(names)})
        qs = [prog.io[x] for x in names]
        build(prog, qs)
        n_and = prog.n_and
        comp = prog.finish("test", "test")
        keys = rng.sample(domain, min(len(domain), nkeys))
        amps = {k: complex(rng.gauss(0, 1), rng.gauss(0, 1)) for k in keys}
        nrm = sum(abs(a) ** 2 for a in amps.values()) ** 0.5
        amps = {k: a / nrm for k, a in amps.items()}
        sim = Sim(random.Random(rng.random()))
        sim.set_io_state(list(names), amps)
        sim.run(comp)
        out = sim.io_state(list(names))
        exp = {}
        for k, a in amps.items():
            kk = fn(k)
            exp[kk] = exp.get(kk, 0) + a
        worst = min(worst, fidelity_up_to_phase(exp, out))
    return worst, n_and


def fld(k, off, n):
    return (k >> off) & ((1 << n) - 1)


def t_modadd(n, p, pfun=None, seed=0):
    names = [f"x{i}" for i in range(n)] + [f"y{i}" for i in range(n)]
    dom = [x | (y << n) for x in range(p) for y in range(p)]
    def build(pr, q):
        modarith.modadd_into(pr, q[:n], q[n:], pfun or p)
    def f(k):
        x, y = fld(k, 0, n), fld(k, n, n)
        return x | (((x + y) % p) << n)
    return check(build, names, f, dom, seed=seed + 100 * n + p)


def t_cmodadd(n, p, seed=0):
    names = ["c"] + [f"x{i}" for i in range(n)] + [f"y{i}" for i in range(n)]
    dom = [c | (x << 1) | (y << (n + 1)) for c in (0, 1) for x in range(p) for y in range(p)]
    def build(pr, q):
        modarith.cmodadd_into(pr, P(q[0]), q[1:n + 1], q[n + 1:], p)
    def f(k):
        c, x, y = k & 1, fld(k, 1, n), fld(k, n + 1, n)
        return (k & ((1 << (n + 1)) - 1)) | (((y + c * x) % p) << (n + 1))
    return check(build, names, f, dom, seed=seed + 7 * n + p)


def t_winmodadd(w, n, p, table, n_low=None, seed=0, fix_table=None):
    names = [f"k{i}" for i in range(w)] + [f"y{i}" for i in range(n)]
    dom = [k | (y << w) for k in range(2 ** w) for y in range(p)]
    def build(pr, q):
        addr, y = q[:w], q[w:]
        reg = modarith.lookup_new(pr, addr, table, n)
        modarith.modadd_into(pr, reg, y, p)
        modarith.unlookup(pr, addr, reg, fix_table or table, n_low=n_low)
    def f(k):
        kk, y = fld(k, 0, w), fld(k, w, n)
        return kk | (((y + table[kk]) % p) << w)
    return check(build, names, f, dom, seed=seed + 31 * w + p, nkeys=6)


if __name__ == "__main__":
    for n, p in [(2, 3), (3, 5), (3, 7), (4, 9), (4, 11), (4, 13), (5, 17), (5, 29)]:
        r, a = t_modadd(n, p); print("modadd", n, p, r, "n_and", a, "4n-2 =", 4 * n - 2); assert r > 1 - 1e-9 and a == 4 * n - 2
    for n, p in [(2, 3), (3, 5), (3, 7), (4, 11), (4, 13)]:
        r, a = t_cmodadd(n, p); print("cmodadd", n, p, r, "n_and", a, "5n-2 =", 5 * n - 2); assert r > 1 - 1e-9 and a == 5 * n - 2
    rng = random.Random(5)
    for w, n, p, nl in [(2, 3, 7, None), (3, 3, 5, None), (3, 4, 13, None), (3, 4, 11, 2), (4, 4, 13, None), (4, 4, 11, 1), (5, 3, 7, None), (5, 4, 13, 3), (2, 3, 7, 0), (3, 4, 11, 0)]:
        c = rng.randrange(1, p)
        table = [(i * c) % p for i in range(2 ** w)]
        r, a = t_winmodadd(w, n, p, table, n_low=nl); print("winmodadd", w, n, p, nl, r, "n_and", a); assert r > 1 - 1e-9
    # planted corruption: wrong modulus must fail
    r, _ = t_modadd(4, 13, pfun=11); print("planted (p=11 vs 13)", r); assert r < 0.99
    # planted corruption: phase fixup computed from a wrong table must fail
    table = [(i * 5) % 13 for i in range(32)]
    bad = list(table); bad[7] ^= 1
    r, _ = t_winmodadd(5, 4, 13, table, fix_table=bad); print("planted (bad fixup)", r); assert r < 0.99
    print("ALL PASS")
