"""intarith benchmarks (05 normsq, 10 kyber dot, 14 mul) at reduced size vs the
independent simulator. Inputs are random superpositions over the valid domain.
"""
import os
import random, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parent))
from ftqc_lppm.reference.prog import P, Prog
from ftqc_lppm.reference.sim import Sim, fidelity_up_to_phase
from ftqc_lppm.reference import intarith
from ftqc_lppm.reference.benchmarks import b05_normsq, b10_kyber, b14_mul


def run_dom(build, names, fn, sample_key, trials=12, seed=1, nkeys=5):
    rng = random.Random(seed)
    worst, nand = 1.0, None
    for _ in range(trials):
        prog = Prog({"R": list(names)})
        build(prog, [prog.io[n] for n in names])
        nand = prog.n_and
        comp = prog.finish("test", "test")
        keys = list({sample_key(rng) for _ in range(nkeys)})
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
    return worst, nand


def fld(k, off, n): return (k >> off) & ((1 << n) - 1)


def t_mul(n, wrong=False):
    names = [f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)] + [f"p{i}" for i in range(2 * n)]
    def build(p, q): b14_mul.build_mul(p, q[:n], q[n:2 * n], q[2 * n:])
    def f(k):
        a, b = fld(k, 0, n), fld(k, n, n)
        return k | ((a * b + (1 if wrong else 0)) % (1 << 2 * n)) << 2 * n
    samp = lambda r: r.randrange(1 << 2 * n)
    return run_dom(build, names, f, samp, seed=n)


def t_normsq(n, wrong=False):
    names = [f"p{i}" for i in range(3 * n)] + [f"y{i}" for i in range(2 * n + 2)]
    def build(p, q): b05_normsq.build_normsq(p, [q[0:n], q[n:2 * n], q[2 * n:3 * n]], q[3 * n:], n)
    def f(k):
        x, y, z = fld(k, 0, n), fld(k, n, n), fld(k, 2 * n, n)
        s = x * x + y * y + z * z + (1 if wrong else 0)
        return k | (s % (1 << 2 * n + 2)) << 3 * n
    samp = lambda r: r.randrange(1 << 3 * n)
    return run_dom(build, names, f, samp, seed=10 + n)


def t_kyber(qm, nb, nt, wrong=False):
    names = [f"a{i}_{r}" for i in range(nt) for r in range(nb)] + \
            [f"b{i}_{r}" for i in range(nt) for r in range(nb)] + [f"y{r}" for r in range(nb)]
    def build(p, q):
        A = [q[i * nb:(i + 1) * nb] for i in range(nt)]
        B = [q[nt * nb + i * nb: nt * nb + (i + 1) * nb] for i in range(nt)]
        b10_kyber.build_dot(p, A, B, q[2 * nt * nb:], qm)
    def f(k):
        a = [fld(k, i * nb, nb) for i in range(nt)]
        b = [fld(k, nt * nb + i * nb, nb) for i in range(nt)]
        s = sum(x * y for x, y in zip(a, b)) % (qm + (1 if wrong else 0))
        return k ^ (s << 2 * nt * nb)
    def samp(r):
        k = 0
        for i in range(2 * nt):
            k |= r.randrange(qm) << (i * nb)
        return k | r.randrange(1 << nb) << 2 * nt * nb
    return run_dom(build, names, f, samp, seed=qm)


def t_csub(n):
    names = ["c"] + [f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)]
    def build(p, q): intarith.csub_into(p, P(q[0]), q[1:n + 1], q[n + 1:])
    def f(k):
        c, a, b = k & 1, fld(k, 1, n), fld(k, n + 1, n)
        return (k & ((1 << n + 1) - 1)) | (((b - c * a) % (1 << n)) << n + 1)
    return run_dom(build, names, f, lambda r: r.randrange(1 << 2 * n + 1), seed=3)


if __name__ == "__main__":
    for n in (2, 3):
        r = t_csub(n); print("csub", n, r); assert r[0] > 1 - 1e-9
    for n in (2, 3, 4):
        r = t_mul(n); print("mul", n, r, "expect n_and", n + (n - 1) * 2 * n); assert r[0] > 1 - 1e-9
    for n in (2, 3):  # n=4 exceeds the sparse simulator's practical size (many held ancillas)
        r = t_normsq(n); print("normsq", n, r, "expect 3n^2-n-1 =", 3 * n * n - n - 1); assert r[0] > 1 - 1e-9
    # (5, 3, 2) takes ~20 min and >2 GB in the sparse simulator: run it with LPPM_FULL=1.
    full = os.environ.get("LPPM_FULL") == "1"
    for qm, nb, nt in ((3, 2, 2), (3, 2, 3)) + (((5, 3, 2),) if full else ()):
        r = t_kyber(qm, nb, nt); print("kyber", qm, nb, nt, r); assert r[0] > 1 - 1e-9
    # planted corruption: wrong oracles must be detected
    for name, r in (("mul", t_mul(3, True)), ("normsq", t_normsq(3, True)), ("kyber", t_kyber(5, 3, 2, True) if full else t_kyber(3, 2, 3, True))):
        print("planted-wrong", name, r); assert r[0] < 0.99
    print("ALL PASS")
