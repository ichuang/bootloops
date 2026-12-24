"""Arithmetic primitives vs the independent simulator (exhaustive-ish small n)."""
import random, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1])); sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_gadgets import run_check
from ftqc_lppm.reference.prog import P
from ftqc_lppm.reference import arith

def field(k, off, n): return (k >> off) & ((1 << n) - 1)

def t_add(n, co):
    names = [f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)] + (["c"] if co else [])
    def build(p, q):
        arith.add_into(p, q[:n], q[n:2*n], carry_out=q[2*n] if co else None)
    def f(k):
        a, b = field(k, 0, n), field(k, n, n); s = a + b
        out = (k & ((1 << n) - 1)) | ((s % (1 << n)) << n)
        if co: out |= (((k >> 2*n) & 1) ^ (s >> n)) << 2*n
        return out
    return run_check(build, names, f, trials=25, seed=n)

def t_addconst(n, c):
    names = [f"b{i}" for i in range(n)]
    def build(p, q): arith.add_into(p, [(c >> i) & 1 for i in range(n)], q)
    return run_check(build, names, lambda k: (k + c) % (1 << n), trials=20, seed=c)

def t_gt(n):
    names = [f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)] + ["o"]
    def build(p, q): arith.gt_into(p, q[:n], q[n:2*n], q[2*n])
    def f(k):
        a, b = field(k, 0, n), field(k, n, n)
        return k ^ ((1 if b > a else 0) << 2*n)
    return run_check(build, names, f, trials=25, seed=7+n)

def t_cadd(n):
    names = ["c"] + [f"a{i}" for i in range(n)] + [f"b{i}" for i in range(n)]
    def build(p, q): arith.cadd_into(p, P(q[0]), q[1:n+1], q[n+1:2*n+1])
    def f(k):
        c, a, b = k & 1, field(k, 1, n), field(k, n+1, n)
        return (k & ((1 << (n+1)) - 1)) | (((b + c*a) % (1 << n)) << (n+1))
    return run_check(build, names, f, trials=25, seed=11+n)

if __name__ == "__main__":
    for n in (1, 2, 3):
        for co in (False, True):
            r = t_add(n, co); print("add", n, co, r); assert r > 1 - 1e-9
    for c in (0, 1, 5, 6):
        r = t_addconst(3, c); print("addconst", c, r); assert r > 1 - 1e-9
    for n in (1, 2, 3):
        r = t_gt(n); print("gt", n, r); assert r > 1 - 1e-9
    for n in (2, 3):
        r = t_cadd(n); print("cadd", n, r); assert r > 1 - 1e-9
    print("ALL PASS")
