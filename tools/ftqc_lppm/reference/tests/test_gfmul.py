"""gfmul (benchmarks 13, 15): classical bilinear checks + small-size simulator checks."""
from __future__ import annotations

import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

from test_gadgets import run_check  # noqa: E402
from ftqc_lppm.reference import gfmul as G  # noqa: E402

M24 = (1 << 24) | 0x1B
M4 = 0b10011      # x^4 + x + 1
M5 = 0b100101     # x^5 + x^2 + 1


def test_hoo20_table5_reproduced():
    for n, v in G.HOO20_TABLE5.items():
        assert G.tof_count(n) == v, n
    assert G.tof_count(24) == 189


def test_karatsuba_terms_unreduced():
    rng = random.Random(3)
    for n in (1, 2, 3, 5, 6, 7, 11, 24):
        t = G.karatsuba_terms(n)
        assert len(t) == G.tof_count(n)
        for _ in range(300):
            a, b = rng.getrandbits(n), rng.getrandbits(n)
            assert G.eval_terms(t, a, b) == G.clmul(a, b)


def test_gf24_mult_terms_and_chain():
    G.check_gf_terms(M24, trials=3000)
    steps, final, exps = G.flt_chain(24)
    assert len(steps) == 7 and exps[final] == 23
    # classical replay of the chain (with Frobenius folded into operand a)
    rng = random.Random(5)
    terms = G.gf_mul_terms(M24)
    sq1 = G.frob_matrix(M24, 1)
    for x in [0, 1] + [rng.getrandbits(24) for _ in range(200)]:
        f = {0: x}
        for dst, src, pw, mul in steps:
            rows = G.frob_matrix(M24, pw)
            a_eff = sum((bin(rows[i] & f[src]).count("1") & 1) << i for i in range(24))
            f[dst] = G.eval_terms(terms, a_eff, f[mul])
        inv = sum((bin(sq1[i] & f[final]).count("1") & 1) << i for i in range(24))
        assert inv == G.gf_inv(x, M24)
        assert x == 0 or G.gf_mul(x, inv, M24) == 1


def test_planted_bad_term_detected():
    terms = G.gf_mul_terms(M24)
    bad = list(terms)
    a, b, o = bad[17]
    bad[17] = (a, b, o ^ 1)
    rng = random.Random(1)
    assert any(G.eval_terms(bad, x, y) != G.gf_mul(x, y, M24)
               for x, y in ((rng.getrandbits(24), rng.getrandbits(24)) for _ in range(50)))


def test_matmul_factors_and_composition():
    t3 = G.matmul_terms_square(3, *G.load_factors("3,3,3"))
    t4 = G.matmul_terms_square(4, *G.load_factors("4,4,4"))
    assert len(t3) == 23 and len(t4) == 47
    G.check_matmul_terms(t3, 3, 300)
    G.check_matmul_terms(t4, 4, 300)
    G.check_matmul_terms(G.kron_terms(t3, 3, t3, 3), 9, 50)
    t12 = G.matmul_terms_12()
    assert len(t12) == 1081
    G.check_matmul_terms(t12, 12, 60)


def _inv_sim(m, n, trials=12):
    names = [f"x{i}" for i in range(n)] + [f"y{i}" for i in range(n)]

    def build(p, q):
        G.gf_inverse_into(p, q[:n], q[n:], m)

    def f(k):
        x, y = k & ((1 << n) - 1), k >> n
        return x | ((y ^ G.gf_inv(x, m)) << n)
    return run_check(build, names, f, trials=trials, seed=n)


def test_sim_gf16_inverse():
    assert _inv_sim(M4, 4) > 1 - 1e-9


def test_sim_gf32_inverse_odd_split():
    assert _inv_sim(M5, 5) > 1 - 1e-9


def test_sim_matmul_3x3():
    t3 = G.matmul_terms_square(3, *G.load_factors("3,3,3"))
    names = [f"a{i}" for i in range(9)] + [f"b{i}" for i in range(9)] + [f"c{i}" for i in range(9)]

    def build(p, q):
        G.bilinear_accumulate(p, t3, q[:9], q[9:18], q[18:])

    def f(k):
        A, B, C = k & 511, (k >> 9) & 511, k >> 18
        return A | (B << 9) | ((C ^ G.matmul_naive(A, B, 3)) << 18)
    assert run_check(build, names, f, trials=10, seed=9) > 1 - 1e-9

    def bad_build(p, q):  # planted: drop one rank-1 term
        G.bilinear_accumulate(p, t3[1:], q[:9], q[9:18], q[18:])
    assert run_check(bad_build, names, f, trials=10, seed=9) < 0.99


if __name__ == "__main__":
    for name, fn in list(globals().items()):
        if name.startswith("test_"):
            fn()
            print("PASS", name)
