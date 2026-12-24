"""15_gf2_matmul_12: C ^= A B over GF(2), 12 x 12.

(12,12,12) = (3,3,3) (x) (4,4,4): outer rank-23 (3,3,3) mod-2 algorithm on 4x4
blocks, inner rank-47 (4,4,4) mod-2 algorithm (Fawzi et al., Nature 610 (2022);
factor sets from github.com/deepmind/alphatensor algorithms/factorizations_f2.npz,
keys '3,3,3' and '4,4,4'; see ftqc_lppm/reference/data/alphatensor_f2_333_444.json).
The (3,3,3) rank-23 factor set is AlphaTensor's mod-2 one (Fig. 3 "Modular 23",
same rank as Laderman 1976); Laderman's own coefficients were not obtained.
Each of the 23*47 = 1,081 rank-1 terms: one and_new of (linear form of A,
linear form of B), cx_multi into the C entries it feeds, unand.
"""
from __future__ import annotations

from pathlib import Path

from ..gfmul import bilinear_accumulate, check_matmul_terms, matmul_terms_12
from ..prog import Prog

BID = "15_gf2_matmul_12"


def build(comp_root: Path) -> Prog:
    n = 12
    io = {k: [f"{k.lower()}{i}_{j}" for i in range(n) for j in range(n)] for k in ("A", "B", "C")}
    prog = Prog(io)
    terms = matmul_terms_12()
    check_matmul_terms(terms, n, trials=20)
    q = lambda k: [prog.io[f"{k}{i}_{j}"] for i in range(n) for j in range(n)]
    bilinear_accumulate(prog, terms, q("a"), q("b"), q("c"))
    assert prog.n_and == 1081, prog.n_and
    return prog
