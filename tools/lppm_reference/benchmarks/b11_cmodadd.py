"""11_ecc_p256_cmodadd: B <- (B + c*A) mod P256 (Litinski, arXiv:2306.08585, Fig. 6a, controlled).

Construction (see modarith.cmodadd_into): n temporary ANDs c AND a_i (kept for the
first addition and the comparator, i.e. both controlled), Gidney adder with
carry-out into a fresh MSB, Add(-p) on n+1 bits, MSB-controlled Add(+p) on n
bits, comparator MSB ^= [c*a > b'], NOT. n_and = 5n - 2 = 1278 at n = 256.
"""
from __future__ import annotations

from pathlib import Path

from ..modarith import cmodadd_into
from ..prog import P, Prog

BID = "11_ecc_p256_cmodadd"
P256 = 2 ** 256 - 2 ** 224 + 2 ** 192 + 2 ** 96 - 1


def build(comp_root: Path) -> Prog:
    n = 256
    io = {"A": [f"a{i}" for i in range(n)], "B": [f"b{i}" for i in range(n)], "CTRL": ["c0"]}
    prog = Prog(io)
    a = [prog.io[f"a{i}"] for i in range(n)]
    b = [prog.io[f"b{i}"] for i in range(n)]
    cmodadd_into(prog, P(prog.io["c0"]), a, b, P256)
    return prog
