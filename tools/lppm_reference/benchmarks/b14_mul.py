"""14_int_mul_32: P = a*b (32 x 32 -> 64 bits, P promised |0>).

Schoolbook multiplication as 32 controlled additions: for i = 0..31, b_i controls
adding (a << i) into P (Gidney, Quantum 2, 74 (2018): controlled addition = AND the
control into each addend bit + Gidney adder, uncomputed by measurement).
  * i = 0: P is all-zero, so the controlled addition is a controlled copy
    P[0:32] ^= b_0 * a: 32 Toffolis (no adder needed).
  * i >= 1: cadd_into(b_i, a, P[i:i+32], carry_out=P[i+32]); P[i+32] is still 0
    because the partial product sum_{j<i} b_j a 2^j < 2^{i+32}, so XORing the carry
    into it is the same as adding. Cost 32 (control ANDs) + 32 (32-bit adder with
    carry-out) = 64 ANDs.
Total 32 + 31*64 = 2016 ANDs.
"""
from __future__ import annotations

from pathlib import Path
from typing import Sequence

from ..arith import cadd_into
from ..intarith import ccopy_into
from ..prog import P, Prog, Q

BID = "14_int_mul_32"
N = 32


def build_mul(prog: Prog, A: Sequence[Q], B: Sequence[Q], Pr: Sequence[Q]) -> None:
    n = len(A)
    ccopy_into(prog, P(B[0]), A, Pr[0:n])
    for i in range(1, len(B)):
        cadd_into(prog, P(B[i]), A, Pr[i:i + n], carry_out=Pr[i + n])


def build(comp_root: Path) -> Prog:
    io = {"A": [f"a{i}" for i in range(N)], "B": [f"b{i}" for i in range(N)],
          "P": [f"p{i}" for i in range(2 * N)]}
    prog = Prog(io)
    build_mul(prog, [prog.io[f"a{i}"] for i in range(N)], [prog.io[f"b{i}"] for i in range(N)],
              [prog.io[f"p{i}"] for i in range(2 * N)])
    return prog
