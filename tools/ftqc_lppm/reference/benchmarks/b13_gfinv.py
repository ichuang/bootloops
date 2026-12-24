"""13_gf2_inversion_24: Y ^= X^{-1} in GF(2^24), m = x^24 + x^4 + x^3 + x + 1 (0^{-1} = 0).

Banegas-Bernstein-van Hoof-Lange, TCHES 2021(1) 451-472, Alg. 2 (FLT / Itoh-Tsujii):
n-1 = 23 = 2^4+2^2+2^1+2^0, k1 = 4, t = 4 -> 7 multiplications to compute
f^{2^23-1}, one squaring gives f^{-1}, XOR it into Y (instead of Alg. 2 line 17's
MODMULT, since the benchmark is inversion), then uncompute (7 multiplications).
Multiplier: van Hoof 2020 Karatsuba (k = ceil(n/2)), M(24) = 189 products.
Squarings (Frobenius, linear) are folded into the operand parities of the next
multiplication / of the final XOR (no separate CNOT network).
Target: 14 * 189 = 2,646 ANDs.
"""
from __future__ import annotations

from pathlib import Path

from ..gfmul import gf_inverse_into
from ..prog import Prog

BID = "13_gf2_inversion_24"
M24 = (1 << 24) | 0x1B  # 0x100001b


def build(comp_root: Path) -> Prog:
    io = {"X": [f"x{i}" for i in range(24)], "Y": [f"y{i}" for i in range(24)]}
    prog = Prog(io)
    gf_inverse_into(prog, [prog.io[f"x{i}"] for i in range(24)], [prog.io[f"y{i}"] for i in range(24)], M24)
    assert prog.n_and == 2646, prog.n_and
    return prog
