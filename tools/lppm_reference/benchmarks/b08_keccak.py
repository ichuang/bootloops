"""08_keccak_round_1600: out-of-place Keccak-f[1600] round 0 (FIPS 202), Y = iota(chi(pi(rho(theta(X))))).

Chi cost per Amy, Matteo, Gheorghiu, Mosca, Parent, Schanck (SAC 2016, arXiv:1603.09383) §6.1:
one Toffoli per state bit, 25w = 1600. Since Y starts |0> and X is preserved, each output bit
Y[x,y,z] = B[x,y,z] ^ (NOT B[x+1,y,z] AND B[x+2,y,z]), where B = pi(rho(theta(X))) is a parity of
11 X bits. The linear part is XORed into Y (xor_into) and the AND by toffoli_into with parity
operands; theta/rho/pi are never applied in place. iota (RC[0] = 1) is a free X on lane (0,0) bit 0.
"""
from __future__ import annotations

from pathlib import Path

from ..gf2logic import RC, keccak_linear_sets, kidx, toffoli_into
from ..prog import P, Prog

BID = "08_keccak_round_1600"


def chi_layer(prog: Prog, xs, ys, lin_sets, lanes, rc_bits) -> None:
    """lanes: list of rows; each row is a list of output indices o_0..o_{r-1} (chi ring).

    ys[o_a] = B[o_a] ^ (~B[o_{a+1}] & B[o_{a+2}]) ^ rc_bits[o_a]."""
    Bp = [P(*[xs[i] for i in sorted(s)]) for s in lin_sets]
    for row in lanes:
        r = len(row)
        for a in range(r):
            o, o1, o2 = row[a], row[(a + 1) % r], row[(a + 2) % r]
            prog.xor_into(ys[o], Bp[o] ^ P(const=rc_bits.get(o, 0)))
            toffoli_into(prog, ys[o], Bp[o1].neg(), Bp[o2])  # = Prog.toffoli_into, operand order per gf2logic.and_order


def build(comp_root: Path) -> Prog:
    io = {"X": [f"x{i}" for i in range(1600)], "Y": [f"y{i}" for i in range(1600)]}
    prog = Prog(io, prefix="_")  # avoid ancilla names (x1, c2, ...) colliding with I/O names x0../y0..
    xs = [prog.io[f"x{i}"] for i in range(1600)]
    ys = [prog.io[f"y{i}"] for i in range(1600)]
    lanes = [[kidx(x, y, z) for x in range(5)] for y in range(5) for z in range(64)]
    rc = {kidx(0, 0, z): 1 for z in range(64) if (RC[0] >> z) & 1}
    chi_layer(prog, xs, ys, keccak_linear_sets(), lanes, rc)
    assert prog.n_and == 1600
    return prog
