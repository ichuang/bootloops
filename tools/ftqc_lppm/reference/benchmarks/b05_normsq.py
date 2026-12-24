"""05_chemistry_normsq3d_16: y = px^2 + py^2 + pz^2 (n = 16, Y = 34 bits, promised |0>).

Reference: Su, Berry, Wiebe, Rubin, Babbush, PRX Quantum 2, 040332 (2021),
arXiv:2105.12767, Appendix "Complexity of binary squaring", Lemma "Summing triple
squares": 3n^2 - n - 1 Toffolis (= 751 at n = 16).

Construction as in the lemma's proof:
  p^2 = sum_j p_j 4^j + sum_{j>k} p_j p_k 2^{j+k+1}       (Eq. evenodd, Sigma_1..Sigma_4)
  * the 3 n(n-1)/2 cross products p_j p_k (j>k) are computed with one Toffoli each;
    diagonal terms p_j p_j = p_j are free;
  * levels (powers of two) are processed from low to high; the m bits at a level
    (own bits plus carries from the level below) are summed with floor(m/2) Toffolis
    (full adders on 3 bits, a half adder on a final pair), leaving one bit and
    passing floor(m/2) carries up ("completely summing" at the last levels);
  * the single bit left at level k is XORed into y_k (linear, no Toffoli);
  * all products and carries are then uncomputed by measurement (no Toffolis), as
    the paper does when it keeps these qubits for Toffoli-free uncomputation.
Free choices not fixed by the paper (no effect on the Toffoli count): order in which
bits within a level are grouped (FIFO: own bits, then carries; a sum bit goes to the
back of the queue).
"""
from __future__ import annotations

from pathlib import Path
from typing import List, Sequence

from ..intarith import ColumnSummer
from ..prog import P, Prog, Q

BID = "05_chemistry_normsq3d_16"
N = 16


def build_normsq(prog: Prog, regs: Sequence[Sequence[Q]], Y: Sequence[Q], n: int) -> ColumnSummer:
    cs = ColumnSummer(prog)
    carries: List = []
    for L in range(len(Y)):
        bits = []
        for p in regs:
            if L % 2 == 0 and L // 2 < n:
                bits.append(P(p[L // 2]))
            for j in range(n):
                k = L - 1 - j
                if 0 <= k < j:
                    bits.append(cs.product(P(p[j]), P(p[k])))
        bits += carries
        out, carries = cs.sum_level(bits)
        if out is not None:
            prog.xor_into(Y[L], out)
    assert not carries, "output register too narrow"
    cs.uncompute()
    return cs


def build(comp_root: Path) -> Prog:
    io = {"PX": [f"px{i}" for i in range(N)], "PY": [f"py{i}" for i in range(N)],
          "PZ": [f"pz{i}" for i in range(N)], "Y": [f"y{i}" for i in range(2 * N + 2)]}
    prog = Prog(io)
    regs = [[prog.io[f"{c}{i}"] for i in range(N)] for c in ("px", "py", "pz")]
    Y = [prog.io[f"y{i}"] for i in range(2 * N + 2)]
    cs = build_normsq(prog, regs, Y, N)
    prog.note = {"n_products": cs.n_prod_tof, "n_sum": cs.n_sum_tof}
    return prog
