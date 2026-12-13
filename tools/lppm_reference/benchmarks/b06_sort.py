"""06_antisym_sort_8x8: bitonic network of 24 comparators (SPEC order).

Comparator (a, b): r_s ^= [arr[a] > arr[b]] by the n-Toffoli inequality test (Berry et al.,
Quantum 3, 208 (2019), App. on addition/inequality tests; library arith.gt_into = carry of
NOT(arr[b]) + arr[a], n = 8 ANDs, measurement uncompute), then a controlled swap of the two
8-bit registers controlled by r_s, one Toffoli per bit (Fredkin as AND of r_s with a XOR b;
Lee et al. PRX Quantum 2, 030305 Sec. III C; BGMMB19 QROAM proof). r_s is kept (output).
"""
from __future__ import annotations

from pathlib import Path

from ..arith import gt_into
from ..lookup import cswap_regs
from ..prog import P, Prog

BID = "06_antisym_sort_8x8"
STAGES = [
    [(0, 1), (3, 2), (4, 5), (7, 6)],
    [(0, 2), (1, 3), (6, 4), (7, 5)],
    [(0, 1), (2, 3), (5, 4), (7, 6)],
    [(0, 4), (1, 5), (2, 6), (3, 7)],
    [(0, 2), (1, 3), (4, 6), (5, 7)],
    [(0, 1), (2, 3), (4, 5), (6, 7)],
]


def build(comp_root: Path) -> Prog:
    io = {"X": [[f"x{i}_{b}" for b in range(8)] for i in range(8)], "R": [f"r{s}" for s in range(24)]}
    prog = Prog(io)
    arr = [[prog.io[f"x{i}_{b}"] for b in range(8)] for i in range(8)]
    R = [prog.io[f"r{s}"] for s in range(24)]
    s = 0
    for stage in STAGES:
        for a, b in stage:
            gt_into(prog, arr[b], arr[a], R[s])        # r_s ^= [arr[a] > arr[b]]
            cswap_regs(prog, P(R[s]), arr[a], arr[b])
            s += 1
    return prog
