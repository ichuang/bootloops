"""10_pqc_kyber_dot8: Y ^= (sum_{i<8} a_i b_i) mod 3329, a_i, b_i in [0, 3328].

CONSTRUCTED BASELINE -- no published circuit exists for this benchmark. This is a
plain textbook composition of published primitives (Gidney, Quantum 2, 74 (2018)
adders/controlled adders; Berry et al. comparator = carry of NOT(c) + x), fixed in
the campaign plan before building; it is not a literature reference count.

Construction:
 1. Accumulate. acc (27 bits) <- sum_i a_i*b_i by schoolbook rows: for each i and
    each bit r of b_i, b_{i,r} controls adding (a_i << r) into acc (Gidney controlled
    adder, arith.cadd_into). The adder spans acc[r : W], W = bit length of the
    running valid-domain bound sum (3328*3328 per finished product + 3328*2^r per
    row), i.e. every bit that can be nonzero; no carry leaves the top (the bound
    guarantees it). The very first row writes into an all-zero accumulator, so it is
    a controlled copy: acc[j] = b_{0,0} AND a_{0,j} (12 fresh ANDs).
 2. Reduce. Restoring division by repeated conditional subtraction of shifted q:
    for k = 14 .. 0 (invariant x < q*2^(k+1), true at k = 14 since 8*3328^2 <
    q*2^15): f_k ^= [x[k:k+13] >= q] (comparator vs constant q-1, arith.gt_into),
    then x[k:k+13] -= f_k*q (adding the constant f_k*(2^13-q), addend bits are f_k
    or 0, so no control ANDs). Afterwards x = acc mod q < q sits in acc[0:12];
    the f_k (quotient bits) are kept.
 3. Y ^= acc[0:12] (CNOTs, no Toffolis).
 4. Uncompute. Reduction in reverse (x[k:] += f_k*q, f_k ^= [x[k:] >= q], free f_k),
    then the accumulation in reverse (controlled subtractions via the complement
    identity, intarith.csub_into); the first-row ANDs are uncomputed by measurement.
    Every AND inside an adder/comparator is uncomputed by measurement (Gidney), but
    the accumulated value itself has to be reversed coherently, so steps 1-2 are
    paid twice.
"""
from __future__ import annotations

from pathlib import Path
from typing import Dict, List, Sequence

from ..arith import add_into, cadd_into, gt_into
from ..intarith import alloc_zero, csub_into, free_zero
from ..prog import P, Prog, Q

BID = "10_pqc_kyber_dot8"
QMOD, NB, NT = 3329, 12, 8


def build_dot(prog: Prog, A: Sequence[Sequence[Q]], B: Sequence[Sequence[Q]], Y: Sequence[Q],
              q: int, stats: Dict[str, int] = None) -> None:
    nb = len(A[0])
    vmax = q - 1
    stats = stats if stats is not None else {}

    def tick(key, n0):
        stats[key] = stats.get(key, 0) + prog.n_and - n0

    acc: List[Q] = []
    ops = []  # (i, r, width) for the controlled additions, for reversal
    bound = 0
    # --- 1. accumulate
    n0 = prog.n_and
    for i in range(len(A)):
        for r in range(nb):
            bound += vmax << r
            W = bound.bit_length()
            if not acc:
                acc = [prog.and_new(P(B[i][r]), P(A[i][j])) for j in range(nb)]
                ops.append((i, r, None))
                continue
            while len(acc) < W:
                acc.append(alloc_zero(prog, acc[-1:], "acc"))
            cadd_into(prog, P(B[i][r]), A[i], acc[r:W])
            ops.append((i, r, W))
        bound = (i + 1) * vmax * vmax  # exact bound once product i is complete
    tick("accumulate", n0)
    # --- 2. reduce (restoring division by shifted q)
    win = q.bit_length() + 1  # x[k:] < 2q < 2^win
    K = 0
    while q << (K + 1) <= bound:
        K += 1
    assert K + win <= len(acc) + 1
    while len(acc) < K + win:
        acc.append(alloc_zero(prog, acc[-1:], "acc"))
    qm1 = [((q - 1) >> j) & 1 for j in range(win)]
    negq = (1 << win) - q
    flags: Dict[int, Q] = {}
    n0 = prog.n_and
    for k in range(K, -1, -1):
        x = acc[k:k + win]
        f = alloc_zero(prog, x, "f")
        gt_into(prog, qm1, x, f)
        add_into(prog, [P(f) if (negq >> j) & 1 else 0 for j in range(win)], x)
        flags[k] = f
    tick("reduce", n0)
    # --- 3. output
    for j in range(len(Y)):
        prog.xor_into(Y[j], P(acc[j]))
    # --- 4. uncompute
    n0 = prog.n_and
    for k in range(0, K + 1):
        x = acc[k:k + win]
        f = flags[k]
        add_into(prog, [P(f) if (q >> j) & 1 else 0 for j in range(win)], x)
        gt_into(prog, qm1, x, f)
        free_zero(prog, f)
    tick("unreduce", n0)
    n0 = prog.n_and
    for i, r, W in reversed(ops):
        if W is None:
            for j in range(nb):
                prog.unand(acc[j], P(B[i][r]), P(A[i][j]))
        else:
            csub_into(prog, P(B[i][r]), A[i], acc[r:W])
    for qq in acc[nb:]:
        free_zero(prog, qq)
    tick("unaccumulate", n0)


def build(comp_root: Path) -> Prog:
    io = {"A": [f"a{i}_{r}" for i in range(NT) for r in range(NB)],
          "B": [f"b{i}_{r}" for i in range(NT) for r in range(NB)],
          "Y": [f"y{r}" for r in range(NB)]}
    prog = Prog(io)
    A = [[prog.io[f"a{i}_{r}"] for r in range(NB)] for i in range(NT)]
    B = [[prog.io[f"b{i}_{r}"] for r in range(NB)] for i in range(NT)]
    Y = [prog.io[f"y{r}"] for r in range(NB)]
    stats: Dict[str, int] = {}
    build_dot(prog, A, B, Y, QMOD, stats)
    prog.note = stats
    return prog
