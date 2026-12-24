"""07_pqc_mq_48x96: Schwabe & Westerbaan (SPACE 2016, LNCS 10076) first-oracle E(k) circuit.

SW16 §4 / App. A listing (cryptojedi.org mqgrover-20160901.pdf): for each equation k and
variable i with a nonzero row, put y_i^(k) = lambda_ii + XOR_{j>i} lambda_ij x_j into t,
one Toffoli e_k ^= x_i * t, uncompute t. Here e_k is the benchmark's Y register
(y_k ^= P_k(x)), so there is no big AND and no E-uncompute. The linear form t is a
library Parity (no ancilla for t), so each SW16 Toffoli is toffoli_into(y_k, P(x_i), L_ki).
c^(k) is a free X on y_k. No monomial sharing (literature reference, not an optimisation).

Deviation: a row whose form is the constant 1 (only lambda_ii = b_i set; always possible for
i = n-1) is x_i * 1 = x_i; and_new cannot take a constant operand, so it is a CNOT
(xor_into) instead of SW16's Toffoli-with-t=|1>. Rows with form identically 0 are skipped,
as in the SW16 listing (`if not any(sqe[k-1][i-1]): continue`). STATS records both counts.
"""
from __future__ import annotations

import json
from pathlib import Path

from ..prog import P, Prog

BID = "07_pqc_mq_48x96"
STATS: dict = {}


def load(comp_root: Path, name: str = "mq_48_96"):
    d = json.loads((comp_root / "benchmarks" / BID / "data" / "mq_instances.json").read_text())
    return d["instances"][name]


def rows(inst):
    """For each equation: (const, [(i, b_i, [j > i with a_ij = 1])])."""
    n = inst["n"]
    out = []
    for eq in sorted(inst["equations"], key=lambda e: e["k"]):
        qd, ln = int(eq["quad_hex"], 16), int(eq["lin_hex"], 16)
        rr = []
        for i in range(n):
            js = [j for j in range(i + 1, n) if (qd >> (n * i - i * (i + 1) // 2 + (j - i - 1))) & 1]
            rr.append((i, (ln >> i) & 1, js))
        out.append((int(eq["const"]) & 1, rr))
    return out


def build_into(prog: Prog, xs, ys, inst) -> dict:
    st = {"toffoli": 0, "skipped_zero_form": 0, "cnot_const_form": 0}
    for k, (c, rr) in enumerate(rows(inst)):
        if c:
            prog.xor_into(ys[k], P(const=1))
        for i, b, js in rr:
            if not js and not b:
                st["skipped_zero_form"] += 1
            elif not js:
                st["cnot_const_form"] += 1
                prog.xor_into(ys[k], P(xs[i]))
            else:
                st["toffoli"] += 1
                prog.toffoli_into(ys[k], P(xs[i]), P(*[xs[j] for j in js], const=b))
    return st


def build(comp_root: Path) -> Prog:
    inst = load(comp_root)
    n, m = inst["n"], inst["m"]
    io = {"X": [f"x{i}" for i in range(n)], "Y": [f"y{k}" for k in range(m)]}
    prog = Prog(io, prefix="_")  # avoid ancilla names (x1, c2, ...) colliding with I/O names x0../y0..
    STATS.clear()
    STATS.update(build_into(prog, [prog.io[f"x{i}"] for i in range(n)], [prog.io[f"y{k}"] for k in range(m)], inst))
    assert prog.n_and == STATS["toffoli"]
    return prog
