"""01_qrom_4096x32: clean QROAM (select-swap) lookup, Berry, Gidney, Motta, McClean, Babbush,
Quantum 3, 208 (2019) [BGMMB19], App. "Cost of computing table lookups assisted by clean
ancillae", Theorem: ceil(d/k) + b(k-1) Toffolis, k a power of 2.

d = 4096, b = 32. The paper's rule "k approximately sqrt(d/b)" gives sqrt(128) = 11.3; the two
neighbouring powers of two tie (k=8: 512 + 224 = 736; k=16: 256 + 480 = 736). We take k = 8,
the smaller clean-ancilla footprint ((k-1)b = 224 vs 480 qubits), following the paper's remark
that available clean qubits bound k in practice.

Y is r_0 (the SPEC promises Y = |0>). The proof of the theorem measures r_1..r_{k-1} in the X
basis at once and defers their phase fixup to the later unlookup; a stand-alone lookup must pay
that fixup here (the theorem's count does not include it). It is done with the paper's
measurement-based phase fixup (App. "Efficient uncomputation ...", Fig. unlookupc) with
k' = 64 = sqrt(d) (the paper's stated optimum for the clean-ancilla fixup).
"""
from __future__ import annotations

import json
from pathlib import Path

from ..lookup import phase_fixup, qroam_clean
from ..prog import Prog

BID = "01_qrom_4096x32"
K = 8
KP = 64


def build(comp_root: Path) -> Prog:
    data = json.loads((comp_root / "benchmarks" / BID / "data" / "table_4096x32.json").read_text())
    T = [int(v) for v in data["entries"]]
    d, b = len(T), 32
    io = {"X": [f"x{i}" for i in range(12)], "Y": [f"y{j}" for j in range(32)]}
    prog = Prog(io)
    X = [prog.io[f"x{i}"] for i in range(12)]
    Y = [prog.io[f"y{j}"] for j in range(32)]
    _, junk = qroam_clean(prog, X, d, b, K, lambda x: T[x], out=Y)
    phase_fixup(prog, X, d, KP, junk)
    return prog
