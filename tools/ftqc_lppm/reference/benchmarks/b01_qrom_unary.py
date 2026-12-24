"""01_qrom_4096x32, unary-iteration QROM variant (Babbush et al., PRX 8, 041015 (2018),
"Unary Iteration"; uncontrolled root saves one AND -> L - 2 = 4094 ANDs, Lee et al. PRX Quantum
2, 030305 (2021) Sec. III C). Each leaf is a multi-target CNOT of T[x] into Y.
Not in build.py MODULES; build with ftqc_lppm.reference.benchmarks.b01_qrom_unary.build.
"""
from __future__ import annotations

import json
from pathlib import Path

from ..lookup import qrom_unary
from ..prog import Prog

BID = "01_qrom_4096x32"


def build(comp_root: Path) -> Prog:
    data = json.loads((comp_root / "benchmarks" / BID / "data" / "table_4096x32.json").read_text())
    T = [int(v) for v in data["entries"]]
    io = {"X": [f"x{i}" for i in range(12)], "Y": [f"y{j}" for j in range(32)]}
    prog = Prog(io)
    X = [prog.io[f"x{i}"] for i in range(12)]
    Y = [prog.io[f"y{j}"] for j in range(32)]
    qrom_unary(prog, X, len(T), lambda x: T[x], Y)
    return prog
