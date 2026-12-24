"""02_lcu_select_256x64: unary-iteration SELECT (Babbush et al. 2018).

Leaf l applies sign_l * i^{#Y} * X^{x_mask} Z^{z_mask} controlled on the
unary-iteration control: a multi-target CZ, a multi-target CNOT and a
diagonal phase (Z / S / Sdg) on the control qubit. All are Clifford.
"""
from __future__ import annotations

import json
from pathlib import Path

from ..prog import Prog
from ..unary import unary_iterate

BID = "02_lcu_select_256x64"


def build(comp_root: Path) -> Prog:
    data = json.loads((comp_root / "benchmarks" / BID / "data" / "pauli_select_256x64.json").read_text())
    io = {"L": [f"l{i}" for i in range(8)], "S": [f"s{j}" for j in range(64)]}
    prog = Prog(io)
    addr = [prog.io[f"l{i}"] for i in range(8)]
    sysq = [prog.io[f"s{j}"] for j in range(64)]
    terms = {t["index"]: t for t in data["terms"]}

    def leaf(c, ell):
        t = terms[ell]
        xm, zm = int(t["x_mask_hex"], 16), int(t["z_mask_hex"], 16)
        assert len(c.qubits) == 1 and c.const == 0
        w = c.qubits[0]
        prog.cz_multi(c, [sysq[j] for j in range(64) if (zm >> j) & 1])
        prog.cx_multi(c, [sysq[j] for j in range(64) if (xm >> j) & 1])
        k = (int(t["y_count"]) + (2 if int(t["sign"]) < 0 else 0)) % 4
        if k == 1:
            prog.local(w, "S")
        elif k == 2:
            prog.local(w, "Z")
        elif k == 3:
            prog.local(w, "Sdg")

    unary_iterate(prog, addr, 256, leaf)
    return prog
