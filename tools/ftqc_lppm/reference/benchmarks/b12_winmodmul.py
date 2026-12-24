"""12_shor_win_modmul_256: Y <- (Y + T[k]) mod P256, 5-bit window k.

1. Table lookup T[k] into a fresh 256-qubit register: unary iteration (Babbush
   et al., PRX 8, 041015 (2018)); uncontrolled, 2^5 - 2 = 30 ANDs.
2. Exact modular addition (Litinski, arXiv:2306.08585, Fig. 6a): 4n - 2 = 1022 ANDs.
3. Measurement-based unlookup (Gidney, arXiv:1905.07682, Fig. 3/4): X-measure
   the lookup register, phase fixup via a unary register for the low 2 address
   bits (2 ANDs) and a lookup over the high 3 bits (8 entries, 6 ANDs).
Total 30 + 1022 + 8 = 1060 ANDs.
"""
from __future__ import annotations

import json
from pathlib import Path

from ..modarith import lookup_new, modadd_into, unlookup
from ..prog import Prog

BID = "12_shor_win_modmul_256"


def build(comp_root: Path) -> Prog:
    inst = json.loads((comp_root / "benchmarks" / BID / "data" / "shor_tables.json").read_text())["instances"]["256"]
    n = int(inst["n"])
    p = int(inst["modulus_hex"], 16)
    table = [int(x, 16) for x in inst["tables"]["5"]]
    assert len(table) == 32 and all(0 <= v < p for v in table)
    c = int(inst["multiplier_hex"], 16)
    assert all(table[k] == (k * c) % p for k in range(32))
    io = {"K": [f"k{i}" for i in range(5)], "Y": [f"y{i}" for i in range(n)]}
    prog = Prog(io)
    k = [prog.io[f"k{i}"] for i in range(5)]
    y = [prog.io[f"y{i}"] for i in range(n)]
    reg = lookup_new(prog, k, table, n)
    modadd_into(prog, reg, y, p)
    unlookup(prog, k, reg, table)
    return prog
