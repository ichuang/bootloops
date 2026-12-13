"""03_chemistry_walk_1024: coherent alias sampling + SELECT (Babbush et al., PRX 8, 041015 (2018)
Fig. 11 / Sec. III D; QROAM costs from Berry et al., Quantum 3, 208 (2019) [BGMMB19]).

1. Clean QROAM lookup of (keep[l], alt[l]) (26 bits) on IDX, BGMMB19 Theorem (clean ancillae),
   k = 8 (paper rule k ~ sqrt(d/b) = sqrt(1024/26) = 6.3 -> 8; formula 128 + 26*7 = 310).
   Junk registers r_1..r_7 are X-measured at once (phase fixup deferred to step 7).
2. Inequality test f = [keep <= sigma] = NOT carry(NOT sigma + keep): 16 ANDs (BGMMB19
   inequality test, n Toffolis); the carry chain is held until step 6.
3. Controlled swap IDX <-> alt controlled by f: 10 ANDs (1 per bit).
4. SELECT by unary iteration on IDX (= l'), L = 1024 uncontrolled: L - 2 = 1022 ANDs; leaves as
   benchmark 02 (Pauli string with sign and i^{#Y} on the iteration control).
5. Undo the controlled swap: 10 ANDs.
6. Undo the inequality test: reverse the held carry chain with measurement-based AND uncompute,
   0 ANDs.
7. Erase the lookup: X-measure keep/alt, then one phase fixup over IDX covering both these and the
   junk registers (BGMMB19 unlookup Theorem, Fig. unlookupc), k' = 32 = sqrt(1024).
"""
from __future__ import annotations

import json
from pathlib import Path

from ..arith import _forward, _undo_step, neg
from ..lookup import cswap_regs, measure_x, phase_fixup, qroam_clean, reg_cond
from ..prog import P, Prog
from ..unary import unary_iterate

BID = "03_chemistry_walk_1024"
K = 8
KP = 32


def build(comp_root: Path) -> Prog:
    data = json.loads((comp_root / "benchmarks" / BID / "data" / "walk_1024x16x64.json").read_text())
    keep, alt = data["keep"], data["alt"]
    L = 1024
    tab = [int(keep[l]) | (int(alt[l]) << 16) for l in range(L)]
    terms = {t["index"]: t for t in data["terms"]}
    io = {"IDX": [f"l{i}" for i in range(10)], "SIG": [f"g{i}" for i in range(16)],
          "SYS": [f"s{j}" for j in range(64)]}
    prog = Prog(io)
    idx = [prog.io[f"l{i}"] for i in range(10)]
    sig = [prog.io[f"g{i}"] for i in range(16)]
    sysq = [prog.io[f"s{j}"] for j in range(64)]

    # 1. QROAM lookup
    r0, junk = qroam_clean(prog, idx, L, 26, K, lambda x: tab[x])
    kq, aq = r0[:16], r0[16:26]
    # 2. inequality test, held: carry of (NOT sigma) + keep = [keep > sigma]
    carries, steps = _forward(prog, [neg(q) for q in sig], kq, 16, P())
    f_le = carries[16].neg()
    # 3. controlled swap
    cswap_regs(prog, f_le, idx, aq)

    # 4. SELECT on l'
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

    unary_iterate(prog, idx, L, leaf)
    # 5. undo swap
    cswap_regs(prog, f_le, idx, aq)
    # 6. undo inequality test (measurement-based)
    for i in range(15, -1, -1):
        if steps[i] is not None:
            _undo_step(prog, steps[i])
    # 7. erase lookup
    m = measure_x(prog, r0)
    phase_fixup(prog, idx, L, KP, lambda x: junk(x) ^ reg_cond(m, tab[x]))
    return prog
