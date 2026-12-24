"""04_chemistry_thc_512: QROM of 32 x 16-bit angles + 32 exact controlled additions + erase.

1. QROM over nu (512 entries, 512-bit words) by unary iteration, uncontrolled: L - 2 = 510 ANDs
   (Babbush et al. PRX 8 041015 (2018); Lee et al. PRX Quantum 2, 030305 (2021) Sec. III C).
   QROAM cannot beat k = 1 at b = 512.
2. phi_j += c_j * theta_j mod 2^16 for j = 0..31: AND c_j into each theta bit (16 temporary
   ANDs, measurement uncompute; Gidney, Quantum 2, 74 (2018)) then Gidney's adder mod 2^16
   (n - 1 = 15 ANDs; BGMMB19 add without carry n - 1): 31 ANDs each, 992 total
   (library arith.cadd_into). The Sanders 2020 / Lee 2021 b - 2 phase-gradient trick is not used:
   it implements +-theta on a phase-gradient eigenstate, not the SPEC's exact +c*theta on
   arbitrary phi.
3. Erase the QROM: X-measure theta, phase fixup over nu (Berry et al. Quantum 3, 208 (2019),
   unlookup Theorem, clean-ancilla Fig. unlookupc), k' = 16 (paper: k' ~ sqrt(d) = 22.6;
   k' = 16 and 32 tie at d/k' + k' = 48; 16 uses fewer ancillae).
"""
from __future__ import annotations

import json
from pathlib import Path

from ..arith import cadd_into
from ..lookup import measure_x, phase_fixup, qrom_unary_new, reg_cond
from ..prog import P, Prog

BID = "04_chemistry_thc_512"
KP = 16


def build(comp_root: Path) -> Prog:
    data = json.loads((comp_root / "benchmarks" / BID / "data" / "thc_512x32x16.json").read_text())
    ang = data["angles"]
    M, K, B = 512, 32, 16
    words = [sum(int(ang[nu][j]) << (B * j) for j in range(K)) for nu in range(M)]
    io = {"NU": [f"nu{i}" for i in range(9)], "CTRL": [f"c{j}" for j in range(K)],
          "PHI": [f"p{j}_{r}" for j in range(K) for r in range(B)]}
    prog = Prog(io)
    nu = [prog.io[f"nu{i}"] for i in range(9)]
    ctrl = [prog.io[f"c{j}"] for j in range(K)]
    phi = [[prog.io[f"p{j}_{r}"] for r in range(B)] for j in range(K)]
    th = qrom_unary_new(prog, nu, M, lambda x: words[x], K * B)
    for j in range(K):
        cadd_into(prog, P(ctrl[j]), th[B * j:B * (j + 1)], phi[j])
    m = measure_x(prog, th)
    phase_fixup(prog, nu, M, KP, lambda x: reg_cond(m, words[x]))
    return prog
