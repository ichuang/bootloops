"""09_aes128_subbytes: 16 AES S-boxes, Boyar-Peralta depth-16 forward S-box SLP.

Circuit: Peralta's posted file AESDEPTH16SIZE125 (https://www.cs.yale.edu/homes/peralta/CircuitStuff/AESDEPTH16SIZE125,
linked from https://www.cs.yale.edu/homes/peralta/CircuitStuff/CMT.html; 125 gates: 34 AND, 87 XOR, 4 XNOR),
the circuit of Boyar & Peralta, "A Small Depth-16 Circuit for the AES S-Box", SEC 2012 (IFIP AICT 376).
Read from $LPPM_BP_AES (default ftqc_lppm/reference/data/AESDEPTH16SIZE125.txt; sha256 in DATA_SHA256).
Bit convention: U0 = MSB of the input byte, S0 = MSB of the output (checked against FIPS-197 for all 256 inputs).

Per S-box: XOR/XNOR gates are free symbolic Parities of X qubits and AND outputs; each AND is one
and_new (fresh ancilla); the 8 output parities are XORed into Y; then the ANDs are uncomputed by
unand in reverse order. 16 x 34 = 544 TOF states.
"""
from __future__ import annotations

import hashlib
import os
import json
from pathlib import Path

from ..gf2logic import eval_slp, parse_slp, slp_compute, slp_uncompute
from ..prog import P, Prog

BID = "09_aes128_subbytes"
# The posted file carries no license statement, so BootLoops does not ship it: fetch it from
# Peralta's page and point LPPM_BP_AES at it (the sha256 below is checked on load).
SLP_PATH = Path(os.environ.get("LPPM_BP_AES", str(Path(__file__).resolve().parents[1] / "data" / "AESDEPTH16SIZE125.txt")))
DATA_SHA256 = "b72f635d5a58e06b44d4040b95901da27418ec5a037f9123392155e96966f162"


def load_slp():
    raw = SLP_PATH.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == DATA_SHA256
    return parse_slp(raw.decode())


def check_classical(comp_root: Path) -> int:
    _, _, g = load_slp()
    S = json.loads((comp_root / "benchmarks" / BID / "data" / "aes_sbox_table.json").read_text())["sbox"]
    ok = 0
    for b in range(256):
        v = eval_slp(g, {f"U{i}": (b >> (7 - i)) & 1 for i in range(8)})
        ok += sum(v[f"S{i}"] << (7 - i) for i in range(8)) == S[b]
    return ok


def sbox_into(prog: Prog, xbits, ybits, gates) -> None:
    """xbits/ybits LSB-first (8 each). ybits ^= S(xbits)."""
    env = {f"U{i}": P(xbits[7 - i]) for i in range(8)}
    v, rec = slp_compute(prog, gates, env)
    for i in range(8):
        prog.xor_into(ybits[7 - i], v[f"S{i}"])
    slp_uncompute(prog, rec)


def build(comp_root: Path) -> Prog:
    assert check_classical(comp_root) == 256
    _, _, gates = load_slp()
    io = {"X": [f"x{i}" for i in range(128)], "Y": [f"y{i}" for i in range(128)]}
    prog = Prog(io, prefix="_")  # avoid ancilla names (x1, c2, ...) colliding with I/O names x0../y0..
    for k in range(16):
        sbox_into(prog, [prog.io[f"x{8*k+i}"] for i in range(8)], [prog.io[f"y{8*k+i}"] for i in range(8)], gates)
    assert prog.n_and == 16 * 34
    return prog
