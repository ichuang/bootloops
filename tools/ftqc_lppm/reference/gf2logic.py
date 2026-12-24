"""GF(2) logic helpers for the PQC/crypto reference benchmarks (07 MQ, 08 Keccak, 09 AES).

Owned by the 07/08/09 builder. Contents:
  * straight-line-program (SLP) parser/evaluator in Peralta's CircuitStuff format
    ("+" XOR, "#" XNOR, "x" AND);
  * `slp_compute` / `slp_uncompute`: quantum evaluation of an SLP where every XOR/XNOR
    is a free symbolic Parity and every AND is one `and_new` (one TOF state);
    uncompute is `unand` in reverse order;
  * Keccak-f[1600] (FIPS 202) classical reference and the round-0 linear layer
    pi∘rho∘theta as index sets (each output bit = XOR of 11 input bits).
"""
from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

from .prog import P, Parity, Prog, Q

# ----------------------------------------------------------------------------- SLP
Gate = Tuple[str, str, str, str]  # (dst, op, a, b), op in {"+", "#", "x"}


def parse_slp(text: str):
    """Parse Peralta's SLP text. Returns (inputs, outputs, gates)."""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    i_in = next(i for i, ln in enumerate(lines) if ln.endswith("inputs"))
    inputs = lines[i_in + 1].split()
    i_out = next(i for i, ln in enumerate(lines) if ln.endswith("outputs"))
    outputs = lines[i_out + 1].split()
    b = lines.index("begin")
    e = lines.index("end")
    gates: List[Gate] = []
    for ln in lines[b + 1:e]:
        dst, rhs = [s.strip() for s in ln.split("=")]
        a, op, c = rhs.split()
        assert op in ("+", "#", "x"), ln
        gates.append((dst, op, a, c))
    return inputs, outputs, gates


def eval_slp(gates: Sequence[Gate], env: Dict[str, int]) -> Dict[str, int]:
    v = dict(env)
    for dst, op, a, b in gates:
        if op == "+":
            v[dst] = v[a] ^ v[b]
        elif op == "#":
            v[dst] = v[a] ^ v[b] ^ 1
        else:
            v[dst] = v[a] & v[b]
    return v


def _t(p: Parity) -> int:
    return max([1] + [q.free_at for q in p.qubits])


def and_order(a: Parity, b: Parity) -> Tuple[Parity, Parity]:
    """Operand order for Prog.and_new (AND is symmetric).

    Workaround for a scheduling assertion in the shared prog.py: and_new computes
    ta, tb up front and only bumps tb when the operands share a qubit AND ta == tb.
    If they share a qubit and tb < ta, the PPM at ta moves the shared qubit's free_at
    past tb and the PPM at tb asserts. Passing the earlier-ready operand first
    avoids that case; the gate is unchanged (w = a*b = b*a).
    """
    if _t(b) < _t(a) and ({id(q) for q in a.qubits} & {id(q) for q in b.qubits}):
        return b, a
    return a, b


def and_new(prog: Prog, a: Parity, b: Parity):
    a, b = and_order(a, b)
    return prog.and_new(a, b), a, b


def toffoli_into(prog: Prog, tgt: Q, a: Parity, b: Parity) -> None:
    """Same gadget as Prog.toffoli_into (and_new, xor_into, unand) with and_order applied."""
    w, a, b = and_new(prog, a, b)
    prog.xor_into(tgt, P(w))
    prog.unand(w, a, b)


def slp_compute(prog: Prog, gates: Sequence[Gate], env: Dict[str, Parity]):
    """Evaluate an SLP on Parities. XOR/XNOR: free (symbolic). AND: one and_new.

    Returns (signals, records) where records = [(w, Pa, Pb)] in compute order.
    """
    v: Dict[str, Parity] = dict(env)
    rec: List[Tuple[Q, Parity, Parity]] = []
    for dst, op, a, b in gates:
        if op == "+":
            v[dst] = v[a] ^ v[b]
        elif op == "#":
            v[dst] = (v[a] ^ v[b]).neg()
        else:
            w, pa, pb = and_new(prog, v[a], v[b])
            rec.append((w, pa, pb))
            v[dst] = P(w)
    return v, rec


def slp_uncompute(prog: Prog, rec: Sequence[Tuple[Q, Parity, Parity]]) -> None:
    for w, pa, pb in reversed(rec):
        prog.unand(w, pa, pb)


# ----------------------------------------------------------------------------- Keccak
def _rho_offsets() -> Dict[Tuple[int, int], int]:
    """FIPS 202 Algorithm 2 (rho) offsets mod 64."""
    r = {(0, 0): 0}
    x, y = 1, 0
    for t in range(24):
        r[(x, y)] = ((t + 1) * (t + 2) // 2) % 64
        x, y = y, (2 * x + 3 * y) % 5
    return r


RHO = _rho_offsets()


def kidx(x: int, y: int, z: int) -> int:
    """FIPS 202 §3.1.2 string index of A[x, y, z]."""
    return 64 * (5 * y + x) + z


def keccak_linear_sets() -> List[frozenset]:
    """B = pi(rho(theta(A))) as, for each output bit index, the set of input bit indices XORed."""
    # theta: A'[x,y,z] = A[x,y,z] ^ C[x-1,z] ^ C[x+1,z-1], C[x,z] = XOR_y A[x,y,z]
    def theta_set(x, y, z):
        s = {kidx(x, y, z)}
        for yy in range(5):
            for idx in (kidx((x - 1) % 5, yy, z), kidx((x + 1) % 5, yy, (z - 1) % 64)):
                s ^= {idx}
        return frozenset(s)

    out: List[frozenset] = [frozenset()] * 1600
    for x in range(5):
        for y in range(5):
            for z in range(64):
                # pi: B[x,y] = R[(x+3y)%5, x];  rho: R[x',y',z] = T[x',y',(z - r[x',y']) % 64]
                xs, ys = (x + 3 * y) % 5, x
                zs = (z - RHO[(xs, ys)]) % 64
                out[kidx(x, y, z)] = theta_set(xs, ys, zs)
    return out


def _rc_bits() -> List[int]:
    """Round constants RC[ir] as 64-bit ints (FIPS 202 Algorithms 5, 6)."""
    def rc(t):
        if t % 255 == 0:
            return 1
        R = [1, 0, 0, 0, 0, 0, 0, 0]
        for _ in range(1, t % 255 + 1):
            R = [0] + R
            R[0] ^= R[8]
            R[4] ^= R[8]
            R[5] ^= R[8]
            R[6] ^= R[8]
            R = R[:8]
        return R[0]
    out = []
    for ir in range(24):
        v = 0
        for j in range(7):
            v |= rc(j + 7 * ir) << ((1 << j) - 1)
        out.append(v)
    return out


RC = _rc_bits()


def keccak_round(bits: Sequence[int], ir: int) -> List[int]:
    """Classical Keccak-f[1600] round ir on a list of 1600 bits (FIPS 202 indexing)."""
    A = lambda x, y, z: bits[kidx(x % 5, y % 5, z % 64)]
    C = [[0] * 64 for _ in range(5)]
    for x in range(5):
        for z in range(64):
            C[x][z] = A(x, 0, z) ^ A(x, 1, z) ^ A(x, 2, z) ^ A(x, 3, z) ^ A(x, 4, z)
    T = [0] * 1600
    for x in range(5):
        for y in range(5):
            for z in range(64):
                T[kidx(x, y, z)] = A(x, y, z) ^ C[(x - 1) % 5][z] ^ C[(x + 1) % 5][(z - 1) % 64]
    R = [0] * 1600
    for (x, y), r in RHO.items():
        for z in range(64):
            R[kidx(x, y, z)] = T[kidx(x, y, (z - r) % 64)]
    B = [0] * 1600
    for x in range(5):
        for y in range(5):
            for z in range(64):
                B[kidx(x, y, z)] = R[kidx((x + 3 * y) % 5, x, z)]
    out = [0] * 1600
    for x in range(5):
        for y in range(5):
            for z in range(64):
                out[kidx(x, y, z)] = B[kidx(x, y, z)] ^ ((B[kidx((x + 1) % 5, y, z)] ^ 1) & B[kidx((x + 2) % 5, y, z)])
    for z in range(64):
        out[kidx(0, 0, z)] ^= (RC[ir] >> z) & 1
    return out
