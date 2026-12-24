"""Miniature L-PPM benchmark schedule builders (m01_qrom_16x4 .. m08_gf2_matmul_3) reusing ftqc_lppm.reference."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Tuple

_TOOLS_DIR = Path(__file__).resolve().parent.parent
if str(_TOOLS_DIR) not in sys.path:
    sys.path.insert(0, str(_TOOLS_DIR))

from ftqc_lppm.reference.arith import cadd_into, gt_into  # noqa: E402
from ftqc_lppm.reference.gf2logic import RC  # noqa: E402
from ftqc_lppm.reference.gfmul import gf_inverse_into  # noqa: E402
from ftqc_lppm.reference.intarith import ccopy_into  # noqa: E402
from ftqc_lppm.reference.lookup import cswap_regs, phase_fixup, qroam_clean  # noqa: E402
from ftqc_lppm.reference.modarith import cmodadd_into  # noqa: E402
from ftqc_lppm.reference.prog import P, Parity, Prog  # noqa: E402

MINIATURE_IDS = (
    "m01_qrom_16x4",
    "m02_antisym_sort_4x4",
    "m03_keccak_f25",
    "m04_aes_sbox_1",
    "m05_modadd_8bit",
    "m06_gf2_inv_4",
    "m07_int_mul_4",
    "m08_gf2_matmul_3",
)

_DEFAULT_M01_ENTRIES = [11, 4, 14, 1, 9, 13, 2, 7, 15, 0, 6, 10, 3, 12, 8, 5]


def _fips197_sbox() -> List[int]:
    """Compute canonical 256-entry FIPS-197 AES Rijndael S-box over GF(2^8)/0x11b."""
    def _mul(a: int, b: int) -> int:
        res = 0
        for _ in range(8):
            if b & 1:
                res ^= a
            b >>= 1
            a <<= 1
            if a & 0x100:
                a ^= 0x11B
        return res

    def _inv(a: int) -> int:
        if a == 0:
            return 0
        res, base, exp = 1, a, 254
        while exp:
            if exp & 1:
                res = _mul(res, base)
            base = _mul(base, base)
            exp >>= 1
        return res

    def _rotl8(x: int, s: int) -> int:
        return ((x << s) | (x >> (8 - s))) & 0xFF

    out = []
    for x in range(256):
        iv = _inv(x)
        out.append((iv ^ _rotl8(iv, 1) ^ _rotl8(iv, 2) ^ _rotl8(iv, 3) ^ _rotl8(iv, 4) ^ 0x63) & 0xFF)
    return out


def build_m01(repo_root: Optional[Path] = None) -> Prog:
    if repo_root is not None and (repo_root / "benchmarks" / "miniatures" / "m01_qrom_16x4" / "data" / "table_16x4.json").is_file():
        data = json.loads((repo_root / "benchmarks" / "miniatures" / "m01_qrom_16x4" / "data" / "table_16x4.json").read_text())
        entries = [int(v) for v in data["entries"]]
    else:
        entries = list(_DEFAULT_M01_ENTRIES)
    io = {"X": [f"x{i}" for i in range(4)], "Y": [f"y{i}" for i in range(4)]}
    prog = Prog(io, prefix="_")
    X = [prog.io[f"x{i}"] for i in range(4)]
    Y = [prog.io[f"y{i}"] for i in range(4)]
    _, junk = qroam_clean(prog, X, 16, 4, 2, lambda x: entries[x], out=Y)
    phase_fixup(prog, X, 16, 4, junk)
    return prog


def build_m02(repo_root: Optional[Path] = None) -> Prog:
    del repo_root
    io = {"X": [[f"x{i}_{b}" for b in range(4)] for i in range(4)], "R": [f"r{s}" for s in range(6)]}
    prog = Prog(io, prefix="_")
    arr = [[prog.io[f"x{i}_{b}"] for b in range(4)] for i in range(4)]
    R = [prog.io[f"r{s}"] for s in range(6)]
    pairs = [(0, 1), (3, 2), (0, 2), (1, 3), (0, 1), (2, 3)]
    for s, (a, b) in enumerate(pairs):
        gt_into(prog, arr[b], arr[a], R[s])
        cswap_regs(prog, P(R[s]), arr[a], arr[b])
    return prog


def build_m03(repo_root: Optional[Path] = None) -> Prog:
    del repo_root
    io = {"X": [f"x{i}" for i in range(25)], "Y": [f"y{i}" for i in range(25)]}
    prog = Prog(io, prefix="_")
    xs = [prog.io[f"x{i}"] for i in range(25)]
    ys = [prog.io[f"y{i}"] for i in range(25)]

    def idx(x: int, y: int) -> int:
        return 5 * y + x

    b_sets: List[frozenset[int]] = [frozenset() for _ in range(25)]
    for x in range(5):
        for y in range(5):
            tset = {idx(x, y)}
            for yy in range(5):
                tset ^= {idx((x - 1) % 5, yy)}
                tset ^= {idx((x + 1) % 5, yy)}
            nx, ny = y, (2 * x + 3 * y) % 5
            b_sets[idx(nx, ny)] = frozenset(tset)

    bp = [P(*[xs[i] for i in sorted(s)]) for s in b_sets]
    for y in range(5):
        for x in range(5):
            o = idx(x, y)
            o1 = idx((x + 1) % 5, y)
            o2 = idx((x + 2) % 5, y)
            rc = 1 if (x == 0 and y == 0 and (RC[0] & 1)) else 0
            prog.xor_into(ys[o], bp[o] ^ P(const=rc))
            prog.toffoli_into(ys[o], bp[o1].neg(), bp[o2])
    return prog


# Tower basis GF(2) -> GF(4)[w]/(w^2+w+1) -> GF(16)[y]/(y^2+y+w) -> GF(256)[x]/(x^2+x+8)
# embedded into AES GF(2^8)/0x11b with y=0x5c, w=0xbc, x=0xf2.
_AES_TOWER_BASIS: Tuple[int, ...] = (0x01, 0xBC, 0x5C, 0xB0, 0xF2, 0x5B, 0x5F, 0x6F)


def _rotl8(x: int, s: int) -> int:
    return ((x << s) | (x >> (8 - s))) & 0xFF


def _gf4_mul_const(a: int, b: int) -> int:
    a0, a1 = a & 1, (a >> 1) & 1
    b0, b1 = b & 1, (b >> 1) & 1
    p = a0 & b0
    q = a1 & b1
    r = (a0 ^ a1) & (b0 ^ b1)
    return (p ^ q) | ((r ^ p) << 1)


def _gf16_mul_const(u: int, v: int) -> int:
    u0, u1 = u & 3, u >> 2
    v0, v1 = v & 3, v >> 2
    p = _gf4_mul_const(u0, v0)
    q = _gf4_mul_const(u1, v1)
    r = _gf4_mul_const(u0 ^ u1, v0 ^ v1)
    wq = (q >> 1) | (((q & 1) ^ (q >> 1)) << 1)
    return (p ^ wq) | ((r ^ p) << 2)


def build_m03_parallel(repo_root: Optional[Path] = None) -> Prog:
    """Wave-parallel Keccak-f[25] round 0: factor theta via column parities and run all 25 Chi Toffolis concurrently."""
    del repo_root
    io = {"X": [f"x{i}" for i in range(25)], "Y": [f"y{i}" for i in range(25)]}
    prog = Prog(io, prefix="_")
    xs = [prog.io[f"x{i}"] for i in range(25)]
    ys = [prog.io[f"y{i}"] for i in range(25)]

    def idx(x: int, y: int) -> int:
        return 5 * y + x

    # Step 1: 5 disjoint column parities C[x] = XOR_y x_{x,y}
    C = [prog.copy_new(P(*[xs[idx(x, y)] for y in range(5)])) for x in range(5)]
    # Step 2: D[x] = C[x-1] ^ C[x+1], then fan each D[x] into 5 zero-init copies simultaneously
    D = [prog.copy_new(P(C[(x - 1) % 5], C[(x + 1) % 5])) for x in range(5)]
    t_df = max(d.free_at for d in D)
    D_fan = [[prog.new_qubit(t_df, "0", "df") for _ in range(5)] for _ in range(5)]
    for x in range(5):
        prog.cx_multi(P(D[x]), D_fan[x])

    # Step 3: Build 25 disjoint B[o] = x_{x,y} ^ D_fan[x][y] where o = idx(y, (2x+3y)%5)
    B = [None] * 25
    b_map = [None] * 25
    for x in range(5):
        for y in range(5):
            nx, ny = y, (2 * x + 3 * y) % 5
            o = idx(nx, ny)
            B[o] = prog.copy_new(P(xs[idx(x, y)], D_fan[x][y]))
            b_map[o] = (x, y)

    # Step 4: Fan each B[o] into (B1[o], B2[o]) simultaneously (all 25 B[o] are disjoint!)
    t_bf = max(b.free_at for b in B)
    B1 = [prog.new_qubit(t_bf, "0", "b1") for _ in range(25)]
    B2 = [prog.new_qubit(t_bf, "0", "b2") for _ in range(25)]
    for o in range(25):
        prog.cx_multi(P(B[o]), [B1[o], B2[o]])

    # Step 5: First XOR linear B[o] ^ rc into ys[o] (all 25 disjoint!)
    for y in range(5):
        for x in range(5):
            o = idx(x, y)
            rc = 1 if (x == 0 and y == 0 and (RC[0] & 1)) else 0
            prog.xor_into(ys[o], P(B[o], const=rc))

    # Step 6: All 25 Chi ANDs in parallel! Note: B1[o1] and B2[o2] are pairwise disjoint across all 25 o!
    W = [None] * 25
    for y in range(5):
        for x in range(5):
            o = idx(x, y)
            o1 = idx((x + 1) % 5, y)
            o2 = idx((x + 2) % 5, y)
            W[o] = prog.and_new(P(B1[o1]).neg(), P(B2[o2]))

    # Step 7: XOR W[o] into ys[o] in parallel, then unand W[o] in parallel!
    for y in range(5):
        for x in range(5):
            o = idx(x, y)
            prog.xor_into(ys[o], P(W[o]))
    for y in range(5):
        for x in range(5):
            o = idx(x, y)
            o1 = idx((x + 1) % 5, y)
            o2 = idx((x + 2) % 5, y)
            prog.unand(W[o], P(B1[o1]).neg(), P(B2[o2]))

    # Step 8: Uncompute B1, B2, B, D_fan, D, C cleanly
    for o in range(25):
        prog.uncopy(B2[o], P(B[o]))
        prog.uncopy(B1[o], P(B[o]))
    for o in range(25):
        x, y = b_map[o]
        prog.uncopy(B[o], P(xs[idx(x, y)], D_fan[x][y]))
    for x in range(5):
        for y in range(5):
            prog.uncopy(D_fan[x][y], P(D[x]))
    for x in range(5):
        prog.uncopy(D[x], P(C[(x - 1) % 5], C[(x + 1) % 5]))
    for x in range(5):
        prog.uncopy(C[x], P(*[xs[idx(x, y)] for y in range(5)]))
    return prog


def build_m04(repo_root: Optional[Path] = None) -> Prog:
    """Compact 36-AND tower-field GF((2^4)^2) AES S-box with reverse unand."""
    del repo_root
    tower_to_aes = [0] * 256
    aes_to_tower = [0] * 256
    for t in range(256):
        v = 0
        for k in range(8):
            if (t >> k) & 1:
                v ^= _AES_TOWER_BASIS[k]
        tower_to_aes[t] = v
        aes_to_tower[v] = t

    io = {"X": [f"x{i}" for i in range(8)], "Y": [f"y{i}" for i in range(8)]}
    prog = Prog(io, prefix="_")
    X = [prog.io[f"x{i}"] for i in range(8)]
    Y = [prog.io[f"y{i}"] for i in range(8)]
    stack: List[Tuple[Any, Parity, Parity]] = []

    def qand(pa: Parity, pb: Parity) -> Parity:
        w = prog.and_new(pa, pb)
        stack.append((w, pa, pb))
        return P(w)

    def gf4_mul_p(a0: Parity, a1: Parity, b0: Parity, b1: Parity) -> Tuple[Parity, Parity]:
        p = qand(a0, b0)
        q = qand(a1, b1)
        r = qand(a0 ^ a1, b0 ^ b1)
        return (p ^ q, r ^ p)

    def gf16_mul_p(u: List[Parity], v: List[Parity]) -> List[Parity]:
        p0, p1 = gf4_mul_p(u[0], u[1], v[0], v[1])
        q0, q1 = gf4_mul_p(u[2], u[3], v[2], v[3])
        r0, r1 = gf4_mul_p(u[0] ^ u[2], u[1] ^ u[3], v[0] ^ v[2], v[1] ^ v[3])
        wq0, wq1 = q1, q0 ^ q1
        return [p0 ^ wq0, p1 ^ wq1, r0 ^ p0, r1 ^ p1]

    def gf16_inv_p(u: List[Parity]) -> List[Parity]:
        # norm = u0*(u0^u1) ^ w * u1^2; u1^2=(u2^u3, u3); w*u1^2=(u3, u2)
        m0, m1 = gf4_mul_p(u[0], u[1], u[0] ^ u[2], u[1] ^ u[3])
        n0, n1 = m0 ^ u[3], m1 ^ u[2]
        # inv(norm) = norm^2 in GF(4) = (n0^n1, n1)
        ni0, ni1 = n0 ^ n1, n1
        o0, o1 = gf4_mul_p(u[0] ^ u[2], u[1] ^ u[3], ni0, ni1)
        o2, o3 = gf4_mul_p(u[2], u[3], ni0, ni1)
        return [o0, o1, o2, o3]

    tower_bits = [
        P(*[X[j] for j in range(8) if (aes_to_tower[1 << j] >> k) & 1])
        for k in range(8)
    ]
    a, b = tower_bits[:4], tower_bits[4:]
    ab = [a[i] ^ b[i] for i in range(4)]

    # delta = a*(a^b) ^ nu*b^2 with nu = 8
    nub2_imgs = [_gf16_mul_const(8, _gf16_mul_const(1 << j, 1 << j)) for j in range(4)]
    nub2 = [P() for _ in range(4)]
    for k in range(4):
        for j in range(4):
            if (nub2_imgs[j] >> k) & 1:
                nub2[k] = nub2[k] ^ b[j]
    p_aab = gf16_mul_p(a, ab)
    delta = [p_aab[i] ^ nub2[i] for i in range(4)]
    di = gf16_inv_p(delta)
    inv_t = gf16_mul_p(ab, di) + gf16_mul_p(b, di)

    l_imgs = [
        (
            tower_to_aes[1 << k]
            ^ _rotl8(tower_to_aes[1 << k], 1)
            ^ _rotl8(tower_to_aes[1 << k], 2)
            ^ _rotl8(tower_to_aes[1 << k], 3)
            ^ _rotl8(tower_to_aes[1 << k], 4)
        )
        & 0xFF
        for k in range(8)
    ]
    for i in range(8):
        out_p = P(const=(0x63 >> i) & 1)
        for k in range(8):
            if (l_imgs[k] >> i) & 1:
                out_p = out_p ^ inv_t[k]
        prog.xor_into(Y[i], out_p)

    for w, pa, pb in reversed(stack):
        prog.unand(w, pa, pb)
    return prog


def build_m05(repo_root: Optional[Path] = None) -> Prog:
    del repo_root
    io = {"A": [f"a{i}" for i in range(8)], "B": [f"b{i}" for i in range(8)], "CTRL": ["c0"]}
    prog = Prog(io, prefix="_")
    a = [prog.io[f"a{i}"] for i in range(8)]
    b = [prog.io[f"b{i}"] for i in range(8)]
    cmodadd_into(prog, P(prog.io["c0"]), a, b, 251)
    return prog


def build_m06(repo_root: Optional[Path] = None) -> Prog:
    del repo_root
    io = {"X": [f"x{i}" for i in range(4)], "Y": [f"y{i}" for i in range(4)]}
    prog = Prog(io, prefix="_")
    gf_inverse_into(prog, [prog.io[f"x{i}"] for i in range(4)], [prog.io[f"y{i}"] for i in range(4)], 0x13)
    return prog


def build_m07(repo_root: Optional[Path] = None) -> Prog:
    del repo_root
    io = {"A": [f"a{i}" for i in range(4)], "B": [f"b{i}" for i in range(4)], "P": [f"p{i}" for i in range(8)]}
    prog = Prog(io, prefix="_")
    A = [prog.io[f"a{i}"] for i in range(4)]
    B = [prog.io[f"b{i}"] for i in range(4)]
    Pr = [prog.io[f"p{i}"] for i in range(8)]
    ccopy_into(prog, P(B[0]), A, Pr[0:4])
    for i in range(1, 4):
        cadd_into(prog, P(B[i]), A, Pr[i : i + 4], carry_out=Pr[i + 4])
    return prog


def build_m08(repo_root: Optional[Path] = None) -> Prog:
    del repo_root
    io = {k: [f"{k.lower()}{i}_{j}" for i in range(3) for j in range(3)] for k in ("A", "B", "C")}
    prog = Prog(io, prefix="_")
    A = [prog.io[f"a{i}_{j}"] for i in range(3) for j in range(3)]
    B = [prog.io[f"b{i}_{j}"] for i in range(3) for j in range(3)]
    C = [prog.io[f"c{i}_{j}"] for i in range(3) for j in range(3)]
    for i in range(3):
        for j in range(3):
            for k in range(3):
                prog.toffoli_into(C[3 * i + j], P(A[3 * i + k]), P(B[3 * k + j]))
    return prog


BUILDERS: Dict[str, Callable[[Optional[Path]], Prog]] = {
    "m01_qrom_16x4": build_m01,
    "m02_antisym_sort_4x4": build_m02,
    "m03_keccak_f25": build_m03,
    "m04_aes_sbox_1": build_m04,
    "m05_modadd_8bit": build_m05,
    "m06_gf2_inv_4": build_m06,
    "m07_int_mul_4": build_m07,
    "m08_gf2_matmul_3": build_m08,
}


def build_miniature_compute_and_dag(
    benchmark_id: str,
    repo_root: Optional[Path] = None,
) -> Tuple[Dict[str, Any], Dict[str, Any]]:
    """Build logical (compute, dag) for any Measured Board miniature."""
    prog = BUILDERS[benchmark_id](repo_root)
    comp = prog.finish(benchmark_id, benchmark_id)
    dag = {
        "schema_version": "lppm-factory-dag-v1",
        "track": "track2",
        "p_raw": "0.001",
        "target_epsilon": "1e-3",
        "factories": [],
        "batches": [],
        "inter_stage_links": [],
    }
    return comp, dag
