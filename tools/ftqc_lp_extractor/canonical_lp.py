"""ZZJX symmetric canonical lifted-product codes LP_l(A, A^*) and canonical bases."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Sequence, Tuple

from ftqc_codes import gf2
from .ring import poly_conj, poly_exps, poly_from_exps, poly_mul


LP_SPECS: Dict[str, Dict[str, object]] = {
    "Toy_LP2x4_5": {
        "l": 5,
        "A_exps": [[[0], [0], [0], [0]], [[0], [1], [2], [3]]],
        "info_cols": [0, 1],
        "d_target": 4,
        "expected_n": 100,
        "expected_k": 26,
        "expected_kc": 20,
        "boost_rows_exps": [[[], [0], [3], []]],
        "bridged_expected": 0,
        "table_viii": None,
    },
    "T1_LP2x3_36": {
        "l": 36,
        "A_exps": [[[0], [0, 11, 29], [0]], [[0], [], [8, 13, 16, 17]]],
        "info_cols": [2],
        "d_target": 20,
        "expected_n": 468,
        "expected_k": 36,
        "expected_kc": 36,
        "boost_rows_exps": [],
        "bridged_expected": 0,
        "table_viii": {
            "rho_d": "18/7",
            "V": 108, "E": 360, "C": 324, "cycle_rank": 253, "E_b": 0,
            "merged_qubits": 828, "merged_x": 540, "merged_z": 324,
            "max_wt": 12, "max_x_deg": 8, "max_z_deg": 6, "added_deg": 2,
            "mu2_approx": "1.506",
        },
    },
    "T2_LP3x5_33": {
        "l": 33,
        "A_exps": [
            [[0], [0], [0], [0], [0]],
            [[0], [14], [19], [11], [26]],
            [[0], [13], [2], [15], [21]],
        ],
        "info_cols": [3, 4],
        "d_target": 20,
        "expected_n": 1122,
        "expected_k": 148,
        "expected_kc": 132,
        "boost_rows_exps": [],
        "bridged_expected": 0,
        "table_viii": {
            "rho_d": "9/2",
            "V": 165, "E": 495, "C": 363, "cycle_rank": 331, "E_b": 0,
            "merged_qubits": 1617, "merged_x": 858, "merged_z": 660,
            "max_wt": 11, "max_x_deg": 9, "max_z_deg": 5, "added_deg": 3,
            "css_single_deg": [10, 7, 5],
        },
    },
    "T4_LP3x5_28": {
        "l": 28,
        "A_exps": [
            [[8, 11, 22], [18], [1], [], []],
            [[], [4], [], [14, 19], [18, 25]],
            [[], [], [12], [1, 10], [3, 27]],
        ],
        "info_cols": [3, 4],
        "d_target": 17,
        "expected_n": 952,
        "expected_k": 112,
        "expected_kc": 112,
        "boost_rows_exps": [],
        "bridged_expected": 28,
        "table_viii": {
            "rho_d": "8/3",
            "V": 140, "E": 448, "C": 420, "cycle_rank": 309, "E_b": 28,
            "merged_qubits": 1400, "merged_x": 840, "merged_z": 560,
            "max_wt": 13, "max_x_deg": 10, "max_z_deg": 5, "added_deg": 4,
        },
    },
    "T3_LP3x7_75": {
        "l": 75,
        "A_exps": [
            [[0], [71], [73], [68], [33], [50], [47]],
            [[38], [39], [60], [26], [18], [1], [23]],
            [[73], [6], [5], [42], [20], [22], [73]],
        ],
        "info_cols": [0, 1, 2, 4],
        "d_target": 20,
        "expected_n": 4350,
        "expected_k": 1224,
        "expected_kc": 1200,
        "boost_rows_exps": [],
        "bridged_expected": 450,
        "table_viii": {
            "rho_d": "9/2",
            "V": 525, "E": 2025, "C": 1725, "cycle_rank": 1501, "E_b": 450,
            "merged_qubits": 6375, "merged_x": 3300, "merged_z": 2100,
            "max_wt": 16, "max_x_deg": 13, "max_z_deg": 7, "added_deg": 6,
        },
    },
}


@dataclass
class CanonicalLPCode:
    name: str
    l: int
    mA: int
    nA: int
    rA: int
    A_poly: List[List[int]]
    info_cols: List[int]
    hx: List[int]
    hz: List[int]
    n: int
    nL: int
    nR: int
    k: int
    kc: int
    d_target: int
    # Canonical logicals indexed by (i_idx, j_idx, m) where i_idx, j_idx in range(rA), m in range(l)
    # Physical qubit q_L(col_i, col_j, m) = (col_i * nA + col_j) * l + m
    z_log: Dict[Tuple[int, int, int], int]
    x_log: Dict[Tuple[int, int, int], int]
    # Codewords u_A^{(i)} in R_l^{nA} with u_A^{(i)}[info_cols[i']] = delta_{i,i'} and A * (u_A^{(i)})^T = 0
    u_A: List[List[int]]

    def qL(self, col_i: int, col_j: int, m: int) -> int:
        return (col_i * self.nA + col_j) * self.l + (m % self.l)

    def xcheck_idx(self, row_a: int, col_b: int, m: int) -> int:
        return (row_a * self.nA + col_b) * self.l + (m % self.l)

    def zcheck_idx(self, col_i: int, row_b: int, m: int) -> int:
        return (col_i * self.mA + row_b) * self.l + (m % self.l)

    def tau_qubit(self, q: int) -> int:
        """ZX-duality involution tau: q_L(i,j,m) <-> q_L(j,i,m); q_R(a,b,m) <-> q_R(b,a,m)."""
        if q < self.nL:
            fibre, m = divmod(q, self.l)
            i, j = divmod(fibre, self.nA)
            return (j * self.nA + i) * self.l + m
        fibre, m = divmod(q - self.nL, self.l)
        a, b = divmod(fibre, self.mA)
        return self.nL + (b * self.mA + a) * self.l + m

    def tau_mask(self, mask: int) -> int:
        out = 0
        x = mask
        while x:
            lsb = x & -x
            q = lsb.bit_length() - 1
            out |= 1 << self.tau_qubit(q)
            x ^= lsb
        return out


def _solve_canonical_uA(A_poly: List[List[int]], info_cols: List[int], l: int) -> List[List[int]]:
    """Find u_A^{(p)} in R_l^{nA} with A * u^T = 0 (mod x^l + 1) and u[info_cols[q]] = delta_{p,q}.

    Over GF(2), note ZZJX Ex. III.6 pins down A * G_A^T = 0 (NOT A * G_A^* = 0)!
    We solve the exact binary linear system B(A) * vec(u) = 0 with fixed info-column bits!
    """
    mA = len(A_poly)
    nA = len(A_poly[0])
    rA = len(info_cols)
    piv_cols = [c for c in range(nA) if c not in info_cols]
    assert len(piv_cols) == mA

    # Build B(A) rows of width nA * l, where x = vec(u) puts u[c] coeff of x^m at bit (c*l + m)
    bA = [0] * (mA * l)
    for r in range(mA):
        for c in range(nA):
            p = A_poly[r][c]
            if not p:
                continue
            for e in poly_exps(p, l):
                for m in range(l):
                    bA[r * l + ((m + e) % l)] ^= 1 << (c * l + m)

    # Restrict columns to piv_cols * l (solve B(A') * y = B(A[:, info_col]) * e_0)
    npiv = mA * l
    piv_map = {c: idx for idx, c in enumerate(piv_cols)}
    lhs_rows = [0] * (mA * l)
    for r_idx, row in enumerate(bA):
        v = 0
        for c in piv_cols:
            block = (row >> (c * l)) & ((1 << l) - 1)
            v |= block << (piv_map[c] * l)
        lhs_rows[r_idx] = v

    # Augmented Gaussian elimination for all rA RHS vectors simultaneously (col = info_cols[p], m=0)
    aug = [lhs_rows[r] for r in range(mA * l)]
    rhs = [0] * (mA * l)
    for r_idx in range(mA * l):
        rm = 0
        for p_idx, ic in enumerate(info_cols):
            if (bA[r_idx] >> (ic * l)) & 1:
                rm |= 1 << p_idx
        rhs[r_idx] = rm

    piv_row_for_col: Dict[int, int] = {}
    cur = 0
    for col in range(npiv):
        hit = -1
        for r in range(cur, mA * l):
            if (aug[r] >> col) & 1:
                hit = r
                break
        if hit < 0:
            continue
        aug[cur], aug[hit] = aug[hit], aug[cur]
        rhs[cur], rhs[hit] = rhs[hit], rhs[cur]
        for r in range(mA * l):
            if r != cur and ((aug[r] >> col) & 1):
                aug[r] ^= aug[cur]
                rhs[r] ^= rhs[cur]
        piv_row_for_col[col] = cur
        cur += 1

    # Check consistency (zero rows must have zero rhs)
    for r in range(cur, mA * l):
        if rhs[r] != 0:
            raise ValueError("No canonical codeword solution over R_l for given info_cols")

    # Extract u_A^{(p)} (setting any free pivot bits to 0 — works for full-rank & odd-l canonical codes)
    # Wait: for odd l with non-full-rank B(A') (T2, T3), we need R_l-linear solutions (valid under
    # cyclic shift and matching A * u^T = 0); setting free bits per row of the reduced system works
    # iff the unique R^{(i)}-component idempotent gluing satisfies the consistency condition!
    # Check: if rank == npiv (T1, T4), solution is unique! If rank < npiv (Toy, T2, T3), verify
    # all shifts satisfy A * u^T = 0 AND verify every Z_{i,j,m} commutes with H_X!
    u_list: List[List[int]] = []
    for p_idx, ic in enumerate(info_cols):
        u = [0] * nA
        u[ic] = 1  # x^0
        for pc_i, pc in enumerate(piv_cols):
            poly = 0
            for m in range(l):
                col = pc_i * l + m
                if col in piv_row_for_col:
                    r_i = piv_row_for_col[col]
                    if (rhs[r_i] >> p_idx) & 1:
                        poly |= 1 << m
            u[pc] = poly
        # Verify A * u^T == 0 over R_l
        for a in range(mA):
            acc = 0
            for c in range(nA):
                acc ^= poly_mul(A_poly[a][c], u[c], l)
            if acc != 0:
                raise ValueError(f"Canonical solve failed A*u^T=0 at row {a} for info col {ic}")
        u_list.append(u)
    return u_list


def build_canonical_lp(name: str) -> CanonicalLPCode:
    if name not in LP_SPECS:
        raise KeyError(f"Unknown LP code spec: {name!r}")
    spec = LP_SPECS[name]
    l = int(spec["l"])
    A_poly = [[poly_from_exps(cell, l) for cell in row] for row in spec["A_exps"]]  # type: ignore[index]
    info_cols = [int(x) for x in spec["info_cols"]]  # type: ignore[union-attr]
    mA = len(A_poly)
    nA = len(A_poly[0])
    rA = nA - mA
    B_poly = [[poly_conj(A_poly[i][j], l) for i in range(mA)] for j in range(nA)]
    mB, nB = nA, mA
    nL = nA * mB * l
    nR = mA * nB * l
    n = nL + nR

    nx = mA * mB * l
    nz = nA * nB * l
    hx = [0] * nx
    hz = [0] * nz
    for a in range(mA):
        for b in range(mB):
            rb = (a * mB + b) * l
            for i in range(nA):
                p = A_poly[a][i]
                if p:
                    cb = (i * mB + b) * l
                    for e in poly_exps(p, l):
                        for m in range(l):
                            hx[rb + ((m + e) % l)] ^= 1 << (cb + m)
            for j in range(nB):
                p = B_poly[b][j]
                if p:
                    cb = nL + (a * nB + j) * l
                    for e in poly_exps(p, l):
                        for m in range(l):
                            hx[rb + ((m + e) % l)] ^= 1 << (cb + m)

    for i in range(nA):
        for j in range(nB):
            rb = (i * nB + j) * l
            for b in range(mB):
                p = poly_conj(B_poly[b][j], l)  # = A[j][b]
                if p:
                    cb = (i * mB + b) * l
                    for e in poly_exps(p, l):
                        for m in range(l):
                            hz[rb + ((m + e) % l)] ^= 1 << (cb + m)
            for a in range(mA):
                p = poly_conj(A_poly[a][i], l)
                if p:
                    cb = nL + (a * nB + j) * l
                    for e in poly_exps(p, l):
                        for m in range(l):
                            hz[rb + ((m + e) % l)] ^= 1 << (cb + m)

    # Compute exact [[n, k]] (skip full GF2 rank if T3? Actually T3 is 1575x4350, fast enough ~1s)
    rkx = gf2.rank(hx)
    rkz = gf2.rank(hz)
    k = n - rkx - rkz
    kc = rA * rA * l

    # Solve canonical u_A over R_l
    u_A = _solve_canonical_uA(A_poly, info_cols, l)

    # Build canonical logical operators:
    # Z_{p, q, m} has u_A^{(p)} shifted by x^m on physical column b = info_cols[q] (left block)
    # X_{p, q, m} = tau(Z_{q, p, m})!
    z_log: Dict[Tuple[int, int, int], int] = {}
    x_log: Dict[Tuple[int, int, int], int] = {}
    for p_idx in range(rA):
        for q_idx in range(rA):
            col_b = info_cols[q_idx]
            u = u_A[p_idx]
            for m in range(l):
                zm = 0
                for col_i, poly in enumerate(u):
                    if not poly:
                        continue
                    for e in poly_exps(poly, l):
                        zm ^= 1 << ((col_i * nA + col_b) * l + ((m + e) % l))
                z_log[(p_idx, q_idx, m)] = zm

    for p_idx in range(rA):
        for q_idx in range(rA):
            col_i = info_cols[p_idx]
            u = u_A[q_idx]
            for m in range(l):
                xm = 0
                for col_b, poly in enumerate(u):
                    if not poly:
                        continue
                    for e in poly_exps(poly, l):
                        xm ^= 1 << ((col_i * nA + col_b) * l + ((m + e) % l))
                x_log[(p_idx, q_idx, m)] = xm

    return CanonicalLPCode(
        name=name, l=l, mA=mA, nA=nA, rA=rA, A_poly=A_poly, info_cols=info_cols,
        hx=hx, hz=hz, n=n, nL=nL, nR=nR, k=k, kc=kc,
        d_target=int(spec["d_target"]),  # type: ignore[arg-type]
        z_log=z_log, x_log=x_log, u_A=u_A,
    )
