"""Zero-float GF(2) sparse-basis reduction, check recycling, & L-PPM schedule compiler.

Implements Q4 (sparse-basis reduction + lazy allocation + early check retirement +
multi-start disjoint PPM layer packing) without float literals or ast.Div (`/`).
Supports arbitrary check rank r (removing the r > 13 / r > 14 limitation of
`canon_css_compiler.py`) and selects the tightest rigorous 80-digit error method.
"""
from __future__ import annotations

from decimal import Decimal, localcontext
from itertools import combinations, permutations
from math import comb
import random
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from ftqc_magic.block_triorthogonal import (
    certify_z_distance_mitm,
    solve_odd_weights_cz_free,
)

_PREC = 80
_LARGE_COST = 10 ** 12


def popcount(x: int) -> int:
    return bin(x).count("1")


def xor_expr(terms: Sequence[str]) -> str:
    cnt: Dict[str, int] = {}
    for t in terms:
        if t and t != "0":
            cnt[t] = cnt.get(t, 0) ^ 1
    live = sorted(k for k, v in cnt.items() if v)
    return "0" if not live else " ^ ".join(live)


def gf2_rank(rows: Sequence[int]) -> int:
    pivs: Dict[int, int] = {}
    for r in rows:
        v = int(r)
        while v:
            p = (v & -v).bit_length() - 1
            if p in pivs:
                v ^= pivs[p]
            else:
                pivs[p] = v
                break
    return len(pivs)


def gf2_rref_rows(rows: Sequence[int]) -> List[int]:
    pivs: Dict[int, int] = {}
    for r in rows:
        v = int(r)
        while v:
            p = (v & -v).bit_length() - 1
            if p in pivs:
                v ^= pivs[p]
            else:
                pivs[p] = v
                break
    return [pivs[p] for p in sorted(pivs)]


def gf2_nullspace(rows: Sequence[int], n: int) -> List[int]:
    pivs: Dict[int, int] = {}
    for r in rows:
        v = int(r)
        while v:
            p = v.bit_length() - 1
            if p in pivs:
                v ^= pivs[p]
            else:
                pivs[p] = v
                break
    for p in sorted(pivs):
        for p2 in list(pivs):
            if p2 != p and ((pivs[p2] >> p) & 1):
                pivs[p2] ^= pivs[p]
    return [
        (1 << f) | sum((1 << p) for p, row in pivs.items() if (row >> f) & 1)
        for f in range(n)
        if f not in pivs
    ]


def gf2_invert_submatrix(rows: Sequence[int], cols: Sequence[int]) -> Optional[List[int]]:
    r = len(cols)
    if len(rows) != r:
        return None
    aug = [
        sum((((rows[i] >> cols[j]) & 1) << j) for j in range(r)) | (1 << (r + i))
        for i in range(r)
    ]
    for col in range(r):
        piv = next((i for i in range(col, r) if (aug[i] >> col) & 1), None)
        if piv is None:
            return None
        aug[col], aug[piv] = aug[piv], aug[col]
        for i in range(r):
            if i != col and ((aug[i] >> col) & 1):
                aug[i] ^= aug[col]
    return [row >> r for row in aug]


def gf2_solve(eqs: Sequence[Tuple[int, int]], n_vars: int) -> Optional[List[int]]:
    pivots: List[Tuple[int, int, int]] = []
    for mask, rhs in eqs:
        m = int(mask)
        b = int(rhs) & 1
        for pcol, pm, pr in pivots:
            if (m >> pcol) & 1:
                m ^= pm
                b ^= pr
        if m == 0:
            if b:
                return None
            continue
        pcol = (m & -m).bit_length() - 1
        new_pivs: List[Tuple[int, int, int]] = []
        for oc, om, ob in pivots:
            if (om >> pcol) & 1:
                new_pivs.append((oc, om ^ m, ob ^ b))
            else:
                new_pivs.append((oc, om, ob))
        new_pivs.append((pcol, m, b))
        pivots = new_pivs
    sol = [0] * n_vars
    for pcol, pm, pb in sorted(pivots, key=lambda x: -x[0]):
        rest = pm ^ (1 << pcol)
        val = pb
        while rest:
            lsb = rest & -rest
            c = lsb.bit_length() - 1
            val ^= sol[c]
            rest ^= lsb
        sol[pcol] = val
    return sol


def solve_cz_free_powers(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    powers: Optional[Sequence[int]] = None,
) -> Optional[Tuple[Tuple[int, ...], Tuple[int, ...]]]:
    """Return odd powers in {1,3,5,7}^n and output linear Z/8Z phases if CZ-free.

    Handles both odd-weight T rows and even-weight CCZ/multi-qubit rows.
    """
    k, r = len(G1), len(G0)
    all_rows = [int(x) for x in G1] + [int(x) for x in G0]
    if any(popcount(row) & 1 for row in G0):
        return None
    for i in range(k + r):
        ri = all_rows[i]
        for j in range(i + 1, k + r):
            if popcount(ri & all_rows[j]) & 1:
                return None
            rij = ri & all_rows[j]
            if not rij:
                continue
            for l_idx in range(max(j + 1, k), k + r):
                if popcount(rij & all_rows[l_idx]) & 1:
                    return None

    if powers is not None:
        w = tuple(int(x) & 7 for x in powers)
        if len(w) != n or any((x & 1) == 0 for x in w):
            return None
    else:
        eqs_b: List[Tuple[int, int]] = []
        for i in range(k + r):
            ri = all_rows[i]
            for j in range(i + 1, k + r):
                ov = ri & all_rows[j]
                rhs = (popcount(ov) >> 1) & 1
                if ov or rhs:
                    eqs_b.append((ov, rhs))
        for a in range(r):
            ra = all_rows[k + a]
            eqs_b.append((ra, (popcount(ra) >> 1) & 1))
        b_sol = gf2_solve(eqs_b, n)
        if b_sol is None:
            return None
        w_mod4 = [1 + 2 * b for b in b_sol]
        eqs_c: List[Tuple[int, int]] = []
        for a in range(r):
            ra = all_rows[k + a]
            s = sum(w_mod4[q] for q in range(n) if (ra >> q) & 1) & 7
            if (s & 3) != 0:
                return None
            eqs_c.append((ra, (s >> 2) & 1))
        extra_c: List[Tuple[int, int]] = []
        for i in range(k):
            ri = all_rows[i]
            s = sum(w_mod4[q] for q in range(n) if (ri >> q) & 1) & 7
            if (s & 3) == 0:
                extra_c.append((ri, (s >> 2) & 1))
        c_sol = gf2_solve(eqs_c + extra_c, n)
        if c_sol is None:
            c_sol = gf2_solve(eqs_c, n)
        if c_sol is None:
            return None
        w = tuple((w_mod4[q] + 4 * c_sol[q]) & 7 for q in range(n))

    for i in range(k + r):
        for j in range(i + 1, k + r):
            ov = sum(w[q] for q in range(n) if ((all_rows[i] & all_rows[j]) >> q) & 1) & 3
            if ov != 0:
                return None
    for row in G0:
        lin = sum(w[q] for q in range(n) if (row >> q) & 1) & 7
        if lin != 0:
            return None
    d1o = tuple(sum(w[q] for q in range(n) if (row >> q) & 1) & 7 for row in G1)
    return w, d1o


def solve_stabilizer_cz_free_powers(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    powers: Optional[Sequence[int]] = None,
) -> Optional[Tuple[Tuple[int, ...], Tuple[int, ...], Tuple[Tuple[int, int], ...]]]:
    """Solve for odd input powers {1,3,5,7}^n that make `G0` CZ-free and `G0+G1` check-orthogonal.

    Unlike `solve_cz_free_powers`, output-output pairs (i < j < k) are permitted to have
    sum_{q in G1[i] & G1[j]} w_q == 2 (mod 4), returning those pairs as `output_cz_pairs`
    for post-projection Clifford CZ cleanup via ancilla-PPM star gadgets.
    """
    k, r = len(G1), len(G0)
    all_rows = [int(x) for x in G1] + [int(x) for x in G0]
    if any(popcount(row) & 1 for row in G0):
        return None
    for i in range(k + r):
        ri = all_rows[i]
        for j in range(i + 1, k + r):
            if popcount(ri & all_rows[j]) & 1:
                return None
            rij = ri & all_rows[j]
            if not rij:
                continue
            for l_idx in range(max(j + 1, k), k + r):
                if popcount(rij & all_rows[l_idx]) & 1:
                    return None

    if powers is not None:
        w = tuple(int(x) & 7 for x in powers)
        if len(w) != n or any((x & 1) == 0 for x in w):
            return None
    else:
        # First check if fully CZ-free powers exist!
        full_cz = solve_cz_free_powers(G1, G0, n, powers=None)
        if full_cz is not None:
            return full_cz[0], full_cz[1], ()
        # Otherwise enforce mod-4 zero ONLY on pairs involving G0 (stabilizer-stabilizer and stab-logical)!
        eqs_b: List[Tuple[int, int]] = []
        for i in range(k + r):
            ri = all_rows[i]
            for j in range(max(i + 1, k), k + r):
                ov = ri & all_rows[j]
                rhs = (popcount(ov) >> 1) & 1
                if ov or rhs:
                    eqs_b.append((ov, rhs))
        for a in range(r):
            ra = all_rows[k + a]
            eqs_b.append((ra, (popcount(ra) >> 1) & 1))
        b_sol = gf2_solve(eqs_b, n)
        if b_sol is None:
            return None
        w_mod4 = [1 + 2 * b for b in b_sol]
        eqs_c: List[Tuple[int, int]] = []
        for a in range(r):
            ra = all_rows[k + a]
            s = sum(w_mod4[q] for q in range(n) if (ra >> q) & 1) & 7
            if (s & 3) != 0:
                return None
            eqs_c.append((ra, (s >> 2) & 1))
        extra_c: List[Tuple[int, int]] = []
        for i in range(k):
            ri = all_rows[i]
            s = sum(w_mod4[q] for q in range(n) if (ri >> q) & 1) & 7
            if (s & 3) == 0:
                extra_c.append((ri, (s >> 2) & 1))
        c_sol = gf2_solve(eqs_c + extra_c, n)
        if c_sol is None:
            c_sol = gf2_solve(eqs_c, n)
        if c_sol is None:
            return None
        w = tuple((w_mod4[q] + 4 * c_sol[q]) & 7 for q in range(n))

    # Enforce ZERO CZ touching any G0 row (i or j >= k), and collect output CZ pairs (i < j < k)
    out_cz: List[Tuple[int, int]] = []
    for i in range(k + r):
        for j in range(i + 1, k + r):
            ov = sum(w[q] for q in range(n) if ((all_rows[i] & all_rows[j]) >> q) & 1) & 3
            if ov != 0:
                if i < k and j < k and ov == 2:
                    out_cz.append((i, j))
                else:
                    return None
    for row in G0:
        lin = sum(w[q] for q in range(n) if (row >> q) & 1) & 7
        if lin != 0:
            return None
    d1o = tuple(sum(w[q] for q in range(n) if (row >> q) & 1) & 7 for row in G1)
    return w, d1o, tuple(out_cz)


def make_target_meta(
    target_type: str,
    k: int,
    prefix: str = "o",
    ideal_state: Optional[Dict[str, Any]] = None,
    post_local_cliffords: Optional[Dict[int, str]] = None,
) -> Tuple[Dict[str, Any], Dict[int, str], List[int]]:
    """Construct competition outputs metadata + terminal Cliffords for a target family."""
    t_lin = [0] * k
    out_post: Dict[int, str] = {}
    if target_type == "T":
        states = [{"qubits": [f"{prefix}{i}"], "state_type": "T"} for i in range(k)]
        t_lin = [1] * k
        return {"m_F": k, "states": states}, out_post, t_lin
    if target_type in ("CCZ", "TOF"):
        if k % 3 != 0:
            raise ValueError(f"{target_type} requires k divisible by 3, got {k}")
        m_f = k // 3
        states = [
            {"qubits": [f"{prefix}{3 * s}", f"{prefix}{3 * s + 1}", f"{prefix}{3 * s + 2}"], "state_type": target_type}
            for s in range(m_f)
        ]
        if target_type == "TOF":
            for s in range(m_f):
                out_post[3 * s + 2] = "H"
        return {"m_F": m_f, "states": states}, out_post, t_lin
    if isinstance(ideal_state, list):
        if post_local_cliffords:
            out_post.update(post_local_cliffords)
        return {"m_F": len(ideal_state), "states": ideal_state}, out_post, t_lin
    if ideal_state is not None:
        states = [{"qubits": [f"{prefix}{i}" for i in range(k)], "state_type": target_type, "ideal_state": ideal_state}]
        if post_local_cliffords:
            out_post.update(post_local_cliffords)
        return {"m_F": 1, "states": states}, out_post, t_lin
    raise ValueError(f"Unsupported target_type {target_type!r} without explicit ideal_state")


def find_sparse_hz_basis(rows: Sequence[int], n: int, trials: int = 120, seed: int = 42) -> Tuple[List[int], List[int]]:
    """Find a low-weight, low-degree basis of H_Z = ker(rows) via randomized RREF + reductions."""
    base = gf2_nullspace(rows, n)
    m = len(base)
    if m == 0:
        return [], base
    rng = random.Random(seed)
    cands: Set[int] = set(base)
    for i in range(m):
        wi = popcount(base[i])
        for j in range(i + 1, m):
            v = base[i] ^ base[j]
            if v and popcount(v) <= max(wi, popcount(base[j])):
                cands.add(v)
    order = list(range(n))
    for _ in range(trials):
        rng.shuffle(order)
        inv_ord = [0] * n
        for pos, col in enumerate(order):
            inv_ord[col] = pos
        pivs: Dict[int, int] = {}
        for r in rows:
            v = 0
            tmp = r
            while tmp:
                lsb = tmp & -tmp
                q = lsb.bit_length() - 1
                v |= 1 << inv_ord[q]
                tmp ^= lsb
            while v:
                p = v.bit_length() - 1
                if p in pivs:
                    v ^= pivs[p]
                else:
                    pivs[p] = v
                    break
        for p in sorted(pivs):
            for p2 in list(pivs):
                if p2 != p and ((pivs[p2] >> p) & 1):
                    pivs[p2] ^= pivs[p]
        for f in range(n):
            if f not in pivs:
                vec_perm = (1 << f) | sum((1 << p) for p, row in pivs.items() if (row >> f) & 1)
                vec = 0
                while vec_perm:
                    lsb = vec_perm & -vec_perm
                    pos = lsb.bit_length() - 1
                    vec |= 1 << order[pos]
                    vec_perm ^= lsb
                cands.add(vec)
    # Remove weight-1 vectors only if none exist (cannot use weight-1 PPMs in L-PPM)
    valid = sorted([v for v in cands if popcount(v) >= 2], key=lambda v: (popcount(v), v))
    # Greedy independent basis selection minimizing total weight and max column degree
    col_deg = [0] * n
    chosen: List[int] = []
    rref_pivs: Dict[int, int] = {}
    for v in valid:
        tmp = v
        for p in sorted(rref_pivs, reverse=True):
            if (tmp >> p) & 1:
                tmp ^= rref_pivs[p]
        if tmp:
            p = tmp.bit_length() - 1
            rref_pivs[p] = tmp
            chosen.append(v)
            tv = v
            while tv:
                lsb = tv & -tv
                col_deg[lsb.bit_length() - 1] += 1
                tv ^= lsb
            if len(chosen) == m:
                break
    if len(chosen) < m:
        for v in base:
            tmp = v
            for p in sorted(rref_pivs, reverse=True):
                if (tmp >> p) & 1:
                    tmp ^= rref_pivs[p]
            if tmp:
                p = tmp.bit_length() - 1
                rref_pivs[p] = tmp
                chosen.append(v)
                if len(chosen) == m:
                    break
    # Pairwise XOR weight reduction while keeping popcount >= 2
    improved = True
    while improved:
        improved = False
        for i in range(m):
            wi = popcount(chosen[i])
            for j in range(m):
                if i == j:
                    continue
                nv = chosen[i] ^ chosen[j]
                if popcount(nv) >= 2 and popcount(nv) < wi:
                    chosen[i] = nv
                    wi = popcount(nv)
                    improved = True
    return chosen, base


def _find_canon_identity_blocks_any_r(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    trials: int = 80,
    seed: int = 42,
    max_blocks: int = 4,
) -> List[Tuple[List[int], List[int]]]:
    """Find (G1_sheared, I_out) with G1_sheared[:, I_out] = I_k for ANY r (including r > 14!).

    Uses randomized column-priority RREF on [G1^T; G0^T]^T: choosing a column set I_out
    and reducing G0 to eliminate off-diagonal/diagonal overlaps via GF(2) solve.
    """
    k, r = len(G1), len(G0)
    col_g1 = [sum(((G1[i] >> j) & 1) << i for i in range(k)) for j in range(n)]
    unit_cols = [[j for j in range(n) if col_g1[j] == (1 << i)] for i in range(k)]
    g0_inc = [sum((g >> c) & 1 for g in G0) for c in range(n)]
    rng = random.Random(seed)
    res: List[Tuple[List[int], List[int]]] = []
    seen: Set[Tuple[int, ...]] = set()
    if all(unit_cols):
        base = [min(u, key=lambda c: g0_inc[c]) for u in unit_cols]
        res.append((list(G1), base))
        seen.add(tuple(base))
        for _ in range(min(8, trials)):
            cand = [min(u, key=lambda c: (g0_inc[c], rng.randrange(0, 1000))) for u in unit_cols]
            if tuple(cand) not in seen:
                seen.add(tuple(cand))
                res.append((list(G1), cand))
                if len(res) >= max_blocks:
                    break

    # Also generate sheared (G1_w, I_out) minimizing weights / maximizing zero columns in G1_w
    # (essential for direct_z_chks when G1 has high weight like RM15!)
    all_rows = list(G1) + list(G0)
    col_all = [sum(((all_rows[i] >> j) & 1) << i for i in range(k + r)) for j in range(n)]
    cols_sorted = sorted(range(n), key=lambda c: (g0_inc[c], popcount(col_g1[c]), c))

    def _shear_g1_with_g0(g1_rows: Sequence[int], i_out_cols: Sequence[int]) -> List[int]:
        g0_sub = [sum(((G0[a] >> c) & 1) << a for a in range(r)) for c in i_out_cols]
        out_rows: List[int] = []
        # Find basis of G0 combinations that vanish on i_out_cols
        null_g0_coeffs = gf2_nullspace(g0_sub, r)
        null_g0_vecs = []
        for coeff in null_g0_coeffs:
            gv = 0
            for a in range(r):
                if (coeff >> a) & 1:
                    gv ^= G0[a]
            null_g0_vecs.append(gv)
        for i in range(k):
            eqs = [
                (g0_sub[j], ((1 if i == j else 0) ^ ((g1_rows[i] >> i_out_cols[j]) & 1)))
                for j in range(k)
            ]
            sol = gf2_solve(eqs, r)
            if sol is None:
                return []
            row = g1_rows[i]
            for a, bit in enumerate(sol):
                if bit:
                    row ^= G0[a]
            # Greedily reduce weight of row using null_g0_vecs (preserves row[:, i_out_cols] == e_i!)
            changed = True
            while changed:
                changed = False
                rw = popcount(row)
                for gv in null_g0_vecs:
                    if popcount(row ^ gv) < rw:
                        row ^= gv
                        rw = popcount(row)
                        changed = True
            out_rows.append(row)
        return out_rows

    if all(unit_cols) and res:
        sheared_res: List[Tuple[List[int], List[int]]] = []
        for _, base_out in res:
            sh = _shear_g1_with_g0(G1, base_out)
            if sh:
                sheared_res.append((sh, base_out))
        if sheared_res:
            res = sheared_res + res

    for tr in range(trials):
        if len(res) >= max_blocks * 2:
            break
        order = list(cols_sorted)
        if tr > 0:
            rng.shuffle(order)
            order.sort(key=lambda c: g0_inc[c] + rng.randrange(0, 3))
        pivs: Dict[int, int] = {}
        i_out: List[int] = []
        for c in order:
            v = col_all[c]
            for p in sorted(pivs, reverse=True):
                if (v >> p) & 1:
                    v ^= pivs[p]
            if v:
                pivs[v.bit_length() - 1] = v
                i_out.append(c)
                if len(i_out) == k:
                    break
        if len(i_out) < k or tuple(sorted(i_out)) in seen:
            continue
        sheared = _shear_g1_with_g0(G1, i_out)
        if sheared:
            seen.add(tuple(sorted(i_out)))
            res.append((sheared, i_out))
    return res[: max_blocks * 2]


def _complete_check_pivots(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    I_out: Sequence[int],
    trials: int = 16,
    seed: int = 42,
) -> List[List[int]]:
    k, r = len(G1), len(G0)
    G_all = list(G1) + list(G0)
    union_g1 = 0
    for row in G1:
        union_g1 |= row
    out_set = set(I_out)
    rem = [j for j in range(n) if j not in out_set]
    z_cols = [j for j in rem if not ((union_g1 >> j) & 1)]
    nz_cols = [j for j in rem if (union_g1 >> j) & 1]
    col_all = [sum(((G_all[i] >> j) & 1) << i for i in range(k + r)) for j in range(n)]
    piv_out: Dict[int, int] = {}
    for c in I_out:
        v = col_all[c]
        while v:
            p = v.bit_length() - 1
            if p in piv_out:
                v ^= piv_out[p]
            else:
                piv_out[p] = v
                break
    if len(piv_out) < k:
        return []
    rng = random.Random(seed)
    out: List[List[int]] = []
    seen: Set[Tuple[int, ...]] = set()
    for tr in range(trials):
        zc, nzc = list(z_cols), list(nz_cols)
        if tr > 0:
            rng.shuffle(zc)
            rng.shuffle(nzc)
        pivs, ichk = dict(piv_out), []
        for c in zc + nzc:
            v = col_all[c]
            while v:
                p = v.bit_length() - 1
                if p in pivs:
                    v ^= pivs[p]
                else:
                    pivs[p] = v
                    ichk.append(c)
                    break
            if len(ichk) == r:
                break
        if (
            len(ichk) == r
            and tuple(ichk) not in seen
            and gf2_invert_submatrix(G_all, list(I_out) + ichk) is not None
        ):
            seen.add(tuple(ichk))
            out.append(ichk)
    return out


def _reduce_basis_legal_any_r(
    rows: Sequence[int],
    k: int,
    trials: int = 24,
    seed: int = 7,
    forbid_wt1_out: bool = True,
) -> Tuple[Optional[List[int]], Optional[List[int]]]:
    """Invertible row-XOR transform T minimizing row weights & disjoint layer count for any r."""
    r = len(rows)
    if r == 0:
        return [], []
    rng = random.Random(seed)

    def legal(v: int) -> bool:
        if v == 0:
            return False
        if forbid_wt1_out and popcount(v) == 1 and v < (1 << k):
            return False
        return True

    best_r = None
    if r <= 12:
        span_v = [0]
        span_c = [0]
        for i, row in enumerate(rows):
            bit = 1 << i
            span_v += [x ^ row for x in span_v]
            span_c += [c ^ bit for c in span_c]
        pool = [
            (popcount(span_v[i]), span_v[i], span_c[i])
            for i in range(1, len(span_v))
            if legal(span_v[i])
        ]
        pool.sort(key=lambda t: (t[0], t[1]))
        wt1 = [t for t in pool if t[0] == 1]
        rest = [t for t in pool if t[0] > 1][:1024]
        for tr in range(trials):
            cur_pool = list(rest)
            if tr > 0:
                cur_pool.sort(key=lambda t: (t[0] + rng.randrange(0, 4), rng.randrange(0, 10000)))
            chosen_v: List[int] = []
            chosen_c: List[int] = []
            rbas: List[int] = []
            layers_v: List[int] = []

            def add_vec(v: int, c: int) -> bool:
                tmp = v
                for b in rbas:
                    tmp = min(tmp, tmp ^ b)
                if not tmp:
                    return False
                rbas.append(tmp)
                rbas.sort(reverse=True)
                chosen_v.append(v)
                chosen_c.append(c)
                if not (popcount(v) == 1 and v >= (1 << k)):
                    for li in range(len(layers_v)):
                        if (layers_v[li] & v) == 0:
                            layers_v[li] |= v
                            return True
                    layers_v.append(v)
                return True

            for _, v, c in wt1:
                add_vec(v, c)
            while len(chosen_v) < r:
                added = False
                for li in range(len(layers_v)):
                    for _, v, c in cur_pool:
                        if (layers_v[li] & v) == 0 and add_vec(v, c):
                            added = True
                            if len(chosen_v) == r:
                                break
                    if len(chosen_v) == r:
                        break
                if len(chosen_v) == r:
                    break
                if not added:
                    for _, v, c in cur_pool:
                        if add_vec(v, c):
                            added = True
                            break
                if not added:
                    break
            if len(chosen_v) == r:
                n_free = sum(1 for v in chosen_v if popcount(v) == 1 and v >= (1 << k))
                sc = (len(layers_v), -n_free, sum(popcount(v) for v in chosen_v))
                if best_r is None or sc < best_r[0]:
                    best_r = (sc, chosen_v, chosen_c)

    for tr in range(trials if r >= 2 else 1):
        cur = list(rows)
        T = [1 << i for i in range(r)]
        for i in range(r):
            if not legal(cur[i]):
                for j in range(r):
                    if j != i and legal(cur[i] ^ cur[j]):
                        cur[i] ^= cur[j]
                        T[i] ^= T[j]
                        break
        if tr > 0 and r >= 2:
            for _ in range(r):
                a, b = rng.sample(range(r), 2)
                if rng.randrange(0, 100) < 35 and legal(cur[a] ^ cur[b]):
                    cur[a] ^= cur[b]
                    T[a] ^= T[b]
        improved = True
        while improved:
            improved = False
            for i in range(r):
                wi = popcount(cur[i])
                for j in range(r):
                    if i == j:
                        continue
                    nv = cur[i] ^ cur[j]
                    if legal(nv) and popcount(nv) < wi:
                        cur[i] = nv
                        T[i] ^= T[j]
                        wi = popcount(nv)
                        improved = True
        for i in range(r):
            if popcount(cur[i]) == 1 and cur[i] >= (1 << k):
                for j in range(r):
                    if j != i and (cur[j] & cur[i]) and legal(cur[j] ^ cur[i]):
                        cur[j] ^= cur[i]
                        T[j] ^= T[i]
        if all(legal(v) for v in cur):
            n_free = sum(1 for v in cur if popcount(v) == 1 and v >= (1 << k))
            # Count greedy disjoint rounds among non-free rows
            nf = [v for v in cur if not (popcount(v) == 1 and v >= (1 << k))]
            rounds = _greedy_ppm_layers(nf)
            sc = (len(rounds), -n_free, sum(popcount(v) for v in cur))
            if best_r is None or sc < best_r[0]:
                best_r = (sc, cur, T)
    return (best_r[1], best_r[2]) if best_r else (None, None)


def _greedy_ppm_layers(masks: Sequence[int]) -> List[List[int]]:
    """Pack bitmasks into disjoint PPM layers, returning indices into `masks`."""
    rem = sorted(range(len(masks)), key=lambda i: (-popcount(masks[i]), i))
    layers: List[List[int]] = []
    while rem:
        used = 0
        lay: List[int] = []
        nxt: List[int] = []
        for idx in rem:
            m = masks[idx]
            if (m & used) == 0:
                used |= m
                lay.append(idx)
            else:
                nxt.append(idx)
        layers.append(lay)
        rem = nxt
    return layers


def _pack_hz_layers(
    cands: Sequence[int],
    hz_base: Sequence[int],
    m: int,
    rng: random.Random,
    mode: int,
) -> List[List[int]]:
    """Select an independent weight>=2 basis of H_Z and pack into disjoint layers."""
    pool = [v for v in set(cands) | set(hz_base) if popcount(v) >= 2]
    if mode == 0:
        pool.sort(key=lambda v: (popcount(v), v))
    elif mode == 1:
        pool.sort(key=lambda v: (popcount(v) + rng.randrange(0, 3), rng.randrange(0, 10000)))
    else:
        pool.sort(key=lambda v: (popcount(v) + rng.randrange(0, 5), rng.randrange(0, 10000)))
    chosen: List[int] = []
    pivs: Dict[int, int] = {}
    layers: List[List[int]] = []
    layer_used: List[int] = []

    def try_add(v: int) -> bool:
        tmp = v
        for p in sorted(pivs, reverse=True):
            if (tmp >> p) & 1:
                tmp ^= pivs[p]
        if not tmp:
            return False
        pivs[tmp.bit_length() - 1] = tmp
        chosen.append(v)
        for li in range(len(layers)):
            if (layer_used[li] & v) == 0:
                layer_used[li] |= v
                layers[li].append(v)
                return True
        layers.append([v])
        layer_used.append(v)
        return True

    layers: List[List[int]] = []
    layer_used: List[int] = []
    # Layer-by-layer maximal independent packing: try fitting into existing layers first!
    while len(chosen) < m:
        added_any = False
        for li in range(len(layers)):
            for v in pool:
                if (layer_used[li] & v) == 0 and try_add(v):
                    added_any = True
                    if len(chosen) == m:
                        break
            if len(chosen) == m:
                break
        if len(chosen) == m:
            break
        if not added_any:
            for v in pool:
                if try_add(v):
                    added_any = True
                    break
        if not added_any:
            break
    if len(chosen) < m:
        for v in hz_base:
            if popcount(v) >= 2:
                try_add(v)
                if len(chosen) == m:
                    break
    if len(chosen) < m:
        # Combine weight-1 vectors if any existed in hz_base
        for i in range(len(hz_base)):
            for j in range(i + 1, len(hz_base)):
                v = hz_base[i] ^ hz_base[j]
                if popcount(v) >= 2:
                    try_add(v)
                    if len(chosen) == m:
                        break
            if len(chosen) == m:
                break
    return layers


def _opt_z_layer_order(
    layers: Sequence[Sequence[int]],
    n: int,
    piv_cols: Sequence[int],
    nonpiv_cols: Sequence[int],
    rng: random.Random,
) -> List[List[int]]:
    """Order Z-PPM layers to minimize non-pivot idle cycles (exact for <= 6 layers, SA/greedy above)."""
    L = len(layers)
    if L <= 1:
        return [list(lay) for lay in layers]
    lay_mask = [0] * L
    for li, lay in enumerate(layers):
        for v in lay:
            lay_mask[li] |= v
    piv_mask = sum(1 << c for c in piv_cols)

    def score_perm(perm: Sequence[int]) -> int:
        first_c = [L + 1] * n
        last_c = [0] * n
        for tc, li in enumerate(perm, 1):
            mk = lay_mask[li]
            while mk:
                lsb = mk & -mk
                q = lsb.bit_length() - 1
                if tc < first_c[q]:
                    first_c[q] = tc
                last_c[q] = tc
                mk ^= lsb
        tot = 0
        for q in nonpiv_cols:
            if first_c[q] <= L:
                tot += last_c[q] - first_c[q] + 1
            else:
                tot += 1
        for q in piv_cols:
            if first_c[q] <= L:
                tot += (L + 1 - first_c[q])
            else:
                tot += L
        _ = piv_mask
        return tot

    if L <= 6:
        best_sc = _LARGE_COST
        best_p = list(range(L))
        for perm in permutations(range(L)):
            sc = score_perm(perm)
            if sc < best_sc:
                best_sc = sc
                best_p = list(perm)
        return [list(layers[i]) for i in best_p]

    best_p = sorted(range(L), key=lambda i: -popcount(lay_mask[i] & ~piv_mask))
    best_sc = score_perm(best_p)
    cur_p = list(best_p)
    cur_sc = best_sc
    for step in range(min(400, L * L * 8)):
        i, j = rng.sample(range(L), 2)
        cur_p[i], cur_p[j] = cur_p[j], cur_p[i]
        sc = score_perm(cur_p)
        if sc <= cur_sc:
            cur_sc = sc
            if sc < best_sc:
                best_sc = sc
                best_p = list(cur_p)
        else:
            cur_p[i], cur_p[j] = cur_p[j], cur_p[i]
        _ = step
    return [list(layers[i]) for i in best_p]


class _ScheduleEmitter:
    def __init__(self) -> None:
        self.cycles: Dict[int, Dict[str, List[Dict[str, Any]]]] = {}

    def _c(self, t: int) -> Dict[str, List[Dict[str, Any]]]:
        return self.cycles.setdefault(
            t, {"alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []}
        )

    def alloc_raw_t(self, t: int, q: str, port: int, idx: int) -> None:
        self._c(t)["alloc"].append({"op": "RAW_T", "q": q, "input_port": port, "input_idx": idx})

    def alloc_magic_in(self, t: int, qubits: Sequence[str], port: int, idx: int) -> None:
        self._c(t)["alloc"].append(
            {"op": "MAGIC_IN", "qubits": list(qubits), "input_port": port, "input_idx": idx}
        )

    def pre_clif(self, t: int, q: str, gate: str, cond: Optional[str] = None) -> None:
        if gate != "I" and cond != "0":
            op: Dict[str, Any] = {"op": "LOCAL_CLIF", "q": q, "gate": gate}
            if cond is not None and cond != "1":
                op["cond"] = cond
            self._c(t)["pre_clif"].append(op)

    def post_clif(self, t: int, q: str, gate: str, cond: Optional[str] = None) -> None:
        if gate != "I" and cond != "0":
            op: Dict[str, Any] = {"op": "LOCAL_CLIF", "q": q, "gate": gate}
            if cond is not None and cond != "1":
                op["cond"] = cond
            self._c(t)["post_clif"].append(op)

    def add_phase(self, t: int, q: str, delta: int, slot: str = "post", cond: Optional[str] = None) -> None:
        g = {0: "I", 2: "S", 4: "Z", 6: "Sdg"}.get(delta & 7)
        if g is None:
            raise ValueError(f"Non-Clifford phase delta={delta}")
        if g != "I":
            (self.pre_clif if slot == "pre" else self.post_clif)(t, q, g, cond=cond)

    def ppm(self, t: int, pauli: Dict[str, str], out: str, cond: Optional[str] = None) -> None:
        if cond != "0":
            op: Dict[str, Any] = {"op": "PPM", "pauli": dict(pauli), "out": out}
            if cond is not None and cond != "1":
                op["cond"] = cond
            self._c(t)["ppms"].append(op)

    def meas(self, t: int, q: str, basis: str, out: str) -> None:
        self._c(t)["meas"].append({"op": "MEAS_1Q", "q": q, "basis": basis, "out": out})

    def to_list(self, t_run: int) -> List[Dict[str, Any]]:
        return [
            {"t": t, **{k: v for k, v in self.cycles[t].items() if v}}
            for t in range(1, t_run + 1)
            if t in self.cycles and any(self.cycles[t].values())
        ]


def _audit_metrics(fac: Dict[str, Any]) -> Dict[str, int]:
    sched = fac["schedule"]
    T_run = int(sched["T_run"])
    out_set = set(sched["output_qubits"])
    alloc_t: Dict[str, int] = {}
    free_t: Dict[str, int] = {}
    for cyc in sched["cycles"]:
        t = int(cyc["t"])
        for op in cyc.get("alloc", []):
            for q in (op["qubits"] if "qubits" in op else [op["q"]]):
                if q in alloc_t:
                    raise ValueError(f"Double alloc of {q}")
                alloc_t[q] = t
        seen_p: Set[str] = set()
        for op in cyc.get("ppms", []):
            if len(op["pauli"]) < 2:
                raise ValueError(f"Weight < 2 PPM at t={t}")
            if not op.get("cond"):
                for q in op["pauli"]:
                    if q in seen_p:
                        raise ValueError(f"Overlapping PPM on {q} at t={t}")
                    seen_p.add(q)
        for op in cyc.get("meas", []):
            free_t[op["q"]] = t
    for q in out_set:
        if q in free_t:
            raise ValueError(f"Output {q} freed early")
        free_t[q] = T_run
    if any(q not in free_t for q in alloc_t):
        raise ValueError("Unfreed non-output qubit")
    v_run = sum(free_t[q] - alloc_t[q] + 1 for q in alloc_t)
    w_peak = max(
        (sum(1 for q in alloc_t if alloc_t[q] <= t <= free_t[q]) for t in range(1, T_run + 1)),
        default=0,
    )
    return {"T_run": T_run, "W_peak": w_peak, "V_run": v_run}


def _emit_schedule_from_plan(
    fid: str,
    desc: str,
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    outputs_meta: Dict[str, Any],
    input_source: str,
    G1_w: Sequence[int],
    G0_red: Sequence[int],
    I_out: Sequence[int],
    I_chk: Sequence[int],
    I_nonpiv: Sequence[int],
    chk_red: Sequence[int],
    free_x: Dict[int, int],
    non_free_a: Sequence[int],
    v_red_nf: Sequence[int],
    R_inv: Sequence[int],
    powers: Sequence[int],
    d1o: Sequence[int],
    z_layers: Sequence[Sequence[int]],
    t_lin_target: Sequence[int],
    output_post_1q: Optional[Dict[int, str]],
    error_model_cfg: Dict[str, Any],
) -> Tuple[Dict[str, Any], Dict[str, int]]:
    k, r = len(G1), len(G0)
    m = n - (k + r)
    out_names = [q for st in outputs_meta["states"] for q in st["qubits"]]
    piv_cols = list(I_out) + list(I_chk)
    q_name = {
        **{c: out_names[i] for i, c in enumerate(I_out)},
        **{c: f"c{a}" for a, c in enumerate(I_chk)},
        **{c: f"j{idx}" for idx, c in enumerate(I_nonpiv)},
    }
    chosen: List[int] = []
    stab_cyc: List[int] = []
    first_z = [10 ** 9] * n
    last_z = [0] * n
    for tc, lay in enumerate(z_layers, 1):
        for v in lay:
            chosen.append(v)
            stab_cyc.append(tc)
            for q in range(n):
                if (v >> q) & 1:
                    if tc < first_z[q]:
                        first_z[q] = tc
                    last_z[q] = tc
    for q in range(n):
        if first_z[q] == 10 ** 9:
            first_z[q] = 1
            last_z[q] = 1

    col_ord = list(piv_cols) + sorted(I_nonpiv, key=lambda q: -last_z[q])
    col_v = [sum(((chosen[row] >> q) & 1) << row for row in range(m)) for q in range(n)]
    P: List[int] = []
    pbas: List[int] = []
    for q in col_ord:
        tmp = col_v[q]
        for b in pbas:
            if tmp & (1 << (b.bit_length() - 1)):
                tmp ^= b
        if tmp:
            P.append(q)
            pbas.append(tmp)
            pbas.sort(reverse=True)
            if len(P) == m:
                break
    P_inv = gf2_invert_submatrix(chosen, P)
    if P_inv is None:
        raise ValueError("Selected H_Z does not have full rank m")
    z0_deps = {P[j]: P_inv[j] for j in range(m)}
    z0_expr = {
        q: xor_expr([f"sz_{s}" for s in range(m) if (dm >> s) & 1])
        for q, dm in z0_deps.items()
    }

    sb = _ScheduleEmitter()
    for q in range(n):
        if input_source == "RAW_T":
            sb.alloc_raw_t(first_z[q], q_name[q], 0, q)
        else:
            sb.alloc_magic_in(first_z[q], [q_name[q]], 0, q)
        sb.add_phase(first_z[q], q_name[q], (powers[q] - 1) & 7, slot="pre")

    s_idx = 0
    for tc, lay in enumerate(z_layers, 1):
        for v in lay:
            pauli = {q_name[q]: "Z" for q in range(n) if (v >> q) & 1}
            sb.ppm(tc, pauli, f"sz_{s_idx}")
            s_idx += 1

    t_fix: Dict[int, int] = {}
    fix_is_pre: Dict[int, bool] = {}
    for q in range(n):
        if q in z0_deps:
            md = max((stab_cyc[s] for s in range(m) if (z0_deps[q] >> s) & 1), default=0)
            tf = max(last_z[q], md + 1)
            is_pre = tf > last_z[q]
            fn = sb.pre_clif if is_pre else sb.post_clif
            fn(tf, q_name[q], "X", cond=z0_expr[q])
            fn(tf, q_name[q], "S" if (powers[q] & 3) == 1 else "Sdg", cond=z0_expr[q])
        else:
            tf = last_z[q]
            is_pre = False
        t_fix[q] = tf
        fix_is_pre[q] = is_pre

    for q in I_nonpiv:
        sb.meas(t_fix[q], q_name[q], "X", f"mx_{q}")

    t_all_z = max(((t_fix[q] if not fix_is_pre[q] else t_fix[q] - 1) for q in range(n)), default=1)
    t_chk_start = max(
        t_all_z + 1,
        max(((t_fix[q] if fix_is_pre[q] else t_fix[q] + 1) for q in piv_cols), default=2),
    )
    free_ci_to_a = {ci: a for a, ci in free_x.items()}
    for a, ci in free_x.items():
        sb.meas(max(t_all_z, t_fix[I_chk[ci]]), q_name[I_chk[ci]], "X", f"px_{a}")

    busy_mask: Dict[int, int] = {}
    px_t: Dict[int, int] = {}
    unsched = sorted(non_free_a, key=lambda a: (-popcount(chk_red[a]), a))
    t_cur = t_chk_start
    while unsched:
        used = 0
        rem_u: List[int] = []
        for a in unsched:
            if (chk_red[a] & used) == 0:
                used |= chk_red[a]
                px_t[a] = t_cur
                pauli = {q_name[piv_cols[j]]: "X" for j in range(k + r) if (chk_red[a] >> j) & 1}
                sb.ppm(t_cur, pauli, f"px_{a}")
            else:
                rem_u.append(a)
        busy_mask[t_cur] = used
        unsched = rem_u
        t_cur += 1

    nf_len = len(non_free_a)
    z_ppm_chks: List[int] = []
    direct_z_chks: List[Tuple[int, int]] = []
    for b in range(nf_len):
        ve = v_red_nf[b]
        if popcount(ve) == 1 and ve >= (1 << k):
            direct_z_chks.append((b, ve.bit_length() - 1 - k))
        else:
            z_ppm_chks.append(b)
    wz_t: Dict[int, int] = {}
    for b in sorted(z_ppm_chks, key=lambda x: (-popcount(v_red_nf[x]), x)):
        ve = v_red_nf[b]
        tc = max(
            [t_chk_start]
            + [px_t[a] + 1 for a in non_free_a if (popcount(chk_red[a] & ve) & 1)]
        )
        while (busy_mask.get(tc, 0) & ve) != 0:
            tc += 1
        busy_mask[tc] = busy_mask.get(tc, 0) | ve
        wz_t[b] = tc
        pauli = {q_name[piv_cols[j]]: "Z" for j in range(k + r) if (ve >> j) & 1}
        sb.ppm(tc, pauli, f"wz_{b}")

    direct_chk_idx = {ci: b for b, ci in direct_z_chks}
    t_end = max([t_all_z] + list(px_t.values()) + list(wz_t.values()))
    for ci in range(r):
        if ci in free_ci_to_a:
            t_end = max(t_end, max(t_all_z, t_fix[I_chk[ci]]))
            continue
        bit_ci = 1 << (k + ci)
        lt = max(
            [t_chk_start - 1]
            + [px_t[a] for a in non_free_a if chk_red[a] & bit_ci]
            + [wz_t[b] for b in wz_t if v_red_nf[b] & bit_ci]
        )
        if ci in direct_chk_idx:
            sb.meas(lt, q_name[I_chk[ci]], "Z", f"wz_{direct_chk_idx[ci]}")
            t_end = max(t_end, lt)
        else:
            tf_c = max(lt, t_all_z)
            sb.meas(tf_c, q_name[I_chk[ci]], "X", f"cx_{ci}")
            t_end = max(t_end, tf_c)

    x_frame: Dict[int, List[str]] = {}
    for i in range(k):
        w_mask = 0
        for idx_nf, a in enumerate(non_free_a):
            if (G0_red[a] >> I_out[i]) & 1:
                w_mask ^= R_inv[idx_nf]
        x_frame[i] = [f"wz_{b}" for b in range(nf_len) if (w_mask >> b) & 1]

    z_frame: Dict[int, List[str]] = {}
    for i in range(k):
        z_src = [f"mx_{j}" for j in I_nonpiv if (G1_w[i] >> j) & 1]
        for ci in range(r):
            if (G1_w[i] >> I_chk[ci]) & 1:
                if ci in free_ci_to_a:
                    z_src.append(f"px_{free_ci_to_a[ci]}")
                elif ci not in direct_chk_idx:
                    z_src.append(f"cx_{ci}")
        diff = (t_lin_target[i] - d1o[i]) & 7
        if diff:
            sb.add_phase(t_end, out_names[i], diff, "post")
            if diff in (2, 6):
                z_src.extend(x_frame[i])
        z_frame[i] = z_src

    if output_post_1q:
        for i, gate in sorted(output_post_1q.items()):
            sb.post_clif(t_end, out_names[i], gate)
            if gate == "H":
                x_frame[i], z_frame[i] = z_frame[i], x_frame[i]
            elif gate in ("S", "Sdg"):
                z_frame[i] = list(z_frame[i]) + list(x_frame[i])

    frame = {out_names[i]: {"X": xor_expr(x_frame[i]), "Z": xor_expr(z_frame[i])} for i in range(k)}
    syn = [
        {"name": f"chk_{a}", "expr": xor_expr([f"px_{a}"] + [f"mx_{j}" for j in I_nonpiv if (G0_red[a] >> j) & 1])}
        for a in range(r)
    ]
    em = dict(error_model_cfg)
    em["generator_matrix"] = {
        "G1": ["".join(str((row >> j) & 1) for j in range(n)) for row in G1],
        "G0": ["".join(str((row >> j) & 1) for j in range(n)) for row in G0],
    }
    fac: Dict[str, Any] = {
        "id": fid,
        "description": desc,
        "code_type": "triorthogonal",
        "inputs": [{"port": 0, "state_type": "T", "width": 1, "count": n, "source": input_source}],
        "outputs": outputs_meta,
        "error_model": em,
        "schedule": {
            "T_run": t_end,
            "output_qubits": out_names,
            "cycles": sb.to_list(t_end),
            "output_pauli_frame": frame,
            "syndrome_checks": syn,
        },
    }
    st = _audit_metrics(fac)
    st["z_layers"] = len(z_layers)
    return fac, st


def choose_error_model_cfg(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    max_d_mitm: int = 6,
) -> Dict[str, Any]:
    """Choose the tightest rigorous 80-digit error model for (G1, G0)."""
    k, r = len(G1), len(G0)
    if k + r <= 22:
        return {"method": "macwilliams_exact", "marginal_mode": "q_max"}
    from ftqc_magic.matrix import BinaryFactory

    bf = BinaryFactory(k=k, r=r, n=n, output_rows=tuple(G1), check_rows=tuple(G0), gamma=(1,) * n)
    try:
        dc = bf.certify_distance(max_exact_weight=min(n, max_d_mitm), use_sat_if_available=False)
        d_z = int(dc.distance)
    except Exception:
        d_z = int(max_d_mitm) + 1
    if r <= 24:
        return {"method": "accepted_tail_upper_bound", "marginal_mode": "q_max", "d_Z": d_z}
    return {"method": "binomial_tail_upper_bound", "marginal_mode": "q_max", "d_Z": d_z}


def evaluate_css_error_80d(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    p_str: str = "1e-3",
    method: Optional[str] = None,
    max_d_mitm: int = 6,
) -> Dict[str, Any]:
    """Zero-float 80-digit Decimal evaluation matching `error_engine_80d.py` conventions."""
    k, r = len(G1), len(G0)
    if method is None:
        cfg = choose_error_model_cfg(G1, G0, n, max_d_mitm=max_d_mitm)
        method = cfg["method"]
    with localcontext() as ctx:
        ctx.prec = _PREC
        p = Decimal(p_str)
        q = Decimal(1) - p
        if method == "macwilliams_exact":
            lam = Decimal(1) - Decimal(2) * p
            pows = [Decimal(1)] * (n + 1)
            for i in range(1, n + 1):
                pows[i] = pows[i - 1] * lam

            def sum_rows(rows: Sequence[int]) -> Decimal:
                m_r = len(rows)
                acc = Decimal(1)
                cur = 0
                for idx in range(1, 1 << m_r):
                    cur ^= rows[(idx & -idx).bit_length() - 1]
                    acc += pows[popcount(cur)]
                return ctx.divide(acc, Decimal(1 << m_r))

            p_acc = sum_rows(G0)
            p_ok = sum_rows(list(G1) + list(G0))
            p_blk = max(Decimal(0), Decimal(1) - ctx.divide(p_ok, p_acc))
            return {
                "method": method,
                "p_acc_str": str(p_acc),
                "P_block_str": str(p_blk),
                "d_Z": None,
                "A_d": None,
            }

        from ftqc_magic.matrix import BinaryFactory

        bf = BinaryFactory(k=k, r=r, n=n, output_rows=tuple(G1), check_rows=tuple(G0), gamma=(1,) * n)
        dc = bf.certify_distance(max_exact_weight=min(n, max_d_mitm), use_sat_if_available=False)
        d_z = int(dc.distance)
        a_d = int(dc.leading_harmful_count)
        if method in ("accepted_tail_upper_bound", "macwilliams_c0_tail_upper_bound"):
            hist = [0] * (n + 1)
            hist[0] = 1
            cur = 0
            for idx in range(1, 1 << r):
                cur ^= G0[(idx & -idx).bit_length() - 1]
                hist[popcount(cur)] += 1
            lam = Decimal(1) - Decimal(2) * p
            pows = [Decimal(1)] * (n + 1)
            for i in range(1, n + 1):
                pows[i] = pows[i - 1] * lam
            p_acc = ctx.divide(
                sum(Decimal(c) * pows[w] for w, c in enumerate(hist) if c),
                Decimal(1 << r),
            )
            p_lead = Decimal(a_d) * (p ** d_z) * (q ** (n - d_z))
            p_le_d_minus_1 = q ** n
            p_tail = max(Decimal(0), p_acc - p_le_d_minus_1 - p_lead)
            p_blk = min(Decimal(1), ctx.divide(p_lead + p_tail, p_acc))
            return {
                "method": method,
                "p_acc_str": str(p_acc),
                "P_block_str": str(p_blk),
                "d_Z": d_z,
                "A_d": a_d,
            }

        p_acc_lb = q ** n
        p_lead = Decimal(a_d) * (p ** d_z) * (q ** (n - d_z))
        p_tail = sum(
            (Decimal(comb(n, w)) * (p ** w) * (q ** (n - w)) for w in range(d_z + 1, n + 1)),
            Decimal(0),
        )
        p_blk = min(Decimal(1), ctx.divide(p_lead + p_tail, p_acc_lb))
        return {
            "method": "binomial_tail_upper_bound",
            "p_acc_str": str(p_acc_lb),
            "P_block_str": str(p_blk),
            "d_Z": d_z,
            "A_d": a_d,
        }


def compile_sparse_css_lppm(
    fid: str,
    desc: str,
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    target_type: str = "T",
    powers: Optional[Sequence[int]] = None,
    input_source: str = "RAW_T",
    ideal_state: Optional[Dict[str, Any]] = None,
    post_local_cliffords: Optional[Dict[int, str]] = None,
    hz_trials: int = 120,
    z_layer_trials: int = 16,
    pivot_trials: int = 40,
    seed: int = 42,
    error_model_cfg: Optional[Dict[str, Any]] = None,
) -> Optional[Tuple[Dict[str, Any], Dict[str, int]]]:
    """Compile a CZ-free CSS/generalized-triorthogonal factory into a sparse L-PPM schedule.

    Works for arbitrary check rank r (including r >= 14), enforces zero IEEE-754 floats,
    and minimizes V_run = sum_q (t_free(q) - t_alloc(q) + 1).
    """
    k, r = len(G1), len(G0)
    m = n - (k + r)
    if m < 0:
        return None
    cz_res = solve_cz_free_powers(G1, G0, n, powers=powers)
    if cz_res is None:
        return None
    w_pow, d1o = cz_res
    outputs_meta, out_post, t_lin = make_target_meta(
        target_type, k, ideal_state=ideal_state, post_local_cliffords=post_local_cliffords
    )
    if error_model_cfg is None:
        error_model_cfg = choose_error_model_cfg(G1, G0, n)

    id_blocks = _find_canon_identity_blocks_any_r(G1, G0, n, trials=pivot_trials, seed=seed, max_blocks=4)
    if not id_blocks:
        return None

    plans: List[Tuple[Any, ...]] = []
    seen_piv: Set[Tuple[int, ...]] = set()
    for b_idx, (g1_w, i_out) in enumerate(id_blocks):
        for i_chk in _complete_check_pivots(g1_w, G0, n, i_out, trials=12, seed=seed + b_idx):
            piv_cols = list(i_out) + list(i_chk)
            pkey = tuple(piv_cols)
            if pkey in seen_piv:
                continue
            seen_piv.add(pkey)
            chk_orig = [sum(((G0[a] >> piv_cols[j]) & 1) << j for j in range(k + r)) for a in range(r)]
            chk_red, q_mat = _reduce_basis_legal_any_r(
                chk_orig, k, trials=16, seed=seed + len(plans), forbid_wt1_out=True
            )
            if chk_red is None or q_mat is None:
                continue
            G0_red = []
            for a in range(r):
                row = 0
                for b in range(r):
                    if (q_mat[a] >> b) & 1:
                        row ^= G0[b]
                G0_red.append(row)
            free_x: Dict[int, int] = {}
            for a in range(r):
                if popcount(chk_red[a]) == 1 and chk_red[a] >= (1 << k):
                    ci = chk_red[a].bit_length() - 1 - k
                    if all(a2 == a or not ((chk_red[a2] >> (k + ci)) & 1) for a2 in range(r)):
                        free_x[a] = ci
            g_inv = gf2_invert_submatrix(list(g1_w) + G0_red, piv_cols)
            if g_inv is None:
                continue
            non_free_a = [a for a in range(r) if a not in free_x]
            if any(popcount(chk_red[a]) < 2 for a in non_free_a):
                continue
            v_ext_nf = [sum(((g_inv[j] >> (k + a)) & 1) << j for j in range(k + r)) for a in non_free_a]
            if non_free_a:
                v_red_nf, r_mat = _reduce_basis_legal_any_r(
                    v_ext_nf, k, trials=16, seed=seed + 100 + len(plans), forbid_wt1_out=True
                )
                if v_red_nf is None or r_mat is None:
                    continue
            else:
                v_red_nf, r_mat = [], []
            x_r = len(_greedy_ppm_layers([chk_red[a] for a in non_free_a]))
            z_r = len(_greedy_ppm_layers(v_red_nf))
            sc = (
                x_r + z_r,
                -len(free_x),
                sum(popcount(chk_red[a]) for a in non_free_a) + sum(popcount(x) for x in v_red_nf),
            )
            plans.append((sc, g1_w, i_out, i_chk, piv_cols, chk_red, G0_red, free_x, non_free_a, v_red_nf, r_mat))

    if not plans:
        return None
    plans.sort(key=lambda x: x[0])
    top_plans = plans[:3]

    cands, hz_base = find_sparse_hz_basis(list(G1) + list(G0), n, trials=hz_trials, seed=seed)
    cands_alt, _ = find_sparse_hz_basis(list(G1) + list(G0), n, trials=max(30, hz_trials // 2), seed=seed + 95)
    cands_list = [cands, cands_alt]

    best_res: Optional[Tuple[Tuple[int, int, int], Dict[str, Any], Dict[str, int]]] = None
    for p_idx, plan in enumerate(top_plans):
        _, g1_w, i_out, i_chk, piv_cols, chk_red, g0_red, free_x, non_free_a, v_red_nf, r_mat = plan
        nf_len = len(non_free_a)
        r_inv = gf2_invert_submatrix(r_mat, list(range(nf_len))) if nf_len else []
        if r_inv is None:
            continue
        i_nonpiv = [j for j in range(n) if j not in set(piv_cols)]
        seen_z: Set[Tuple[Tuple[int, ...], ...]] = set()
        for c_idx, c_pool in enumerate(cands_list):
            rng = random.Random(seed + 13 * p_idx + 7 * c_idx)
            for tr in range(z_layer_trials):
                zl0 = _pack_hz_layers(c_pool, hz_base, m, rng, tr % 3)
                if sum(len(lay) for lay in zl0) != m:
                    continue
                zkey = tuple(sorted(tuple(sorted(lay)) for lay in zl0))
                if zkey in seen_z:
                    continue
                seen_z.add(zkey)
                z_layers = _opt_z_layer_order(zl0, n, piv_cols, i_nonpiv, rng)
                fac, st = _emit_schedule_from_plan(
                    fid, desc, G1, G0, n, outputs_meta, input_source,
                    g1_w, g0_red, i_out, i_chk, i_nonpiv, chk_red, free_x, non_free_a,
                    v_red_nf, r_inv, w_pow, d1o, z_layers, t_lin, out_post, error_model_cfg,
                )
                key_s = (st["V_run"], st["T_run"], st["W_peak"])
                if best_res is None or key_s < best_res[0]:
                    best_res = (key_s, fac, st)
    return (best_res[1], best_res[2]) if best_res else None


def compile_symmetric_pure_z_lppm(
    fid: str,
    desc: str,
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
    target_name: str,
    *,
    copies: int = 1,
    powers: Optional[Sequence[int]] = None,
    input_source: str = "RAW_T",
    error_model_cfg: Optional[Dict[str, Any]] = None,
    restarts: int = 16,
    seed: int = 42,
) -> Optional[Tuple[Dict[str, Any], Dict[str, int]]]:
    """Thin dispatch hook routing symmetry-certified CSS factories to Pure Z-Projection."""
    from ftqc_qldpc_msd.pure_z_projection_compiler import compile_pure_z_projection_lppm
    from ftqc_qldpc_msd.rm2_exterior_packer import multi_copy_spec

    spec = multi_copy_spec(target_name, copies)
    return compile_pure_z_projection_lppm(
        fid,
        desc,
        G1,
        G0,
        n,
        spec,
        powers=powers,
        input_source=input_source,
        error_model_cfg=error_model_cfg,
        copies=copies,
        restarts=restarts,
        seed=seed,
    )
