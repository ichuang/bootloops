"""Exact zero-float, zero-ast.Div L-PPM compilers, optimizers, & Q(omega_8) statevector oracle.

Implements:
1. `compile_css_factory`: Compiles any `BinaryFactory` / `BorrowedIdentityFactory` CSS X-shadow
   via extended matrix G_ext = [G_1 | I_k; G_0 | 0] and greedy sparse G_ext^perp Z-PPM packing
   with delayed RAW_T/MAGIC_IN allocations and exact affine output_pauli_frame / syndrome_checks.
2. `compile_symbol_ccz_factory`: Compiles any (A, B, cold_triples) satisfying P-Thm-2 Part (a)
   (`3|c`, `c<=22`, whole-triple `cold`, `rank(A[:, cold])==c`, inhomogeneous cubic parity)
   into a valid `symbol_proof.py` `CCZ projection` schedule with weight-reduced Z-PPM basis of
   ker([A | B]), delayed MAGIC_IN, early cold MEAS_1Q(X), and adaptive `_late` gadgets.
3. `compress_lppm_schedule`: Multi-start optimizer minimizing `V_run` on existing competition
   schedules (`Klein_25CCZ_3TOF_twins`, `L1_14T_2CCZ`, Track 1/2 CSS schedules).
4. `statevector_verify_lppm`: Disjoint pure-stdlib Q(omega_8) 2^n statevector simulator (`P3`).
"""
from __future__ import annotations

import copy
from itertools import permutations
import random
from fractions import Fraction
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

from .exact_math import QOmega8, frac_div, parse_exact_fraction


_GAMMA_INIT_CLIF: Dict[int, Tuple[str, ...]] = {
    1: (),
    3: ("S",),
    5: ("Z",),
    7: ("Sdg",),
}

_GAMMA_X_FIXUP: Dict[int, Tuple[str, ...]] = {
    1: ("X", "S"),
    3: ("X", "Sdg"),
    5: ("X", "S"),
    7: ("X", "Sdg"),
}


def _gf2_rref(rows: Sequence[int], n_cols: int, *, col_order: Sequence[int] | None = None) -> Tuple[List[int], List[int]]:
    """Return RREF rows and pivot column indices in `col_order` preference."""
    order = list(col_order) if col_order is not None else list(range(n_cols))
    pivs: List[Tuple[int, int]] = []
    for row in rows:
        v = int(row)
        for col, prow in pivs:
            if (v >> col) & 1:
                v ^= prow
        if v:
            lead = next(c for c in order if (v >> c) & 1)
            pivs = [(c, pr ^ v if ((pr >> lead) & 1) else pr) for c, pr in pivs]
            pivs.append((lead, v))
    pivs.sort(key=lambda item: order.index(item[0]))
    return [pr for _, pr in pivs], [c for c, _ in pivs]


def _gf2_nullspace(rows: Sequence[int], n_cols: int, *, col_order: Sequence[int] | None = None) -> Tuple[List[int], List[int]]:
    """Compute basis of ker(rows) with diagonal identity on free columns, sorted by `col_order`."""
    order = list(col_order) if col_order is not None else list(range(n_cols))
    rref, piv_cols = _gf2_rref(rows, n_cols, col_order=order)
    piv_map = dict(zip(piv_cols, rref))
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n_cols) if c not in piv_set]
    basis: List[int] = []
    for fc in free_cols:
        vec = 1 << fc
        for pcol, prow in piv_map.items():
            if (prow >> fc) & 1:
                vec |= 1 << pcol
        basis.append(vec)
    return basis, free_cols


def _gf2_solve_right_inverse(h_rows: Sequence[int], n_cols: int, *, prefer_free: Sequence[int] = ()) -> List[int]:
    """Find m-bit XOR expressions c_0..c_{n_cols-1} (as ints of len(h_rows) bits) s.t. H * c = I_m.

    Each column j gets an int mask over m = len(h_rows) syndrome bits `sz_0..sz_{m-1}`.
    Minimizes weight of columns outside `prefer_free` via greedy column preference and row reduction.
    """
    m = len(h_rows)
    if m == 0:
        return [0] * n_cols
    # Build transpose columns: col[j] has bit `i` = (h_rows[i] >> j) & 1, for j = 0..n_cols-1
    # We need m columns from `0..n_cols-1` whose m x m submatrix is invertible!
    cols = [
        sum((((int(h_rows[i]) >> j) & 1) << i) for i in range(m))
        for j in range(n_cols)
    ]
    pref_set = set(prefer_free)
    # Order candidate columns: preferred columns first (e.g. output qubits!), then lowest-weight raw cols
    cand_order = sorted(
        range(n_cols),
        key=lambda j: (0 if j in pref_set else 1, cols[j].bit_count(), j),
    )
    piv_cols: List[int] = []
    aug: List[Tuple[int, int, int]] = []  # (orig_j, reduced_vec, inv_mask_in_m)
    for j in cand_order:
        v = cols[j]
        inv_v = 1 << len(piv_cols) if len(piv_cols) < m else 0
        for p_idx, (_, pv, _) in enumerate(aug):
            lead = (pv & -pv).bit_length() - 1
            if (v >> lead) & 1:
                v ^= pv
        if v:
            aug.append((j, v, 0))
            piv_cols.append(j)
            if len(piv_cols) == m:
                break
    if len(piv_cols) != m:
        raise ValueError("H_PPM matrix does not have full row rank")

    # Solve H[:, piv_cols] * C_sub = I_m via Gaussian elimination on m x m submatrix
    work = [[(cols[j] >> r) & 1 for j in piv_cols] + [1 if r == i else 0 for i in range(m)] for r in range(m)]
    for col_i in range(m):
        piv_r = next((rr for rr in range(col_i, m) if work[rr][col_i]), None)
        if piv_r is None:
            raise ValueError("Singular selected submatrix in _gf2_solve_right_inverse")
        if piv_r != col_i:
            work[col_i], work[piv_r] = work[piv_r], work[col_i]
        prow = work[col_i]
        for rr in range(m):
            if rr != col_i and work[rr][col_i]:
                wrow = work[rr]
                for cc in range(2 * m):
                    wrow[cc] ^= prow[cc]

    c_exprs = [0] * n_cols
    for idx_j, orig_j in enumerate(piv_cols):
        mask = sum((work[idx_j][m + s] << s) for s in range(m))
        c_exprs[orig_j] = mask
    return c_exprs


def _isd_low_weight_pool(
    null_basis: Sequence[int],
    n_bits: int,
    *,
    n_trials: int = 200,
    max_wt: int = 8,
    seed: int = 20261212,
) -> List[int]:
    """Collect a rich pool of low-weight nullspace vectors via randomized column-permutation RREF (ISD)."""
    rng = random.Random(seed)
    k = len(null_basis)
    if k == 0:
        return []
    pool: set[int] = {int(v) for v in null_basis if v and int(v).bit_count() <= max_wt}
    cols = list(range(n_bits))
    for trial in range(max(1, n_trials)):
        if trial > 0:
            rng.shuffle(cols)
        rows = [int(v) for v in null_basis]
        r_idx = 0
        for c in cols:
            bit = 1 << c
            found = -1
            for i in range(r_idx, len(rows)):
                if rows[i] & bit:
                    found = i
                    break
            if found == -1:
                continue
            if found != r_idx:
                rows[r_idx], rows[found] = rows[found], rows[r_idx]
            piv = rows[r_idx]
            for i in range(len(rows)):
                if i != r_idx and (rows[i] & bit):
                    rows[i] ^= piv
            r_idx += 1
            if r_idx == k:
                break
        for v in rows:
            if v and v.bit_count() <= max_wt:
                pool.add(v)
        short = [v for v in rows if v and v.bit_count() <= max_wt + 2]
        for i in range(len(short)):
            vi = short[i]
            for j in range(i + 1, len(short)):
                x = vi ^ short[j]
                if x and x.bit_count() <= max_wt:
                    pool.add(x)
    # Always include weight-reduced basis vectors as fallback span insurance
    for p_i in range(min(3, max(1, n_trials // 40))):
        rb = _reduce_basis_weights(null_basis, max_passes=10, rng=(None if p_i == 0 else rng))
        for v in rb:
            if v:
                pool.add(int(v))
    return sorted(pool, key=lambda v: (v.bit_count(), v))


def _find_resolvable_hz_candidates(
    null_basis: Sequence[int],
    n_bits: int,
    *,
    n_isd_trials: int = 200,
    max_wt: int = 8,
    n_restarts: int = 12,
    top_k: int = 3,
    seed: int = 20261212,
) -> List[Tuple[List[int], List[List[int]]]]:
    """Build low-weight GF(2) bases of ker(H) directly as disjoint parallel cycles (resolvable-basis ISD)."""
    target_dim = len(null_basis)
    if target_dim == 0:
        return [([], [])]
    rng = random.Random(seed)
    base_list = [int(v) for v in null_basis if v]
    max_base_w = max((v.bit_count() for v in base_list), default=max_wt)
    eff_max_wt = max(max_wt, min(14, max_base_w))
    pool = _isd_low_weight_pool(base_list, n_bits, n_trials=n_isd_trials, max_wt=eff_max_wt, seed=seed)
    all_cands: List[int] = list(pool)
    seen_p = set(pool)
    for v in base_list:
        if v not in seen_p:
            seen_p.add(v)
            all_cands.append(v)

    # Group pool into low-weight tier and fallback tier for fast cycle packing
    min_w = min(v.bit_count() for v in all_cands)
    low_tier = [v for v in all_cands if v.bit_count() <= min_w + 2]
    results: List[Tuple[Tuple[int, int, int], List[int], List[List[int]]]] = []
    seen_sigs: set[Tuple[int, int, int, int]] = set()

    for r_i in range(max(1, n_restarts)):
        echelon: Dict[int, int] = {}

        def _is_indep(v: int) -> bool:
            x = v
            while x:
                msb = x.bit_length() - 1
                if msb in echelon:
                    x ^= echelon[msb]
                else:
                    return True
            return False

        def _add_vec(v: int) -> None:
            x = v
            while x:
                msb = x.bit_length() - 1
                if msb in echelon:
                    x ^= echelon[msb]
                else:
                    echelon[msb] = x
                    return

        chosen: List[int] = []
        pack: List[List[int]] = []
        deg = [0] * n_bits
        rem_low = list(low_tier)
        if r_i > 0:
            rng.shuffle(rem_low)
        rem_low.sort(key=lambda v: v.bit_count())
        rem_all = list(all_cands)
        if r_i > 0:
            rng.shuffle(rem_all)
        rem_all.sort(key=lambda v: v.bit_count())
        use_full = False

        while len(chosen) < target_dim:
            cur_rem = rem_all if use_full else rem_low
            cur_rem = [v for v in cur_rem if _is_indep(v)]
            if not cur_rem:
                if not use_full:
                    use_full = True
                    continue
                break
            if use_full:
                rem_all = cur_rem
            else:
                rem_low = cur_rem

            cyc_mask = 0
            cyc_items: List[int] = []
            for v in cur_rem:
                if (v & cyc_mask) == 0 and _is_indep(v):
                    idx = len(chosen)
                    chosen.append(v)
                    _add_vec(v)
                    cyc_mask |= v
                    cyc_items.append(idx)
                    tmp = v
                    while tmp:
                        lsb = tmp & -tmp
                        deg[lsb.bit_length() - 1] += 1
                        tmp ^= lsb
                    if len(chosen) == target_dim:
                        break
            if cyc_items:
                pack.append(cyc_items)
            elif not use_full:
                use_full = True

        if len(chosen) == target_dim:
            max_d = max(deg) if deg else 0
            sum_wt = sum(v.bit_count() for v in chosen)
            sig = (len(pack), sum_wt, max_d, hash(tuple(sorted(chosen))) & 0xFFFFFFFF)
            if sig not in seen_sigs:
                seen_sigs.add(sig)
                results.append(((len(pack), sum_wt, max_d), chosen, pack))

    results.sort(key=lambda it: it[0])
    out = [(ch, pk) for _, ch, pk in results[:max(1, top_k)]]
    if not out:
        fb = _reduce_basis_weights(base_list, max_passes=12, rng=None)
        return [(fb, _pack_disjoint_ppms(fb))]
    return out


def _reduce_basis_weights(
    rows: Sequence[int],
    *,
    max_passes: int = 12,
    rng: random.Random | None = None,
) -> List[int]:
    """Greedily reduce Hamming weights of GF(2) basis rows via pairwise XOR."""
    cur = list(int(x) for x in rows)
    m = len(cur)
    if m <= 1:
        return cur
    order_i = list(range(m))
    order_j = list(range(m))
    for _ in range(max_passes):
        changed = False
        if rng is not None:
            rng.shuffle(order_i)
            rng.shuffle(order_j)
        for i in order_i:
            best_w = cur[i].bit_count()
            best_v = cur[i]
            for j in order_j:
                if i == j:
                    continue
                cand = cur[i] ^ cur[j]
                cw = cand.bit_count()
                if cw < best_w:
                    best_w = cw
                    best_v = cand
            if best_v != cur[i]:
                cur[i] = best_v
                changed = True
        if not changed:
            break
    return cur


def _pack_disjoint_ppms(ppm_masks: Sequence[int], *, seed_order: Sequence[int] | None = None) -> List[List[int]]:
    """Pack bitmask PPMs into minimum number of disjoint cycles via greedy coloring."""
    m = len(ppm_masks)
    indices = list(seed_order) if seed_order is not None else sorted(
        range(m), key=lambda idx: (-int(ppm_masks[idx]).bit_count(), idx)
    )
    cycles_used_bits: List[int] = []
    cycles_items: List[List[int]] = []
    for idx in indices:
        mask = int(ppm_masks[idx])
        placed = False
        for c_i, used in enumerate(cycles_used_bits):
            if (used & mask) == 0:
                cycles_used_bits[c_i] = used | mask
                cycles_items[c_i].append(idx)
                placed = True
                break
        if not placed:
            cycles_used_bits.append(mask)
            cycles_items.append([idx])
    return cycles_items


def _pack_disjoint_ppms_dsatur(
    ppm_masks: Sequence[int],
    *,
    rng: random.Random | None = None,
) -> List[List[int]]:
    """DSATUR graph coloring on the PPM conflict graph (dramatically cuts cycle count on dense H_Z)."""
    m = len(ppm_masks)
    if m == 0:
        return []
    adj = [0] * m
    for i in range(m):
        mi = int(ppm_masks[i])
        ai = 0
        for j in range(m):
            if i != j and (mi & int(ppm_masks[j])):
                ai |= 1 << j
        adj[i] = ai
    degs = [adj[i].bit_count() for i in range(m)]
    sat_mask = [0] * m
    colors = [-1] * m
    cyc_adj_bits: List[int] = []  # cycle c -> mask of vertices colored c? Store color bit per vertex in sat_mask
    cycles_items: List[List[int]] = []
    tie_vals = [rng.random() if False else (rng.randrange(1 << 20) if rng is not None else i) for i in range(m)]

    uncolored = (1 << m) - 1
    while uncolored:
        # Pick uncolored vertex maximizing (sat_mask[v].bit_count(), degs[v], -tie_vals[v])
        best_v = -1
        best_k: Tuple[int, int, int] = (-1, -1, 1)
        tmp = uncolored
        while tmp:
            lsb = tmp & -tmp
            v = lsb.bit_length() - 1
            k = (sat_mask[v].bit_count(), degs[v], -tie_vals[v])
            if k > best_k:
                best_k = k
                best_v = v
            tmp ^= lsb
        used_cols = sat_mask[best_v]
        c_free = 0
        while (used_cols >> c_free) & 1:
            c_free += 1
        colors[best_v] = c_free
        if c_free == len(cycles_items):
            cycles_items.append([])
        cycles_items[c_free].append(best_v)
        uncolored ^= 1 << best_v
        col_bit = 1 << c_free
        nbrs = adj[best_v] & uncolored
        while nbrs:
            lsb = nbrs & -nbrs
            nb = lsb.bit_length() - 1
            sat_mask[nb] |= col_bit
            nbrs ^= lsb
    return cycles_items


def _pack_disjoint_ppms_best_order(
    ppm_masks: Sequence[int],
    n_wires: int,
    output_indices: Sequence[int],
    *,
    restarts: int = 24,
    seed: int = 20261212,
) -> List[List[int]]:
    """Try DSATUR & multiple PPM orderings and pick the packing with minimal (cycles, qubit-cycles)."""
    out_mask = sum(1 << o for o in output_indices)
    raw_mask = ((1 << n_wires) - 1) ^ out_mask
    m = len(ppm_masks)
    rng = random.Random(seed)
    pack_candidates: List[List[int]] = [_pack_disjoint_ppms_dsatur(ppm_masks, rng=None)]
    for _ in range(min(8, max(2, restarts // 4))):
        pack_candidates.append(_pack_disjoint_ppms_dsatur(ppm_masks, rng=rng))

    order_cands: List[List[int]] = [
        sorted(range(m), key=lambda i: (-int(ppm_masks[i]).bit_count(), i)),
        sorted(range(m), key=lambda i: (int(ppm_masks[i]).bit_count(), i)),
        list(range(m)),
        sorted(range(m), key=lambda i: ((int(ppm_masks[i]) & out_mask) != 0, int(ppm_masks[i]).bit_count(), i)),
    ]
    for _ in range(max(0, min(24, restarts))):
        perm = list(range(m))
        rng.shuffle(perm)
        order_cands.append(perm)
    for order in order_cands:
        pack_candidates.append(_pack_disjoint_ppms(ppm_masks, seed_order=order))

    best_pack: List[List[int]] | None = None
    best_score: Tuple[int, int] | None = None
    n_out = len(output_indices)
    n_raw = n_wires - n_out
    for pack in pack_candidates:
        t_tot = len(pack)
        cyc_masks = [0] * t_tot
        for t_idx, items in enumerate(pack):
            cm = 0
            for it in items:
                cm |= int(ppm_masks[it])
            cyc_masks[t_idx] = cm
        seen = 0
        v_est = n_raw + n_out * t_tot
        # Count output spans (subtract cycles saved by late first-use) and raw active intervals in O(t_tot)
        seen_out = 0
        seen_raw_f = 0
        sum_first_out = 0
        sum_first_raw = 0
        for ci in range(t_tot):
            wm = cyc_masks[ci]
            tc = ci + 1
            no = (wm & out_mask) & ~seen_out
            if no:
                sum_first_out += no.bit_count() * (tc - 1)
                seen_out |= no
            nr = (wm & raw_mask) & ~seen_raw_f
            if nr:
                sum_first_raw += nr.bit_count() * tc
                seen_raw_f |= nr
        seen_raw_l = 0
        sum_last_raw = 0
        for ci in range(t_tot - 1, -1, -1):
            wm = cyc_masks[ci]
            tc = ci + 1
            nr = (wm & raw_mask) & ~seen_raw_l
            if nr:
                sum_last_raw += nr.bit_count() * tc
                seen_raw_l |= nr
        unseen_raw = n_raw - seen_raw_f.bit_count()
        v_est = (n_out * t_tot - sum_first_out) + (sum_last_raw - sum_first_raw + seen_raw_f.bit_count()) + unseen_raw
        score = (t_tot, v_est)
        if best_score is None or score < best_score:
            best_score = score
            best_pack = pack
    return best_pack if best_pack is not None else []


def _xor_expr(names: Sequence[str], *, neg: bool = False) -> str:
    if not names:
        return "1" if neg else "0"
    body = " ^ ".join(names)
    if neg:
        return f"~({body})" if len(names) > 1 else f"~{names[0]}"
    return body


def _bits_to_names(mask: int, names: Sequence[str]) -> List[str]:
    out: List[str] = []
    tmp = int(mask)
    while tmp:
        lsb = tmp & -tmp
        idx = lsb.bit_length() - 1
        out.append(names[idx])
        tmp ^= lsb
    return out


def _solve_odd_gamma_for_css(
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    *,
    zero_linear_g1: bool = False,
) -> Optional[List[int]]:
    """Solve gamma_c = 1 + 2*x_c in {1, 3} over GF(2) so checks & all pairwise overlaps are 0 mod 4."""
    k = len(g1)
    rows = list(g1) + list(g0)
    eqs: List[Tuple[int, int]] = []
    for a, row in enumerate(g0):
        w = int(row).bit_count()
        if w & 1:
            return None
        eqs.append((int(row), (w >> 1) & 1))
    if zero_linear_g1:
        for row in g1:
            w = int(row).bit_count()
            if w & 1:
                return None
            eqs.append((int(row), (w >> 1) & 1))
    for i in range(len(rows)):
        ri = int(rows[i])
        for j in range(i + 1, len(rows)):
            ov = ri & int(rows[j])
            if not ov:
                continue
            w = ov.bit_count()
            if w & 1:
                return None
            eqs.append((ov, (w >> 1) & 1))

    pivots: List[Tuple[int, int, int]] = []
    for mask, rhs in eqs:
        m = mask
        b = rhs & 1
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

    sol = [0] * n
    for pcol, pm, pb in sorted(pivots, key=lambda it: -it[0]):
        rest = pm ^ (1 << pcol)
        val = pb
        while rest:
            lsb = rest & -rest
            c = lsb.bit_length() - 1
            val ^= sol[c]
            rest ^= lsb
        sol[pcol] = val
    return [1 + 2 * sol[c] for c in range(n)]


def _as_css_spec(binary_factory: Any, state_type: str) -> Tuple[int, int, int, List[int], List[int], List[int], str]:
    """Normalize BinaryFactory, BorrowedIdentityFactory, or raw dict into (n, k, r, g1, g0, gamma, name)."""
    if isinstance(binary_factory, dict):
        n = int(binary_factory["n"])
        g1 = [int(x) for x in binary_factory["g1"]]
        g0 = [int(x) for x in binary_factory["g0"]]
        gamma = [int(x) & 7 for x in binary_factory.get("gamma", [1] * n)]
        name = str(binary_factory.get("name", "css_factory"))
        return n, len(g1), len(g0), g1, g0, gamma, name

    # BinaryFactory (`ftqc_magic.matrix`)
    if hasattr(binary_factory, "output_rows") and hasattr(binary_factory, "check_rows"):
        n = int(binary_factory.n)
        g1 = [int(x) for x in binary_factory.output_rows]
        g0 = [int(x) for x in binary_factory.check_rows]
        gamma = [int(x) & 7 for x in binary_factory.gamma]
        name = str(getattr(binary_factory, "name", "binary_factory"))
        return n, len(g1), len(g0), g1, g0, gamma, name

    # BlockTriorthogonalCode (`ftqc_magic.block_triorthogonal`)
    if hasattr(binary_factory, "g1") and hasattr(binary_factory, "g0") and hasattr(binary_factory, "n"):
        n = int(binary_factory.n)
        g1 = [int(x) for x in binary_factory.g1]
        g0 = [int(x) for x in binary_factory.g0]
        gamma = [int(x) & 7 for x in getattr(binary_factory, "weights", getattr(binary_factory, "gamma", [1] * n))]
        name = str(getattr(binary_factory, "name", "block_triorthogonal"))
        return n, len(g1), len(g0), g1, g0, gamma, name

    # BorrowedIdentityFactory (`ftqc_borrowed_id.borrowed_id`) when borrowed_id checks decompose into CSS
    if hasattr(binary_factory, "columns") and hasattr(binary_factory, "coeffs") and hasattr(binary_factory, "r"):
        k = int(binary_factory.k)
        r = int(binary_factory.r)
        cols = list(binary_factory.columns)
        coeffs = list(binary_factory.coeffs)
        n = len(cols)
        g1 = [sum((((c >> i) & 1) << j) for j, c in enumerate(cols)) for i in range(k)]
        g0 = [sum((((c >> (k + a)) & 1) << j) for j, c in enumerate(cols)) for a in range(r)]
        gamma = [int(x) & 7 for x in coeffs]
        name = str(getattr(binary_factory, "name", "borrowed_id_css"))
        return n, k, r, g1, g0, gamma, name

    raise TypeError(f"Unsupported factory type for compile_css_factory: {type(binary_factory)!r}")


def _extract_ideal_state_specs(
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    gamma: Sequence[int],
    state_type: str,
) -> Tuple[List[Dict[str, Any]], List[int], List[int]]:
    """Compute exact output state specs (`ideal_state`), linear residual bits d1o_flip (mod 8 == 4), and d1c_flip."""
    k = len(g1)
    r = len(g0)
    # Linear phase on check rows
    d1c_flips = [0] * r
    for a in range(r):
        s = sum(gamma[j] for j in range(n) if (g0[a] >> j) & 1) & 7
        if s not in (0, 4):
            raise ValueError(f"Check row {a} has non-Pauli phase sum {s} mod 8; not CSS triorthogonal")
        d1c_flips[a] = 1 if s == 4 else 0

    # Check quadratic terms across rows
    rows = list(g1) + list(g0)
    for i in range(k + r):
        for j in range(i + 1, k + r):
            if i >= k or j >= k:
                # Check-output and check-check pairwise products MUST be 0 mod 4
                ov = rows[i] & rows[j]
                s_ov = sum(gamma[c] for c in range(n) if (ov >> c) & 1) & 3
                if s_ov != 0:
                    raise ValueError(f"Non-zero quadratic CS overlap between rows {i} and {j} (sum={s_ov} mod 4)")

    if state_type == "T":
        # Pure T^{\otimes k}: all pairwise outputs 0 mod 4, output linear sums odd (fixed up to T via post_clif + Z flip)
        for i in range(k):
            for j in range(i + 1, k):
                ov = g1[i] & g1[j]
                s_ov = sum(gamma[c] for c in range(n) if (ov >> c) & 1) & 3
                if s_ov != 0:
                    raise ValueError(f"Non-zero output-output CZ/CS term between {i} and {j}")
        d1o_linear = [sum(gamma[c] for c in range(n) if (g1[i] >> c) & 1) & 7 for i in range(k)]
        if any((v & 1) == 0 for v in d1o_linear):
            raise ValueError(f"Expected odd linear T weight on outputs, got {d1o_linear}")
        states = [
            {
                "state_type": "T",
                "qubits": [f"o{i}"],
                "ideal_state": {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0], "coeff": 1}]},
            }
            for i in range(k)
        ]
        # Note d1o_linear[i] handled by terminal 1Q Clifford on o_i (returned in post_fix_cliffords via d1o_linear)
        return states, d1o_linear, d1c_flips

    if state_type in ("CCZ", "TOF"):
        if k % 3 != 0:
            raise ValueError(f"CCZ/TOF requires k divisible by 3, got {k}")
        d1o_flips = [0] * k
        for i in range(k):
            s = sum(gamma[c] for c in range(n) if (g1[i] >> c) & 1) & 7
            if s not in (0, 4):
                raise ValueError(f"CCZ output {i} has linear coeff {s} mod 8; expected 0 or 4")
            d1o_flips[i] = s  # 0 or 4 (4 means Z frame needs ~ inversion!)
        # Verify quadratic terms zero and cubic terms on disjoint triples (3b, 3b+1, 3b+2)
        for i in range(k):
            for j in range(i + 1, k):
                ov = g1[i] & g1[j]
                s_ov = sum(gamma[c] for c in range(n) if (ov >> c) & 1) & 3
                if s_ov != 0:
                    raise ValueError(f"CCZ quadratic overlap nonzero at ({i}, {j}): {s_ov} mod 4")
        states = []
        for b_idx in range(k // 3):
            b0 = 3 * b_idx
            for a in range(b0, b0 + 3):
                for b in range(a + 1, b0 + 3):
                    for c in range(b + 1, b0 + 3):
                        pass
            ov3 = g1[b0] & g1[b0 + 1] & g1[b0 + 2]
            s3 = (4 * sum(gamma[col] for col in range(n) if (ov3 >> col) & 1)) & 7
            if s3 != 4:
                raise ValueError(f"Triple {b_idx} lacks cubic term CCZ (got {s3} mod 8)")
            st_name = "TOF" if state_type == "TOF" else "CCZ"
            terms: List[Dict[str, Any]] = [{"qubits": [0, 1, 2], "coeff": 4}]
            spec: Dict[str, Any] = {"kind": "phase_poly", "denom_power": 3, "terms": terms}
            if st_name == "TOF":
                spec["post_local_cliffords"] = {"2": "H"}
            states.append({"state_type": st_name, "qubits": [f"o{b0}", f"o{b0 + 1}", f"o{b0 + 2}"], "ideal_state": spec})
        return states, d1o_flips, d1c_flips

    if state_type == "TOF#_H0":
        if k % 5 != 0:
            raise ValueError(f"TOF#_H0 requires k divisible by 5, got {k}")
        d1o_flips = [0] * k
        for i in range(k):
            s = sum(gamma[c] for c in range(n) if (g1[i] >> c) & 1) & 7
            if s not in (0, 4):
                raise ValueError(f"TOF#_H0 output {i} has linear coeff {s} mod 8; expected 0 or 4")
            d1o_flips[i] = s
        for i in range(k):
            for j in range(i + 1, k):
                ov = g1[i] & g1[j]
                s_ov = sum(gamma[c] for c in range(n) if (ov >> c) & 1) & 3
                if s_ov != 0:
                    raise ValueError(f"TOF#_H0 quadratic overlap nonzero at ({i}, {j}): {s_ov} mod 4")
        states = []
        for b_idx in range(k // 5):
            b0 = 5 * b_idx
            for t_a, t_b in ((1, 2), (3, 4)):
                ov3 = g1[b0] & g1[b0 + t_a] & g1[b0 + t_b]
                s3 = (4 * sum(gamma[col] for col in range(n) if (ov3 >> col) & 1)) & 7
                if s3 != 4:
                    raise ValueError(f"TOF#_H0 block {b_idx} lacks cubic term (0,{t_a},{t_b}) (got {s3} mod 8)")
            spec = {
                "kind": "phase_poly",
                "denom_power": 3,
                "terms": [{"qubits": [0, 1, 2], "coeff": 4}, {"qubits": [0, 3, 4], "coeff": 4}],
            }
            states.append({
                "state_type": "TOF#_H0",
                "qubits": [f"o{b0 + q_o}" for q_o in range(5)],
                "ideal_state": spec,
            })
        return states, d1o_flips, d1c_flips

    if state_type == "CS":
        if k % 2 != 0:
            raise ValueError(f"CS requires even k, got {k}")
        d1o_flips = [0] * k
        for i in range(k):
            s = sum(gamma[c] for c in range(n) if (g1[i] >> c) & 1) & 7
            if s not in (0, 4):
                raise ValueError(f"CS output {i} linear coeff {s} mod 8")
            d1o_flips[i] = s
        states = [
            {
                "state_type": "CS",
                "qubits": [f"o{2 * b_idx}", f"o{2 * b_idx + 1}"],
                "ideal_state": {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0, 1], "coeff": 2}]},
            }
            for b_idx in range(k // 2)
        ]
        return states, d1o_flips, d1c_flips

    raise ValueError(f"Unsupported state_type {state_type!r}")


def _css_schedule_metrics_for_pack(
    pack: Sequence[Sequence[int]],
    h_ppm: Sequence[int],
    c_exprs: Sequence[int],
    n: int,
    k: int,
    need_out_post: bool,
) -> Tuple[int, int, int, List[int], List[int], List[bool], List[int]]:
    """Compute exact (V_run, T_run, W_peak, raw_alloc_t, raw_fix_t, raw_fix_need, out_alloc_t) for CSS Z-PPM packing."""
    n_tot = n + k
    n_z_cycles = len(pack)
    m_cnt = len(h_ppm)
    ppm_cycle = [0] * m_cnt
    first_z_cyc = [n_z_cycles + 1] * n_tot
    last_z_cyc = [0] * n_tot
    for c_idx, items in enumerate(pack):
        tc = c_idx + 1
        for m in items:
            ppm_cycle[m] = tc
            tmp = int(h_ppm[m])
            while tmp:
                lsb = tmp & -tmp
                q = lsb.bit_length() - 1
                if tc < first_z_cyc[q]:
                    first_z_cyc[q] = tc
                if tc > last_z_cyc[q]:
                    last_z_cyc[q] = tc
                tmp ^= lsb

    raw_alloc_t = [1] * n
    raw_fix_t = [1] * n
    raw_fix_need = [False] * n
    for j in range(n):
        c_mask = c_exprs[j]
        alloc_c = first_z_cyc[j] if first_z_cyc[j] <= n_z_cycles else 1
        raw_alloc_t[j] = alloc_c
        if c_mask == 0:
            raw_fix_need[j] = False
            raw_fix_t[j] = last_z_cyc[j] if last_z_cyc[j] > 0 else alloc_c
        else:
            raw_fix_need[j] = True
            dep_t = 0
            tmp = c_mask
            while tmp:
                lsb = tmp & -tmp
                m = lsb.bit_length() - 1
                if ppm_cycle[m] > dep_t:
                    dep_t = ppm_cycle[m]
                tmp ^= lsb
            raw_fix_t[j] = max(last_z_cyc[j], dep_t) + 1

    out_alloc_t = [first_z_cyc[n + i] if first_z_cyc[n + i] <= n_z_cycles else 1 for i in range(k)]
    t_run = max([n_z_cycles] + raw_fix_t + ([1] if not need_out_post else [0]))
    if t_run < 1:
        t_run = 1

    active_by_t = [0] * (t_run + 1)
    for j in range(n):
        for t in range(raw_alloc_t[j], raw_fix_t[j] + 1):
            active_by_t[t] += 1
    for i in range(k):
        for t in range(out_alloc_t[i], t_run + 1):
            active_by_t[t] += 1
    v_run = sum(active_by_t[1:])
    w_peak = max(active_by_t[1:]) if t_run > 0 else 0
    return v_run, t_run, w_peak, raw_alloc_t, raw_fix_t, raw_fix_need, out_alloc_t


def _optimize_css_cycle_order(
    pack: List[List[int]],
    h_ppm: Sequence[int],
    c_exprs: Sequence[int],
    n: int,
    k: int,
    need_out_post: bool,
) -> List[List[int]]:
    """Permute independent Z-PPM cycles to minimize exact (V_run, T_run, W_peak)."""
    c_cnt = len(pack)
    if c_cnt <= 1:
        return pack
    best_pack = pack
    bm = _css_schedule_metrics_for_pack(best_pack, h_ppm, c_exprs, n, k, need_out_post)
    best_key = (bm[0], bm[1], bm[2])
    if c_cnt <= 6:
        for perm in permutations(range(c_cnt)):
            cand = [pack[i] for i in perm]
            m = _css_schedule_metrics_for_pack(cand, h_ppm, c_exprs, n, k, need_out_post)
            key = (m[0], m[1], m[2])
            if key < best_key:
                best_key = key
                best_pack = cand
        return best_pack

    # Pairwise swap hill-climb for c_cnt > 6
    cur = list(pack)
    for _ in range(3):
        improved = False
        for i in range(c_cnt):
            for j in range(i + 1, c_cnt):
                cur[i], cur[j] = cur[j], cur[i]
                m = _css_schedule_metrics_for_pack(cur, h_ppm, c_exprs, n, k, need_out_post)
                key = (m[0], m[1], m[2])
                if key < best_key:
                    best_key = key
                    best_pack = list(cur)
                    improved = True
                else:
                    cur[i], cur[j] = cur[j], cur[i]
        cur = list(best_pack)
        if not improved:
            break
    return best_pack


def compile_css_factory(
    binary_factory: Any,
    factory_id: str,
    *,
    state_type: str = "T",
    source: str = "RAW_T",
    restarts: int = 24,
    seed: int = 20261212,
    skip_recycle_reorder: bool = False,
) -> Dict[str, Any]:
    """Compile any CSS triorthogonal BinaryFactory / BorrowedIdentityFactory into `lppm-factory-v1` JSON."""
    n, k, r, g1, g0, gamma, raw_name = _as_css_spec(binary_factory, state_type)
    if k < 1 or n < k + r:
        raise ValueError(f"Invalid CSS dimensions n={n}, k={k}, r={r}")

    # Optional active-qubit column compression using ftqc_magic.recycle if beneficial & pure BinaryFactory
    perm_candidates: List[List[int]] = [list(range(n))]
    if not skip_recycle_reorder and n <= 75 and r <= 18:
        try:
            from ftqc_magic.matrix import BinaryFactory
            from ftqc_magic.recycle import compress_active_qubits, minimize_generator_weights

            bf = BinaryFactory(k=k, r=r, n=n, output_rows=tuple(g1), check_rows=tuple(g0), gamma=tuple(gamma), name=raw_name)
            rec_bf = compress_active_qubits(minimize_generator_weights(bf, reduce_checks=True), max_nodes=4000)
            perm_rec = list(rec_bf.column_order)
            if perm_rec != perm_candidates[0]:
                perm_candidates.append(perm_rec)
        except Exception:
            pass

    if state_type in ("T", "CCZ", "TOF", "CS", "TOF#_H0"):
        needs_cz_solve = False
        for a in range(r):
            if (sum(gamma[c] for c in range(n) if (g0[a] >> c) & 1) & 7) not in (0, 4):
                needs_cz_solve = True
        all_rows_chk = list(g1) + list(g0)
        lin_target = (1, 3, 5, 7) if state_type == "T" else (0, 4)
        for i in range(k):
            if (sum(gamma[c] for c in range(n) if (g1[i] >> c) & 1) & 7) not in lin_target:
                needs_cz_solve = True
        for i in range(k + r):
            for j in range(i + 1, k + r):
                if (sum(gamma[c] for c in range(n) if ((all_rows_chk[i] & all_rows_chk[j]) >> c) & 1) & 3) != 0:
                    needs_cz_solve = True
        if needs_cz_solve:
            sol_g = _solve_odd_gamma_for_css(g1, g0, n, zero_linear_g1=(state_type != "T"))
            if sol_g is not None:
                gamma = sol_g
            elif state_type != "T":
                from ftqc_magic.block_triorthogonal import solve_odd_weights_cz_free

                sol_cz = solve_odd_weights_cz_free(g1, g0, n, zero_linear=True)
                gamma = list(sol_cz["powers"])
            else:
                raise ValueError("Cannot solve mod-4 CZ-free odd gamma weights for T factory")

    n_tot = n + k
    out_indices = list(range(n, n_tot))
    rng_css = random.Random(seed)

    # Search over column permutations & H_PPM weight reductions for minimum (V_run, T_run, W_peak)
    best_build: Tuple[Any, ...] | None = None
    best_obj: Tuple[int, int, int] | None = None
    max_b_tries = 2 if n >= 40 else (3 if len(perm_candidates) > 1 else 4)
    basis_tries = max(1, min(max_b_tries, restarts // 6 if restarts >= 6 else 1))

    for p_idx, col_perm in enumerate(perm_candidates):
        def _permute_row(row: int) -> int:
            out = 0
            for new_pos, old_pos in enumerate(col_perm):
                if (row >> old_pos) & 1:
                    out |= 1 << new_pos
            return out

        g1_p = [_permute_row(row) for row in g1]
        g0_p = [_permute_row(row) for row in g0]
        gamma_p = [gamma[old_pos] for old_pos in col_perm]
        states_meta, d1o_linear, d1c_flips = _extract_ideal_state_specs(g1_p, g0_p, n, gamma_p, state_type)

        g_ext: List[int] = []
        for i in range(k):
            g_ext.append(g1_p[i] | (1 << (n + i)))
        for a in range(r):
            g_ext.append(g0_p[a])

        raw_first_order = list(range(n)) + list(range(n, n_tot))
        h_ppm_base, _ = _gf2_nullspace(g_ext, n_tot, col_order=raw_first_order)
        if len(h_ppm_base) != n - r:
            raise ValueError(f"Expected n - r = {n - r} Z-PPM checks, got {len(h_ppm_base)}")

        need_out_post = False
        out_terminal_gates: Dict[int, str] = {}
        out_z_invert: List[bool] = [False] * k
        if state_type == "T":
            for i in range(k):
                lin = d1o_linear[i]
                if lin == 1:
                    pass
                elif lin == 3:
                    out_terminal_gates[i] = "Sdg"
                    need_out_post = True
                elif lin == 5:
                    out_z_invert[i] = True
                elif lin == 7:
                    out_terminal_gates[i] = "S"
                    need_out_post = True
        elif state_type == "TOF":
            need_out_post = True
            for i in range(k):
                if d1o_linear[i] == 4:
                    out_z_invert[i] = True
                if (i % 3) == 2:
                    out_terminal_gates[i] = "H"
        else:
            for i in range(k):
                if d1o_linear[i] == 4:
                    out_z_invert[i] = True

        hz_candidates: List[Tuple[List[int], List[List[int]]]] = []
        for b_i in range(basis_tries):
            hc = _reduce_basis_weights(h_ppm_base, max_passes=14, rng=(None if b_i == 0 else rng_css))
            pk = _pack_disjoint_ppms_best_order(hc, n_tot, out_indices, restarts=restarts, seed=seed + 101 * p_idx + b_i)
            hz_candidates.append((hc, pk))
        if p_idx == 0 and n <= 185:
            res_cands = _find_resolvable_hz_candidates(
                h_ppm_base,
                n_tot,
                n_isd_trials=max(120, restarts * 6),
                max_wt=max(6, min(12, n // 8 + 2)),
                n_restarts=max(6, min(16, restarts // 2)),
                top_k=3,
                seed=seed + 17 * p_idx + 7,
            )
            hz_candidates.extend(res_cands)

        for h_ppm, pack0 in hz_candidates:
            c_exprs = _gf2_solve_right_inverse(h_ppm, n_tot, prefer_free=out_indices)
            pack = _optimize_css_cycle_order(pack0, h_ppm, c_exprs, n, k, need_out_post)
            v_c, t_c, w_c, r_alloc, r_fix, r_need, o_alloc = _css_schedule_metrics_for_pack(
                pack, h_ppm, c_exprs, n, k, need_out_post
            )
            obj = (v_c, t_c, w_c)
            if best_obj is None or obj < best_obj:
                best_obj = obj
                best_build = (
                    g1_p, g0_p, gamma_p, states_meta, d1c_flips, need_out_post, out_terminal_gates, out_z_invert,
                    h_ppm, pack, c_exprs, v_c, t_c, w_c, r_alloc, r_fix, r_need, o_alloc,
                )

    (
        g1_p, g0_p, gamma_p, states_meta, d1c_flips, need_out_post, out_terminal_gates, out_z_invert,
        h_ppm, pack, c_exprs, v_run, t_run, w_peak, raw_alloc_t, raw_fix_t, raw_fix_need, out_alloc_t,
    ) = best_build
    n_z_cycles = len(pack)
    sz_names = [f"sz_{m}" for m in range(len(h_ppm))]
    q_names = [f"q{j}" for j in range(n)] + [f"o{i}" for i in range(k)]

    cycles_dict: Dict[int, Dict[str, Any]] = {
        t: {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "meas": [], "post_clif": []}
        for t in range(1, t_run + 1)
    }

    # Place raw allocations & initial gamma Cliffords
    for j in range(n):
        t0 = raw_alloc_t[j]
        if source == "RAW_T":
            cycles_dict[t0]["alloc"].append({"op": "RAW_T", "q": f"q{j}", "input_port": 0, "input_idx": j})
        else:
            cycles_dict[t0]["alloc"].append({"op": "MAGIC_IN", "qubits": [f"q{j}"], "state_type": "T", "input_port": 0, "input_idx": j})
        for gt in _GAMMA_INIT_CLIF[gamma_p[j]]:
            cycles_dict[t0]["pre_clif"].append({"op": "LOCAL_CLIF", "q": f"q{j}", "gate": gt})

    # Place output |+> allocations
    for i in range(k):
        cycles_dict[out_alloc_t[i]]["alloc"].append({"op": "INIT", "q": f"o{i}", "basis": "+"})

    # Place Z-PPMs
    for c_idx, items in enumerate(pack):
        tc = c_idx + 1
        for m in items:
            pauli = {q_names[idx]: "Z" for idx in range(n_tot) if (h_ppm[m] >> idx) & 1}
            cycles_dict[tc]["ppms"].append({"op": "PPM", "pauli": pauli, "out": f"sz_{m}"})

    # Place raw conditional X/S fixups (pre_clif) and X measurements
    for j in range(n):
        tf = raw_fix_t[j]
        if raw_fix_need[j]:
            cond = _xor_expr(_bits_to_names(c_exprs[j], sz_names))
            for gt in _GAMMA_X_FIXUP[gamma_p[j]]:
                cycles_dict[tf]["pre_clif"].append({"op": "LOCAL_CLIF", "q": f"q{j}", "gate": gt, "cond": cond})
        cycles_dict[tf]["meas"].append({"op": "MEAS_1Q", "q": f"q{j}", "basis": "X", "out": f"mx_{j}"})

    # Place terminal 1Q Cliffords on outputs at cycle t_run (preserving X/Z frames properly!)
    for i, gt in out_terminal_gates.items():
        cycles_dict[t_run]["post_clif"].append({"op": "LOCAL_CLIF", "q": f"o{i}", "gate": gt})

    cycles = []
    for t in range(1, t_run + 1):
        cobj = {"t": t}
        for key in ("alloc", "pre_clif", "ppms", "meas", "post_clif"):
            if cycles_dict[t][key]:
                cobj[key] = cycles_dict[t][key]
        cycles.append(cobj)

    mx_names = [f"mx_{j}" for j in range(n)]
    frames: Dict[str, Dict[str, str]] = {}
    for i in range(k):
        x_bits = c_exprs[n + i]
        x_expr = _xor_expr(_bits_to_names(x_bits, sz_names))
        z_terms = _bits_to_names(g1_p[i], mx_names)
        if out_terminal_gates.get(i) in ("S", "Sdg"):
            # Applying X^{c} Z^{z} AFTER terminal S/Sdg requires pulling X^{c} past S/Sdg:
            # S (X^c Z^z) = (up to global phase) (X Z)^c Z^z S => add x_bits into Z frame!
            z_terms = z_terms + _bits_to_names(x_bits, sz_names)
        z_expr = _xor_expr(z_terms, neg=out_z_invert[i])
        if out_terminal_gates.get(i) == "H":
            frames[f"o{i}"] = {"X": z_expr, "Z": x_expr}
        else:
            frames[f"o{i}"] = {"X": x_expr, "Z": z_expr}

    syn_checks = [
        {"name": f"chk_{a}", "expr": _xor_expr(_bits_to_names(g0_p[a], mx_names), neg=bool(d1c_flips[a]))}
        for a in range(r)
    ]

    # Map generator strings back into original 0..n-1 index order for standard receipts
    g1_strs = ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g1_p]
    g0_strs = ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g0_p]

    err_method = "macwilliams_exact" if (k + r) <= 22 else ("accepted_tail_upper_bound" if r <= 22 else "binomial_tail_upper_bound")
    err_model: Dict[str, Any] = {
        "method": err_method,
        "marginal_mode": "q_max",
        "generator_matrix": {"G1": g1_strs, "G0": g0_strs},
    }
    if err_method != "macwilliams_exact":
        # Exact d_z must be filled by caller or certifier if n large
        err_model["max_d"] = 5

    # Exact V_run & W_peak calculation already computed on winning build!
    outputs_obj: Dict[str, Any] = {"m_F": len(states_meta), "states": states_meta}
    if state_type == "TOF#_H0":
        outputs_obj["ccz_eq_per_batch"] = 2 * len(states_meta)
    out_of_place = {
        "id": factory_id,
        "description": f"ftqc_lppm_factories compiled {raw_name} ({n}T->{k}x{state_type}, V={v_run}, T={t_run}, W={w_peak})",
        "code_type": "triorthogonal",
        "inputs": [{"source": source, "state_type": "T", "width": 1, "count": n}],
        "outputs": outputs_obj,
        "error_model": err_model,
        "schedule": {
            "T_run": t_run,
            "output_qubits": [f"o{i}" for i in range(k)],
            "cycles": cycles,
            "output_pauli_frame": frames,
            "syndrome_checks": syn_checks,
        },
    }

    if not skip_recycle_reorder and k + r <= n:
        inplace = compile_css_factory_inplace(
            {"n": n, "g1": g1, "g0": g0, "gamma": gamma, "name": raw_name},
            factory_id,
            state_type=state_type,
            source=source,
            restarts=restarts,
            seed=seed,
        )
        if inplace is not None and _schedule_volume(inplace) < _schedule_volume(out_of_place):
            return inplace
    return out_of_place


def _find_inplace_ox_port_assignment(
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    k: int,
    r: int,
    rng: random.Random,
    *,
    trials: int = 24,
) -> List[Tuple[List[int], List[int], List[int]]]:
    """Find compact in-place output/Z-teleport/X-PPM decompositions (O, Z_p, S_rows) of [G1; G0]."""
    m_x = list(g1) + list(g0)
    kr = k + r
    col_vecs = [sum((((m_x[ri] >> j) & 1) << ri) for ri in range(kr)) for j in range(n)]
    vec_to_cols: Dict[int, List[int]] = {}
    for j, v in enumerate(col_vecs):
        vec_to_cols.setdefault(v, []).append(j)

    candidates: List[Tuple[List[int], List[int], List[int]]] = []
    seen_oz: set[Tuple[Tuple[int, ...], Tuple[int, ...]]] = set()

    def _solve_for_o(out_cols: Sequence[int]) -> Optional[Tuple[List[int], List[int], List[int]]]:
        d_cols = [col_vecs[out_cols[i]] ^ (1 << i) for i in range(k)]
        # Collect basis of colspan(D) and prefer raw columns in `rest` already matching spanning combinations!
        used_o = set(out_cols)
        rest = [j for j in range(n) if j not in used_o]
        rref_d, _ = _gf2_rref(d_cols, kr)
        rank_d = len(rref_d)

        if rank_d == 0:
            return list(out_cols), [], []

        # Greedily select Z_p in `rest` overlapping colspan(D) first, then minimal spanning completion
        def _in_d_span(v: int) -> bool:
            x = v
            for rd in rref_d:
                lsb = rd & -rd
                if x & lsb:
                    x ^= rd
            return x == 0

        in_span_rest = [j for j in rest if col_vecs[j] and _in_d_span(col_vecs[j])]
        out_span_rest = [j for j in rest if col_vecs[j] and not _in_d_span(col_vecs[j])]
        rng.shuffle(in_span_rest)
        rng.shuffle(out_span_rest)
        z_p: List[int] = []
        piv_vecs: List[int] = []
        for j in in_span_rest + out_span_rest:
            vj = col_vecs[j]
            x = vj
            for pv in piv_vecs:
                lsb = pv & -pv
                if x & lsb:
                    x ^= pv
            if x:
                piv_vecs.append(x)
                z_p.append(j)
                # Check if colspan(D) is already inside span(piv_vecs)
                all_covered = True
                for dv in d_cols:
                    t = dv
                    for pv in piv_vecs:
                        lsb = pv & -pv
                        if t & lsb:
                            t ^= pv
                    if t:
                        all_covered = False
                        break
                if all_covered:
                    break
        # Verify solvability of V * S = D (`kr x p` matrix V = col_vecs[Z_p])
        p = len(z_p)
        work = [
            [(col_vecs[z_p[pi]] >> ri) & 1 for pi in range(p)] + [(d_cols[ci] >> ri) & 1 for ci in range(k)]
            for ri in range(kr)
        ]
        piv_r_list: List[int] = []
        r_cur = 0
        for pi in range(p):
            pr = next((rr for rr in range(r_cur, kr) if work[rr][pi]), None)
            if pr is None:
                return None
            work[r_cur], work[pr] = work[pr], work[r_cur]
            for rr in range(kr):
                if rr != r_cur and work[rr][pi]:
                    for cc in range(p + k):
                        work[rr][cc] ^= work[r_cur][cc]
            piv_r_list.append(r_cur)
            r_cur += 1
        for rr in range(r_cur, kr):
            if any(work[rr][p:]):
                return None
        s_rows = [sum((work[pi][p + ci] << ci) for ci in range(k)) for pi in range(p)]
        keep_p = [pi for pi in range(p) if s_rows[pi] != 0]
        return list(out_cols), [z_p[pi] for pi in keep_p], [s_rows[pi] for pi in keep_p]

    # Strategy 1: Bridge-anchor O via shared Z columns (`vec_to_cols[col_vecs[z] ^ (1 << i)]`)
    if k % 3 == 0:
        for z_mode in range(min(4, max(1, trials // 6))):
            # Group triples by matching common Z column or pure identity col `1<<i`
            chosen_o: List[int] = []
            used_c: set[int] = set()
            z_order = list(range(n))
            if z_mode > 0:
                rng.shuffle(z_order)
            for b in range(k // 3):
                trip = (3 * b, 3 * b + 1, 3 * b + 2)
                matched = False
                # Exact 3-bit pivot via single Z bridge `zv`
                for zv in z_order:
                    if zv in used_c:
                        continue
                    o_trio: List[int] = []
                    for ti in trip:
                        hits = [c for c in vec_to_cols.get(col_vecs[zv] ^ (1 << ti), ()) if c not in used_c and c != zv and c not in o_trio]
                        if not hits:
                            break
                        o_trio.append(hits[0])
                    if len(o_trio) == 3:
                        chosen_o.extend(o_trio)
                        used_c.update(o_trio)
                        used_c.add(zv)
                        matched = True
                        break
                if not matched:
                    break
            if len(chosen_o) == k:
                sol = _solve_for_o(chosen_o)
                if sol is not None:
                    key = (tuple(sol[0]), tuple(sol[1]))
                    if key not in seen_oz:
                        seen_oz.add(key)
                        candidates.append(sol)

    # Strategy 2: Greedy low-residual `O` selection + random restarts
    for t_i in range(max(4, trials)):
        used_c = set()
        chosen_o = []
        order_j = list(range(n))
        if t_i > 0:
            rng.shuffle(order_j)
        cur_span: List[int] = []
        for i in range(k):
            target_v = 1 << i
            best_c = None
            best_sc = (999999, 999999)
            for c in order_j:
                if c in used_c:
                    continue
                diff = col_vecs[c] ^ target_v
                # Prefer exact match or residual already in current diff span
                tmp = diff
                for pv in cur_span:
                    lsb = pv & -pv
                    if tmp & lsb:
                        tmp ^= pv
                sc = (0 if tmp == 0 else 1, diff.bit_count())
                if sc < best_sc:
                    best_sc = sc
                    best_c = c
                    if sc == (0, 0):
                        break
            if best_c is None:
                break
            chosen_o.append(best_c)
            used_c.add(best_c)
            dv = col_vecs[best_c] ^ target_v
            for pv in cur_span:
                lsb = pv & -pv
                if dv & lsb:
                    dv ^= pv
            if dv:
                cur_span.append(dv)
        if len(chosen_o) == k:
            sol = _solve_for_o(chosen_o)
            if sol is not None:
                key = (tuple(sol[0]), tuple(sol[1]))
                if key not in seen_oz:
                    seen_oz.add(key)
                    candidates.append(sol)
        if len(candidates) >= 8:
            break

    candidates.sort(key=lambda item: (len(item[1]), sum(sr.bit_count() for sr in item[2])))
    return candidates[:4]


def compile_css_factory_inplace(
    binary_factory: Any,
    factory_id: str,
    *,
    state_type: str = "T",
    source: str = "RAW_T",
    restarts: int = 24,
    seed: int = 20261212,
) -> Optional[Dict[str, Any]]:
    """Compile a CSS BinaryFactory in-place onto `n` RAW_T qubits (`0` extra output INIT ancillas) if smaller."""
    n, k, r, g1, g0, gamma, raw_name = _as_css_spec(binary_factory, state_type)
    if k < 1 or n < k + r:
        return None
    if state_type in ("T", "CCZ", "TOF", "CS", "TOF#_H0"):
        needs_cz_solve = False
        for a in range(r):
            if (sum(gamma[c] for c in range(n) if (g0[a] >> c) & 1) & 7) not in (0, 4):
                needs_cz_solve = True
        all_rows_chk = list(g1) + list(g0)
        lin_target = (1, 3, 5, 7) if state_type == "T" else (0, 4)
        for i in range(k):
            if (sum(gamma[c] for c in range(n) if (g1[i] >> c) & 1) & 7) not in lin_target:
                needs_cz_solve = True
        for i in range(k + r):
            for j in range(i + 1, k + r):
                if (sum(gamma[c] for c in range(n) if ((all_rows_chk[i] & all_rows_chk[j]) >> c) & 1) & 3) != 0:
                    needs_cz_solve = True
        if needs_cz_solve:
            sol_g = _solve_odd_gamma_for_css(g1, g0, n, zero_linear_g1=(state_type != "T"))
            if sol_g is not None:
                gamma = sol_g
            elif state_type != "T":
                from ftqc_magic.block_triorthogonal import solve_odd_weights_cz_free

                gamma = list(solve_odd_weights_cz_free(g1, g0, n, zero_linear=True)["powers"])
            else:
                raise ValueError("Cannot solve mod-4 CZ-free odd gamma weights for T factory")

    states_meta, d1o_linear, d1c_flips = _extract_ideal_state_specs(g1, g0, n, gamma, state_type)
    rng = random.Random(seed)
    oz_cands = _find_inplace_ox_port_assignment(g1, g0, n, k, r, rng, trials=max(12, restarts))
    if not oz_cands:
        return None

    h_z_base, _ = _gf2_nullspace(list(g1) + list(g0), n)
    if len(h_z_base) != n - k - r:
        return None

    out_terminal_gates: Dict[int, str] = {}
    out_z_invert: List[bool] = [False] * k
    if state_type == "T":
        for i in range(k):
            lin = d1o_linear[i]
            if lin == 3:
                out_terminal_gates[i] = "Sdg"
            elif lin == 5:
                out_z_invert[i] = True
            elif lin == 7:
                out_terminal_gates[i] = "S"
    elif state_type == "TOF":
        for i in range(k):
            if d1o_linear[i] == 4:
                out_z_invert[i] = True
            if (i % 3) == 2:
                out_terminal_gates[i] = "H"
    else:
        for i in range(k):
            if d1o_linear[i] == 4:
                out_z_invert[i] = True

    best_obj: Optional[Tuple[int, int, int]] = None
    best_fac: Optional[Dict[str, Any]] = None
    b_tries = max(2, min(5, restarts // 4))

    for oz_idx, (out_cols, z_p, s_rows) in enumerate(oz_cands):
        out_set = set(out_cols)
        z_set = set(z_p)
        a_x = [j for j in range(n) if j not in out_set and j not in z_set]
        prefer = list(out_cols) + list(z_p)
        qnames = [f"o{out_cols.index(j)}" if j in out_set else f"x{j}" for j in range(n)]
        px_masks = [s_rows[pi] | (1 << (k + pi)) for pi in range(len(z_p))]
        px_pack = (
            _pack_disjoint_ppms_best_order(px_masks, k + len(z_p), list(range(k)), restarts=8, seed=seed + 19 * oz_idx)
            if px_masks
            else []
        )

        inplace_hz_cands: List[Tuple[List[int], List[List[int]]]] = []
        for b_i in range(b_tries):
            hz_c = _reduce_basis_weights(h_z_base, max_passes=14, rng=(None if (oz_idx == 0 and b_i == 0) else rng))
            pk_c = _pack_disjoint_ppms_best_order(hz_c, n, prefer, restarts=max(8, restarts // 2), seed=seed + 41 * oz_idx + b_i)
            inplace_hz_cands.append((hz_c, pk_c))
        if oz_idx == 0 and n <= 185:
            res_in = _find_resolvable_hz_candidates(
                h_z_base,
                n,
                n_isd_trials=max(120, restarts * 6),
                max_wt=max(6, min(12, n // 8 + 2)),
                n_restarts=max(6, min(16, restarts // 2)),
                top_k=3,
                seed=seed + 53 + oz_idx,
            )
            inplace_hz_cands.extend(res_in)

        for h_z, pack0 in inplace_hz_cands:
            c_exp = _gf2_solve_right_inverse(h_z, n, prefer_free=prefer)

            # Evaluate candidate cycle permutation minimizing V_run
            c_cnt = len(pack0)
            perms: Sequence[Sequence[int]] = (
                list(permutations(range(c_cnt))) if c_cnt <= 5 else [tuple(range(c_cnt)), tuple(reversed(range(c_cnt)))]
            )
            for perm in perms:
                pack = [pack0[idx] for idx in perm]
                n_zc = len(pack)
                m_z = len(h_z)
                first_c = [n_zc + 1] * n
                last_c = [0] * n
                ppm_c = [0] * m_z
                for ci, items in enumerate(pack):
                    tc = ci + 1
                    for m in items:
                        ppm_c[m] = tc
                        tmp = h_z[m]
                        while tmp:
                            lsb = tmp & -tmp
                            q_i = lsb.bit_length() - 1
                            if tc < first_c[q_i]:
                                first_c[q_i] = tc
                            if tc > last_c[q_i]:
                                last_c[q_i] = tc
                            tmp ^= lsb
                raw_alloc = [first_c[j] if first_c[j] <= n_zc else 1 for j in range(n)]
                raw_meas: List[int] = [0] * n
                fix_t: List[int] = [1] * n
                for j in range(n):
                    if c_exp[j]:
                        dep = 0
                        tmp = c_exp[j]
                        while tmp:
                            lsb = tmp & -tmp
                            dep = max(dep, ppm_c[lsb.bit_length() - 1])
                            tmp ^= lsb
                        fix_t[j] = max(last_c[j], dep) + 1
                    else:
                        fix_t[j] = max(1, last_c[j])

                t_run = max(n_zc + 1, 2)
                for a in a_x:
                    if c_exp[a]:
                        tm = fix_t[a]
                        if tm > t_run:
                            t_run = tm
                        raw_meas[a] = tm
                    else:
                        raw_meas[a] = max(last_c[a], raw_alloc[a])

                # Schedule overlapping X-PPMs (`px_pi`) into disjoint cycles strictly after Z-PPMs & fixups
                wire_ready: List[int] = [
                    (fix_t[j] if c_exp[j] else max(1, last_c[j] + 1)) if j < n else 1
                    for j in range(n)
                ]
                px_cyc: List[int] = [t_run] * len(z_p)
                prev_px_t = 0
                for p_grp in px_pack:
                    t_grp = prev_px_t + 1
                    for pi in p_grp:
                        zq = z_p[pi]
                        if wire_ready[zq] > t_grp:
                            t_grp = wire_ready[zq]
                        sr_pi = s_rows[pi]
                        tmp_s = sr_pi
                        while tmp_s:
                            lsb = tmp_s & -tmp_s
                            oq = out_cols[lsb.bit_length() - 1]
                            if wire_ready[oq] > t_grp:
                                t_grp = wire_ready[oq]
                            tmp_s ^= lsb
                    for pi in p_grp:
                        px_cyc[pi] = t_grp
                        raw_meas[z_p[pi]] = t_grp
                    prev_px_t = t_grp
                if prev_px_t > t_run:
                    t_run = prev_px_t
                for oq in out_cols:
                    if c_exp[oq] and fix_t[oq] > t_run:
                        t_run = fix_t[oq]
                    raw_meas[oq] = t_run

                # Compute exact (V_run, T_run, W_peak)
                active = [0] * (t_run + 1)
                for j in range(n):
                    for t in range(raw_alloc[j], raw_meas[j] + 1):
                        active[t] += 1
                v_c = sum(active[1:])
                w_c = max(active[1:]) if t_run > 0 else 0
                obj = (v_c, t_run, w_c)
                if best_obj is not None and obj >= best_obj:
                    continue

                sz_names = [f"sz_{m}" for m in range(m_z)]
                px_names = [f"px_{pi}" for pi in range(len(z_p))]
                mz_names = [f"mz_{pi}" for pi in range(len(z_p))]
                cycles_d: Dict[int, Dict[str, Any]] = {
                    t: {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "meas": [], "post_clif": []}
                    for t in range(1, t_run + 1)
                }
                for j in range(n):
                    t0 = raw_alloc[j]
                    if source == "RAW_T":
                        cycles_d[t0]["alloc"].append({"op": "RAW_T", "q": qnames[j], "input_port": 0, "input_idx": j})
                    else:
                        cycles_d[t0]["alloc"].append({"op": "MAGIC_IN", "qubits": [qnames[j]], "state_type": "T", "input_port": 0, "input_idx": j})
                    for gt in _GAMMA_INIT_CLIF[gamma[j]]:
                        cycles_d[t0]["pre_clif"].append({"op": "LOCAL_CLIF", "q": qnames[j], "gate": gt})
                for ci, items in enumerate(pack):
                    tc = ci + 1
                    for m in items:
                        cycles_d[tc]["ppms"].append({"op": "PPM", "pauli": {qnames[j]: "Z" for j in range(n) if (h_z[m] >> j) & 1}, "out": sz_names[m]})
                for j in range(n):
                    if c_exp[j]:
                        cond = _xor_expr(_bits_to_names(c_exp[j], sz_names))
                        tc_f = fix_t[j]
                        for gt in _GAMMA_X_FIXUP[gamma[j]]:
                            cycles_d[tc_f]["pre_clif"].append({"op": "LOCAL_CLIF", "q": qnames[j], "gate": gt, "cond": cond})
                for a in a_x:
                    cycles_d[raw_meas[a]]["meas"].append({"op": "MEAS_1Q", "q": qnames[a], "basis": "X", "out": f"mx_{a}"})
                for pi, zq in enumerate(z_p):
                    t_p = px_cyc[pi]
                    pauli = {qnames[zq]: "X", **{f"o{i}": "X" for i in range(k) if (s_rows[pi] >> i) & 1}}
                    cycles_d[t_p]["ppms"].append({"op": "PPM", "pauli": pauli, "out": px_names[pi]})
                    cycles_d[t_p]["meas"].append({"op": "MEAS_1Q", "q": qnames[zq], "basis": "Z", "out": mz_names[pi]})
                for i, gt in out_terminal_gates.items():
                    cycles_d[t_run]["post_clif"].append({"op": "LOCAL_CLIF", "q": f"o{i}", "gate": gt})

                cycles_list = []
                for t in range(1, t_run + 1):
                    cobj = {"t": t}
                    for key in ("alloc", "pre_clif", "ppms", "meas", "post_clif"):
                        if cycles_d[t][key]:
                            cobj[key] = cycles_d[t][key]
                    cycles_list.append(cobj)

                frames: Dict[str, Dict[str, str]] = {}
                for i in range(k):
                    x_terms = [mz_names[pi] for pi in range(len(z_p)) if (s_rows[pi] >> i) & 1]
                    adj = g1[i]
                    z_terms: List[str] = []
                    for pi, zq in enumerate(z_p):
                        if (g1[i] >> zq) & 1:
                            z_terms.append(px_names[pi])
                            adj ^= (1 << zq) | sum((1 << out_cols[ii]) for ii in range(k) if (s_rows[pi] >> ii) & 1)
                    for a in a_x:
                        if (adj >> a) & 1:
                            z_terms.append(f"mx_{a}")
                    if out_terminal_gates.get(i) in ("S", "Sdg"):
                        z_terms = z_terms + x_terms
                    x_expr = _xor_expr(x_terms)
                    z_expr = _xor_expr(z_terms, neg=out_z_invert[i])
                    if out_terminal_gates.get(i) == "H":
                        frames[f"o{i}"] = {"X": z_expr, "Z": x_expr}
                    else:
                        frames[f"o{i}"] = {"X": x_expr, "Z": z_expr}

                syn_checks: List[Dict[str, str]] = []
                for ai in range(r):
                    ga = g0[ai]
                    adj = ga
                    terms: List[str] = []
                    for pi, zq in enumerate(z_p):
                        if (ga >> zq) & 1:
                            terms.append(px_names[pi])
                            adj ^= (1 << zq) | sum((1 << out_cols[ii]) for ii in range(k) if (s_rows[pi] >> ii) & 1)
                    for a in a_x:
                        if (adj >> a) & 1:
                            terms.append(f"mx_{a}")
                    syn_checks.append({"name": f"chk_{ai}", "expr": _xor_expr(terms, neg=bool(d1c_flips[ai]))})

                g1_strs = ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g1]
                g0_strs = ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g0]
                err_method = "macwilliams_exact" if (k + r) <= 22 else ("accepted_tail_upper_bound" if r <= 22 else "binomial_tail_upper_bound")
                err_model: Dict[str, Any] = {
                    "method": err_method,
                    "marginal_mode": "q_max",
                    "generator_matrix": {"G1": g1_strs, "G0": g0_strs},
                }
                if err_method != "macwilliams_exact":
                    err_model["max_d"] = 5

                best_obj = obj
                outputs_in: Dict[str, Any] = {"m_F": len(states_meta), "states": states_meta}
                if state_type == "TOF#_H0":
                    outputs_in["ccz_eq_per_batch"] = 2 * len(states_meta)
                best_fac = {
                    "id": factory_id,
                    "description": f"ftqc_lppm_factories compiled-inplace {raw_name} ({n}T->{k}x{state_type}, V={v_c}, T={t_run}, W={w_c})",
                    "code_type": "triorthogonal",
                    "inputs": [{"source": source, "state_type": "T", "width": 1, "count": n}],
                    "outputs": outputs_in,
                    "error_model": err_model,
                    "schedule": {
                        "T_run": t_run,
                        "output_qubits": [f"o{i}" for i in range(k)],
                        "cycles": cycles_list,
                        "output_pauli_frame": frames,
                        "syndrome_checks": syn_checks,
                    },
                }
    return best_fac


def _gf2_mat_rows_to_ints(mat: Sequence[Any], n_cols: int) -> List[int]:
    """Convert rows of 0/1 sequences or bit-strings (left-to-right j=0..n_cols-1) to bitmasks (bit j)."""
    out: List[int] = []
    for row in mat:
        if isinstance(row, str):
            val = sum((1 << j) for j, ch in enumerate(row) if ch == "1")
        elif isinstance(row, int):
            val = row
        else:
            val = sum((1 << j) for j, bit in enumerate(row) if int(bit) & 1)
        out.append(val)
    return out


def _check_inhomogeneous_cubic_parity(
    a_rows: Sequence[int],
    b_rows: Sequence[int],
    m_in: int,
    m_out: int,
    c: int,
) -> None:
    """Verify exact inhomogeneous cubic identity mod 2 for (A, B) in O(c^3 * (m_in + m_out)) time!

    sum_{s=0}^{m_in-1} (1 + l_{s,0})(1 + l_{s,1})(1 + l_{s,2}) ==
    sum_{t=0}^{m_out-1} (1 + r_{t,0})(1 + r_{t,1})(1 + r_{t,2})  in F_2[u_0..u_{c-1}]/(u^2=u).
    """
    n_in = 3 * m_in
    n_out = 3 * m_out
    # Column i of A gives c-bit linear functional l_i(u) = sum_{u_r in supp} u_r (constant term 0):
    a_cols = [sum((((a_rows[r] >> i) & 1) << r) for r in range(c)) for i in range(n_in)]
    b_cols = [sum((((b_rows[r] >> i) & 1) << r) for r in range(c)) for i in range(n_out)]

    def _poly_sum(cols: Sequence[int], m_cnt: int) -> Tuple[int, int, Dict[Tuple[int, int], int], Dict[Tuple[int, int, int], int]]:
        const_b = m_cnt & 1
        lin_mask = 0
        quad: Dict[Tuple[int, int], int] = {}
        cub: Dict[Tuple[int, int, int], int] = {}
        for t_idx in range(m_cnt):
            x, y, z = cols[3 * t_idx], cols[3 * t_idx + 1], cols[3 * t_idx + 2]
            lin_mask ^= x ^ y ^ z
            # Quadratic terms: xy + xz + yz (u_i^2 = u_i!)
            for p_m, q_m in ((x, y), (x, z), (y, z)):
                for i in range(c):
                    if not ((p_m >> i) & 1):
                        continue
                    for j in range(c):
                        if not ((q_m >> j) & 1):
                            continue
                        if i == j:
                            lin_mask ^= 1 << i
                        else:
                            key2 = (i, j) if i < j else (j, i)
                            quad[key2] = quad.get(key2, 0) ^ 1
            # Cubic term: x * y * z
            for i in range(c):
                if not ((x >> i) & 1):
                    continue
                for j in range(c):
                    if not ((y >> j) & 1):
                        continue
                    for k in range(c):
                        if not ((z >> k) & 1):
                            continue
                        uniq = tuple(sorted({i, j, k}))
                        if len(uniq) == 1:
                            lin_mask ^= 1 << uniq[0]
                        elif len(uniq) == 2:
                            key2 = (uniq[0], uniq[1])
                            quad[key2] = quad.get(key2, 0) ^ 1
                        else:
                            cub[(uniq[0], uniq[1], uniq[2])] = cub.get((uniq[0], uniq[1], uniq[2]), 0) ^ 1
        q_clean = {kk: vv for kk, vv in quad.items() if vv}
        c_clean = {kk: vv for kk, vv in cub.items() if vv}
        return const_b, lin_mask, q_clean, c_clean

    lhs = _poly_sum(a_cols, m_in)
    rhs = _poly_sum(b_cols, m_out)
    if lhs != rhs:
        raise ValueError(f"Inhomogeneous cubic parity mismatch between A and B: const/lin diff={lhs[0]^rhs[0]}/{lhs[1]^rhs[1]}")


def _late_ccz_gadget(
    triple: Sequence[str],
    d_exprs: Sequence[str],
    p_rec: str,
    last_cyc: Dict[str, Any],
) -> List[str]:
    """Emit P-Thm-2 / symbol_proof.py adaptive late-triple gadget (zero `cond_pauli`) and return 3 Z signs."""
    pre, post = last_cyc["pre_clif"], last_cyc["post_clif"]
    m_recs = [f"m{q}" for q in triple]

    def match(mask: int) -> str:
        parts = []
        for i, bit in enumerate(d_exprs):
            wrapped = f"({bit})" if ("^" in bit and not bit.startswith("(")) else bit
            parts.append(wrapped if ((mask >> i) & 1) else f"~{wrapped}")
        return "(" + "&".join(parts) + ")"

    for i, q in enumerate(triple):
        d_a = d_exprs[(i + 1) % 3]
        d_b = d_exprs[(i + 2) % 3]
        wa = f"({d_a})" if ("^" in d_a and not d_a.startswith("(")) else d_a
        wb = f"({d_b})" if ("^" in d_b and not d_b.startswith("(")) else d_b
        pre.append({"op": "LOCAL_CLIF", "q": q, "gate": "Z", "cond": f"{wa}|{wb}"})

    for i, q in enumerate(triple):
        masks = [1 << i, 1 << ((i - 1) % 3), 7 ^ (1 << i)]
        if i == 0:
            masks.append(7)
        pre.append({"op": "LOCAL_CLIF", "q": q, "gate": "H", "cond": "|".join(match(mk) for mk in masks)})
        post.append({"op": "LOCAL_CLIF", "q": q, "gate": "H", "cond": match(1 << i)})

    for i, q in enumerate(triple):
        pre.append({"op": "LOCAL_CLIF", "q": q, "gate": "Sdg" if i == 0 else "S", "cond": match(7)})

    w_d = [f"({b})" if ("^" in b and not b.startswith("(")) else b for b in d_exprs]
    last_cyc["ppms"].append({"op": "PPM", "pauli": {q: "Z" for q in triple}, "out": p_rec, "cond": "|".join(w_d)})
    for q in triple:
        last_cyc["meas"].append({"op": "MEAS_1Q", "q": q, "basis": "X", "out": f"m{q}"})

    def signs(mask: int) -> List[str]:
        if mask == 0:
            return list(m_recs)
        if mask == 7:
            return [p_rec, f"{m_recs[1]}^{m_recs[0]}^{p_rec}", f"{m_recs[2]}^{m_recs[0]}^{p_rec}"]
        if mask in (1, 2, 4):
            i = mask.bit_length() - 1
            j, k = (i + 1) % 3, (i + 2) % 3
            vals = list(m_recs)
            vals[j] = f"{p_rec}^{m_recs[i]}"
            vals[k] = f"{m_recs[k]}^{m_recs[j]}"
            return vals
        i = (7 ^ mask).bit_length() - 1
        return [p_rec if j == i else f"{m_recs[j]}^{m_recs[i]}" for j in range(3)]

    return ["^".join(f"({match(v)}&({signs(v)[i]}))" for v in range(8)) for i in range(3)]


def _symbol_schedule_metrics_for_pack(
    pack: Sequence[Sequence[int]],
    h_z: Sequence[int],
    cold_t: Sequence[int],
    m_in: int,
    n_tot: int,
) -> Tuple[int, int, int, int, List[int], List[int], List[int], List[int]]:
    """Compute exact (V_run, T_run, W_peak, n_z_cycles, first_wire, last_wire, triple_alloc_t, out_alloc_t)."""
    n_z_cycles = len(pack)
    n_in = 3 * m_in
    n_out = n_tot - n_in
    cold_set = {3 * s + i for s in cold_t for i in range(3)}
    first_w = [n_z_cycles + 1] * n_tot
    last_w = [0] * n_tot
    for ci, items in enumerate(pack):
        tc = ci + 1
        for m in items:
            tmp = int(h_z[m])
            while tmp:
                lsb = tmp & -tmp
                w = lsb.bit_length() - 1
                if tc < first_w[w]:
                    first_w[w] = tc
                if tc > last_w[w]:
                    last_w[w] = tc
                tmp ^= lsb

    triple_alloc_t = [
        min(first_w[3 * s], first_w[3 * s + 1], first_w[3 * s + 2])
        for s in range(m_in)
    ]
    triple_alloc_t = [t if t <= n_z_cycles else 1 for t in triple_alloc_t]
    out_alloc_t = [first_w[n_in + i] if first_w[n_in + i] <= n_z_cycles else 1 for i in range(n_out)]

    t_run = max(n_z_cycles + 1, 2)
    active = [0] * (t_run + 1)
    for s in range(m_in):
        t0 = triple_alloc_t[s]
        for q_i in (3 * s, 3 * s + 1, 3 * s + 2):
            if q_i in cold_set:
                q_end = last_w[q_i] if last_w[q_i] > 0 else t0
            else:
                q_end = t_run
            for t in range(t0, q_end + 1):
                active[t] += 1
    for i in range(n_out):
        for t in range(out_alloc_t[i], t_run + 1):
            active[t] += 1
    v_run = sum(active[1:])
    w_peak = max(active[1:]) if t_run > 0 else 0
    return v_run, t_run, w_peak, n_z_cycles, first_w, last_w, triple_alloc_t, out_alloc_t


def _optimize_symbol_cycle_order(
    pack: List[List[int]],
    h_z: Sequence[int],
    cold_t: Sequence[int],
    m_in: int,
    n_tot: int,
) -> Tuple[List[List[int]], int, int, int]:
    """Permute Z-PPM cycles in O(C * C!) bitmask ops to minimize exact (V_run, T_run, W_peak)."""
    c_cnt = len(pack)
    if c_cnt <= 1:
        m = _symbol_schedule_metrics_for_pack(pack, h_z, cold_t, m_in, n_tot)
        return pack, m[0], m[1], m[2]

    n_in = 3 * m_in
    n_out = n_tot - n_in
    t_run = max(c_cnt + 1, 2)
    cold_set = set(cold_t)
    cold_t_mask = sum((1 << s) for s in cold_t)
    late_t_mask = ((1 << m_in) - 1) ^ cold_t_mask
    cold_w_mask = sum((7 << (3 * s)) for s in cold_t)
    out_w_mask = ((1 << n_out) - 1) << n_in

    # Precompute cycle bitmasks ONCE (`O(m_in + C)`)
    cyc_w = [0] * c_cnt
    cyc_t = [0] * c_cnt
    all_w_seen = 0
    for ci, items in enumerate(pack):
        wm = 0
        for m in items:
            wm |= int(h_z[m])
        cyc_w[ci] = wm
        all_w_seen |= wm
        tm = 0
        for s in range(m_in):
            if (wm >> (3 * s)) & 7:
                tm |= 1 << s
        cyc_t[ci] = tm

    all_t_seen = 0
    for tm in cyc_t:
        all_t_seen |= tm
    never_out_cnt = (out_w_mask & ~all_w_seen).bit_count()
    never_late_cnt = (late_t_mask & ~all_t_seen).bit_count()
    never_cold_end_w = (cold_w_mask & ~all_w_seen)
    # Any cold triple with `first == last == alloc` adds exact offset when some wire has 0 PPMs
    zero_ppm_cold_triples = [(s, (never_cold_end_w >> (3 * s)) & 7) for s in cold_t if (never_cold_end_w >> (3 * s)) & 7]
    base_const = (never_out_cnt + 3 * never_late_cnt) * t_run + 3 * len(cold_t)

    def _fast_v_for_perm(perm: Sequence[int]) -> int:
        seen_t = 0
        seen_o = 0
        v = base_const
        alloc_cold_accum = 0
        for idx in range(c_cnt):
            ci = perm[idx]
            tc = idx + 1
            wm = cyc_w[ci]
            tm = cyc_t[ci]
            new_t = tm & ~seen_t
            if new_t:
                seen_t |= new_t
                nl = (new_t & late_t_mask).bit_count()
                if nl:
                    v += 3 * nl * (t_run - tc + 1)
                nc = (new_t & cold_t_mask).bit_count()
                if nc:
                    alloc_cold_accum += 3 * nc * tc
            no = (wm & out_w_mask) & ~seen_o
            if no:
                seen_o |= no
                v += no.bit_count() * (t_run - tc + 1)
        # Backward scan for cold wire last_ppm
        seen_cw = 0
        end_cold_accum = 0
        for idx in range(c_cnt - 1, -1, -1):
            ci = perm[idx]
            tc = idx + 1
            ncw = (cyc_w[ci] & cold_w_mask) & ~seen_cw
            if ncw:
                seen_cw |= ncw
                end_cold_accum += ncw.bit_count() * tc
        # Handle rare cold wires that never appear in any Z-PPM (end = alloc_triple!)
        if zero_ppm_cold_triples:
            first_zero_t = {}
            seen_z = 0
            for idx in range(c_cnt):
                tm = cyc_t[perm[idx]] & ~seen_z
                if tm:
                    seen_z |= tm
                    for s, mask3 in zero_ppm_cold_triples:
                        if (tm >> s) & 1:
                            first_zero_t[s] = idx + 1
            for s, mask3 in zero_ppm_cold_triples:
                t_a = first_zero_t.get(s, 1)
                end_cold_accum += mask3.bit_count() * t_a
        return v + end_cold_accum - alloc_cold_accum

    best_perm: Tuple[int, ...] = tuple(range(c_cnt))
    best_v = _fast_v_for_perm(best_perm)
    best_tied: List[Tuple[int, ...]] = [best_perm]
    if c_cnt <= 6:
        for perm in permutations(range(c_cnt)):
            v = _fast_v_for_perm(perm)
            if v < best_v:
                best_v = v
                best_perm = perm
                best_tied = [perm]
            elif v == best_v and len(best_tied) < 8:
                best_tied.append(perm)
    else:
        cur = list(best_perm)
        for _ in range(3):
            improved = False
            for i in range(c_cnt):
                for j in range(i + 1, c_cnt):
                    cur[i], cur[j] = cur[j], cur[i]
                    v = _fast_v_for_perm(cur)
                    if v < best_v:
                        best_v = v
                        best_perm = tuple(cur)
                        best_tied = [best_perm]
                        improved = True
                    else:
                        cur[i], cur[j] = cur[j], cur[i]
            cur = list(best_perm)
            if not improved:
                break

    # Break V_run ties by W_peak using exact metrics on <= 8 winners
    best_pack = [pack[i] for i in best_perm]
    bm = _symbol_schedule_metrics_for_pack(best_pack, h_z, cold_t, m_in, n_tot)
    best_key = (bm[0], bm[1], bm[2])
    for tp in best_tied[1:]:
        cand = [pack[i] for i in tp]
        m = _symbol_schedule_metrics_for_pack(cand, h_z, cold_t, m_in, n_tot)
        key = (m[0], m[1], m[2])
        if key < best_key:
            best_key = key
            best_pack = cand
    return best_pack, best_key[0], best_key[1], best_key[2]


def compile_symbol_ccz_factory(
    a_matrix: Sequence[Any],
    b_matrix: Sequence[Any],
    cold_triples: Sequence[int],
    factory_id: str,
    l1_source: str,
    *,
    restarts: int = 24,
    seed: int = 20261212,
    state_type_out: str = "TOF",
    precomputed_hz_pack: Tuple[Sequence[int], List[List[int]]] | None = None,
) -> Dict[str, Any]:
    """Compile any Tier-A P-Thm-2 Part (a) (A, B, cold_triples) into a `symbol_proof.py` `CCZ projection` schedule."""
    c = len(a_matrix)
    if len(b_matrix) != c or c == 0 or c % 3 != 0 or c > 22:
        raise ValueError(f"Expected 3 | c <= 22 with matching rows, got c={c}")
    n_in = len(a_matrix[0]) if not isinstance(a_matrix[0], int) else (3 * (max(a_matrix).bit_length() + 2) // 3)
    n_out = len(b_matrix[0]) if not isinstance(b_matrix[0], int) else (3 * (max(b_matrix).bit_length() + 2) // 3)
    if n_in % 3 != 0 or n_out % 3 != 0:
        raise ValueError(f"Expected 3 | n_in, n_out; got ({n_in}, {n_out})")
    m_in = n_in // 3
    m_out = n_out // 3

    a_rows = _gf2_mat_rows_to_ints(a_matrix, n_in)
    b_rows = _gf2_mat_rows_to_ints(b_matrix, n_out)

    cold_t = tuple(int(t) for t in cold_triples)
    if len(cold_t) * 3 != c or len(set(cold_t)) != len(cold_t) or any(t < 0 or t >= m_in for t in cold_t):
        raise ValueError(f"Invalid cold_triples {cold_t} for c={c}, m_in={m_in}")
    cold_cols = [3 * t + i for t in cold_t for i in range(3)]
    cold_set = set(cold_cols)

    # Check ranks and inhomogeneous cubic identity
    ab_rows = [a_rows[r] | (b_rows[r] << n_in) for r in range(c)]
    _, piv_ab = _gf2_rref(ab_rows, n_in + n_out)
    if len(piv_ab) != c:
        raise ValueError("Rank([A|B]) < c")
    a_cold = [sum((((a_rows[r] >> col) & 1) << i) for i, col in enumerate(cold_cols)) for r in range(c)]
    _, piv_cold = _gf2_rref(a_cold, c)
    if len(piv_cold) != c:
        raise ValueError("Selected cold_triples do not make A[:, cold] invertible (rank < c)")
    _, piv_b = _gf2_rref(b_rows, n_out)
    if len(piv_b) != n_out:
        raise ValueError("Rank(B) < 3*m_out")
    _check_inhomogeneous_cubic_parity(a_rows, b_rows, m_in, m_out, c)

    # Solve H_Z = ker([A | B]) (s = n_in + n_out - c rows) and search sparse bases & cycle orders
    n_tot = n_in + n_out
    out_indices = list(range(n_in, n_tot))
    m_rows_cold = [1 << col for col in cold_cols]
    if precomputed_hz_pack is not None:
        h_z, pack = [int(x) for x in precomputed_hz_pack[0]], [list(c_it) for c_it in precomputed_hz_pack[1]]
        s_ppm = len(h_z)
    else:
        h_z_base, _ = _gf2_nullspace(ab_rows, n_tot)
        rng_sym = random.Random(seed)
        basis_tries = 1 if restarts <= 8 else min(8, max(2, restarts // 6))

        best_sym_build: Tuple[Any, ...] | None = None
        best_sym_key: Tuple[int, int, int] | None = None

        sym_cands: List[Tuple[List[int], List[List[int]]]] = []
        for b_i in range(basis_tries):
            h_z_cand = _reduce_basis_weights(h_z_base, max_passes=16, rng=(None if b_i == 0 else rng_sym))
            pack0 = _pack_disjoint_ppms_best_order(h_z_cand, n_tot, out_indices, restarts=restarts, seed=seed + 37 * b_i)
            sym_cands.append((h_z_cand, pack0))
        res_sym = _find_resolvable_hz_candidates(
            h_z_base,
            n_tot,
            n_isd_trials=max(160, restarts * 8),
            max_wt=8,
            n_restarts=max(8, min(20, restarts)),
            top_k=3,
            seed=seed + 911,
        )
        sym_cands.extend(res_sym)

        sa_steps = max(400, min(2500, restarts * 30))
        for c_i, (h_z_cand, pack0) in enumerate(sym_cands):
            s_ppm_c = len(h_z_cand)
            pack_c, v_run_c, t_run_c, w_peak_c = _optimize_symbol_cycle_order(pack0, h_z_cand, cold_t, m_in, n_tot)
            pack_sa, v_sa, t_sa, w_sa = _sa_repack_symbol_ppms(pack_c, h_z_cand, cold_t, m_in, n_tot, rng_sym, steps=sa_steps)
            if (v_sa, t_sa, w_sa) < (v_run_c, t_run_c, w_peak_c):
                pack_c, v_run_c, t_run_c, w_peak_c = pack_sa, v_sa, t_sa, w_sa
            key = (v_run_c, t_run_c, w_peak_c)
            if best_sym_key is None or key < best_sym_key:
                best_sym_key = key
                best_sym_build = (h_z_cand, s_ppm_c, pack_c)

        h_z, s_ppm, pack = best_sym_build
    # Compute M^{-1} columns for first s_ppm rows: solves M * x = [sz_vec; 0_cold]
    m_rows = list(h_z) + m_rows_cold
    work = [[(m_rows[r] >> col) & 1 for col in range(n_tot)] + [1 if col == r else 0 for col in range(n_tot)] for r in range(n_tot)]
    for col_i in range(n_tot):
        piv_r = next((rr for rr in range(col_i, n_tot) if work[rr][col_i]), None)
        if piv_r is None:
            raise ValueError("M = [H_Z; E_cold] unexpectedly singular")
        if piv_r != col_i:
            work[col_i], work[piv_r] = work[piv_r], work[col_i]
        prow = work[col_i]
        for rr in range(n_tot):
            if rr != col_i and work[rr][col_i]:
                wrow = work[rr]
                for cc in range(2 * n_tot):
                    wrow[cc] ^= prow[cc]
    wire_z_masks = [sum((work[w][n_tot + m] << m) for m in range(s_ppm)) for w in range(n_tot)]

    # Compute G0 = K*A (K = ker(B^T)) and G1 = L*A (L*B = I_{n_out})
    b_t_rows = [sum((((b_rows[r] >> col) & 1) << r) for r in range(c)) for col in range(n_out)]
    k_rows, _ = _gf2_nullspace(b_t_rows, c)
    r_chk = len(k_rows)
    g0_mat = [
        [
            sum((((a_rows[row_u] >> j) & 1) if ((k_r >> row_u) & 1) else 0) for row_u in range(c)) & 1
            for j in range(n_in)
        ]
        for k_r in k_rows
    ]
    b_mat_for_inv = [[(b_rows[r] >> col) & 1 for col in range(n_out)] for r in range(c)]
    bw = [list(b_mat_for_inv[r]) + [1 if rr == r else 0 for rr in range(c)] for r in range(c)]
    l_rows: List[int] = [0] * n_out
    cur_r = 0
    for col_i in range(n_out):
        piv_r = next((rr for rr in range(cur_r, c) if bw[rr][col_i]), None)
        if piv_r is None:
            raise ValueError("Rank(B) < n_out during left inverse")
        bw[cur_r], bw[piv_r] = bw[piv_r], bw[cur_r]
        for rr in range(c):
            if rr != cur_r and bw[rr][col_i]:
                for cc in range(n_out + c):
                    bw[rr][cc] ^= bw[cur_r][cc]
        cur_r += 1
    for col_i in range(n_out):
        l_rows[col_i] = sum((bw[col_i][n_out + rr] << rr) for rr in range(c))
    g1_mat = [
        [
            sum((((a_rows[row_u] >> j) & 1) if ((l_rows[i] >> row_u) & 1) else 0) for row_u in range(c)) & 1
            for j in range(n_in)
        ]
        for i in range(n_out)
    ]

    v_run, t_run, w_peak, n_z_cycles, first_wire_ppm, last_wire_ppm, triple_alloc_t, out_alloc_t = (
        _symbol_schedule_metrics_for_pack(pack, h_z, cold_t, m_in, n_tot)
    )
    # `symbol_proof.py` requires ALL allocs/X/Z-PPMs/cold-meas strictly in cycles[:-1] and ALL late `_late` gadgets in cycles[-1]!
    z_names = [f"z{m}" for m in range(s_ppm)]
    late_triples = [s for s in range(m_in) if s not in cold_t]
    late_t_cyc: Dict[int, int] = {s: t_run for s in late_triples}
    cycles_dict: Dict[int, Dict[str, Any]] = {
        t: {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "meas": [], "post_clif": []}
        for t in range(1, t_run + 1)
    }

    in_names = [f"a{i}" for i in range(n_in)]
    out_names = [f"a{n_in + i}" for i in range(n_out)]
    all_names = in_names + out_names

    # Allocate MAGIC_IN triples (with pre_clif `X` on every wire right at alloc cycle <= n_z_cycles < t_run!)
    for s in range(m_in):
        tc = triple_alloc_t[s]
        qs = [in_names[3 * s + i] for i in range(3)]
        cycles_dict[tc]["alloc"].append({"op": "MAGIC_IN", "input_port": 0, "input_idx": s, "qubits": qs})
        for q in qs:
            cycles_dict[tc]["pre_clif"].append({"op": "LOCAL_CLIF", "q": q, "gate": "X"})

    # Allocate INIT "+" output wires (no X!) at cycle <= n_z_cycles < t_run
    for i in range(n_out):
        tc = out_alloc_t[i]
        cycles_dict[tc]["alloc"].append({"op": "INIT", "q": out_names[i], "basis": "+"})

    # Place Z-PPMs in cycles 1..n_z_cycles (< t_run)
    for c_idx, items in enumerate(pack):
        tc = c_idx + 1
        for m in items:
            pauli = {all_names[w]: "Z" for w in range(n_tot) if (h_z[m] >> w) & 1}
            cycles_dict[tc]["ppms"].append({"op": "PPM", "pauli": pauli, "out": f"z{m}"})

    # Cold qubits measured in X right when their last Z-PPM completes (< t_run)
    for w in cold_cols:
        tm = last_wire_ppm[w] if last_wire_ppm[w] > 0 else triple_alloc_t[w // 3]
        cycles_dict[tm]["meas"].append({"op": "MEAS_1Q", "q": all_names[w], "basis": "X", "out": f"m{all_names[w]}"})

    # Late triples apply adaptive `_late` gadget in `cycles[-1]` (`t == t_run`) and yield wire sign expressions
    wire_sign_exprs: Dict[int, str] = {w: f"m{all_names[w]}" for w in cold_cols}
    for s in late_triples:
        base = 3 * s
        d_exprs = [_xor_expr(_bits_to_names(wire_z_masks[base + i], z_names)) for i in range(3)]
        t_l = late_t_cyc[s]
        signs = _late_ccz_gadget([all_names[base], all_names[base + 1], all_names[base + 2]], d_exprs, f"p{s}", cycles_dict[t_l])
        for i in range(3):
            wire_sign_exprs[base + i] = signs[i]

    # Output Pauli frame and terminal H on TOF wires
    if state_type_out == "TOF":
        for i in range(2, n_out, 3):
            cycles_dict[t_run]["post_clif"].append({"op": "LOCAL_CLIF", "q": out_names[i], "gate": "H"})

    cycles = []
    for t in range(1, t_run + 1):
        cobj = {"t": t}
        for key in ("alloc", "pre_clif", "ppms", "meas", "post_clif"):
            if cycles_dict[t][key]:
                cobj[key] = cycles_dict[t][key]
        cycles.append(cobj)

    # Check syndrome_checks = G_0 * wire_sign_exprs and output_pauli_frame Z = G_1 * wire_sign_exprs
    syn_checks = []
    for a in range(r_chk):
        terms = [f"({wire_sign_exprs[j]})" if "&" in wire_sign_exprs[j] else wire_sign_exprs[j] for j in range(n_in) if g0_mat[a][j]]
        syn_checks.append({"name": f"c{a}", "expr": _xor_expr(terms)})

    frames: Dict[str, Dict[str, str]] = {}
    for i in range(n_out):
        o_q = out_names[i]
        shift_expr = _xor_expr(_bits_to_names(wire_z_masks[n_in + i], z_names), neg=True)
        z_terms = [f"({wire_sign_exprs[j]})" if "&" in wire_sign_exprs[j] else wire_sign_exprs[j] for j in range(n_in) if g1_mat[i][j]]
        z_expr = _xor_expr(z_terms)
        if state_type_out == "TOF" and (i % 3) == 2:
            # post_clif H swaps X and Z computational roles on wire i % 3 == 2 (`symbol_proof.py:377`)
            frames[o_q] = {"Z": shift_expr, "X": z_expr}
        else:
            frames[o_q] = {"X": shift_expr, "Z": z_expr}

    states_meta = []
    for t_out in range(m_out):
        b0 = 3 * t_out
        spec: Dict[str, Any] = {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0, 1, 2], "coeff": 4}]}
        if state_type_out == "TOF":
            spec["post_local_cliffords"] = {"2": "H"}
        states_meta.append(
            {"state_type": state_type_out, "qubits": [out_names[b0], out_names[b0 + 1], out_names[b0 + 2]], "ideal_state": spec}
        )

    return {
        "id": factory_id,
        "description": f"symbol CCZ->TOF {m_in}->{m_out} r={r_chk} c={c} sparse_perp (V={v_run}, T={t_run}, W={w_peak})",
        "code_type": "extension_field",
        "inputs": [{"source": l1_source, "state_type": "CCZ", "width": 3, "count": m_in}],
        "outputs": {"m_F": m_out, "states": states_meta},
        "error_model": {"method": "symbol_macwilliams", "generator_matrix": {"G0": g0_mat, "G1": g1_mat}},
        "schedule": {
            "T_run": t_run,
            "output_qubits": out_names,
            "cycles": cycles,
            "output_pauli_frame": frames,
            "syndrome_checks": syn_checks,
        },
    }


def _schedule_volume(fac: Dict[str, Any]) -> Tuple[int, int, int]:
    """Compute exact (V_run, T_run, W_peak) of an `lppm-factory-v1` schedule."""
    sch = fac["schedule"]
    t_run = int(sch["T_run"])
    out_set = set(sch["output_qubits"])
    alloc_t: Dict[str, int] = {}
    meas_t: Dict[str, int] = {}
    used_t: Dict[str, int] = {}
    for cyc in sch["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            qs = op["qubits"] if "qubits" in op else [op["q"]]
            for q in qs:
                alloc_t[q] = tc
        for op in cyc.get("meas", []):
            meas_t[op["q"]] = tc
        for key in ("pre_clif", "post_clif"):
            for op in cyc.get(key, []):
                if op["q"] not in used_t or tc > used_t[op["q"]]:
                    used_t[op["q"]] = tc
        for op in cyc.get("ppms", []):
            for q in op["pauli"]:
                if q not in used_t or tc > used_t[q]:
                    used_t[q] = tc
    active = [0] * (t_run + 2)
    for q, t0 in alloc_t.items():
        t1 = t_run if q in out_set else meas_t.get(q, used_t.get(q, t0))
        for t in range(t0, t1 + 1):
            active[t] += 1
    return sum(active[1 : t_run + 1]), t_run, max(active[1 : t_run + 1]) if t_run > 0 else 0


def _delay_allocs_in_schedule(fac: Dict[str, Any]) -> Dict[str, Any]:
    """Strictly delay every `RAW_T`/`MAGIC_IN`/`INIT` allocation as late as possible before first use (triple-atomic)."""
    out = copy.deepcopy(fac)
    sch = out["schedule"]
    # Identify first use cycle for every qubit
    first_use: Dict[str, int] = {}
    alloc_ops: List[Tuple[int, Dict[str, Any]]] = []
    for cyc in sch["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            alloc_ops.append((tc, op))
        for key in ("pre_clif", "post_clif"):
            for op in cyc.get(key, []):
                q = op["q"]
                # Initial cycle pre_clif before first PPM moves with allocation if it's purely unconditional at alloc tc!
                pass
    # Identify qubit groups mapped to each alloc op and unconditional local_clifs at alloc cycle
    alloc_groups: List[Tuple[int, Dict[str, Any], List[Dict[str, Any]]]] = []
    cyc_by_t = {int(cyc["t"]): cyc for cyc in sch["cycles"]}
    group_by_q: Dict[str, int] = {}
    for g_idx, (tc, op) in enumerate(alloc_ops):
        qs = op["qubits"] if "qubits" in op else [op["q"]]
        for q in qs:
            group_by_q[q] = g_idx
        init_pre: List[Dict[str, Any]] = []
        keep_pre: List[Dict[str, Any]] = []
        for pop in cyc_by_t[tc].get("pre_clif", []):
            if pop["q"] in qs and "cond" not in pop:
                init_pre.append(pop)
            else:
                keep_pre.append(pop)
        cyc_by_t[tc]["pre_clif"] = keep_pre
        cyc_by_t[tc]["alloc"] = []
        alloc_groups.append((tc, op, init_pre))

    # Find first PPM / meas / post_clif / conditional pre_clif for every qubit
    for cyc in sch["cycles"]:
        tc = int(cyc["t"])
        for op in cyc.get("pre_clif", []):
            q = op["q"]
            if q not in first_use or tc < first_use[q]:
                first_use[q] = tc
        for op in cyc.get("ppms", []):
            for q in op["pauli"]:
                if q not in first_use or tc < first_use[q]:
                    first_use[q] = tc
        for op in cyc.get("meas", []):
            q = op["q"]
            if q not in first_use or tc < first_use[q]:
                first_use[q] = tc
        for op in cyc.get("post_clif", []):
            q = op["q"]
            if q not in first_use or tc < first_use[q]:
                first_use[q] = tc

    sym_method = out.get("error_model", {}).get("method", "")
    t_run = int(sch["T_run"])
    for old_tc, op, init_pre in alloc_groups:
        qs = op["qubits"] if "qubits" in op else [op["q"]]
        new_tc = min(first_use.get(q, old_tc) for q in qs)
        if sym_method == "symbol_macwilliams":
            new_tc = min(new_tc, max(1, t_run - 1))
        cyc_by_t[new_tc].setdefault("alloc", []).append(op)
        if init_pre:
            cyc_by_t[new_tc].setdefault("pre_clif", [])
            cyc_by_t[new_tc]["pre_clif"] = init_pre + cyc_by_t[new_tc]["pre_clif"]

    for cyc in sch["cycles"]:
        for key in ("alloc", "pre_clif"):
            if key in cyc and not cyc[key]:
                del cyc[key]
    return out


def _extract_symbol_ab_from_generator_matrix(
    factory_json: Dict[str, Any],
) -> Tuple[List[int], List[int], Tuple[int, ...], int, int]:
    """Extract standard form (A, B, cold_triples, m_in, m_out) directly from `error_model.generator_matrix`."""
    gm = factory_json["error_model"]["generator_matrix"]
    g0 = gm["G0"]
    g1 = gm["G1"]
    n_in = len(g0[0]) if g0 else len(g1[0])
    n_out = len(g1)
    m_in = n_in // 3
    m_out = n_out // 3
    r = len(g0)
    a_rows = _gf2_mat_rows_to_ints(g1, n_in) + _gf2_mat_rows_to_ints(g0, n_in)
    b_rows = [1 << i for i in range(n_out)] + [0] * r
    rng = random.Random(20261212)
    cold_t = _sample_valid_cold_triples(a_rows, m_in, n_out + r, rng)
    if cold_t is None:
        for _ in range(32):
            cold_t = _sample_valid_cold_triples(a_rows, m_in, n_out + r, rng)
            if cold_t is not None:
                break
    if cold_t is None:
        raise ValueError("Unable to find valid cold_triples in _extract_symbol_ab_from_generator_matrix")
    return a_rows, b_rows, cold_t, m_in, m_out


def extract_klein_5cycle_hz_from_schedule(
    klein_fac: Dict[str, Any],
) -> Tuple[List[int], List[int], List[int], List[List[int]]]:
    """Extract Klein_25CCZ_3TOF's full [84, 21] generator rows and exact 5-cycle 63-check (h_z, pack)."""
    sch = klein_fac["schedule"]
    wire_to_idx: Dict[str, int] = {}
    for cyc in sch["cycles"]:
        for op in cyc.get("alloc", []):
            if op["op"] == "MAGIC_IN":
                idx = int(op["input_idx"])
                for j, q in enumerate(op["qubits"]):
                    wire_to_idx[q] = 3 * idx + j
    n_in = 3 * int(klein_fac["inputs"][0]["count"])
    for j, q in enumerate(sch["output_qubits"]):
        wire_to_idx[q] = n_in + j
    h_z: List[int] = []
    pack: List[List[int]] = []
    for cyc in sch["cycles"]:
        c_ppms: List[int] = []
        for op in cyc.get("ppms", []):
            if "cond" in op:
                continue
            pmap = op.get("pauli", {})
            if isinstance(pmap, dict) and set(pmap.values()) == {"Z"} and len(pmap) > 1:
                m = 0
                for q in pmap:
                    m |= 1 << wire_to_idx[q]
                c_ppms.append(m)
        if c_ppms:
            base = len(h_z)
            h_z.extend(c_ppms)
            pack.append(list(range(base, len(h_z))))
    gm = klein_fac["error_model"]["generator_matrix"]
    g1 = _gf2_mat_rows_to_ints(gm["G1"], n_in)
    g0 = _gf2_mat_rows_to_ints(gm["G0"], n_in)
    g_full = [g1[i] | (1 << (n_in + i)) for i in range(len(g1))] + list(g0)
    return g1, g0, h_z, pack


def _extract_symbol_ab_from_schedule(
    factory_json: Dict[str, Any],
) -> Tuple[List[int], List[int], Tuple[int, ...], int, int, List[int], List[List[int]]]:
    """Invert M = [H_Z; E_cold] on an existing `symbol_macwilliams` schedule to recover (A, B, cold_triples, h_z_orig, orig_pack)."""
    sch = factory_json["schedule"]
    outputs = sch["output_qubits"]
    cycles = sch["cycles"]
    count = int(factory_json["inputs"][0]["count"])
    raw: List[List[str] | None] = [None] * count
    early: List[Dict[str, Any]] = []
    checks: List[Dict[str, Any]] = []
    orig_pack_raw: List[List[int]] = []
    for cyc in cycles[:-1]:
        for op in cyc.get("alloc", []):
            if op["op"] == "MAGIC_IN":
                raw[int(op["input_idx"])] = list(op["qubits"])
        cyc_ppms = cyc.get("ppms", [])
        if cyc_ppms:
            base_idx = len(checks)
            checks.extend(cyc_ppms)
            orig_pack_raw.append(list(range(base_idx, len(checks))))
        early.extend(cyc.get("meas", []))
    words = [q for qs in raw for q in (qs or [])] + list(outputs)
    index = {q: i for i, q in enumerate(words)}
    cold_q = [o["q"] for o in early]
    cold_set = set(cold_q)
    cold_triples = tuple(s for s, qs in enumerate(raw) if qs and set(qs) <= cold_set)
    rows = [sum((1 << index[q]) for q in op["pauli"]) for op in checks]
    all_rows = rows + [1 << index[q] for q in cold_q]
    size = len(all_rows)
    if size != len(words):
        raise ValueError(f"M dimension {size} != words {len(words)}")
    work = [all_rows[r] | (1 << (size + r)) for r in range(size)]
    for col_i in range(size):
        piv = next((rr for rr in range(col_i, size) if (work[rr] >> col_i) & 1), None)
        if piv is None:
            raise ValueError("Singular projection matrix M in _extract_symbol_ab_from_schedule")
        work[col_i], work[piv] = work[piv], work[col_i]
        for rr in range(size):
            if rr != col_i and ((work[rr] >> col_i) & 1):
                work[rr] ^= work[col_i]
    form = [row >> size for row in work]
    s_ppm = len(rows)
    c_dim = len(cold_q)
    n_in = 3 * count
    n_out = len(outputs)
    a_rows = [sum((((form[j] >> (s_ppm + r)) & 1) << j) for j in range(n_in)) for r in range(c_dim)]
    b_rows = [sum((((form[n_in + i] >> (s_ppm + r)) & 1) << i) for i in range(n_out)) for r in range(c_dim)]
    return a_rows, b_rows, cold_triples, count, n_out // 3, rows, orig_pack_raw


def _sample_valid_cold_triples(
    a_rows: Sequence[int],
    m_in: int,
    c: int,
    rng: random.Random,
    *,
    prefer_order: Sequence[int] | None = None,
) -> Optional[Tuple[int, ...]]:
    """Sample c // 3 input triples making A[:, cold] invertible."""
    need = c // 3
    if need == 0:
        return tuple()
    order = list(prefer_order) if prefer_order is not None else list(range(m_in))
    if prefer_order is None:
        rng.shuffle(order)
    col_vecs = [sum((((a_rows[r] >> j) & 1) << r) for r in range(c)) for j in range(3 * m_in)]
    chosen: List[int] = []
    pivs: List[Tuple[int, int]] = []
    for s in order:
        nxt = list(pivs)
        ok = True
        for j in (3 * s, 3 * s + 1, 3 * s + 2):
            v = col_vecs[j]
            for bit, pv in nxt:
                if (v >> bit) & 1:
                    v ^= pv
            if v == 0:
                ok = False
                break
            nxt.append(((v & -v).bit_length() - 1, v))
        if ok:
            chosen.append(s)
            pivs = nxt
            if len(chosen) == need:
                return tuple(sorted(chosen))
    return None


def _sa_repack_symbol_ppms(
    pack_init: Sequence[Sequence[int]],
    h_z: Sequence[int],
    cold_t: Sequence[int],
    m_in: int,
    n_tot: int,
    rng: random.Random,
    *,
    steps: int = 800,
) -> Tuple[List[List[int]], int, int, int]:
    """Simulated-annealing single-PPM moves & cross-cycle swaps for symbol_macwilliams minimizing (V_run, T_run, W_peak)."""
    cur_pack: List[List[int]] = [list(c) for c in pack_init if c]
    if len(cur_pack) <= 1:
        bm = _symbol_schedule_metrics_for_pack(cur_pack, h_z, cold_t, m_in, n_tot)
        return cur_pack, bm[0], bm[1], bm[2]

    cur_pack, best_v, best_t, best_w = _optimize_symbol_cycle_order(cur_pack, h_z, cold_t, m_in, n_tot)
    best_pack = [list(c) for c in cur_pack]
    best_key = (best_v, best_t, best_w)
    cur_v = best_v

    cyc_masks = []
    for cyc in cur_pack:
        mk = 0
        for m in cyc:
            mk |= int(h_z[m])
        cyc_masks.append(mk)

    for st in range(max(1, steps)):
        c_cnt = len(cur_pack)
        if c_cnt < 2:
            break
        c1 = rng.randrange(c_cnt)
        if not cur_pack[c1]:
            continue
        pos1 = rng.randrange(len(cur_pack[c1]))
        m1 = cur_pack[c1][pos1]
        hm1 = int(h_z[m1])
        c2 = rng.randrange(c_cnt)
        if c1 == c2:
            continue

        moved = False
        old_m1, old_m2 = cyc_masks[c1], cyc_masks[c2]
        if (old_m2 & hm1) == 0:
            # Try moving m1 from c1 -> c2
            cur_pack[c1].pop(pos1)
            cur_pack[c2].append(m1)
            cyc_masks[c1] = old_m1 ^ hm1
            cyc_masks[c2] = old_m2 | hm1
            drop_empty = (len(cur_pack[c1]) == 0)
            eval_pack = [c for c in cur_pack if c] if drop_empty else cur_pack
            bm = _symbol_schedule_metrics_for_pack(eval_pack, h_z, cold_t, m_in, n_tot)
            key = (bm[0], bm[1], bm[2])
            # Greedy or tiny uphill acceptance on exact integer difference (no floats!)
            thresh = 2 if st * 3 < steps else (1 if st * 3 < 2 * steps else 0)
            if key < best_key or bm[0] <= cur_v + thresh:
                cur_v = bm[0]
                if key < best_key:
                    best_key = key
                    best_pack = [list(c) for c in eval_pack]
                if drop_empty:
                    cur_pack = [list(c) for c in eval_pack]
                    cyc_masks = [cyc_masks[i] for i in range(len(cyc_masks)) if i != c1]
                moved = True
            else:
                cur_pack[c2].pop()
                cur_pack[c1].insert(pos1, m1)
                cyc_masks[c1] = old_m1
                cyc_masks[c2] = old_m2
        if not moved and cur_pack[c2]:
            # Try pairwise swap m1 <-> m2
            pos2 = rng.randrange(len(cur_pack[c2]))
            m2 = cur_pack[c2][pos2]
            hm2 = int(h_z[m2])
            rem1 = old_m1 ^ hm1
            rem2 = old_m2 ^ hm2
            if (rem1 & hm2) == 0 and (rem2 & hm1) == 0:
                cur_pack[c1][pos1] = m2
                cur_pack[c2][pos2] = m1
                cyc_masks[c1] = rem1 | hm2
                cyc_masks[c2] = rem2 | hm1
                bm = _symbol_schedule_metrics_for_pack(cur_pack, h_z, cold_t, m_in, n_tot)
                key = (bm[0], bm[1], bm[2])
                thresh = 2 if st * 3 < steps else 0
                if key < best_key or bm[0] <= cur_v + thresh:
                    cur_v = bm[0]
                    if key < best_key:
                        best_key = key
                        best_pack = [list(c) for c in cur_pack]
                else:
                    cur_pack[c1][pos1] = m1
                    cur_pack[c2][pos2] = m2
                    cyc_masks[c1] = old_m1
                    cyc_masks[c2] = old_m2

    opt_pack, vo, to, wo = _optimize_symbol_cycle_order(best_pack, h_z, cold_t, m_in, n_tot)
    if (vo, to, wo) < best_key:
        return opt_pack, vo, to, wo
    return best_pack, best_key[0], best_key[1], best_key[2]


def _extract_cond_vars(expr: str) -> set[str]:
    """Extract variable names (e.g. `sz_0`, `flip_1`) from a boolean XOR condition string."""
    toks: set[str] = set()
    cur: List[str] = []
    for ch in expr:
        if ch.isalnum() or ch == "_":
            cur.append(ch)
        else:
            if cur:
                toks.add("".join(cur))
                cur = []
    if cur:
        toks.add("".join(cur))
    return toks


_COND_RESERVED = frozenset({"0", "1", "and", "or", "not", "xor", "true", "false", "True", "False"})


def _audit_schedule_causality_strict(fac: Dict[str, Any]) -> bool:
    """Strictly verify cycle-by-cycle qubit liveness, classical-bit causality (< t), and endpoint frame refs."""
    sch = fac.get("schedule", {})
    cycles = sch.get("cycles", [])
    out_set = set(sch.get("output_qubits", []))
    alive: set[str] = set()
    bit_cycle: Dict[str, int] = {}

    def _cond_ok(expr: Any, t_cur: int) -> bool:
        if expr is None:
            return True
        for v in _extract_cond_vars(str(expr)):
            if v in _COND_RESERVED or v.isdigit():
                continue
            if v not in bit_cycle or bit_cycle[v] >= t_cur:
                return False
        return True

    for cyc in cycles:
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            qs = op["qubits"] if "qubits" in op else [op["q"]]
            for q in qs:
                if q in alive:
                    return False
                alive.add(q)
        for op in cyc.get("pre_clif", []) or []:
            if op.get("q") not in alive or not _cond_ok(op.get("cond"), tc):
                return False
        new_bits: List[str] = []
        seen_uncond_supp: set[str] = set()
        for op in cyc.get("ppms", []) or []:
            pdict = op.get("pauli", {})
            for q in pdict:
                if q not in alive:
                    return False
            if not _cond_ok(op.get("cond"), tc):
                return False
            if not op.get("cond"):
                for q in pdict:
                    if q in seen_uncond_supp:
                        return False
                    seen_uncond_supp.add(q)
            ob = op.get("out")
            if ob:
                if ob in bit_cycle or ob in new_bits:
                    return False
                new_bits.append(ob)
        for op in cyc.get("post_clif", []) or []:
            if op.get("q") not in alive or not _cond_ok(op.get("cond"), tc):
                return False
        freed: List[str] = []
        for op in cyc.get("meas", []) or []:
            q = op.get("q")
            if q not in alive or q in out_set or not _cond_ok(op.get("cond"), tc):
                return False
            ob = op.get("out")
            if ob:
                if ob in bit_cycle or ob in new_bits:
                    return False
                new_bits.append(ob)
            freed.append(q)
        for b in new_bits:
            bit_cycle[b] = tc
        for q in freed:
            alive.discard(q)

    if alive != out_set:
        return False
    for sc in sch.get("syndrome_checks", []) or []:
        if not _cond_ok(sc.get("expr"), len(cycles) + 2):
            return False
    pframe = sch.get("output_pauli_frame") or {}
    for q_f in pframe.values():
        if isinstance(q_f, dict):
            for pk in ("X", "Z"):
                if not _cond_ok(q_f.get(pk), len(cycles) + 2):
                    return False
    return True


def _compress_css_schedule_retiming(
    factory_json: Dict[str, Any],
    *,
    restarts: int = 32,
    seed: int = 20261212,
) -> Dict[str, Any]:
    """Safely retime movable Z-PPMs & eager-measure/delay-alloc qubits on ANY existing CSS schedule preserving semantics."""
    base = _delay_allocs_in_schedule(factory_json)
    v_best, t_best, w_best = _schedule_volume(base)
    sch = base["schedule"]
    cycles = sch["cycles"]
    t_run = int(sch["T_run"])
    if t_run <= 2:
        return base
    out_set = set(sch.get("output_qubits", []))

    # Gather all qubits and per-cycle events
    all_qs: List[str] = []
    q_alloc_op: Dict[str, Dict[str, Any]] = {}
    q_init_pre: Dict[str, List[Dict[str, Any]]] = {}
    q_meas_op: Dict[str, Dict[str, Any]] = {}
    q_meas_c: Dict[str, int] = {}
    meas_out_to_q: Dict[str, str] = {}
    q_cond_pre: Dict[str, List[Tuple[int, Dict[str, Any], set[str]]]] = {}
    q_post: Dict[str, List[Tuple[int, Dict[str, Any]]]] = {}
    pinned_ppms: List[Tuple[int, Dict[str, Any]]] = []
    movable_ppms: List[Dict[str, Any]] = []
    ppm_c_orig: Dict[str, int] = {}
    q_cond_all_c: Dict[str, List[int]] = {}
    q_non_z_or_post_c: Dict[str, List[int]] = {}
    all_cond_uses: List[Tuple[int, set[str]]] = []

    for ci, cyc in enumerate(cycles):
        tc = int(cyc["t"])
        for op in cyc.get("alloc", []):
            qs = op["qubits"] if "qubits" in op else [op["q"]]
            for q in qs:
                if q not in q_alloc_op:
                    all_qs.append(q)
                    q_alloc_op[q] = op
                    q_init_pre[q] = []
        alloc_qs_here = {q for op in cyc.get("alloc", []) for q in (op["qubits"] if "qubits" in op else [op["q"]])}
        for op in cyc.get("pre_clif", []) or []:
            q = op["q"]
            if op.get("cond"):
                all_cond_uses.append((tc, _extract_cond_vars(str(op["cond"]))))
            if "cond" not in op and q in alloc_qs_here:
                q_init_pre[q].append(op)
            else:
                deps = _extract_cond_vars(op.get("cond", ""))
                q_cond_pre.setdefault(q, []).append((tc, op, deps))
                q_cond_all_c.setdefault(q, []).append(tc)
        for op in cyc.get("ppms", []) or []:
            pdict = op["pauli"]
            if op.get("cond"):
                all_cond_uses.append((tc, _extract_cond_vars(str(op["cond"]))))
            is_z = all(b == "Z" for b in pdict.values()) and not op.get("cond")
            if is_z:
                idx = len(movable_ppms)
                movable_ppms.append({"out": op["out"], "pauli": dict(pdict), "c_orig": tc, "op": op})
                ppm_c_orig[op["out"]] = tc
            else:
                pinned_ppms.append((tc, op))
                for q in pdict:
                    q_non_z_or_post_c.setdefault(q, []).append(tc)
        for op in cyc.get("meas", []) or []:
            q = op["q"]
            q_meas_op[q] = op
            q_meas_c[q] = tc
            if op.get("out"):
                meas_out_to_q[op["out"]] = q
            if op.get("cond"):
                all_cond_uses.append((tc, _extract_cond_vars(str(op["cond"]))))
            if op.get("basis") != "X" or op.get("cond"):
                q_non_z_or_post_c.setdefault(q, []).append(tc)
        for op in cyc.get("post_clif", []) or []:
            q = op["q"]
            if op.get("cond"):
                all_cond_uses.append((tc, _extract_cond_vars(str(op["cond"]))))
            q_post.setdefault(q, []).append((tc, op))
            q_non_z_or_post_c.setdefault(q, []).append(tc)

    if len(movable_ppms) <= 1 or len(q_alloc_op) != len(all_qs):
        return base
    # Bail safely if multi-qubit MAGIC_IN allocs exist in CSS
    if any(len(op.get("qubits", [])) > 1 for op in q_alloc_op.values()):
        return base

    q_idx = {q: i for i, q in enumerate(all_qs)}
    n_q = len(all_qs)
    ppm_masks = [sum((1 << q_idx[q]) for q in p["pauli"] if q in q_idx) for p in movable_ppms]
    # Compute safe [lo_c, hi_c] bounds (1-based) for each Z-PPM so relative order vs ALL pre_clif/post_clif/meas & ALL cond deps is strictly preserved!
    dep_max_use: Dict[str, int] = {}
    meas_q_max_use: Dict[str, int] = {}
    for tc_op, deps in all_cond_uses:
        for d in deps:
            if d in _COND_RESERVED or d.isdigit():
                continue
            if d in ppm_c_orig:
                prev = dep_max_use.get(d, t_run + 1)
                if tc_op < prev:
                    dep_max_use[d] = tc_op
            if d in meas_out_to_q:
                q_src = meas_out_to_q[d]
                prev_q = meas_q_max_use.get(q_src, t_run + 1)
                if tc_op < prev_q:
                    meas_q_max_use[q_src] = tc_op

    # Any cond_pre on `q` stays strictly BEFORE Z-PPMs originally at > tc_op, and strictly AFTER Z-PPMs originally at < tc_op; Z-PPMs at == tc_op stay pinned!
    p_lo = [1] * len(movable_ppms)
    p_hi = [t_run] * len(movable_ppms)
    p_pinned = [False] * len(movable_ppms)
    for m, pinfo in enumerate(movable_ppms):
        tc0 = pinfo["c_orig"]
        out_nm = pinfo["out"]
        if out_nm in dep_max_use:
            p_hi[m] = min(p_hi[m], dep_max_use[out_nm] - 1)
        for q in pinfo["pauli"]:
            if q in meas_q_max_use:
                p_hi[m] = min(p_hi[m], meas_q_max_use[q] - 1)
            for tc_f in q_cond_all_c.get(q, ()):
                if tc0 == tc_f:
                    p_pinned[m] = True
                    p_lo[m] = tc0
                    p_hi[m] = tc0
                elif tc0 < tc_f:
                    p_hi[m] = min(p_hi[m], tc_f - 1)
                else:
                    p_lo[m] = max(p_lo[m], tc_f + 1)
            for tc_n in q_non_z_or_post_c.get(q, ()):
                if tc0 == tc_n:
                    p_pinned[m] = True
                    p_lo[m] = tc0
                    p_hi[m] = tc0
                elif tc0 < tc_n:
                    p_hi[m] = min(p_hi[m], tc_n - 1)
                else:
                    p_lo[m] = max(p_lo[m], tc_n + 1)
        if p_lo[m] > p_hi[m]:
            return base

    cur_c = [p["c_orig"] for p in movable_ppms]
    cyc_masks = [0] * (t_run + 1)
    for tc_p, op in pinned_ppms:
        for q in op["pauli"]:
            if q in q_idx:
                cyc_masks[tc_p] |= 1 << q_idx[q]
    for m, tc_p in enumerate(cur_c):
        if cyc_masks[tc_p] & ppm_masks[m]:
            # Disjointness invariant check failed on original schedule -> abort safely
            return base
        cyc_masks[tc_p] |= ppm_masks[m]

    # Exact volume evaluator from cur_c (`O(M)` bitmask pass + pinned ops + eager meas / delayed alloc)
    # Note: for every qubit q NOT having any non-X meas or post_clif or cond_pre, meas[q] = max(last_ppm(q), 1);
    # with cond_pre, keep original fixed cycle (or move down if all dep Z-PPMs & last Z-PPM moved earlier!).
    pinned_q_first = [t_run + 1] * n_q
    pinned_q_last = [0] * n_q
    for q, i in q_idx.items():
        if q in out_set:
            pinned_q_last[i] = t_run
        for tc_p, _ in q_post.get(q, ()):
            pinned_q_first[i] = min(pinned_q_first[i], tc_p)
            pinned_q_last[i] = max(pinned_q_last[i], tc_p)
        for tc_f, _, _ in q_cond_pre.get(q, ()):
            pinned_q_first[i] = min(pinned_q_first[i], tc_f)
            pinned_q_last[i] = max(pinned_q_last[i], tc_f)
        if q in q_meas_op and (q_meas_op[q].get("basis") != "X" or bool(q_meas_op[q].get("cond"))):
            pinned_q_first[i] = min(pinned_q_first[i], q_meas_c[q])
            pinned_q_last[i] = max(pinned_q_last[i], q_meas_c[q])
    for tc_p, op in pinned_ppms:
        for q in op["pauli"]:
            i = q_idx[q]
            pinned_q_first[i] = min(pinned_q_first[i], tc_p)
            pinned_q_last[i] = max(pinned_q_last[i], tc_p)

    def _eval_c(c_arr: Sequence[int]) -> Tuple[int, int, int, List[int], List[int]]:
        f_q = list(pinned_q_first)
        l_q = list(pinned_q_last)
        for m, tc_m in enumerate(c_arr):
            tmp = ppm_masks[m]
            while tmp:
                lsb = tmp & -tmp
                qi = lsb.bit_length() - 1
                if tc_m < f_q[qi]:
                    f_q[qi] = tc_m
                if tc_m > l_q[qi]:
                    l_q[qi] = tc_m
                tmp ^= lsb
        alloc_t = [1] * n_q
        end_t = [1] * n_q
        active = [0] * (t_run + 1)
        for qi in range(n_q):
            a_t = f_q[qi] if f_q[qi] <= t_run else 1
            e_t = l_q[qi] if l_q[qi] > 0 else a_t
            if e_t < a_t:
                e_t = a_t
            alloc_t[qi] = a_t
            end_t[qi] = e_t
            for t in range(a_t, e_t + 1):
                active[t] += 1
        v_r = sum(active[1:])
        w_p = max(active[1:])
        return v_r, t_run, w_p, alloc_t, end_t

    best_v, best_t, best_w, best_alloc, best_end = _eval_c(cur_c)
    best_key = (best_v, best_t, best_w)
    best_c = list(cur_c)
    cur_v = best_v

    rng = random.Random(seed)
    free_ms = [m for m in range(len(movable_ppms)) if not p_pinned[m] and p_lo[m] < p_hi[m]]
    if not free_ms:
        return base

    steps = max(1200, min(18000, restarts * 250))
    cyc_items: List[List[int]] = [[] for _ in range(t_run + 1)]
    for m, tc_m in enumerate(cur_c):
        cyc_items[tc_m].append(m)

    # Deterministic greedy pass over movable PPMs before simulated annealing
    for _pass in range(2):
        improved_g = False
        for m in sorted(free_ms, key=lambda idx_m: -ppm_masks[idx_m].bit_count()):
            old_tc = cur_c[m]
            pm = ppm_masks[m]
            best_tc = old_tc
            for cand_tc in range(p_lo[m], p_hi[m] + 1):
                if cand_tc == old_tc or (cyc_masks[cand_tc] & pm):
                    continue
                cyc_masks[old_tc] ^= pm
                cyc_masks[cand_tc] |= pm
                cur_c[m] = cand_tc
                vr, tr, wp, alloc_t, end_t = _eval_c(cur_c)
                if (vr, tr, wp) < best_key:
                    best_key = (vr, tr, wp)
                    best_c = list(cur_c)
                    best_alloc = alloc_t
                    best_end = end_t
                    cyc_items[old_tc].remove(m)
                    cyc_items[cand_tc].append(m)
                    old_tc = cand_tc
                    cur_v = vr
                    best_tc = cand_tc
                    improved_g = True
                else:
                    cur_c[m] = old_tc
                    cyc_masks[cand_tc] ^= pm
                    cyc_masks[old_tc] |= pm
        cur_c = list(best_c)
        if not improved_g:
            break

    for st in range(steps):
        m = free_ms[rng.randrange(len(free_ms))]
        old_tc = cur_c[m]
        new_tc = rng.randint(p_lo[m], p_hi[m])
        if new_tc == old_tc:
            continue
        pm = ppm_masks[m]
        moved = False
        if (cyc_masks[new_tc] & pm) == 0:
            cyc_masks[old_tc] ^= pm
            cyc_masks[new_tc] |= pm
            cyc_items[old_tc].remove(m)
            cyc_items[new_tc].append(m)
            cur_c[m] = new_tc
            vr, tr, wp, alloc_t, end_t = _eval_c(cur_c)
            thresh = 2 if st * 3 < steps else (1 if st * 3 < 2 * steps else 0)
            if (vr, tr, wp) < best_key or vr <= cur_v + thresh:
                cur_v = vr
                if (vr, tr, wp) < best_key:
                    best_key = (vr, tr, wp)
                    best_c = list(cur_c)
                    best_alloc = alloc_t
                    best_end = end_t
                moved = True
            else:
                cur_c[m] = old_tc
                cyc_items[new_tc].remove(m)
                cyc_items[old_tc].append(m)
                cyc_masks[new_tc] ^= pm
                cyc_masks[old_tc] |= pm
        if not moved and cyc_items[new_tc]:
            # Try pairwise PPM swap between cycles `old_tc` <-> `new_tc`
            cand_m2s = [m2 for m2 in cyc_items[new_tc] if not p_pinned[m2] and p_lo[m2] <= old_tc <= p_hi[m2]]
            if cand_m2s:
                m2 = cand_m2s[rng.randrange(len(cand_m2s))]
                pm2 = ppm_masks[m2]
                rem_old = cyc_masks[old_tc] ^ pm
                rem_new = cyc_masks[new_tc] ^ pm2
                if (rem_old & pm2) == 0 and (rem_new & pm) == 0:
                    cyc_masks[old_tc] = rem_old | pm2
                    cyc_masks[new_tc] = rem_new | pm
                    idx1 = cyc_items[old_tc].index(m)
                    idx2 = cyc_items[new_tc].index(m2)
                    cyc_items[old_tc][idx1] = m2
                    cyc_items[new_tc][idx2] = m
                    cur_c[m] = new_tc
                    cur_c[m2] = old_tc
                    vr, tr, wp, alloc_t, end_t = _eval_c(cur_c)
                    thresh = 2 if st * 3 < steps else 0
                    if (vr, tr, wp) < best_key or vr <= cur_v + thresh:
                        cur_v = vr
                        if (vr, tr, wp) < best_key:
                            best_key = (vr, tr, wp)
                            best_c = list(cur_c)
                            best_alloc = alloc_t
                            best_end = end_t
                    else:
                        cur_c[m] = old_tc
                        cur_c[m2] = new_tc
                        cyc_items[old_tc][idx1] = m
                        cyc_items[new_tc][idx2] = m2
                        cyc_masks[old_tc] = rem_old | pm
                        cyc_masks[new_tc] = rem_new | pm2

    if best_key >= (v_best, t_best, w_best):
        return base

    # Rebuild exact schedule from best_c, best_alloc, best_end
    new_cycs: Dict[int, Dict[str, Any]] = {
        t: {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "meas": [], "post_clif": []}
        for t in range(1, t_run + 1)
    }
    for qi, q in enumerate(all_qs):
        t0 = best_alloc[qi]
        new_cycs[t0]["alloc"].append(copy.deepcopy(q_alloc_op[q]))
        for pop in q_init_pre[q]:
            new_cycs[t0]["pre_clif"].append(copy.deepcopy(pop))
        for tc_f, fop, _ in q_cond_pre.get(q, ()):
            new_cycs[tc_f]["pre_clif"].append(copy.deepcopy(fop))
        if q in q_meas_op:
            tm = q_meas_c[q] if (q_meas_op[q].get("basis") != "X" or bool(q_meas_op[q].get("cond"))) else best_end[qi]
            new_cycs[tm]["meas"].append(copy.deepcopy(q_meas_op[q]))
        for tc_p, pop in q_post.get(q, ()):
            new_cycs[tc_p]["post_clif"].append(copy.deepcopy(pop))
    for tc_p, op in pinned_ppms:
        new_cycs[tc_p]["ppms"].append(copy.deepcopy(op))
    for m, tc_m in enumerate(best_c):
        new_cycs[tc_m]["ppms"].append(copy.deepcopy(movable_ppms[m]["op"]))

    cycles_out = []
    for t in range(1, t_run + 1):
        cobj: Dict[str, Any] = {"t": t}
        for key in ("alloc", "pre_clif", "ppms", "meas", "post_clif"):
            if new_cycs[t][key]:
                cobj[key] = new_cycs[t][key]
        cycles_out.append(cobj)

    out_fac = copy.deepcopy(base)
    out_fac["schedule"]["cycles"] = cycles_out
    if not _audit_schedule_causality_strict(out_fac):
        return base
    return out_fac


def compress_lppm_schedule(
    factory_json: Dict[str, Any],
    *,
    restarts: int = 32,
    seed: int = 20261212,
) -> Dict[str, Any]:
    """Minimize `V_run` on an existing L-PPM factory while preserving algebraic equivalence."""
    best = _delay_allocs_in_schedule(factory_json)
    v_best, t_best, w_best = _schedule_volume(best)

    em = factory_json.get("error_model", {})
    gm = em.get("generator_matrix", {})
    method = em.get("method", "")

    if method == "symbol_macwilliams":
        try:
            a_rows, b_rows, orig_cold, m_in, m_out, h_z_orig, orig_pack = _extract_symbol_ab_from_schedule(factory_json)
            has_orig_pack = True
        except Exception:
            a_rows, b_rows, orig_cold, m_in, m_out = _extract_symbol_ab_from_generator_matrix(factory_json)
            h_z_orig, orig_pack = [], []
            has_orig_pack = False
        n_in = 3 * m_in
        n_out = 3 * m_out
        n_tot = n_in + n_out
        c = len(a_rows)
        ab_rows = [a_rows[r] | (b_rows[r] << n_in) for r in range(c)]
        h_z_null, _ = _gf2_nullspace(ab_rows, n_tot)
        out_indices = list(range(n_in, n_tot))
        rng = random.Random(seed)

        # Sample valid cold_triples sets (starting with orig_cold)
        cold_pool: List[Tuple[int, ...]] = [orig_cold]
        seen_c = {orig_cold}
        for _ in range(max(16, restarts * 3)):
            ct = _sample_valid_cold_triples(a_rows, m_in, c, rng)
            if ct is not None and ct not in seen_c:
                seen_c.add(ct)
                cold_pool.append(ct)
            if len(cold_pool) >= max(24, min(64, restarts * 2)):
                break

        best_meta: Tuple[List[int], List[List[int]], Tuple[int, ...]] | None = None
        best_score = (v_best, t_best, w_best)

        pack_seeds: List[Tuple[List[int], List[List[int]]]] = []
        if has_orig_pack:
            pack_seeds.append((list(h_z_orig), orig_pack))
            pack_seeds.append((list(h_z_orig), _pack_disjoint_ppms_best_order(h_z_orig, n_tot, out_indices, restarts=max(16, restarts), seed=seed)))

        # Resolvable low-weight ISD H_Z bases
        pack_seeds.extend(
            _find_resolvable_hz_candidates(
                h_z_null,
                n_tot,
                n_isd_trials=max(160, restarts * 8),
                max_wt=8,
                n_restarts=max(8, min(20, restarts)),
                top_k=4,
                seed=seed + 313,
            )
        )

        # Stage 2: Sparse XOR perturbations from h_z_orig + reduced nullspace
        b_trials = max(4, min(12, restarts // 4))
        for b_i in range(b_trials):
            if has_orig_pack and b_i % 3 != 2:
                h_z = list(h_z_orig)
                for _ in range(len(h_z) * 2):
                    r_a = rng.randrange(len(h_z))
                    r_b = rng.randrange(len(h_z))
                    if r_a != r_b:
                        cand_row = h_z[r_a] ^ h_z[r_b]
                        if cand_row.bit_count() <= h_z[r_a].bit_count():
                            h_z[r_a] = cand_row
                h_z = _reduce_basis_weights(h_z, max_passes=6, rng=rng)
            else:
                h_z = _reduce_basis_weights(h_z_null, max_passes=12, rng=rng)
            pack_c = _pack_disjoint_ppms_best_order(h_z, n_tot, out_indices, restarts=max(12, restarts // 2), seed=seed + 19 * b_i)
            pack_seeds.append((h_z, pack_c))

        ranked_starts: List[Tuple[Tuple[int, int, int], List[int], List[List[int]], Tuple[int, ...]]] = []
        for h_z_c, pack_c in pack_seeds:
            if len(pack_c) + 1 > t_best + 1:
                continue
            for ct in cold_pool:
                pack_opt, vc, tc, wc = _optimize_symbol_cycle_order(pack_c, h_z_c, ct, m_in, n_tot)
                sc_c = (vc, tc, wc)
                if sc_c < best_score:
                    best_score = sc_c
                    best_meta = (h_z_c, pack_opt, ct)
                ranked_starts.append((sc_c, h_z_c, pack_opt, ct))

        # Stage 3: Simulated-annealing single-PPM moves & swaps on top seeds!
        ranked_starts.sort(key=lambda item: item[0])
        sa_steps = max(400, min(4000, restarts * 40))
        for _, h_z_s, pack_s, ct_s in ranked_starts[:min(8, max(2, restarts // 8))]:
            sa_pack, vc, tc, wc = _sa_repack_symbol_ppms(pack_s, h_z_s, ct_s, m_in, n_tot, rng, steps=sa_steps)
            if (vc, tc, wc) < best_score:
                best_score = (vc, tc, wc)
                best_meta = (h_z_s, sa_pack, ct_s)

        if best_meta is not None:
            win_hz, win_pack, win_cold = best_meta
            a_strs = ["".join("1" if (r >> j) & 1 else "0" for j in range(n_in)) for r in a_rows]
            b_strs = ["".join("1" if (r >> j) & 1 else "0" for j in range(n_out)) for r in b_rows]
            stype_out = factory_json["outputs"]["states"][0]["state_type"]
            src = factory_json["inputs"][0]["source"]
            cand = compile_symbol_ccz_factory(
                a_strs,
                b_strs,
                win_cold,
                factory_json["id"],
                src,
                restarts=1,
                seed=seed,
                state_type_out=stype_out,
                precomputed_hz_pack=(win_hz, win_pack),
            )
            vc, tc, wc = _schedule_volume(cand)
            if (vc, tc, wc) < (v_best, t_best, w_best):
                best = cand
                v_best, t_best, w_best = vc, tc, wc
        return best

    # Stage A for CSS: Surgical retiming preserving semantics on existing schedule
    retimed = _compress_css_schedule_retiming(best, restarts=restarts, seed=seed)
    vr, tr, wr = _schedule_volume(retimed)
    if (vr, tr, wr) < (v_best, t_best, w_best):
        best = retimed
        v_best, t_best, w_best = vr, tr, wr

    # Stage B for CSS: Test fresh sparse + in-place recompilation (bounded inner restarts & exact error_model preservation)
    css_methods = ("macwilliams_exact", "accepted_tail_upper_bound", "macwilliams_c0_tail_upper_bound", "small_r_upper_bound")
    if method in css_methods and "G1" in gm and "G0" in gm and len(factory_json.get("inputs", [])) == 1:
        g1_strs = gm["G1"]
        g0_strs = gm["G0"]
        if g1_strs and isinstance(g1_strs[0], str):
            n = len(g1_strs[0])
            g1_ints = [sum((1 << j) for j, ch in enumerate(s) if ch == "1") for s in g1_strs]
            g0_ints = [sum((1 << j) for j, ch in enumerate(s) if ch == "1") for s in g0_strs]
            out_types = {st["state_type"] for st in factory_json["outputs"]["states"]}
            if len(out_types) == 1 and len(g0_ints) <= 18:
                stype = next(iter(out_types))
                src = factory_json["inputs"][0]["source"]
                n_stage_b = 1 if n > 120 else min(3, max(1, restarts // 16))
                sb_restarts = min(24, max(8, restarts // 2))
                for r_i in range(n_stage_b):
                    try:
                        cand = compile_css_factory(
                            {"n": n, "g1": g1_ints, "g0": g0_ints, "gamma": [1] * n, "name": factory_json["id"]},
                            factory_json["id"],
                            state_type=stype,
                            source=src,
                            restarts=sb_restarts,
                            seed=seed + r_i,
                            skip_recycle_reorder=False,
                        )
                        if method != "macwilliams_exact":
                            cand_em = dict(cand["error_model"])
                            cand_em["method"] = method
                            for ek in ("max_d", "d_Z", "d_z", "A_d", "a4_nontriv"):
                                if ek in em:
                                    cand_em[ek] = em[ek]
                            cand["error_model"] = cand_em
                        vc, tc, wc = _schedule_volume(cand)
                        if (vc, tc, wc) < (v_best, t_best, w_best):
                            best = cand
                            v_best, t_best, w_best = vc, tc, wc
                    except (ValueError, KeyError):
                        pass
    return best


def _eval_bool_expr(expr: str, vals: Dict[str, int]) -> int:
    """Evaluate Boolean competition expression with `~`, `&`, `|`, `^`, `()`, `'0'`, `'1'`."""
    s = expr.strip()
    idx = 0
    n = len(s)

    def _skip():
        nonlocal idx
        while idx < n and s[idx].isspace():
            idx += 1

    def _parse_xor() -> int:
        nonlocal idx
        val = _parse_or()
        while True:
            _skip()
            if idx < n and s[idx] == "^":
                idx += 1
                val ^= _parse_or()
            else:
                break
        return val

    def _parse_or() -> int:
        nonlocal idx
        val = _parse_and()
        while True:
            _skip()
            if idx < n and s[idx] == "|":
                idx += 1
                val |= _parse_and()
            else:
                break
        return val

    def _parse_and() -> int:
        nonlocal idx
        val = _parse_unary()
        while True:
            _skip()
            if idx < n and s[idx] == "&":
                idx += 1
                val &= _parse_unary()
            else:
                break
        return val

    def _parse_unary() -> int:
        nonlocal idx
        _skip()
        if idx < n and s[idx] == "~":
            idx += 1
            return 1 ^ _parse_unary()
        if idx < n and s[idx] == "(":
            idx += 1
            val = _parse_xor()
            _skip()
            if idx >= n or s[idx] != ")":
                raise ValueError(f"Unmatched '(' in expression {expr!r}")
            idx += 1
            return val
        start = idx
        while idx < n and (s[idx].isalnum() or s[idx] == "_"):
            idx += 1
        tok = s[start:idx]
        if not tok:
            raise ValueError(f"Unexpected token at {idx} in {expr!r}")
        if tok == "0":
            return 0
        if tok == "1":
            return 1
        if tok not in vals:
            raise KeyError(f"Unknown measurement record {tok!r} in {expr!r}")
        return vals[tok] & 1

    res = _parse_xor()
    _skip()
    if idx != n:
        raise ValueError(f"Trailing characters at {idx} in {expr!r}")
    return res


def _apply_1q_q8(state: List[QOmega8], n_q: int, q_bit: int, gate: str) -> List[QOmega8]:
    h = QOmega8.inv_sqrt2()
    w2 = QOmega8.omega(2)
    w6 = QOmega8.omega(6)
    step = 1 << q_bit
    out = list(state)
    for base in range(0, 1 << n_q, 2 * step):
        for off in range(step):
            i0 = base + off
            i1 = i0 + step
            a, b = state[i0], state[i1]
            if gate == "X":
                out[i0], out[i1] = b, a
            elif gate == "Z":
                out[i0], out[i1] = a, -b
            elif gate == "Y":
                out[i0], out[i1] = b * w6, a * w2
            elif gate == "S":
                out[i0], out[i1] = a, b * w2
            elif gate == "Sdg":
                out[i0], out[i1] = a, b * w6
            elif gate == "H":
                out[i0], out[i1] = (a + b) * h, (a - b) * h
            elif gate == "I":
                pass
            else:
                raise ValueError(f"Unsupported L-PPM 1Q gate {gate!r}")
    return out


def statevector_verify_lppm(
    factory_json: Dict[str, Any],
    *,
    max_qubits: int = 10,
    branches: int = 8,
    seed: int = 20261212,
    expected_state_specs: Sequence[Dict[str, Any]] | None = None,
) -> Dict[str, Any]:
    """Disjoint P3 exact Q(omega_8) 2^n statevector simulator verifying small L-PPM factory schedules."""
    sch = factory_json["schedule"]
    out_qs = list(sch["output_qubits"])
    # Collect all qubit allocations across cycles -> assign fixed slots (if n_total_q <= max_qubits)
    all_qs: List[str] = []
    seen_q: set[str] = set()
    for cyc in sch["cycles"]:
        for op in cyc.get("alloc", []):
            qs = op["qubits"] if "qubits" in op else [op["q"]]
            for q in qs:
                if q not in seen_q:
                    seen_q.add(q)
                    all_qs.append(q)
    n_q = len(all_qs)
    if n_q > max_qubits:
        raise ValueError(f"Schedule allocates {n_q} qubits > max_qubits={max_qubits}")
    q_bit = {q: i for i, q in enumerate(all_qs)}

    # Build target statevector from expected_state_specs or outputs
    specs = list(expected_state_specs) if expected_state_specs is not None else [
        {"qubits": st["qubits"], "ideal_state": st.get("ideal_state"), "state_type": st["state_type"]}
        for st in factory_json["outputs"]["states"]
    ]
    n_out = len(out_qs)
    out_pos = {q: i for i, q in enumerate(out_qs)}
    tgt = [QOmega8.from_int(1) for _ in range(1 << n_out)]
    # Scale by 2^{-n_out/2}
    rt2 = QOmega8.inv_sqrt2()
    scale_t = QOmega8.one()
    for _ in range(n_out):
        scale_t = scale_t * rt2
    for st in specs:
        sp = st.get("ideal_state")
        if sp is None:
            st_t = st["state_type"]
            if st_t == "T":
                sp = {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0], "coeff": 1}]}
            elif st_t == "CS":
                sp = {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0, 1], "coeff": 2}]}
            elif st_t == "CCZ":
                sp = {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0, 1, 2], "coeff": 4}]}
            elif st_t == "TOF":
                sp = {"kind": "phase_poly", "denom_power": 3, "terms": [{"qubits": [0, 1, 2], "coeff": 4}], "post_local_cliffords": {"2": ["H"]}}
            else:
                raise ValueError(f"Cannot infer built-in ideal_state for {st_t!r}")
        sc = 1 << (3 - int(sp["denom_power"]))
        sqs = st["qubits"]
        for term in sp.get("terms", []):
            coeff_w8 = (int(term["coeff"]) * sc) & 7
            qidxs = [out_pos[sqs[int(ti)]] for ti in term["qubits"]]
            for basis_idx in range(1 << n_out):
                if all((basis_idx >> qi) & 1 for qi in qidxs):
                    tgt[basis_idx] = tgt[basis_idx] * QOmega8.omega(coeff_w8)
    tgt = [a * scale_t for a in tgt]
    for st in specs:
        sp = st.get("ideal_state") or {}
        sqs = st["qubits"]
        for k_s, gs in (sp.get("post_local_cliffords") or {}).items():
            glist = [gs] if isinstance(gs, str) else list(gs)
            qb = out_pos[sqs[int(k_s)]]
            for g in glist:
                tgt = _apply_1q_q8(tgt, n_out, qb, g)

    rng = random.Random(seed)
    ket_plus = [QOmega8.inv_sqrt2(), QOmega8.inv_sqrt2()]
    ket_t = [QOmega8.inv_sqrt2(), QOmega8.inv_sqrt2() * QOmega8.omega(1)]
    ket_ccz = [QOmega8.from_int(-1 if x == 7 else 1) for x in range(8)]
    s8 = QOmega8.inv_sqrt2() * QOmega8.inv_sqrt2() * QOmega8.inv_sqrt2()
    ket_ccz = [a * s8 for a in ket_ccz]

    max_accept_err = Fraction(0, 1)
    for br in range(branches):
        # Track active qubits & joint state on all `n_q` slots (unallocated initialized to |0>)
        state = [QOmega8.zero() for _ in range(1 << n_q)]
        state[0] = QOmega8.one()
        rec_vals: Dict[str, int] = {}

        for cyc in sch["cycles"]:
            # 1. alloc (inject |+>, |T>, or |CCZ> onto zeroed fresh slots via tensor replacement)
            for op in cyc.get("alloc", []):
                kind = op["op"]
                qs = op["qubits"] if "qubits" in op else [op["q"]]
                bits = [q_bit[q] for q in qs]
                if kind == "INIT":
                    st_name = op.get("basis", op.get("state", "0"))
                    if st_name == "+":
                        local_sv = ket_plus
                    elif st_name == "0":
                        local_sv = [QOmega8.one(), QOmega8.zero()]
                    else:
                        raise ValueError(f"Unsupported INIT state {st_name!r}")
                elif kind in ("RAW_T", "MAGIC_IN") and len(bits) == 1:
                    local_sv = ket_t
                elif kind == "MAGIC_IN" and len(bits) == 3:
                    local_sv = ket_ccz
                else:
                    raise ValueError(f"Unsupported alloc {op}")

                mask_clear = 0
                for b in bits:
                    mask_clear |= 1 << b
                new_st = [QOmega8.zero() for _ in range(1 << n_q)]
                for idx in range(1 << n_q):
                    if idx & mask_clear:
                        continue
                    amp = state[idx]
                    if amp.is_zero():
                        continue
                    for loc_idx, loc_amp in enumerate(local_sv):
                        target_idx = idx
                        for k_i, b in enumerate(bits):
                            if (loc_idx >> k_i) & 1:
                                target_idx |= 1 << b
                        new_st[target_idx] = amp * loc_amp
                state = new_st

            # 2. pre_clif
            for op in cyc.get("pre_clif", []):
                if "cond" in op and not _eval_bool_expr(op["cond"], rec_vals):
                    continue
                state = _apply_1q_q8(state, n_q, q_bit[op["q"]], op["gate"])

            # 3. ppms (disjoint)
            for op in cyc.get("ppms", []):
                if "cond" in op and not _eval_bool_expr(op["cond"], rec_vals):
                    rec_vals[op["out"]] = 0
                    continue
                pauli = op["pauli"]
                # Map basis state idx -> P|idx> = ph * |idx ^ xmask>
                xmask = 0
                zmask = 0
                ymask = 0
                for q, ax in pauli.items():
                    b = 1 << q_bit[q]
                    if ax == "X":
                        xmask |= b
                    elif ax == "Z":
                        zmask |= b
                    elif ax == "Y":
                        ymask |= b
                        xmask |= b
                        zmask |= b
                    else:
                        raise ValueError(f"Bad Pauli axis {ax!r}")
                # Compute (I + P) and (I - P) projectors normalized
                y_cnt = ymask.bit_count()
                i_pw = QOmega8.omega((2 * y_cnt) & 7)
                st_p0 = [QOmega8.zero() for _ in range(1 << n_q)]
                st_p1 = [QOmega8.zero() for _ in range(1 << n_q)]
                half = Fraction(1, 2)
                for idx in range(1 << n_q):
                    amp = state[idx]
                    if amp.is_zero():
                        continue
                    sgn = -1 if ((idx & zmask).bit_count() & 1) else 1
                    # Y|0> = i|1>, Y|1> = -i|0>: bit of x & z = idx & zmask captures Z and (-i vs +i) cleanly!
                    p_amp = (amp * i_pw) if sgn == 1 else -(amp * i_pw)
                    tgt_idx = idx ^ xmask
                    st_p0[idx] = st_p0[idx] + amp.scale_frac(half)
                    st_p0[tgt_idx] = st_p0[tgt_idx] + p_amp.scale_frac(half)
                    st_p1[idx] = st_p1[idx] + amp.scale_frac(half)
                    st_p1[tgt_idx] = st_p1[tgt_idx] - p_amp.scale_frac(half)
                p0_norm = sum(a.norm_sq() for a in st_p0)
                p1_norm = sum(a.norm_sq() for a in st_p1)
                if p0_norm + p1_norm != Fraction(1, 1):
                    raise AssertionError(f"PPM non-unitary probs {p0_norm} + {p1_norm}")
                choose1 = False
                if p0_norm == 0:
                    choose1 = True
                elif p1_norm == 0:
                    choose1 = False
                else:
                    # Pick deterministic or pseudo-random outcome with non-zero prob
                    choose1 = (rng.randrange(1 << 20) * (p0_norm + p1_norm).denominator) >= int(p0_norm * (1 << 20))
                if choose1:
                    rec_vals[op["out"]] = 1
                    rn = p1_norm
                    rt_norm = QOmega8.inv_sqrt2()  # note for stabilizer outcomes p=1/2 -> factor sqrt(2)!
                    # Generic pure-QOmega8 scaling when rn == 1/2 or 1: scale probabilities safely in Fraction?
                    # Even cleaner: keep unnormalized vector until end? Wait: QOmega8 supports scaling ONLY when sqrt(rn) in Q(omega_8),
                    # or simpler: multiply by sqrt(2) iff rn == 1/2! Check non-1/2 probs:
                    if rn == Fraction(1, 2):
                        mult = QOmega8.omega(1) - QOmega8.omega(3)  # sqrt(2)
                        state = [a * mult for a in st_p1]
                    elif rn == Fraction(1, 1):
                        state = st_p1
                    else:
                        raise AssertionError(f"Non-Clifford stabilizer branch prob {rn} in L-PPM")
                else:
                    rec_vals[op["out"]] = 0
                    if p0_norm == Fraction(1, 2):
                        mult = QOmega8.omega(1) - QOmega8.omega(3)
                        state = [a * mult for a in st_p0]
                    elif p0_norm == Fraction(1, 1):
                        state = st_p0
                    else:
                        raise AssertionError(f"Non-Clifford stabilizer branch prob {p0_norm} in L-PPM")

            # 4. meas (MEAS_1Q)
            for op in cyc.get("meas", []):
                basis = op["basis"]
                q = op["q"]
                qb = q_bit[q]
                if basis == "X":
                    state = _apply_1q_q8(state, n_q, qb, "H")
                elif basis == "Y":
                    state = _apply_1q_q8(state, n_q, qb, "Sdg")
                    state = _apply_1q_q8(state, n_q, qb, "H")
                elif basis != "Z":
                    raise ValueError(f"Unsupported MEAS_1Q basis {basis!r}")
                bit_m = 1 << qb
                st0 = [a if not (idx & bit_m) else QOmega8.zero() for idx, a in enumerate(state)]
                st1 = [a if (idx & bit_m) else QOmega8.zero() for idx, a in enumerate(state)]
                p0 = sum(a.norm_sq() for a in st0)
                p1 = sum(a.norm_sq() for a in st1)
                if p0 == 0:
                    choose1 = True
                elif p1 == 0:
                    choose1 = False
                else:
                    choose1 = bool(rng.getrandbits(1))
                chosen = st1 if choose1 else st0
                rec_vals[op["out"]] = 1 if choose1 else 0
                pr = p1 if choose1 else p0
                if pr == Fraction(1, 2):
                    mult = QOmega8.omega(1) - QOmega8.omega(3)
                    state = [a * mult for a in chosen]
                elif pr == Fraction(1, 1):
                    state = chosen
                else:
                    # Wait: non-1/2 measurement probability can happen in projective postselection (e.g. Steane-14!),
                    # renormalize squared norm? Check `pr`! Notice exact fidelity `|<tgt|psi>|^2 / (<psi|psi><tgt|tgt>)` avoids sqrt(pr)!
                    state = chosen
                if choose1:
                    # Shift bit back to 0 so unmeasured/re-zeroed invariant stays tidy
                    flipped = [QOmega8.zero() for _ in range(1 << n_q)]
                    for idx, amp in enumerate(state):
                        if not amp.is_zero():
                            flipped[idx ^ bit_m] = amp
                    state = flipped

            # 5. post_clif
            for op in cyc.get("post_clif", []):
                if "cond" in op and not _eval_bool_expr(op["cond"], rec_vals):
                    continue
                state = _apply_1q_q8(state, n_q, q_bit[op["q"]], op["gate"])

        # Apply output Pauli frame corrections
        for oq in out_qs:
            fr = sch["output_pauli_frame"][oq]
            if _eval_bool_expr(fr["X"], rec_vals):
                state = _apply_1q_q8(state, n_q, q_bit[oq], "X")
            if _eval_bool_expr(fr["Z"], rec_vals):
                state = _apply_1q_q8(state, n_q, q_bit[oq], "Z")

        # Check all syndrome checks vanish noiselessly
        for sc in sch.get("syndrome_checks", []):
            sv = _eval_bool_expr(sc["expr"], rec_vals)
            if sv != 0:
                raise AssertionError(f"Noiseless branch {br} triggered syndrome check {sc['name']} ({sc['expr']}=1)")

        # Extract reduced output state on `out_qs` (remaining qubits must be |0>!)
        out_vec = [QOmega8.zero() for _ in range(1 << n_out)]
        out_mask_all = sum((1 << q_bit[q]) for q in out_qs)
        for idx, amp in enumerate(state):
            if amp.is_zero():
                continue
            if idx & (~out_mask_all):
                raise AssertionError(f"Unclean residual state outside output_qubits at idx={idx}")
            o_idx = 0
            for oi, oq in enumerate(out_qs):
                if (idx >> q_bit[oq]) & 1:
                    o_idx |= 1 << oi
            out_vec[o_idx] = amp

        nrm_out = sum(a.norm_sq() for a in out_vec)
        ov = QOmega8.zero()
        for a, b in zip(tgt, out_vec):
            ov = ov + (a.conj() * b)
        fid = frac_div(ov.norm_sq(), nrm_out) if nrm_out > 0 else Fraction(0, 1)
        err = Fraction(1, 1) - fid
        if err > max_accept_err:
            max_accept_err = err
        if err != 0:
            raise AssertionError(f"P3 statevector infidelity {err} on branch {br} for {factory_json['id']}")

    v_run, t_run, w_peak = _schedule_volume(factory_json)
    return {
        "factory_id": factory_json["id"],
        "verified_statevector_exact": True,
        "branches_checked": branches,
        "max_infidelity": "0",
        "V_run": v_run,
        "T_run": t_run,
        "W_peak": w_peak,
    }
