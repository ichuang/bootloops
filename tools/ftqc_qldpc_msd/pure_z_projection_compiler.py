"""Zero-float Pure Z-Projection Direct-Readout L-PPM Compiler (S5).

Compiles arbitrary CZ-free CSS / triorthogonal `(G1, G0)` factories (including
`RM(2,9)` r=46, `RM(2,8)` r=37 with non-uniform w_j in {1,3,5,7}, and cyclic
codes) using pure-Z PPMs for H = ker([G1|I ; G0|0]), right inverse R (H R = I),
same-cycle `post_clif` X/S^w fixups (`t_free == last_ppm`), lazy RAW_T entry,
and 3-flat coset-partition basis selection.

Pure Python stdlib; zero IEEE-754 float literals or `ast.Div` (`/`).
"""
from __future__ import annotations

from itertools import combinations, product
import random
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from ftqc_lppm_factories.compiler import _compress_css_schedule_retiming, _schedule_volume
from ftqc_qldpc_msd.rm2_exterior_packer import TargetSpec, make_ideal_state_json
from ftqc_qldpc_msd.sparse_lppm_compiler import (
    gf2_invert_submatrix,
    gf2_nullspace,
    gf2_rank,
    gf2_rref_rows,
    popcount,
    solve_cz_free_powers,
    xor_expr,
)
from ftqc_qldpc_msd.sym_cert_builder import build_rm2_symmetry_cert, rm2_canonical_rows


def _is_rm2_check_code(g0: Sequence[int], n: int) -> Optional[int]:
    """Return `m` if span(g0) == RM(2, m) in standard 0..2^m-1 coords, else None."""
    if n < 8 or (n & (n - 1)) != 0:
        return None
    m = n.bit_length() - 1
    if not 3 <= m <= 11:
        return None
    canon = rm2_canonical_rows(m)
    b0 = gf2_rref_rows(g0)
    if len(b0) == len(canon) and gf2_rank(b0 + canon) == len(canon):
        return m
    return None


def _enumerate_rm2_3flats_by_syndrome(
    g1: Sequence[int], m: int
) -> Tuple[List[Tuple[int, int]], Dict[int, List[Tuple[int, int]]]]:
    """Enumerate all 3-spaces U <= F_2^m through 0 grouped by G1 syndrome.

    Returns `(harmless_coset_blocks, by_syndrome)` where each entry is `(base_vec, syndrome)`
    and for each 3-space U we store `(U_pts_tuple, base_vec)`.
    """
    n = 1 << m
    k = len(g1)
    cols = [sum(((row >> x) & 1) << i for i, row in enumerate(g1)) for x in range(n)]
    harmless: List[Tuple[int, int]] = []
    by_syn: Dict[int, List[Tuple[int, Tuple[int, ...]]]] = {}
    for pivots in combinations(range(m), 3):
        choices = [
            [v for v in range(1 << p, n, 2 << p) if all(q == p or not (v & (1 << q)) for q in pivots)]
            for p in pivots
        ]
        for u, v, w in product(*choices):
            pts = (0, u, v, u ^ v, w, u ^ w, v ^ w, u ^ v ^ w)
            syn = (
                cols[0] ^ cols[u] ^ cols[v] ^ cols[u ^ v]
                ^ cols[w] ^ cols[u ^ w] ^ cols[v ^ w] ^ cols[u ^ v ^ w]
            )
            vec0 = 0
            for pt in pts:
                vec0 |= 1 << pt
            if syn == 0:
                harmless.append((vec0, pivots[0] | (pivots[1] << 4) | (pivots[2] << 8)))
            else:
                lst = by_syn.get(syn)
                if lst is None:
                    by_syn[syn] = [(vec0, pts)]
                elif len(lst) < 4:
                    lst.append((vec0, pts))
    return harmless, by_syn


def _all_coset_translates(vec0: int, m: int, limit: int = 64) -> List[int]:
    """Generate all disjoint translates of 3-space indicator `vec0` under F_2^m XOR shifts."""
    n = 1 << m
    # Compute orthogonal/complement shifts via greedy disjointness: 2^(m-3) translates exist
    translates = [vec0]
    used = vec0
    # Find points not yet covered; for a 3-space U through 0, shifting by any x not in U gives a disjoint coset!
    pts0 = [j for j in range(n) if (vec0 >> j) & 1]
    for c in range(1, n):
        if (used >> c) & 1:
            continue
        t_vec = 0
        for p in pts0:
            t_vec |= 1 << (p ^ c)
        translates.append(t_vec)
        used |= t_vec
        if len(translates) >= limit:
            break
    return translates


def _build_rm_pure_z_basis(
    g1: Sequence[int],
    g0: Sequence[int],
    m: int,
    rng: random.Random,
    *,
    precomputed_flats: Optional[Tuple[List[Tuple[int, int]], Dict[int, List[Tuple[int, Tuple[int, ...]]]]]] = None,
) -> Tuple[List[int], List[List[int]]]:
    """Construct sparse pure-Z basis H of ker([G1|I ; G0|0]) and preferred disjoint coset groups.

    Returns `(h_rows, coset_groups)` over `n + k` bits, where `len(h_rows) == n - r`.
    """
    n = 1 << m
    k = len(g1)
    r = len(gf2_rref_rows(g0))
    n_tot = n + k
    c_perp_dim = n - r - k

    if precomputed_flats is None:
        harmless, by_syn = _enumerate_rm2_3flats_by_syndrome(g1, m)
    else:
        harmless_orig, by_syn = precomputed_flats
        harmless = list(harmless_orig)
    rng.shuffle(harmless)

    # 1. Greedily add full coset blocks (disjoint weight-8 checks!) to build C^perp up to rank(H_8 cap C^perp)
    pivs: Dict[int, int] = {}
    c_perp_rows: List[int] = []
    coset_groups: List[List[int]] = []

    def try_add_cperp(vec: int) -> bool:
        cur = vec
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                cur ^= pivs[lsb]
            else:
                pivs[lsb] = cur
                c_perp_rows.append(vec)
                return True
        return False

    for vec0, _ in harmless:
        if len(c_perp_rows) >= c_perp_dim:
            break
        block = _all_coset_translates(vec0, m, limit=(n >> 3))
        added_block: List[int] = []
        for tv in block:
            if try_add_cperp(tv):
                added_block.append(tv)
                if len(c_perp_rows) >= c_perp_dim:
                    break
        if added_block:
            coset_groups.append(added_block)

    # 2. If rank(H_8 cap C^perp) < c_perp_dim, complete with weight-12/14/16 pairs U1 ^ U2 of matching syndrome!
    if len(c_perp_rows) < c_perp_dim:
        syn_keys = [sk for sk, lst in by_syn.items() if len(lst) >= 2]
        rng.shuffle(syn_keys)
        pair_cands: List[Tuple[int, int]] = []
        for sk in syn_keys:
            lst = by_syn[sk]
            n_l = min(len(lst), 20)
            for idx_a in range(n_l):
                va, _ = lst[idx_a]
                for idx_b in range(idx_a + 1, min(idx_a + 8, n_l)):
                    vb, _ = lst[idx_b]
                    dv = va ^ vb
                    wt = popcount(dv)
                    if 8 <= wt <= 16:
                        pair_cands.append((wt, dv))
            if len(pair_cands) >= 2000:
                break
        pair_cands.sort(key=lambda x: x[0])
        for _, dv0 in pair_cands[:400]:
            if len(c_perp_rows) >= c_perp_dim:
                break
            # Try disjoint translates of dv0 as well!
            pts_dv = [j for j in range(n) if (dv0 >> j) & 1]
            blk_pair: List[int] = []
            used_p = 0
            for c in range(n):
                if (used_p >> c) & 1:
                    continue
                tv = 0
                for p in pts_dv:
                    tv |= 1 << (p ^ c)
                if (tv & used_p) == 0 and try_add_cperp(tv):
                    blk_pair.append(tv)
                    used_p |= tv
                    if len(c_perp_rows) >= c_perp_dim:
                        break
            if blk_pair:
                coset_groups.append(blk_pair)

    # 3. Fallback RREF completion if any rank still missing (with greedy pairwise weight reduction)
    if len(c_perp_rows) < c_perp_dim:
        full_cperp = gf2_nullspace(list(g0) + list(g1), n)
        for v in sorted(full_cperp, key=popcount):
            if try_add_cperp(v):
                coset_groups.append([v])
                if len(c_perp_rows) >= c_perp_dim:
                    break

    # 4. Readout rows: for each output i, prefer a weight-8 3-flat with syn == (1 << i), else min-wt nullspace row
    g_ext = [g1[i] | (1 << (n + i)) for i in range(k)] + list(g0)
    readout_rows: List[int] = []
    # Fallback nullspace for readout masks
    h_full_ns = gf2_nullspace(g_ext, n_tot)
    readout_fallback: Dict[int, int] = {}
    for row in sorted(h_full_ns, key=popcount):
        hi = row >> n
        if popcount(hi) == 1:
            oi = hi.bit_length() - 1
            if oi not in readout_fallback:
                readout_fallback[oi] = row

    for i in range(k):
        bit_i = 1 << i
        cands_i = by_syn.get(bit_i, [])
        if cands_i:
            vec0, _ = cands_i[rng.randrange(len(cands_i))]
            # Pick a random translate of vec0 (all 2^(m-3) translates are weight-8 readouts for i!)
            translates = _all_coset_translates(vec0, m, limit=(n >> 3))
            chosen = translates[rng.randrange(len(translates))] | (1 << (n + i))
            readout_rows.append(chosen)
        elif i in readout_fallback:
            readout_rows.append(readout_fallback[i])
        else:
            # Solve directly for a single readout mask with bit (n+i) == 1
            # Every row of h_full_ns orthogonal to C_0 and matching e_i exists since [G1; G0] has full rank
            piv_h: Dict[int, int] = {}
            for row in h_full_ns:
                cur = row
                while cur:
                    msb = cur.bit_length() - 1
                    if msb in piv_h:
                        cur ^= piv_h[msb]
                    else:
                        piv_h[msb] = cur
                        break
            target_row = piv_h.get(n + i)
            if target_row is None:
                raise ValueError(f"Could not find readout mask for output {i}")
            # Reduce target_row modulo c_perp_rows to lower input weight
            for cp in c_perp_rows:
                if popcount(target_row ^ cp) < popcount(target_row):
                    target_row ^= cp
            readout_rows.append(target_row)

    h_rows = c_perp_rows + readout_rows
    if len(h_rows) != n - r or gf2_rank(h_rows) != n - r:
        raise ValueError("Pure-Z basis H failed rank check")
    return h_rows, coset_groups + [[r_row] for r_row in readout_rows]


def _reduce_hz_rows(rows: List[int], rng: random.Random, passes: int = 4) -> List[int]:
    """Lightweight pairwise XOR weight reduction preserving span."""
    out = list(rows)
    m = len(out)
    for _ in range(passes):
        order = list(range(m))
        rng.shuffle(order)
        improved = False
        for i in order:
            wi = popcount(out[i])
            if wi <= 8:
                continue
            for j in range(m):
                if i == j:
                    continue
                cand = out[i] ^ out[j]
                wc = popcount(cand)
                if wc < wi:
                    out[i] = cand
                    wi = wc
                    improved = True
        if not improved:
            break
    return out


def _pack_pure_z_cycles(
    h_rows: Sequence[int],
    coset_groups: Sequence[Sequence[int]],
    n: int,
    k: int,
    rng: random.Random,
    *,
    separate_readout_tail: bool = True,
) -> List[List[int]]:
    """Pack pure-Z PPM rows into disjoint parallel cycles, favoring coset blocks & late readouts."""
    row_to_idx = {r: i for i, r in enumerate(h_rows)}
    c_perp_cnt = len(h_rows) - k
    pure_cycles: List[List[int]] = []
    # First pack pure checks from coset blocks when disjoint, then greedy fill remaining pure checks
    placed = [False] * len(h_rows)
    for grp in coset_groups:
        idxs = [row_to_idx[r] for r in grp if r in row_to_idx and row_to_idx[r] < c_perp_cnt and not placed[row_to_idx[r]]]
        if len(idxs) < 2:
            continue
        # Try to merge into an existing cycle or open a new cycle
        rem = []
        cur_cyc: List[int] = []
        used = 0
        for idx in idxs:
            mask = h_rows[idx]
            if (used & mask) == 0:
                cur_cyc.append(idx)
                used |= mask
                placed[idx] = True
            else:
                rem.append(idx)
        if cur_cyc:
            pure_cycles.append(cur_cyc)

    rem_pure = [i for i in range(c_perp_cnt) if not placed[i]]
    rem_pure.sort(key=lambda i: (popcount(h_rows[i]), rng.random()))
    cyc_used = [sum(h_rows[i] for i in cyc) for cyc in pure_cycles]
    for idx in rem_pure:
        mask = h_rows[idx]
        best_c = None
        for ci, u in enumerate(cyc_used):
            if (u & mask) == 0:
                best_c = ci
                break
        if best_c is not None:
            pure_cycles[best_c].append(idx)
            cyc_used[best_c] |= mask
        else:
            pure_cycles.append([idx])
            cyc_used.append(mask)

    # Sort pure cycles by decreasing size/density in the middle so inputs enter staggered and leave fast
    pure_cycles.sort(key=lambda cyc: (-len(cyc), sum(popcount(h_rows[i]) for i in cyc)))

    # Readout PPMs (indices c_perp_cnt .. len(h_rows)-1): pack greedily at end (or into pure cycles if non-overlapping)
    readout_idxs = list(range(c_perp_cnt, len(h_rows)))
    readout_idxs.sort(key=lambda i: (popcount(h_rows[i]), rng.random()))
    readout_cycles: List[List[int]] = []
    r_used: List[int] = []
    for idx in readout_idxs:
        mask = h_rows[idx]
        placed_r = False
        if not separate_readout_tail:
            # Allow readout in later pure cycles if disjoint
            for ci in range(len(pure_cycles) - 1, max(-1, len(pure_cycles) - 3), -1):
                if (cyc_used[ci] & mask) == 0:
                    pure_cycles[ci].append(idx)
                    cyc_used[ci] |= mask
                    placed_r = True
                    break
        if not placed_r:
            for ri, u in enumerate(r_used):
                if (u & mask) == 0:
                    readout_cycles[ri].append(idx)
                    r_used[ri] |= mask
                    placed_r = True
                    break
            if not placed_r:
                readout_cycles.append([idx])
                r_used.append(mask)
    return pure_cycles + readout_cycles


def _fast_pack_score(
    h_rows: Sequence[int],
    pack: Sequence[Sequence[int]],
    n: int,
    k: int,
) -> Optional[Tuple[Tuple[int, int], List[int]]]:
    """Evaluate exact `(V_run, T_run)` for a candidate Pure-Z cycle packing."""
    c_exprs = _solve_right_inverse_for_pack(h_rows, pack, n, k)
    if c_exprs is None:
        return None
    m = len(h_rows)
    n_tot = n + k
    first_ppm = [0] * n_tot
    last_ppm = [0] * n_tot
    ppm_cyc = [0] * m
    for tc, cyc in enumerate(pack, 1):
        for r_idx in cyc:
            ppm_cyc[r_idx] = tc
            cur = h_rows[r_idx]
            while cur:
                lsb = (cur & -cur).bit_length() - 1
                if first_ppm[lsb] == 0:
                    first_ppm[lsb] = tc
                last_ppm[lsb] = tc
                cur ^= 1 << lsb
    for q in range(n_tot):
        if first_ppm[q] == 0:
            first_ppm[q] = 1
            last_ppm[q] = 1
    fix_max = 0
    in_v = 0
    for q in range(n):
        dep_mask = c_exprs[q]
        if dep_mask:
            max_dep = 0
            cur_d = dep_mask
            while cur_d:
                sb = cur_d & -cur_d
                s = sb.bit_length() - 1
                if ppm_cyc[s] > max_dep:
                    max_dep = ppm_cyc[s]
                cur_d ^= sb
            tf = last_ppm[q] if max_dep < last_ppm[q] else (max_dep + 1)
        else:
            tf = last_ppm[q]
        if tf > fix_max:
            fix_max = tf
        in_v += tf - first_ppm[q] + 1
    t_run = fix_max if fix_max > len(pack) else len(pack)
    out_v = sum(t_run - first_ppm[n + i] + 1 for i in range(k))
    return (in_v + out_v, t_run), c_exprs


def _is_translation_invariant_span(rows: Sequence[int], m: int) -> bool:
    """Return True iff span(rows) is invariant under unit translations e_0..e_{m-1}."""
    n = 1 << m
    basis = gf2_rref_rows(rows)
    rk = len(basis)
    for i in range(m):
        mask = sum(1 << x for x in range(n) if (x >> i) & 1)
        step = 1 << i
        images = [((row & mask) >> step) | ((row & ~mask) << step) for row in basis]
        if gf2_rank(basis + images) != rk:
            return False
    return True


def _bsp_split_flats(
    pts: List[int],
    target_size: int,
    n: int,
    rng: random.Random,
) -> List[List[int]]:
    """Independently partition an affine flat into `target_size`-point flats via random hyperplanes."""
    if len(pts) <= target_size:
        return [pts]
    p0 = pts[0]
    while True:
        h = rng.randrange(1, n)
        b0: List[int] = []
        b1: List[int] = []
        for p in pts:
            if popcount((p ^ p0) & h) & 1:
                b1.append(p)
            else:
                b0.append(p)
        if b0 and b1:
            return _bsp_split_flats(b0, target_size, n, rng) + _bsp_split_flats(b1, target_size, n, rng)


def _build_and_pack_rm_pure_z(
    g1: Sequence[int],
    g0: Sequence[int],
    m: int,
    rng: random.Random,
    *,
    precomputed_flats: Tuple[List[Tuple[int, int]], Dict[int, List[Tuple[int, Tuple[int, ...]]]]],
) -> Tuple[List[int], List[List[int]], List[int]]:
    """Online rank-growing cycle-by-cycle Pure-Z basis & hourglass packer for RM(2, m)."""
    n = 1 << m
    k = len(g1)
    r = len(gf2_rref_rows(g0))
    n_tot = n + k
    c_perp_dim = n - r - k
    if m < 5 or not _is_translation_invariant_span(list(g0) + list(g1), m):
        h_rows, grps = _build_rm_pure_z_basis(g1, g0, m, rng, precomputed_flats=precomputed_flats)
        pack = _pack_pure_z_cycles(h_rows, grps, n, k, rng, separate_readout_tail=True)
        c_exprs = _solve_right_inverse_for_pack(h_rows, pack, n, k)
        if c_exprs is None:
            raise ValueError("Right inverse solve failed on fallback basis")
        return h_rows, pack, c_exprs

    harmless_orig, by_syn = precomputed_flats
    harmless = list(harmless_orig)
    rng.shuffle(harmless)

    pivs: Dict[int, int] = {}
    c_perp_rows: List[int] = []

    def can_add_cperp(vec: int) -> bool:
        cur = vec
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                cur ^= pivs[lsb]
            else:
                return True
        return False

    def add_cperp(vec: int) -> bool:
        cur = vec
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                cur ^= pivs[lsb]
            else:
                pivs[lsb] = cur
                c_perp_rows.append(vec)
                return True
        return False

    # Phase A: Saturate ONE weight-8 cycle at a time up to max_w8_per_cyc (~6 cycles for m=9)
    hl_vecs = [v0 for v0, _ in harmless]
    hl_pts_map: Dict[int, List[int]] = {v0: [j for j in range(n) if (v0 >> j) & 1] for v0 in hl_vecs}
    hl_blocks = [_all_coset_translates(v0, m, limit=(n >> 3)) for v0 in hl_vecs]
    w8_cycles: List[List[Any]] = []  # [used_mask, row_indices]
    max_w8_per_cyc = n >> 3
    active_hl = list(range(len(hl_vecs)))

    while len(c_perp_rows) < c_perp_dim and active_hl:
        active_hl = [bi for bi in active_hl if any(can_add_cperp(tv) for tv in hl_blocks[bi])]
        if not active_hl:
            break

        best_bi = active_hl[0]
        best_gain = 0
        sample_idxs = active_hl if len(active_hl) <= 24 else [active_hl[rng.randrange(len(active_hl))] for _ in range(24)]
        for bi in sample_idxs:
            tmp_p = dict(pivs)
            gain = 0
            for tv in hl_blocks[bi]:
                cur = tv
                while cur:
                    lsb = (cur & -cur).bit_length() - 1
                    if lsb in tmp_p:
                        cur ^= tmp_p[lsb]
                    else:
                        tmp_p[lsb] = cur
                        gain += 1
                        break
            if gain > best_gain:
                best_gain = gain
                best_bi = bi
            if gain >= max_w8_per_cyc - 2:
                break

        cur_used = 0
        cur_cyc: List[int] = []
        for tv in hl_blocks[best_bi]:
            if (tv & cur_used) == 0 and add_cperp(tv):
                cur_used |= tv
                cur_cyc.append(len(c_perp_rows) - 1)
                if len(c_perp_rows) >= c_perp_dim:
                    break

        empty = [j for j in range(n) if not ((cur_used >> j) & 1)]
        if len(empty) >= 8 and len(c_perp_rows) < c_perp_dim and len(cur_cyc) < max_w8_per_cyc:
            scan_order = list(active_hl)
            rng.shuffle(scan_order)
            misses = 0
            for bi in scan_order:
                if len(empty) < 8 or len(c_perp_rows) >= c_perp_dim or len(cur_cyc) >= max_w8_per_cyc:
                    break
                if not any(can_add_cperp(tv) for tv in hl_blocks[bi]):
                    continue
                pts = hl_pts_map[hl_vecs[bi]]
                p0 = pts[0]
                added_here = False
                for e in list(empty):
                    if (cur_used >> e) & 1:
                        continue
                    sh = p0 ^ e
                    ok_s = True
                    for p in pts[1:]:
                        if (cur_used >> (p ^ sh)) & 1:
                            ok_s = False
                            break
                    if ok_s:
                        tv2 = 0
                        for p in pts:
                            tv2 |= 1 << (p ^ sh)
                        if add_cperp(tv2):
                            cur_used |= tv2
                            cur_cyc.append(len(c_perp_rows) - 1)
                            empty = [j for j in empty if not ((tv2 >> j) & 1)]
                            added_here = True
                            if len(empty) < 8 or len(c_perp_rows) >= c_perp_dim or len(cur_cyc) >= max_w8_per_cyc:
                                break
                if added_here:
                    misses = 0
                else:
                    misses += 1
                    if len(cur_cyc) >= (max_w8_per_cyc - 2) and misses >= 40:
                        break
        if cur_cyc:
            w8_cycles.append([cur_used, cur_cyc])

    # Phase B: Weight-16 4-flats via Independent 5-flat BSP Tree (best of 10 trees per cycle)
    w16_cycles: List[List[Any]] = []
    all_pts = list(range(n))
    for _cyc_i in range(8):
        if len(c_perp_rows) >= c_perp_dim:
            break
        best_vecs: List[int] = []
        p32 = [popcount(x) & 1 for x in range(32)]
        for _tree in range(16):
            flats5 = _bsp_split_flats(all_pts, 32, n, rng)
            tmp_pivs = dict(pivs)
            vecs: List[int] = []
            for f5 in flats5:
                p0 = f5[0]
                bs: List[int] = []
                for x in f5[1:]:
                    cur = x ^ p0
                    for b in bs:
                        if cur & (b & -b):
                            cur ^= b
                    if cur:
                        bs.append(cur)
                        if len(bs) == 5:
                            break
                ord_pts = [p0]
                for b in bs:
                    ord_pts = ord_pts + [p ^ b for p in ord_pts]
                best_pair: List[int] = []
                best_g = 0
                for l1 in range(1, 32):
                    b0 = 0
                    b1 = 0
                    for idx in range(32):
                        if p32[idx & l1]:
                            b1 |= 1 << ord_pts[idx]
                        else:
                            b0 |= 1 << ord_pts[idx]
                    t2p = dict(tmp_pivs)
                    g = 0
                    for cand_4 in (b0, b1):
                        cur = cand_4
                        while cur:
                            lsb = (cur & -cur).bit_length() - 1
                            if lsb in t2p:
                                cur ^= t2p[lsb]
                            else:
                                t2p[lsb] = cur
                                g += 1
                                break
                    if g > best_g:
                        best_g = g
                        best_pair = [b0, b1]
                        if g == 2:
                            break
                for cand_4 in best_pair:
                    cur = cand_4
                    while cur:
                        lsb = (cur & -cur).bit_length() - 1
                        if lsb in tmp_pivs:
                            cur ^= tmp_pivs[lsb]
                        else:
                            tmp_pivs[lsb] = cur
                            vecs.append(cand_4)
                            break
            if len(vecs) > len(best_vecs):
                best_vecs = vecs
        if not best_vecs:
            break
        rem_needed = c_perp_dim - len(c_perp_rows)
        if len(w16_cycles) >= 2 and len(best_vecs) <= 12 and rem_needed <= 12:
            absorbed_vecs: List[int] = []
            for tv in best_vecs:
                pts_4 = [j for j in range(n) if (tv >> j) & 1]
                p0_4 = pts_4[0]
                placed_in_w8 = False
                for ce in sorted(w8_cycles, key=lambda c_e: popcount(c_e[0])):
                    u_c = ce[0]
                    if popcount(u_c) > n - 16:
                        continue
                    for e in range(n):
                        if (u_c >> e) & 1:
                            continue
                        sh = p0_4 ^ e
                        ok_s = True
                        for p in pts_4[1:]:
                            if (u_c >> (p ^ sh)) & 1:
                                ok_s = False
                                break
                        if ok_s:
                            tv_sh = 0
                            for p in pts_4:
                                tv_sh |= 1 << (p ^ sh)
                            if add_cperp(tv_sh):
                                ce[0] |= tv_sh
                                ce[1].append(len(c_perp_rows) - 1)
                                placed_in_w8 = True
                                break
                    if placed_in_w8:
                        break
                if not placed_in_w8:
                    absorbed_vecs.append(tv)
                if len(c_perp_rows) >= c_perp_dim:
                    break
            best_vecs = absorbed_vecs
        if best_vecs and len(c_perp_rows) < c_perp_dim:
            cyc_u = 0
            cyc_r: List[int] = []
            for tv in best_vecs:
                if add_cperp(tv):
                    cyc_u |= tv
                    cyc_r.append(len(c_perp_rows) - 1)
                    if len(c_perp_rows) >= c_perp_dim:
                        break
            if cyc_r:
                w16_cycles.append([cyc_u, cyc_r])

    all_pure: List[Tuple[int, List[int]]] = [(e[0], list(e[1])) for e in w8_cycles + w16_cycles]

    # Fallback RREF translate-insertion if any rank still missing (tries XOR-translates into existing cycles first)
    if len(c_perp_rows) < c_perp_dim:
        full_cperp = gf2_nullspace(list(g0) + list(g1), n)
        shifts = list(range(n))
        for v in sorted(full_cperp, key=popcount):
            if not can_add_cperp(v):
                continue
            pts_v = [j for j in range(n) if (v >> j) & 1]
            rng.shuffle(shifts)
            placed_tr = False
            for c in shifts[:64]:
                tv = 0
                for p in pts_v:
                    tv |= 1 << (p ^ c)
                for cyc_idx, (u_c, idxs_c) in enumerate(all_pure):
                    if (u_c & tv) == 0 and add_cperp(tv):
                        all_pure[cyc_idx] = (u_c | tv, idxs_c + [len(c_perp_rows) - 1])
                        placed_tr = True
                        break
                if placed_tr:
                    break
            if not placed_tr and add_cperp(v):
                all_pure.append((v, [len(c_perp_rows) - 1]))
            if len(c_perp_rows) >= c_perp_dim:
                break

    # Merge any disjoint pure cycles (e.g. sparse tail cycles with zero overlap)
    all_pure.sort(key=lambda item: -popcount(item[0]))
    merged_pure: List[Tuple[int, List[int]]] = []
    for u_c, idxs_c in all_pure:
        placed_m = False
        for mi, (u_m, idxs_m) in enumerate(merged_pure):
            if (u_m & u_c) == 0:
                merged_pure[mi] = (u_m | u_c, idxs_m + idxs_c)
                placed_m = True
                break
        if not placed_m:
            merged_pure.append((u_c, list(idxs_c)))
    w8_cycles_out = merged_pure

    # Phase C: Conflict-minimized weight-(8, 1) readout translates
    g_ext = [g1[i] | (1 << (n + i)) for i in range(k)] + list(g0)
    readout_rows: List[int] = []
    h_full_ns: Optional[List[int]] = None
    readout_fallback: Dict[int, int] = {}

    # Separate pure cycles into dense (>= n-32 qubits covered) vs partial/sparse
    sparse_pure: List[Tuple[int, List[int]]] = []
    dense_pure: List[Tuple[int, List[int]]] = []
    for u_mask, idxs in w8_cycles_out:
        if popcount(u_mask) >= n - 32:
            dense_pure.append((u_mask, list(idxs)))
        else:
            sparse_pure.append((u_mask, list(idxs)))
    sparse_pure.sort(key=lambda item: popcount(item[0]))
    dense_pure.sort(key=lambda item: -popcount(item[0]))

    # Order outputs by fewest candidate flats first (MRV)
    out_order = sorted(range(k), key=lambda i: (len(by_syn.get(1 << i, ())), rng.random()))
    last_readout_cyc: List[int] = []
    last_readout_used = 0
    extra_readout_cycles: List[List[int]] = []
    extra_readout_used: List[int] = []
    # Allow overflow readouts to piggyback in the sparsest late pure cycle (preferring sparse_pure[-1], etc.)
    late_absorb_used: List[int] = [u_mask for u_mask, _ in sparse_pure]
    late_absorb_rows: List[List[int]] = [[] for _ in sparse_pure]
    absorbed_flags = [False] * len(sparse_pure)

    for i in out_order:
        cands_i = by_syn.get(1 << i, [])
        translates_pool: List[int] = []
        if cands_i:
            for vec0, _ in cands_i[:4]:
                translates_pool.extend(_all_coset_translates(vec0, m, limit=(n >> 3)))
            rng.shuffle(translates_pool)
        placed_r = False
        if translates_pool:
            # 1) Try packing into final cycle `last_readout_cyc`
            for tv in translates_pool:
                if (tv & last_readout_used) == 0:
                    r_idx = c_perp_dim + len(readout_rows)
                    readout_rows.append(tv | (1 << (n + i)))
                    last_readout_cyc.append(r_idx)
                    last_readout_used |= tv
                    placed_r = True
                    break
            # 2) Else try absorbing into a sparse pure cycle (with room on inputs)
            if not placed_r:
                # Prefer sparse cycle with highest overlap with last_readout_used or smallest current size
                cand_sp = sorted(range(len(sparse_pure)), key=lambda si: (-absorbed_flags[si], -popcount(late_absorb_used[si])))
                for si in cand_sp:
                    u_si = late_absorb_used[si]
                    best_tv = None
                    for tv in translates_pool:
                        if (tv & u_si) == 0:
                            best_tv = tv
                            break
                    if best_tv is not None:
                        r_idx = c_perp_dim + len(readout_rows)
                        readout_rows.append(best_tv | (1 << (n + i)))
                        late_absorb_rows[si].append(r_idx)
                        late_absorb_used[si] |= best_tv
                        absorbed_flags[si] = True
                        placed_r = True
                        break
            # 3) Else place in extra readout cycle
            if not placed_r:
                for ei, u_ex in enumerate(extra_readout_used):
                    for tv in translates_pool:
                        if (tv & u_ex) == 0:
                            r_idx = c_perp_dim + len(readout_rows)
                            readout_rows.append(tv | (1 << (n + i)))
                            extra_readout_cycles[ei].append(r_idx)
                            extra_readout_used[ei] |= tv
                            placed_r = True
                            break
                    if placed_r:
                        break
                if not placed_r:
                    tv0 = translates_pool[0]
                    r_idx = c_perp_dim + len(readout_rows)
                    readout_rows.append(tv0 | (1 << (n + i)))
                    extra_readout_cycles.append([r_idx])
                    extra_readout_used.append(tv0)
                    placed_r = True
        else:
            if h_full_ns is None:
                h_full_ns = gf2_nullspace(g_ext, n_tot)
                for row in sorted(h_full_ns, key=popcount):
                    hi = row >> n
                    if popcount(hi) == 1:
                        oi = hi.bit_length() - 1
                        if oi not in readout_fallback:
                            readout_fallback[oi] = row
            r_row = readout_fallback.get(i)
            if r_row is None:
                piv_h: Dict[int, int] = {}
                for row in h_full_ns:
                    cur = row
                    while cur:
                        msb = cur.bit_length() - 1
                        if msb in piv_h:
                            cur ^= piv_h[msb]
                        else:
                            piv_h[msb] = cur
                            break
                r_row = piv_h[n + i]
                for cp in c_perp_rows:
                    if popcount(r_row ^ cp) < popcount(r_row):
                        r_row ^= cp
            r_idx = c_perp_dim + len(readout_rows)
            readout_rows.append(r_row)
            in_mask = r_row & ((1 << n) - 1)
            if (in_mask & last_readout_used) == 0:
                last_readout_cyc.append(r_idx)
                last_readout_used |= in_mask
            else:
                extra_readout_cycles.append([r_idx])
                extra_readout_used.append(in_mask)

    h_rows = c_perp_rows + readout_rows
    if len(h_rows) != n - r or gf2_rank(h_rows) != n - r:
        raise ValueError("Pure-Z basis H failed rank check")

    # Phase D: Hourglass assembly + fast local search over outer-cycle ordering for minimum V_run
    dense_list = [idxs for _, idxs in dense_pure]
    pure_only_sparse = [sparse_pure[si][1] for si in range(len(sparse_pure)) if not absorbed_flags[si]]
    late_absorbed = [
        sparse_pure[si][1] + late_absorb_rows[si] for si in range(len(sparse_pure)) if absorbed_flags[si]
    ]
    tail_readout = extra_readout_cycles + ([last_readout_cyc] if last_readout_cyc else [])

    # Candidate initial hourglass orderings: split `pure_only_sparse` across left & right wings
    best_score: Optional[Tuple[int, int]] = None
    best_pack: Optional[List[List[int]]] = None
    best_cexpr: Optional[List[int]] = None

    def try_cand(cand_pack: List[List[int]]) -> bool:
        nonlocal best_score, best_pack, best_cexpr
        ev = _fast_pack_score(h_rows, cand_pack, n, k)
        if ev is None:
            return False
        sc, cx = ev
        if best_score is None or sc < best_score:
            best_score = sc
            best_pack = [list(c) for c in cand_pack]
            best_cexpr = cx
            return True
        return False

    n_sp = len(pure_only_sparse)
    for split in range(n_sp + 1):
        left = pure_only_sparse[:split]
        right = list(reversed(pure_only_sparse[split:]))
        try_cand(left + dense_list + right + late_absorbed + tail_readout)
        if n_sp >= 2:
            try_cand(list(reversed(left)) + dense_list + right + late_absorbed + tail_readout)

    # Local adjacent-swap polish on all cycles except final `last_readout_cyc`
    if best_pack is not None and len(best_pack) > 2:
        improved = True
        passes = 0
        while improved and passes < 3:
            improved = False
            passes += 1
            limit_sw = len(best_pack) - (1 if last_readout_cyc else 0)
            for idx_s in range(limit_sw - 1):
                trial = [list(c) for c in best_pack]
                trial[idx_s], trial[idx_s + 1] = trial[idx_s + 1], trial[idx_s]
                if try_cand(trial):
                    improved = True

    if best_pack is None or best_cexpr is None:
        raise ValueError("Failed to find valid Pure-Z packing with right inverse")
    return h_rows, best_pack, best_cexpr


def _solve_right_inverse_for_pack(
    h_rows: Sequence[int],
    pack: Sequence[Sequence[int]],
    n: int,
    k: int,
) -> Optional[List[int]]:
    """Solve `H R = I` preferring output columns and latest-retiring input columns so `t_free == last_ppm`."""
    m = len(h_rows)
    n_tot = n + k
    last_ppm = [0] * n_tot
    for tc, cyc in enumerate(pack, 1):
        for r_idx in cyc:
            cur = h_rows[r_idx]
            while cur:
                lsb = (cur & -cur).bit_length() - 1
                if tc > last_ppm[lsb]:
                    last_ppm[lsb] = tc
                cur ^= 1 << lsb

    # Order columns: outputs (n..n+k-1) first, then inputs sorted by descending last_ppm!
    col_prio = list(range(n, n_tot)) + sorted(range(n), key=lambda q: (-last_ppm[q], q))
    # Find m linearly independent columns of H in col_prio order
    col_masks = [0] * n_tot
    for r_idx, row in enumerate(h_rows):
        cur = row
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            col_masks[lsb] |= 1 << r_idx
            cur ^= 1 << lsb

    pivs: Dict[int, int] = {}
    chosen_cols: List[int] = []
    for c in col_prio:
        v = col_masks[c]
        cur = v
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                cur ^= pivs[lsb]
            else:
                pivs[lsb] = cur
                chosen_cols.append(c)
                break
        if len(chosen_cols) == m:
            break
    if len(chosen_cols) != m:
        return None
    sub_inv = gf2_invert_submatrix(h_rows, chosen_cols)
    if sub_inv is None:
        return None
    # sub_inv[j] is row j of (H[:, chosen_cols])^-1, i.e., which PPM outcomes s_0..s_{m-1} drive qubit chosen_cols[j]!
    c_exprs = [0] * n_tot
    for j, q in enumerate(chosen_cols):
        c_exprs[q] = sub_inv[j]
    return c_exprs


def _emit_pure_z_schedule(
    fid: str,
    desc: str,
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    spec: TargetSpec,
    h_rows: Sequence[int],
    pack: Sequence[Sequence[int]],
    c_exprs: Sequence[int],
    w_pow: Sequence[int],
    input_source: str,
    error_model_cfg: Dict[str, Any],
    copies: int = 1,
) -> Tuple[Dict[str, Any], Dict[str, int]]:
    """Build complete `lppm-factory-v1` JSON using same-cycle `post_clif` X/S^w retirement."""
    k = len(g1)
    r = len(g0)
    m = len(h_rows)
    n_tot = n + k
    q_names = [f"x{j}" for j in range(n)] + [f"o{i}" for i in range(k)]

    first_ppm = [0] * n_tot
    last_ppm = [0] * n_tot
    ppm_cyc = [0] * m
    for tc, cyc in enumerate(pack, 1):
        for r_idx in cyc:
            ppm_cyc[r_idx] = tc
            cur = h_rows[r_idx]
            while cur:
                lsb = (cur & -cur).bit_length() - 1
                if first_ppm[lsb] == 0:
                    first_ppm[lsb] = tc
                last_ppm[lsb] = tc
                cur ^= 1 << lsb

    # Every input qubit must appear in at least one PPM; if any unused (rare), assign cycle 1
    for q in range(n_tot):
        if first_ppm[q] == 0:
            first_ppm[q] = 1
            last_ppm[q] = 1

    # Compute exact fixup timing for input qubits 0..n-1
    fix_cyc = [0] * n
    fix_is_pre = [False] * n
    for q in range(n):
        dep_mask = c_exprs[q]
        if dep_mask:
            max_dep = max(ppm_cyc[s] for s in range(m) if (dep_mask >> s) & 1)
            # If max_dep < last_ppm[q], fixup executes in `post_clif` of `last_ppm[q]` -> ZERO extra cycles!
            if max_dep < last_ppm[q]:
                fix_cyc[q] = last_ppm[q]
                fix_is_pre[q] = False
            else:
                fix_cyc[q] = max_dep + 1
                fix_is_pre[q] = True
        else:
            fix_cyc[q] = last_ppm[q]
            fix_is_pre[q] = False

    t_z_end = len(pack)
    t_run = max([t_z_end] + fix_cyc)
    # Also check if any output needs terminal local Clifford (e.g. TOF H) -> happens at t_run
    out_terminal_gates: Dict[int, str] = {h_i: "H" for h_i in spec.hadamard_indices}

    cycles_dict: Dict[int, Dict[str, Any]] = {
        t: {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []}
        for t in range(1, t_run + 1)
    }

    for q in range(n):
        tc = first_ppm[q]
        if input_source == "RAW_T":
            cycles_dict[tc]["alloc"].append({"op": "RAW_T", "q": q_names[q], "input_port": 0, "input_idx": q})
        else:
            cycles_dict[tc]["alloc"].append({"op": "MAGIC_IN", "qubits": [q_names[q]], "state_type": "T", "input_port": 0, "input_idx": q})
        diff_w = (w_pow[q] - 1) & 7
        if diff_w:
            gates = []
            if diff_w & 4:
                gates.append("Z")
            if (diff_w & 3) == 2:
                gates.append("S")
            elif (diff_w & 3) == 1 or (diff_w & 3) == 3:
                raise ValueError("Input power must be odd")
            if len(gates) == 1:
                cycles_dict[tc]["pre_clif"].append({"op": "LOCAL_CLIF", "q": q_names[q], "gate": gates[0]})
            elif len(gates) > 1:
                cycles_dict[tc]["pre_clif"].append({"op": "LOCAL_CLIF", "q": q_names[q], "gate": gates})

    for i in range(k):
        tc = first_ppm[n + i]
        cycles_dict[tc]["alloc"].append({"op": "INIT", "q": q_names[n + i], "basis": "+"})

    sz_names = [f"h{s}" for s in range(m)]
    for tc, cyc in enumerate(pack, 1):
        for s_idx in cyc:
            pauli = {q_names[idx]: "Z" for idx in range(n_tot) if (h_rows[s_idx] >> idx) & 1}
            cycles_dict[tc]["ppms"].append({"op": "PPM", "pauli": pauli, "out": sz_names[s_idx]})

    for q in range(n):
        dep_mask = c_exprs[q]
        tf = fix_cyc[q]
        if dep_mask:
            cond = xor_expr([sz_names[s] for s in range(m) if (dep_mask >> s) & 1])
            s_gate = "S" if (w_pow[q] & 3) == 1 else "Sdg"
            slot = "pre_clif" if fix_is_pre[q] else "post_clif"
            cycles_dict[tf][slot].append({"op": "LOCAL_CLIF", "q": q_names[q], "gate": ["X", s_gate], "cond": cond})
        cycles_dict[tf]["meas"].append({"op": "MEAS_1Q", "q": q_names[q], "basis": "X", "out": f"m{q}"})

    # Apply output X fixups for any output bit whose c_exprs[n+i] is nonzero via `output_pauli_frame`
    # Wait: if an output wire appears in a check BEFORE t_run and has c_exprs[n+i] nonzero,
    # Wait: X on o_i commutes with ALL Z-PPMs ONLY up to flipping Z-PPM sign! Wait: in Z-projection,
    # an X fixup on o_i applied at the END (output_pauli_frame) is identical to applying X after all Z-PPMs
    # because o_i starts in |+>, has NO T/S gates, and its ONLY interaction is Z-PPMs!
    # Double check: X_{o_i} after Z-PPMs is purely in output_pauli_frame!
    mx_names = [f"m{q}" for q in range(n)]
    d1c_flips = [1 if ((sum(w_pow[q] for q in range(n) if (g0[a] >> q) & 1) & 7) == 4) else 0 for a in range(r)]
    d1o_linear = [sum(w_pow[q] for q in range(n) if (g1[i] >> q) & 1) & 7 for i in range(k)]
    is_t_target = (spec.name == "T") or spec.name.endswith("xT")
    d1o_flips = [0] * k
    if is_t_target:
        for i in range(k):
            lin = d1o_linear[i]
            if lin == 1:
                pass
            elif lin == 3:
                out_terminal_gates[i] = "Sdg"
            elif lin == 5:
                d1o_flips[i] = 1
            elif lin == 7:
                out_terminal_gates[i] = "S"
            else:
                raise ValueError(f"Expected odd linear T weight on output {i}, got {lin}")
    else:
        for i in range(k):
            if d1o_linear[i] not in (0, 4):
                raise ValueError(f"Expected linear coeff 0 or 4 mod 8 on output {i}, got {d1o_linear[i]}")
            d1o_flips[i] = 1 if d1o_linear[i] == 4 else 0

    for i, gt in sorted(out_terminal_gates.items()):
        cycles_dict[t_run]["post_clif"].append({"op": "LOCAL_CLIF", "q": q_names[n + i], "gate": gt})

    frame: Dict[str, Dict[str, str]] = {}
    for i in range(k):
        x_bits = c_exprs[n + i]
        x_terms = [sz_names[s] for s in range(m) if (x_bits >> s) & 1]
        z_terms = [mx_names[q] for q in range(n) if (g1[i] >> q) & 1]
        if d1o_flips[i]:
            z_terms.append("1")
        if out_terminal_gates.get(i) in ("S", "Sdg"):
            z_terms = z_terms + x_terms
        x_str = xor_expr(x_terms)
        z_str = xor_expr(z_terms)
        if out_terminal_gates.get(i) == "H":
            frame[q_names[n + i]] = {"X": z_str, "Z": x_str}
        else:
            frame[q_names[n + i]] = {"X": x_str, "Z": z_str}

    syn_checks = [
        {"name": f"chk_{a}", "expr": xor_expr(([mx_names[q] for q in range(n) if (g0[a] >> q) & 1]) + (["1"] if d1c_flips[a] else []))}
        for a in range(r)
    ]

    cycles = []
    for t in range(1, t_run + 1):
        cobj: Dict[str, Any] = {"t": t}
        for key in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            if cycles_dict[t][key]:
                cobj[key] = cycles_dict[t][key]
        cycles.append(cobj)

    # Build canonical `outputs` matching `factory_credit.py`
    if copies == 1:
        states_meta = [
            {
                "state_type": spec.name,
                "qubits": [q_names[n + i] for i in range(k)],
                "ideal_state": make_ideal_state_json(spec),
            }
        ]
    else:
        unit_w = spec.width // copies
        unit_name = spec.name.split("x", 1)[1] if "x" in spec.name and spec.name.split("x", 1)[0].isdigit() else spec.name
        unit_triples = [(a, b, c) for a, b, c in spec.triples if a < unit_w and b < unit_w and c < unit_w]
        unit_hads = [h for h in spec.hadamard_indices if h < unit_w]
        unit_spec = TargetSpec(unit_name, unit_w, tuple(unit_triples), tuple(unit_hads), spec.reviewed, spec.ccz_ref // copies)
        unit_ideal = make_ideal_state_json(unit_spec)
        states_meta = [
            {
                "state_type": unit_name,
                "qubits": [q_names[n + c * unit_w + j] for j in range(unit_w)],
                "ideal_state": unit_ideal,
            }
            for c in range(copies)
        ]

    em = dict(error_model_cfg)
    em["generator_matrix"] = {
        "G1": ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g1],
        "G0": ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g0],
    }

    fac: Dict[str, Any] = {
        "id": fid,
        "description": desc,
        "code_type": "triorthogonal",
        "inputs": [{"port": 0, "state_type": "T", "width": 1, "count": n, "source": input_source}],
        "outputs": {"m_F": len(states_meta), "states": states_meta},
        "error_model": em,
        "schedule": {
            "T_run": t_run,
            "output_qubits": [q_names[n + i] for i in range(k)],
            "cycles": cycles,
            "output_pauli_frame": frame,
            "syndrome_checks": syn_checks,
        },
    }
    v_run, t_out, w_peak = _schedule_volume(fac)
    return fac, {"V_run": v_run, "T_run": t_out, "W_peak": w_peak, "z_layers": len(pack)}


def compile_pure_z_projection_lppm(
    fid: str,
    desc: str,
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    spec: TargetSpec,
    *,
    powers: Optional[Sequence[int]] = None,
    input_source: str = "RAW_T",
    error_model_cfg: Optional[Dict[str, Any]] = None,
    copies: int = 1,
    restarts: int = 16,
    seed: int = 42,
    run_retimer: bool = True,
) -> Optional[Tuple[Dict[str, Any], Dict[str, int]]]:
    """Compile `(G1, G0)` using Pure Z-Projection Direct Readout and minimize `V_run`."""
    k = len(g1)
    r = len(gf2_rref_rows(g0))
    cz = solve_cz_free_powers(g1, g0, n, powers=powers)
    if cz is None:
        return None
    w_pow, _ = cz

    rm_m = _is_rm2_check_code(g0, n)
    if error_model_cfg is None:
        if rm_m is not None:
            error_model_cfg = build_rm2_symmetry_cert(g1, g0, rm_m, method="symmetric_tail_upper_bound", max_d=8)
        else:
            error_model_cfg = {"method": "macwilliams_exact" if k + r <= 22 else "accepted_tail_upper_bound", "marginal_mode": "q_max"}

    rng = random.Random(seed)
    best_fac: Optional[Dict[str, Any]] = None
    best_st: Optional[Dict[str, int]] = None
    best_key: Optional[Tuple[int, int, int]] = None

    if rm_m is not None:
        pre_flats = _enumerate_rm2_3flats_by_syndrome(g1, rm_m)
        for r_idx in range(restarts):
            h_rows, pack, c_exprs = _build_and_pack_rm_pure_z(
                g1, g0, rm_m, rng, precomputed_flats=pre_flats
            )
            fac, st = _emit_pure_z_schedule(
                fid, desc, g1, g0, n, spec, h_rows, pack, c_exprs, w_pow, input_source, error_model_cfg, copies=copies
            )
            key = (st["V_run"], st["T_run"], st["W_peak"])
            if best_key is None or key < best_key:
                best_key = key
                best_fac = fac
                best_st = st
    else:
        g_ext = [g1[i] | (1 << (n + i)) for i in range(k)] + list(gf2_rref_rows(g0))
        h_base = gf2_nullspace(g_ext, n + k)
        for r_idx in range(restarts):
            h_rows = _reduce_hz_rows(h_base, rng, passes=6)
            pack = _pack_pure_z_cycles(h_rows, [[r_row] for r_row in h_rows], n, k, rng, separate_readout_tail=(r_idx % 2 == 0))
            c_exprs = _solve_right_inverse_for_pack(h_rows, pack, n, k)
            if c_exprs is None:
                continue
            fac, st = _emit_pure_z_schedule(
                fid, desc, g1, g0, n, spec, h_rows, pack, c_exprs, w_pow, input_source, error_model_cfg, copies=copies
            )
            key = (st["V_run"], st["T_run"], st["W_peak"])
            if best_key is None or key < best_key:
                best_key = key
                best_fac = fac
                best_st = st

    if best_fac is not None and run_retimer and n < 256:
        try:
            retimed = _compress_css_schedule_retiming(best_fac, restarts=min(16, max(4, restarts)), seed=seed + 777)
            vr, tr, wr = _schedule_volume(retimed)
            if (vr, tr, wr) < best_key:  # type: ignore[operator]
                best_fac = retimed
                best_st = {"V_run": vr, "T_run": tr, "W_peak": wr, "z_layers": best_st["z_layers"]}  # type: ignore[index]
        except Exception:
            pass

    if best_fac is None or best_st is None:
        return None
    return best_fac, best_st
