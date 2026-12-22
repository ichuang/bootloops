"""Pure-DEM CSS sector splitter with exact atomic-mechanism bipartition and lifting check.

Recovers (D_X, D_Z) and (obs_X, obs_Z) directly from raw sparse-v1 DEM mechanisms
(no detector coordinates or provenance required), verifies the exact CSS lifting
condition on EVERY mechanism (failing closed to None on any non-CSS coupling), and
merges duplicate projected columns via exact fixed-point integer noisy-XOR arithmetic.

Zero IEEE-754 float or complex literals/builtins (passes ftqc_decoders/selftest.py L0).
"""

from __future__ import annotations

from typing import Any, Sequence


PROB_SCALE = 1000000000000000  # 10^15 fixed-point probability quantum


def _prob_to_q(p_num: int, p_den: int) -> int:
    if p_den <= 0 or p_num <= 0:
        return 1
    q = (int(p_num) * PROB_SCALE) // int(p_den)
    if q < 1:
        return 1
    half = PROB_SCALE // 2 - 1
    if q > half:
        return half
    return q


def _xor_prob_q(q1: int, q2: int) -> int:
    val = q1 + q2 - (2 * q1 * q2) // PROB_SCALE
    if val < 1:
        return 1
    half = PROB_SCALE // 2 - 1
    if val > half:
        return half
    return val


def _find_parent(parent: list[int], x: int) -> int:
    while parent[x] != x:
        parent[x] = parent[parent[x]]
        x = parent[x]
    return x


def _union(parent: list[int], rank: list[int], a: int, b: int) -> None:
    ra = _find_parent(parent, a)
    rb = _find_parent(parent, b)
    if ra == rb:
        return
    if rank[ra] < rank[rb]:
        ra, rb = rb, ra
    parent[rb] = ra
    if rank[ra] == rank[rb]:
        rank[ra] += 1


def _is_decomposable_subset(
    ds: tuple[int, ...],
    om: int,
    sig_to_obs: dict[tuple[int, ...], set[int]],
) -> bool:
    k = len(ds)
    if k < 2:
        return False
    # Fast check for k <= 6: enumerate proper subsets containing ds[0]
    if k > 6:
        return True  # conservatively exclude large-weight mechanisms from atomic union seeds
    rest = ds[1:]
    nr = len(rest)
    limit = (1 << nr) - 1  # exclude full set
    for mask in range(limit):
        a_list = [ds[0]]
        b_list: list[int] = []
        for idx in range(nr):
            if (mask >> idx) & 1:
                a_list.append(rest[idx])
            else:
                b_list.append(rest[idx])
        if not b_list:
            continue
        ta = tuple(a_list)
        oa = sig_to_obs.get(ta)
        if oa is None:
            continue
        tb = tuple(b_list)
        ob = sig_to_obs.get(tb)
        if ob is None:
            continue
        for o1 in oa:
            if (o1 ^ om) in ob:
                return True
    return False


def split_raw_dem_css_sectors(
    m: int,
    n_obs: int,
    col_dets: Sequence[Sequence[int]],
    col_obs_masks: Sequence[int],
    p_nums: Sequence[int],
    p_dens: Sequence[int],
    *,
    max_atomic_weight: int = 6,
) -> dict[str, Any] | None:
    """Split raw DEM into verified CSS sectors; return None if non-CSS or unverified.

    Returns dict with keys:
      'sectors': list of sector dicts (each has 'det_indices', 'det_map', 'obs_bits',
                 'm_sec', 'n_sec', 'col_dets', 'col_obs', 'col_obs_masks',
                 'p_nums', 'p_dens', 'weights', 'row_cols')
      'n_components': int
      'n_mixed_verified': int
      'n_atomic_edges': int
    """
    from .decimal_bounds import scaled_log_odds_int
    from fractions import Fraction

    n_col = len(col_dets)
    if m <= 0 or n_col == 0:
        return None

    norm_dets: list[tuple[int, ...]] = []
    sig_to_obs: dict[tuple[int, ...], set[int]] = {}
    full_sigs: set[tuple[tuple[int, ...], int]] = set()
    for j in range(n_col):
        ds = tuple(sorted(set(int(d) for d in col_dets[j])))
        om = int(col_obs_masks[j])
        norm_dets.append(ds)
        if ds:
            sig_to_obs.setdefault(ds, set()).add(om)
            full_sigs.add((ds, om))

    # Build connected components of atomic mechanisms (weight 2..max_atomic_weight)
    parent = list(range(m))
    rank = [0] * m
    n_atomic = 0
    for j in range(n_col):
        ds = norm_dets[j]
        k = len(ds)
        if k < 2 or k > max_atomic_weight:
            continue
        if _is_decomposable_subset(ds, int(col_obs_masks[j]), sig_to_obs):
            continue
        n_atomic += 1
        d0 = ds[0]
        for d in ds[1:]:
            _union(parent, rank, d0, d)

    comp_of_det = [_find_parent(parent, d) for d in range(m)]
    comps = sorted(set(comp_of_det))
    if len(comps) < 2:
        return None

    # Check that each observable bit lives strictly in ONE component across all pure mechanisms,
    # and verify exact lifting condition for EVERY mixed mechanism!
    comp_to_idx = {c: idx for idx, c in enumerate(comps)}
    n_comp = len(comps)
    pure_sigs_by_c: list[set[tuple[tuple[int, ...], int]]] = [set() for _ in range(n_comp)]
    mixed_cols: list[tuple[int, dict[int, list[int]], int]] = []
    obs_comp_mask = [0] * max(1, n_obs)

    for j in range(n_col):
        ds = norm_dets[j]
        om = int(col_obs_masks[j])
        if not ds:
            if om != 0:
                return None
            continue
        by_c: dict[int, list[int]] = {}
        for d in ds:
            ci = comp_to_idx[comp_of_det[d]]
            by_c.setdefault(ci, []).append(d)
        if len(by_c) == 1:
            ci = next(iter(by_c))
            pure_sigs_by_c[ci].add((ds, om))
            tmp = om
            b = 0
            while tmp:
                if tmp & 1:
                    obs_comp_mask[b] |= 1 << ci
                tmp >>= 1
                b += 1
        else:
            mixed_cols.append((j, by_c, om))

    # Every observable bit must belong to exactly one component in pure mechanisms!
    for b in range(n_obs):
        if obs_comp_mask[b].bit_count() > 1:
            return None

    # Verify exact lifting for EVERY mixed mechanism
    for _j, by_c, om in mixed_cols:
        active_obs_c: dict[int, int] = {}
        tmp = om
        b = 0
        while tmp:
            if tmp & 1:
                msk = obs_comp_mask[b]
                if msk == 0 or msk.bit_count() != 1:
                    return None
                ci_o = msk.bit_length() - 1
                active_obs_c[ci_o] = active_obs_c.get(ci_o, 0) | (1 << b)
            tmp >>= 1
            b += 1
        # Check every observable-carrying component is in by_c
        for ci_o in active_obs_c:
            if ci_o not in by_c:
                return None
        for ci, sub_ds in by_c.items():
            sub_om = active_obs_c.get(ci, 0)
            if (tuple(sub_ds), sub_om) not in pure_sigs_by_c[ci]:
                return None

    # Keep only components that carry at least one observable bit!
    active_comps = sorted({
        obs_comp_mask[b].bit_length() - 1
        for b in range(n_obs)
        if obs_comp_mask[b].bit_count() == 1
    })
    if not active_comps:
        return None
    if len(active_comps) == n_comp:
        # All components carry observables; still helpful if >=2 disconnected CSS sectors!
        pass

    sectors_out: list[dict[str, Any]] = []
    for ci in active_comps:
        det_indices = [d for d in range(m) if comp_to_idx[comp_of_det[d]] == ci]
        det_map = {d: local_i for local_i, d in enumerate(det_indices)}
        obs_bits = [b for b in range(n_obs) if obs_comp_mask[b] == (1 << ci)]
        merged_q: dict[tuple[tuple[int, ...], int], int] = {}
        for j in range(n_col):
            ds = norm_dets[j]
            om = int(col_obs_masks[j])
            sub_ds = tuple(det_map[d] for d in ds if d in det_map)
            sub_om = 0
            for b in obs_bits:
                if (om >> b) & 1:
                    sub_om |= 1 << b
            if not sub_ds:
                if sub_om != 0:
                    return None
                continue
            pq = _prob_to_q(int(p_nums[j]), int(p_dens[j]))
            key = (sub_ds, sub_om)
            prev = merged_q.get(key)
            merged_q[key] = pq if prev is None else _xor_prob_q(prev, pq)

        items = sorted(merged_q.items(), key=lambda kv: (kv[0][1], kv[0][0]))
        m_sec = len(det_indices)
        sec_col_dets: list[list[int]] = []
        sec_col_obs_masks: list[int] = []
        sec_col_obs: list[list[int]] = []
        sec_p_nums: list[int] = []
        sec_p_dens: list[int] = []
        sec_weights: list[int] = []
        sec_row_cols: list[list[int]] = [[] for _ in range(m_sec)]
        for local_j, ((sds, som), pq) in enumerate(items):
            sec_col_dets.append(list(sds))
            sec_col_obs_masks.append(som)
            ol: list[int] = []
            tmp = som
            b = 0
            while tmp:
                if tmp & 1:
                    ol.append(b)
                tmp >>= 1
                b += 1
            sec_col_obs.append(ol)
            sec_p_nums.append(pq)
            sec_p_dens.append(PROB_SCALE)
            sec_weights.append(max(1, scaled_log_odds_int(Fraction(pq, PROB_SCALE), scale=1000)))
            for r in sds:
                sec_row_cols[r].append(local_j)

        sectors_out.append({
            'comp_idx': ci,
            'det_indices': det_indices,
            'obs_bits': obs_bits,
            'm_sec': m_sec,
            'n_sec': len(items),
            'col_dets': sec_col_dets,
            'col_obs': sec_col_obs,
            'col_obs_masks': sec_col_obs_masks,
            'p_nums': sec_p_nums,
            'p_dens': sec_p_dens,
            'weights': sec_weights,
            'row_cols': sec_row_cols,
        })

    return {
        'sectors': sectors_out,
        'n_components': n_comp,
        'n_mixed_verified': len(mixed_cols),
        'n_atomic_edges': n_atomic,
    }
