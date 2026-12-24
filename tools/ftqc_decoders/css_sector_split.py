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
        oa = sig_to_obs.get(tuple(a_list))
        if oa is None:
            continue
        ob = sig_to_obs.get(tuple(b_list))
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
    """Split raw DEM into verified CSS sectors; return None if non-CSS or unverified."""
    from .decimal_bounds import scaled_log_odds_int
    from fractions import Fraction

    n_col = len(col_dets)
    if m <= 0 or n_col == 0:
        return None

    norm_dets: list[tuple[int, ...]] = []
    sig_to_obs: dict[tuple[int, ...], set[int]] = {}
    for j in range(n_col):
        ds = tuple(sorted(set(int(d) for d in col_dets[j])))
        om = int(col_obs_masks[j])
        norm_dets.append(ds)
        if ds:
            sig_to_obs.setdefault(ds, set()).add(om)

    # Phase 1: connected components of atomic mechanisms (weight 2..max_atomic_weight)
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

    # Phase 2: absorb isolated singleton detectors deterministically (e.g. X-sector surgery
    # ancilla checks whose spatial faults broke off via boundary weight-1 faults).
    # Rule A (exact): if a singleton sd appears in any non-decomposable mechanism (comp_ds
    # not in sig_to_obs) whose remaining detectors lie in one big component r, sd MUST
    # share sector r.
    # Rule B (exact for 2-sector CSS): if sd still remains unassigned and appears in a
    # mechanism carrying an observable owned by big component r_obs with (comp_ds, om)
    # present in pure r_obs, sd belongs to the opposite non-observable big component
    # (verified strictly by Phase 3's exact lifting check across ALL mechanisms).
    comp_sizes: dict[int, int] = {}
    for d in range(m):
        r = _find_parent(parent, d)
        comp_sizes[r] = comp_sizes.get(r, 0) + 1
    big_roots = sorted(r for r, sz in comp_sizes.items() if sz > 1)
    singletons = {d for d in range(m) if comp_sizes[_find_parent(parent, d)] == 1}
    if singletons and len(big_roots) >= 2:
        big_set = set(big_roots)
        # Identify which big components own any observable bit in pure mechanisms
        big_obs_owners: set[int] = set()
        for j in range(n_col):
            ds = norm_dets[j]
            om = int(col_obs_masks[j])
            if not ds or om == 0:
                continue
            rs = {_find_parent(parent, d) for d in ds}
            if len(rs) == 1:
                r0 = next(iter(rs))
                if r0 in big_set:
                    big_obs_owners.add(r0)
        non_obs_big = [r for r in big_roots if r not in big_obs_owners]

        assigned: dict[int, int] = {}
        # Pass A: non-decomposable attachments to a single big component (excluding other singletons)
        for j in range(n_col):
            ds = norm_dets[j]
            if len(ds) < 2:
                continue
            s_here = [d for d in ds if d in singletons]
            if len(s_here) != 1:
                continue
            sd = s_here[0]
            comp_ds = tuple(d for d in ds if d != sd)
            other_roots = {_find_parent(parent, d) for d in comp_ds}
            if len(other_roots) != 1:
                continue
            r0 = next(iter(other_roots))
            if r0 not in big_set:
                continue
            if comp_ds not in sig_to_obs:
                prev = assigned.get(sd)
                if prev is not None and prev != r0:
                    assigned[sd] = -1  # conflict -> leave unassigned for lifting check to fail closed
                else:
                    assigned[sd] = r0
        # Pass B: remaining singletons attached via Y-faults (sd + pure-obs-sector edge)
        if len(non_obs_big) == 1:
            opp_r = non_obs_big[0]
            for j in range(n_col):
                ds = norm_dets[j]
                om = int(col_obs_masks[j])
                if len(ds) < 2 or om == 0:
                    continue
                s_here = [d for d in ds if d in singletons and d not in assigned]
                if len(s_here) != 1:
                    continue
                sd = s_here[0]
                comp_ds = tuple(d for d in ds if d != sd)
                other_roots = {_find_parent(parent, d) for d in comp_ds}
                if len(other_roots) == 1:
                    r0 = next(iter(other_roots))
                    if r0 in big_obs_owners and om in sig_to_obs.get(comp_ds, set()):
                        assigned[sd] = opp_r
        # Pass C: time-like chain among remaining singletons (e.g. 18963-20667)
        changed = True
        while changed:
            changed = False
            for j in range(n_col):
                ds = norm_dets[j]
                if len(ds) != 2 or int(col_obs_masks[j]) != 0:
                    continue
                a, b = ds
                if a in singletons and b in singletons:
                    ra = assigned.get(a, -1)
                    rb = assigned.get(b, -1)
                    if ra >= 0 and b not in assigned:
                        assigned[b] = ra
                        changed = True
                    elif rb >= 0 and a not in assigned:
                        assigned[a] = rb
                        changed = True
        # Pass D: any still-unassigned singleton attached to a unique big component via obs=0 edge
        for sd in sorted(singletons):
            if sd in assigned:
                continue
            cand_r: set[int] = set()
            for j in range(n_col):
                ds = norm_dets[j]
                if sd not in ds or int(col_obs_masks[j]) != 0 or len(ds) < 2:
                    continue
                ot = {_find_parent(parent, d) for d in ds if d != sd}
                if len(ot) == 1:
                    r0 = next(iter(ot))
                    if r0 in big_set:
                        cand_r.add(r0)
            if len(cand_r) == 1:
                assigned[sd] = next(iter(cand_r))
        for sd, tr in sorted(assigned.items()):
            if tr >= 0:
                _union(parent, rank, sd, tr)

    comp_of_det = [_find_parent(parent, d) for d in range(m)]
    comps = sorted(set(comp_of_det))
    if len(comps) < 2:
        return None

    # Phase 3: verify exact CSS observable isolation and lifting across EVERY mechanism!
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

    for b in range(n_obs):
        if obs_comp_mask[b].bit_count() > 1:
            return None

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
        for ci_o in active_obs_c:
            if ci_o not in by_c:
                return None
        for ci, sub_ds in by_c.items():
            sub_om = active_obs_c.get(ci, 0)
            if (tuple(sub_ds), sub_om) not in pure_sigs_by_c[ci]:
                return None

    active_comps = sorted({
        obs_comp_mask[b].bit_length() - 1
        for b in range(n_obs)
        if obs_comp_mask[b].bit_count() == 1
    })
    if not active_comps:
        return None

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
            "comp_idx": ci,
            "det_indices": det_indices,
            "obs_bits": obs_bits,
            "m_sec": m_sec,
            "n_sec": len(items),
            "col_dets": sec_col_dets,
            "col_obs": sec_col_obs,
            "col_obs_masks": sec_col_obs_masks,
            "p_nums": sec_p_nums,
            "p_dens": sec_p_dens,
            "weights": sec_weights,
            "row_cols": sec_row_cols,
        })

    return {
        "sectors": sectors_out,
        "n_components": n_comp,
        "n_mixed_verified": len(mixed_cols),
        "n_atomic_edges": n_atomic,
    }
