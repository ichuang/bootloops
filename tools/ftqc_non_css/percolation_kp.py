"""Stage-II Interior-Valid UF+MWD, Orbit Bipartite/r_int KP Solver, & Witness Verifier.

Implements all certified T-2 invariants:
  - Stage-II interior-valid cluster growth + Stage-I neighbor rollback + local MWD
  - Equitable B/Gamma, Alt-2A NB, r_int-step clean-bridge, & G_int/Gamma KP bounds
  - Strict w_fail = w_min_surv = t_core + 1 bound to Stage-I SHA-256
  - Zero-(1-p) LS discipline (q_l = p_l; zero global (1-p)^M on non-complete G_int)
  - Outward bounded-denominator rounding (`round_up_denom` on y,w,z,U; exact or
    `round_down_denom` on subtracted connected weights W^conn), plus exact
    unrounded Fraction inequality check & U(0/1) == 0/1.

Zero IEEE-754 floats; Python 3.10+ stdlib + `fractions.Fraction` only.
"""

from __future__ import annotations

import hashlib
from fractions import Fraction
from typing import Any, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats

from .bundle_dem import FaultBundleModel, _to_fraction
from .contraction import (
    SCHEMA_STAGE1_D2,
    StageIConfig,
    _compose_update,
    stage1_contract,
    verify_stage1_d2_completeness,
)

SCHEMA_PERCOLATION = "ftqc_non_css-percolation-1"
SCHEMA_PERCOLATION_V2 = "ftqc_non_css-percolation-2"


def round_up_denom(q: Fraction, denom: int) -> Fraction:
    """Strict outward ceiling to integer multiple of 1/denom (zero float)."""
    if q < 0:
        raise ValueError("round_up_denom requires non-negative Fraction")
    return Fraction((q.numerator * denom + q.denominator - 1) // q.denominator, denom)


def round_down_denom(q: Fraction, denom: int) -> Fraction:
    """Strict inward floor to integer multiple of 1/denom (for subtracted W^conn only)."""
    if q < 0:
        raise ValueError("round_down_denom requires non-negative Fraction")
    return Fraction((q.numerator * denom) // q.denominator, denom)


def format_outward_decimal(q: Fraction, digits: int = 30) -> str:
    """Format non-negative Fraction rounded UP with >= digits significant and fractional digits (zero float)."""
    if q < 0:
        raise ValueError("format_outward_decimal requires non-negative Fraction")
    d = int(digits)
    if q.numerator == 0 or q.numerator >= q.denominator:
        eff_digits = d
    else:
        k = len(str(q.denominator // q.numerator)) - 1
        shift = k + 1 if q.numerator * (10 ** k) < q.denominator else k
        eff_digits = d + max(0, shift - 1)
    scale = 10 ** eff_digits
    num_scaled = (q.numerator * scale + q.denominator - 1) // q.denominator
    whole, frac = divmod(num_scaled, scale)
    return f"{whole}.{frac:0{eff_digits}d}"


def _delta_bridge(J: int, L: int, h_max: int) -> int:
    """Exact T-2 Lemma bound on Stage-II cluster merge ball: S_m <= (J*L)^{2*h_max}."""
    s = 1
    a = max(0, (L - 1) * (J - 1))
    cur = L * max(0, J - 1)
    for step in range(2 * int(h_max)):
        if step == 0:
            s += L * max(0, J - 1)
        else:
            cur *= a
            s += cur
    return s


def _local_mwd_solve(
    model: FaultBundleModel,
    interior_locs: Sequence[int],
    comp_det_mask: int,
    target_syn: int,
    t_mwd: int,
    *,
    require_footprint_subset: bool = True,
) -> dict[int, int] | None:
    """Exact bounded-weight local MWD solver over interior_locs matching target_syn."""
    if require_footprint_subset:
        valid_locs = [l for l in interior_locs if (model.footprints[l] & ~comp_det_mask) == 0]
    else:
        valid_locs = list(interior_locs)
    m = len(valid_locs)
    for w_lim in range(1, int(t_mwd) + 1):
        # Meet-in-the-middle when m large & w_lim >= 4, or direct DFS up to t_mwd
        found: list[dict[int, int]] = []

        def dfs(idx: int, rem_w: int, cur_s: int, cfg: dict[int, int]) -> bool:
            if cur_s == target_syn:
                found.append(dict(cfg))
                return True
            if rem_w == 0 or idx >= m:
                return False
            # Explore remaining indices
            for j in range(idx, m):
                loc = valid_locs[j]
                for br in range(1, 1 << model.m_bits[loc]):
                    sb = model.s_table[loc][br]
                    cfg[loc] = br
                    if dfs(j + 1, rem_w - 1, cur_s ^ sb, cfg):
                        return True
                    del cfg[loc]
            return False

        if dfs(0, w_lim, 0, {}):
            return found[0]
    return None


def interior_valid_uf_mwd(
    model: FaultBundleModel,
    syn_mask: int,
    stage1_res: dict[str, Any],
    *,
    d_lb: int,
    h_max: int | None = 1,
    enable_rollback: bool = True,
) -> dict[str, Any]:
    """Stage-II Interior-Valid UF+MWD with Stage-I neighbor rollback (T-2a)."""
    t_mwd = (int(d_lb) - 1) // 2
    hat1 = dict(stage1_res["hat"])
    s_cur = int(syn_mask) ^ model.syndrome(hat1)
    if s_cur == 0:
        return {
            "converged": True,
            "hat_total": hat1,
            "hat_obs": model.observable(hat1),
            "s_final": 0,
            "steps": 0,
            "rolled_back_locs": [],
        }

    # Initialize singleton active detector clusters from s_cur
    clusters: list[int] = []
    u = s_cur
    while u:
        lsb = u & -u
        clusters.append(lsb)
        u ^= lsb

    max_rounds = model.n_det if h_max is None else int(h_max)
    d_adj = model.det_graph_adj
    frozen: list[bool] = [False] * len(clusters)
    rolled_back: list[int] = []
    hat2_all: dict[int, int] = {}

    def _merge_touching() -> None:
        nonlocal clusters, frozen
        changed = True
        while changed:
            changed = False
            n_c = len(clusters)
            for i in range(n_c):
                if clusters[i] == 0:
                    continue
                for j in range(i + 1, n_c):
                    if clusters[j] == 0:
                        continue
                    # Merge if detector balls share detector or G^1_loc neighborhood overlaps
                    ci, cj = clusters[i], clusters[j]
                    mi_locs = 0
                    ui = ci
                    while ui:
                        lsb = ui & -ui
                        mi_locs |= model.det_adj[lsb.bit_length() - 1]
                        ui ^= lsb
                    mj_locs = 0
                    uj = cj
                    while uj:
                        lsb = uj & -uj
                        mj_locs |= model.det_adj[lsb.bit_length() - 1]
                        uj ^= lsb
                    if (ci & cj) or (mi_locs & mj_locs):
                        clusters[i] = ci | cj
                        clusters[j] = 0
                        frozen[i] = False
                        changed = True
            clusters = [c for c, f in zip(clusters, frozen) if c != 0]
            frozen = [False] * len(clusters)

    for step in range(max_rounds + 1):
        # Stage-I neighbor rollback check around each active cluster
        if enable_rollback:
            rb_done = True
            while rb_done:
                rb_done = False
                all_c = 0
                for c in clusters:
                    all_c |= c
                # Collect Stage-I committed locations touching active detectors or overlapping clusters
                to_rb: list[int] = []
                for loc, br in list(hat1.items()):
                    if br and (model.footprints[loc] & all_c):
                        to_rb.append(loc)
                if to_rb:
                    rb_done = True
                    for loc in to_rb:
                        br = hat1.pop(loc)
                        sb = model.s_table[loc][br]
                        s_cur ^= sb
                        rolled_back.append(loc)
                        # Add touched detectors as fresh bits into clusters
                        add_m = sb & s_cur
                        if add_m:
                            clusters.append(add_m)
                            frozen.append(False)
                    _merge_touching()

        # Check interior-validity & local MWD per cluster
        all_ok = True
        new_hat2: dict[int, int] = {}
        for idx, c_mask in enumerate(clusters):
            target_s = s_cur & c_mask
            if target_s == 0:
                frozen[idx] = True
                continue
            # Interior locations M_K^{int} = {l : D_l subseteq C_K}
            cand_locs = 0
            uc = c_mask
            while uc:
                lsb = uc & -uc
                cand_locs |= model.det_adj[lsb.bit_length() - 1]
                uc ^= lsb
            int_locs: list[int] = []
            ul = cand_locs
            while ul:
                lsb = ul & -ul
                l_idx = lsb.bit_length() - 1
                if (model.footprints[l_idx] & ~c_mask) == 0:
                    int_locs.append(l_idx)
                ul ^= lsb
            sol = _local_mwd_solve(model, int_locs, c_mask, target_s, t_mwd)
            if sol is None:
                all_ok = False
                frozen[idx] = False
            else:
                frozen[idx] = True
                _compose_update(new_hat2, sol)

        if all_ok and (s_cur ^ model.syndrome(new_hat2)) == 0:
            hat_tot = dict(hat1)
            _compose_update(hat_tot, new_hat2)
            return {
                "converged": True,
                "hat_total": hat_tot,
                "hat_obs": model.observable(hat_tot),
                "s_final": 0,
                "steps": step,
                "rolled_back_locs": sorted(set(rolled_back)),
            }
        if step == max_rounds:
            break
        # Grow unfrozen clusters by 1 D-hop synchronously
        for idx in range(len(clusters)):
            if not frozen[idx]:
                exp = clusters[idx]
                uc = clusters[idx]
                while uc:
                    lsb = uc & -uc
                    exp |= d_adj[lsb.bit_length() - 1]
                    uc ^= lsb
                clusters[idx] = exp
        _merge_touching()

    return {
        "converged": False,
        "hat_total": hat1,
        "hat_obs": model.observable(hat1),
        "s_final": s_cur,
        "steps": max_rounds,
        "rolled_back_locs": sorted(set(rolled_back)),
    }


def _verify_equitable_bipartite_orbits(
    model: FaultBundleModel,
    loc_orbits: Sequence[Sequence[int]],
    det_orbits: Sequence[Sequence[int]],
    q_orb: Sequence[Fraction],
) -> tuple[list[int], list[int], list[list[int]], list[list[int]]]:
    """Verify partition covers all locations & detectors cleanly and is strictly equitable."""
    M = model.n_locs
    C = model.n_det
    loc_to_orb = [-1] * M
    det_to_orb = [-1] * C
    for oi, grp in enumerate(loc_orbits):
        for l in grp:
            li = int(l)
            if not (0 <= li < M) or loc_to_orb[li] != -1:
                raise ValueError("FORGED-BIPARTITE-KP-WITNESS: invalid location orbit partition")
            loc_to_orb[li] = oi
    for oj, grp in enumerate(det_orbits):
        for c in grp:
            ci = int(c)
            if not (0 <= ci < C) or det_to_orb[ci] != -1:
                raise ValueError("FORGED-BIPARTITE-KP-WITNESS: invalid detector orbit partition")
            det_to_orb[ci] = oj
    if any(x < 0 for x in loc_to_orb) or any(x < 0 for x in det_to_orb):
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: orbit partition omits sites or detectors")
    if len(q_orb) != len(loc_orbits):
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: q_orb length mismatch")

    m_loc_orb = len(loc_orbits)
    m_det_orb = len(det_orbits)
    d_loc_to_det: list[list[int]] = [[0] * m_det_orb for _ in range(m_loc_orb)]
    d_det_to_loc: list[list[int]] = [[0] * m_loc_orb for _ in range(m_det_orb)]

    # Verify per-location q_l == q_orb[orb(l)] and identical detector-orbit histograms
    for oi, grp in enumerate(loc_orbits):
        ref_hist: list[int] | None = None
        for l in grp:
            eff_p = model.probs[l] * model.retry_factors[l]
            if eff_p != q_orb[oi]:
                raise ValueError(
                    f"FORGED-BIPARTITE-KP-WITNESS: location {l} weight {eff_p} != orbit weight {q_orb[oi]}"
                )
            hist = [0] * m_det_orb
            u = model.footprints[l]
            while u:
                lsb = u & -u
                hist[det_to_orb[lsb.bit_length() - 1]] += 1
                u ^= lsb
            if ref_hist is None:
                ref_hist = hist
            elif hist != ref_hist:
                raise ValueError(
                    f"FORGED-BIPARTITE-KP-WITNESS: location {l} breaks equitability in orbit {oi}"
                )
        d_loc_to_det[oi] = ref_hist if ref_hist is not None else [0] * m_det_orb

    # Verify detector orbit equitability
    for oj, grp in enumerate(det_orbits):
        ref_hist = None
        for c in grp:
            hist = [0] * m_loc_orb
            u = model.det_adj[c]
            while u:
                lsb = u & -u
                hist[loc_to_orb[lsb.bit_length() - 1]] += 1
                u ^= lsb
            if ref_hist is None:
                ref_hist = hist
            elif hist != ref_hist:
                raise ValueError(
                    f"FORGED-BIPARTITE-KP-WITNESS: detector {c} breaks equitability in orbit {oj}"
                )
        d_det_to_loc[oj] = ref_hist if ref_hist is not None else [0] * m_loc_orb

    return loc_to_orb, det_to_orb, d_loc_to_det, d_det_to_loc


def _connected_gint_subweights(
    model: FaultBundleModel,
    rep_loc: int,
    q_orb: Sequence[Fraction],
    loc_to_orb: Sequence[int],
    r_int: int,
    theta: Fraction,
    w_max_sub: int,
    d_int_row: Sequence[int] | None = None,
) -> Fraction:
    """Compute exact (all orders 1..w_max_sub) rooted G_int-connected subset weight at rep_loc.

    Used strictly for valid subtraction W^conn <= Phi_rep at sizes < w_fail.
    """
    if w_max_sub < 1:
        return Fraction(0, 1)
    q0 = q_orb[loc_to_orb[rep_loc]]
    if q0 == 0:
        return Fraction(0, 1)
    # Size 1: unique subset {rep_loc}
    total = theta * q0
    if w_max_sub == 1:
        return total
    if w_max_sub == 2:
        s2 = Fraction(0, 1)
        if d_int_row is not None:
            for oi, cnt in enumerate(d_int_row):
                if cnt:
                    qi = q_orb[oi]
                    if qi:
                        s2 += Fraction(cnt * qi.numerator, qi.denominator)
            return total + total * theta * s2
        nb = model.g1_ball(1 << rep_loc, int(r_int)) & ~(1 << rep_loc)
        orb_cnts: dict[int, int] = {}
        u = nb
        while u:
            lsb = u & -u
            oi = loc_to_orb[lsb.bit_length() - 1]
            orb_cnts[oi] = orb_cnts.get(oi, 0) + 1
            u ^= lsb
        for oi, cnt in orb_cnts.items():
            qi = q_orb[oi]
            if qi:
                s2 += Fraction(cnt * qi.numerator, qi.denominator)
        return total + total * theta * s2

    # Build local ball inside r_int * (w_max_sub - 1) hops to enumerate connected subsets <= w_max_sub containing rep_loc
    ball_mask = model.g1_ball(1 << rep_loc, int(r_int) * (w_max_sub - 1))
    locs = [q for q in range(model.n_locs) if (ball_mask >> q) & 1]
    loc_set = set(locs)
    adj_r: dict[int, int] = {}
    for l in locs:
        nb = model.g1_ball(1 << l, r_int) & ~(1 << l)
        m = 0
        u = nb
        while u:
            lsb = u & -u
            if (lsb.bit_length() - 1) in loc_set:
                m |= lsb
            u ^= lsb
        adj_r[l] = m

    seen: set[int] = {1 << rep_loc}
    stack: list[tuple[list[int], int, Fraction]] = [([rep_loc], 1 << rep_loc, theta * q0)]
    while stack:
        cur_list, cur_m, cur_w = stack.pop()
        if len(cur_list) >= w_max_sub:
            continue
        nbr = 0
        for l in cur_list:
            nbr |= adj_r[l]
        u = nbr & ~cur_m
        while u:
            lsb = u & -u
            nxt = lsb.bit_length() - 1
            u ^= lsb
            nm = cur_m | lsb
            if nm not in seen:
                seen.add(nm)
                nw = cur_w * theta * q_orb[loc_to_orb[nxt]]
                total += nw
                stack.append((cur_list + [nxt], nm, nw))
    return total


def _gint_orbit_degrees(
    model: FaultBundleModel,
    loc_orbits: Sequence[Sequence[int]],
    loc_to_orb: Sequence[int],
    r_int: int,
) -> list[list[int]]:
    """Compute r_int-neighborhood orbit transition counts d^{int}_{i -> i'} from orbit reps."""
    m_orb = len(loc_orbits)
    orb_masks: list[int] | None = None
    d_int: list[list[int]] = [[0] * m_orb for _ in range(m_orb)]
    for oi, grp in enumerate(loc_orbits):
        rep = grp[0]
        ball = model.g1_ball(1 << rep, r_int) & ~(1 << rep)
        if ball.bit_count() >= 2 * m_orb:
            if orb_masks is None:
                orb_masks = []
                for g in loc_orbits:
                    mk = 0
                    for l in g:
                        mk |= 1 << l
                    orb_masks.append(mk)
            d_int[oi] = [(ball & om).bit_count() for om in orb_masks]
        else:
            hist = [0] * m_orb
            u = ball
            while u:
                lsb = u & -u
                hist[loc_to_orb[lsb.bit_length() - 1]] += 1
                u ^= lsb
            d_int[oi] = hist
    return d_int


def _balanced_rat_prod(pairs: list[tuple[int, int]]) -> tuple[int, int]:
    """Balanced binary-tree rational product of unreduced `(num, den)` pairs."""
    if not pairs:
        return 1, 1
    cur = pairs
    while len(cur) > 1:
        nxt: list[tuple[int, int]] = []
        n_len = len(cur)
        for idx in range(0, n_len - 1, 2):
            a_n, a_d = cur[idx]
            b_n, b_d = cur[idx + 1]
            nxt.append((a_n * b_n, a_d * b_d))
        if n_len & 1:
            nxt.append(cur[-1])
        cur = nxt
    return cur[0]


def _prod_one_plus_int(
    vals: Sequence[Fraction],
    counts: Sequence[int],
    pow_cache: dict[tuple[int, int], tuple[int, int]] | None = None,
) -> tuple[int, int]:
    """Return exact unreduced (num, den) of prod_k (1 + vals[k]) ** counts[k] with zero intermediate gcd."""
    pairs: list[tuple[int, int]] = []
    for k, (v, cnt) in enumerate(zip(vals, counts)):
        if cnt:
            if pow_cache is not None:
                pk = (k, cnt)
                hit = pow_cache.get(pk)
                if hit is None:
                    d = v.denominator
                    s = d + v.numerator
                    hit = (s, d) if cnt == 1 else (s ** cnt, d ** cnt)
                    pow_cache[pk] = hit
                pairs.append(hit)
            else:
                d = v.denominator
                s = d + v.numerator
                pairs.append((s, d) if cnt == 1 else (s ** cnt, d ** cnt))
    return _balanced_rat_prod(pairs)


def _prod_one_plus_pairs_idx(
    nz_list: Sequence[tuple[int, int]],
    vals: Sequence[Fraction],
    pow_cache: dict[tuple[int, int], tuple[int, int]],
) -> tuple[int, int]:
    pairs: list[tuple[int, int]] = []
    for j, cnt in nz_list:
        pk = (j, cnt)
        hit = pow_cache.get(pk)
        if hit is None:
            vj = vals[j]
            d = vj.denominator
            s = d + vj.numerator
            hit = (s, d) if cnt == 1 else (s ** cnt, d ** cnt)
            pow_cache[pk] = hit
        pairs.append(hit)
    return _balanced_rat_prod(pairs)


def _ceil_rat_denom(num: int, den: int, solver_denom: int) -> Fraction:
    return Fraction((num * solver_denom + den - 1) // den, solver_denom)


def _balanced_int_prod(nums: list[int]) -> int:
    """Balanced binary-tree integer product."""
    if not nums:
        return 1
    cur = nums
    while len(cur) > 1:
        nxt: list[int] = []
        n_len = len(cur)
        for idx in range(0, n_len - 1, 2):
            nxt.append(cur[idx] * cur[idx + 1])
        if n_len & 1:
            nxt.append(cur[-1])
        cur = nxt
    return cur[0]


def _compile_row_plans(
    mat: Sequence[Sequence[int]],
) -> list[tuple[int, int, list[tuple[int, int]], list[tuple[int, int]]]]:
    """Compile (row_sum, ones_mask, extra_cols, nz_cols) plans from integer degree matrix."""
    plans: list[tuple[int, int, list[tuple[int, int]], list[tuple[int, int]]]] = []
    for row in mat:
        om = 0
        ex: list[tuple[int, int]] = []
        nz: list[tuple[int, int]] = []
        rs = 0
        for j, c in enumerate(row):
            if c:
                rs += c
                om |= 1 << j
                nz.append((j, c))
                if c > 1:
                    ex.append((j, c - 1))
        plans.append((rs, om, ex, nz))
    return plans


def _row_counts_auto(
    om: int,
    ex: Sequence[tuple[int, int]],
    nz: Sequence[tuple[int, int]],
    grp_masks: Sequence[int],
    val_id: Sequence[int],
) -> dict[int, int]:
    """Compute per-group exponent counts via sparse nz loop or bitmask intersection."""
    if len(nz) * 2 < len(grp_masks):
        by_g: dict[int, int] = {}
        for j, c in nz:
            g = val_id[j]
            by_g[g] = by_g.get(g, 0) + c
        return by_g
    counts = [(om & gm).bit_count() for gm in grp_masks]
    for j, ec in ex:
        counts[val_id[j]] += ec
    return {g: c for g, c in enumerate(counts) if c}


def _common_base_map(rc_list: Sequence[dict[int, int]]) -> dict[int, int]:
    """Return row-wise minimum positive group counts across all rows."""
    if len(rc_list) <= 1:
        return {}
    base_map = dict(rc_list[0])
    for rc in rc_list[1:]:
        if not base_map:
            break
        for g in list(base_map):
            c = rc.get(g, 0)
            if c == 0:
                del base_map[g]
            elif c < base_map[g]:
                base_map[g] = c
    return base_map


def _eval_row_products(
    vals: Sequence[Fraction],
    mat: Sequence[Sequence[int]],
    plans: Sequence[tuple[int, int, list[tuple[int, int]], list[tuple[int, int]]]] | None = None,
) -> list[tuple[int, int]]:
    """Exact rational prod_j (1 + vals[j]) ** mat[i][j] via sparse/bitmask grouping and common-base factoring."""
    m = len(vals)
    if m == 0:
        return [(1, 1) for _ in mat]
    pl = _compile_row_plans(mat) if plans is None else plans
    if not pl:
        return []
    sd_pairs = [(v.denominator + v.numerator, v.denominator) for v in vals]
    uniq_v: list[tuple[int, int]] = []
    v_map: dict[tuple[int, int], int] = {}
    val_id = [0] * m
    grp_masks: list[int] = []
    for j, key in enumerate(sd_pairs):
        gid = v_map.get(key)
        if gid is None:
            gid = len(uniq_v)
            v_map[key] = gid
            uniq_v.append(key)
            grp_masks.append(0)
        val_id[j] = gid
        grp_masks[gid] |= 1 << j
    rc_list = [_row_counts_auto(om, ex, nz, grp_masks, val_id) for _rs, om, ex, nz in pl]
    base_map = _common_base_map(rc_list)
    pow_cache: dict[tuple[int, int], tuple[int, int]] = {}

    def get_pow(g: int, c: int) -> tuple[int, int]:
        pk = (g, c)
        ph = pow_cache.get(pk)
        if ph is None:
            s, d = uniq_v[g]
            ph = (s, d) if c == 1 else (s ** c, d ** c)
            pow_cache[pk] = ph
        return ph

    if len(rc_list) >= 16:
        cmax_map: dict[int, int] = {}
        for rc in rc_list:
            for g, c in rc.items():
                if c > cmax_map.get(g, 0):
                    cmax_map[g] = c
        direct_work = sum(sum(c - base_map.get(g, 0) for g, c in rc.items() if c > base_map.get(g, 0)) for rc in rc_list)
        cmax_items = list(cmax_map.items())
        comp_work = sum(sum(cm - rc[g] if g in rc else cm for g, cm in cmax_items) for rc in rc_list)
        if comp_work * 2 < direct_work:
            s_all, d_all = _balanced_rat_prod([get_pow(g, cm) for g, cm in cmax_map.items()])
            inv_cache: dict[tuple[int, int], tuple[int, int]] = {}

            def get_inv(g: int, df: int) -> tuple[int, int]:
                pk = (g, df)
                ph = inv_cache.get(pk)
                if ph is None:
                    sn, dn = get_pow(g, df)
                    ph = (dn, sn)
                    inv_cache[pk] = ph
                return ph

            row_cache_c: dict[tuple[tuple[int, int], ...], tuple[int, int]] = {}
            out_c: list[tuple[int, int]] = []
            for rc in rc_list:
                def_sig = tuple((g, cm - rc[g]) if g in rc else (g, cm) for g, cm in cmax_items if rc.get(g, 0) < cm)
                hit = row_cache_c.get(def_sig)
                if hit is None:
                    rn, rd = _balanced_rat_prod([get_inv(g, df) for g, df in def_sig]) if def_sig else (1, 1)
                    hit = (s_all * rn, d_all * rd)
                    row_cache_c[def_sig] = hit
                out_c.append(hit)
            return out_c

    bn, bd = _balanced_rat_prod([get_pow(g, b) for g, b in base_map.items()]) if base_map else (1, 1)
    row_cache: dict[tuple[tuple[int, int], ...], tuple[int, int]] = {}
    out: list[tuple[int, int]] = []
    for rc in rc_list:
        sig = (
            tuple(sorted((g, c - base_map[g]) if g in base_map else (g, c) for g, c in rc.items() if c > base_map.get(g, 0)))
            if base_map
            else tuple(sorted(rc.items()))
        )
        hit = row_cache.get(sig)
        if hit is None:
            rn, rd = _balanced_rat_prod([get_pow(g, dc) for g, dc in sig]) if sig else (1, 1)
            hit = (bn * rn, bd * rd)
            row_cache[sig] = hit
        out.append(hit)
    return out


def _eval_kp_for_theta(
    d_loc_to_det: Sequence[Sequence[int]],
    d_det_to_loc: Sequence[Sequence[int]],
    d_int: Sequence[Sequence[int]] | None,
    q_orb: Sequence[Fraction],
    r_int: int,
    theta: Fraction,
    form: str,
    solver_denom: int,
    max_iters: int = 200,
    init_y: Sequence[Fraction] | None = None,
    plans: Sequence[tuple[int, int, list[tuple[int, int]], list[tuple[int, int]]]] | None = None,
) -> tuple[bool, list[Fraction], list[list[Fraction]] | None]:
    """Solve rounded fixed-point KP system for fixed `theta` and verify exact inequalities."""
    m_loc = len(q_orb)
    m_det = len(d_det_to_loc)
    if all(q == 0 for q in q_orb):
        return True, [Fraction(0, 1)] * m_loc, None

    tq_nums = [(theta * q).numerator for q in q_orb]
    tq_dens = [(theta * q).denominator for q in q_orb]

    if form == "gint_quotient":
        assert d_int is not None
        denom_int = int(solver_denom)
        plans = _compile_row_plans(d_int) if plans is None else plans
        pow_d: dict[int, int] = {}
        row_dens: list[int] = []
        for i in range(m_loc):
            rs = plans[i][0]
            pd = pow_d.get(rs)
            if pd is None:
                pd = denom_int ** rs
                pow_d[rs] = pd
            row_dens.append(tq_dens[i] * pd)
        if init_y is not None:
            a = [(yi.numerator * denom_int + yi.denominator - 1) // yi.denominator for yi in init_y]
        else:
            a = [(tq_nums[i] * denom_int + tq_dens[i] - 1) // tq_dens[i] for i in range(m_loc)]
        hist: list[list[int]] = []
        for it in range(max_iters):
            s_vec = [denom_int + aj for aj in a]
            uniq_s: list[int] = []
            s_map: dict[int, int] = {}
            s_id = [0] * m_loc
            grp_masks: list[int] = []
            for j, sv in enumerate(s_vec):
                gid = s_map.get(sv)
                if gid is None:
                    gid = len(uniq_s)
                    s_map[sv] = gid
                    uniq_s.append(sv)
                    grp_masks.append(0)
                s_id[j] = gid
                grp_masks[gid] |= 1 << j
            rc_list = [_row_counts_auto(om, ex, nz, grp_masks, s_id) for _rs, om, ex, nz in plans]
            base_map = _common_base_map(rc_list)
            pcache: dict[tuple[int, int], int] = {}

            def get_ipow(g: int, c: int) -> int:
                pk = (g, c)
                ph = pcache.get(pk)
                if ph is None:
                    sv = uniq_s[g]
                    ph = sv if c == 1 else (sv ** c)
                    pcache[pk] = ph
                return ph

            base_p = _balanced_int_prod([get_ipow(g, b) for g, b in base_map.items()]) if base_map else 1
            rcache: dict[tuple[tuple[int, int], ...], int] = {}
            nxt_cache: dict[tuple[int, int, tuple[tuple[int, int], ...]], int] = {}
            nxt = [0] * m_loc
            for i, rc in enumerate(rc_list):
                sig = (
                    tuple(sorted((g, c - base_map[g]) if g in base_map else (g, c) for g, c in rc.items() if c > base_map.get(g, 0)))
                    if base_map
                    else tuple(sorted(rc.items()))
                )
                nk = (tq_nums[i], tq_dens[i], sig)
                nv = nxt_cache.get(nk)
                if nv is None:
                    res_p = rcache.get(sig)
                    if res_p is None:
                        res_p = _balanced_int_prod([get_ipow(g, dc) for g, dc in sig]) if sig else 1
                        rcache[sig] = res_p
                    p_num = base_p * res_p
                    rnum = tq_nums[i] * p_num
                    rden = row_dens[i]
                    if rnum > 8 * rden:
                        return False, [], None
                    nv = (rnum * denom_int + rden - 1) // rden
                    nxt_cache[nk] = nv
                nxt[i] = nv
            if nxt == a:
                a = nxt
                break
            if init_y is not None and denom_int >= 10**10 and len(hist) >= 2 and (it % 3) == 2:
                a0 = hist[-2]
                a1 = hist[-1]
                a2 = nxt
                acc: list[int] = []
                ok_acc = True
                for i in range(m_loc):
                    da1 = a1[i] - a0[i]
                    da2 = a2[i] - a1[i]
                    dd = da2 - da1
                    if dd != 0 and ((da1 > 0 and dd < 0) or (da1 < 0 and dd > 0)):
                        aj = a0[i] - (da1 * da1) // dd
                        if 0 < aj <= 8 * denom_int:
                            acc.append(aj)
                        elif aj <= 0:
                            acc.append(a2[i])
                        else:
                            ok_acc = False
                            break
                    else:
                        acc.append(a2[i])
                if ok_acc:
                    a = acc
                    hist.clear()
                    continue
            hist.append(nxt)
            if len(hist) > 3:
                hist.pop(0)
            a = nxt
        y = [Fraction(ai, denom_int) for ai in a]
        prods_v = _eval_row_products(y, d_int, plans=plans)
        for i in range(m_loc):
            p_num, p_den = prods_v[i]
            if y[i].numerator * (tq_dens[i] * p_den) < (tq_nums[i] * p_num) * y[i].denominator:
                return False, [], None
        return True, y, None

    nz_l2d = [[(j, d_loc_to_det[i][j]) for j in range(m_det) if d_loc_to_det[i][j]] for i in range(m_loc)]
    nz_d2l = [[(i, d_det_to_loc[j][i]) for i in range(m_loc) if d_det_to_loc[j][i]] for j in range(m_det)]

    if form == "bipartite_r1":
        if r_int != 1:
            raise ValueError("bipartite_r1 strictly requires r_int == 1")
        y = (
            list(init_y)
            if init_y is not None
            else [round_up_denom(theta * q_orb[i], solver_denom) for i in range(m_loc)]
        )
        z = [Fraction(0, 1)] * m_det
        for _ in range(max_iters):
            nxt_z: list[Fraction] = []
            yc: dict[tuple[int, int], tuple[int, int]] = {}
            for j in range(m_det):
                p_num, p_den = _prod_one_plus_pairs_idx(nz_d2l[j], y, yc)
                dnum = p_num - p_den
                if dnum > 8 * p_den:
                    return False, [], None
                nxt_z.append(_ceil_rat_denom(dnum, p_den, solver_denom))
            nxt_y: list[Fraction] = []
            zc: dict[tuple[int, int], tuple[int, int]] = {}
            for i in range(m_loc):
                p_num, p_den = _prod_one_plus_pairs_idx(nz_l2d[i], nxt_z, zc)
                rnum = tq_nums[i] * p_num
                rden = tq_dens[i] * p_den
                if rnum > 8 * rden:
                    return False, [], None
                nxt_y.append(_ceil_rat_denom(rnum, rden, solver_denom))
            if nxt_y == y and nxt_z == z:
                z = nxt_z
                y = nxt_y
                break
            z = nxt_z
            y = nxt_y
        yc_v: dict[tuple[int, int], tuple[int, int]] = {}
        for j in range(m_det):
            p_num, p_den = _prod_one_plus_int(y, d_det_to_loc[j], yc_v)
            if z[j].numerator * p_den < (p_num - p_den) * z[j].denominator:
                return False, [], None
        zc_v: dict[tuple[int, int], tuple[int, int]] = {}
        for i in range(m_loc):
            p_num, p_den = _prod_one_plus_int(z, d_loc_to_det[i], zc_v)
            if y[i].numerator * (tq_dens[i] * p_den) < (tq_nums[i] * p_num) * y[i].denominator:
                return False, [], None
        return True, y, [z]

    if form == "bipartite_r_int":
        y = (
            list(init_y)
            if init_y is not None
            else [round_up_denom(theta * q_orb[i], solver_denom) for i in range(m_loc)]
        )
        z_layers = [[Fraction(0, 1)] * m_det for _ in range(r_int)]
        w_layers = [[Fraction(0, 1)] * m_loc for _ in range(r_int)]
        for _ in range(max_iters):
            prev_y = list(y)
            prev_z0 = list(z_layers[0])
            for m in range(r_int - 1, -1, -1):
                if m == r_int - 1:
                    w_layers[m] = list(y)
                else:
                    zm1 = z_layers[m + 1]
                    wm = w_layers[m]
                    zmc: dict[tuple[int, int], tuple[int, int]] = {}
                    for i in range(m_loc):
                        p_num, p_den = _prod_one_plus_pairs_idx(nz_l2d[i], zm1, zmc)
                        yi = y[i]
                        wnum = yi.numerator * p_den + (p_num - p_den) * yi.denominator
                        wden = yi.denominator * p_den
                        if wnum > 8 * wden:
                            return False, [], None
                        wm[i] = _ceil_rat_denom(wnum, wden, solver_denom)
                wm = w_layers[m]
                zm = z_layers[m]
                wmc: dict[tuple[int, int], tuple[int, int]] = {}
                for j in range(m_det):
                    p_num, p_den = _prod_one_plus_pairs_idx(nz_d2l[j], wm, wmc)
                    dnum = p_num - p_den
                    if dnum > 8 * p_den:
                        return False, [], None
                    zm[j] = _ceil_rat_denom(dnum, p_den, solver_denom)
            nxt_y = []
            z0 = z_layers[0]
            z0c: dict[tuple[int, int], tuple[int, int]] = {}
            for i in range(m_loc):
                p_num, p_den = _prod_one_plus_pairs_idx(nz_l2d[i], z0, z0c)
                rnum = tq_nums[i] * p_num
                rden = tq_dens[i] * p_den
                if rnum > 8 * rden:
                    return False, [], None
                nxt_y.append(_ceil_rat_denom(rnum, rden, solver_denom))
            y = nxt_y
            if y == prev_y and z_layers[0] == prev_z0:
                break
        for m in range(r_int - 1, -1, -1):
            wm = w_layers[m]
            zmc_v: dict[tuple[int, int], tuple[int, int]] = {}
            for i in range(m_loc):
                if m == r_int - 1:
                    if wm[i] < y[i]:
                        return False, [], None
                else:
                    p_num, p_den = _prod_one_plus_int(z_layers[m + 1], d_loc_to_det[i], zmc_v)
                    yi = y[i]
                    wnum = yi.numerator * p_den + (p_num - p_den) * yi.denominator
                    wden = yi.denominator * p_den
                    if wm[i].numerator * wden < wnum * wm[i].denominator:
                        return False, [], None
            zm = z_layers[m]
            wmc_v: dict[tuple[int, int], tuple[int, int]] = {}
            for j in range(m_det):
                p_num, p_den = _prod_one_plus_int(wm, d_det_to_loc[j], wmc_v)
                if zm[j].numerator * p_den < (p_num - p_den) * zm[j].denominator:
                    return False, [], None
        z0c_v: dict[tuple[int, int], tuple[int, int]] = {}
        for i in range(m_loc):
            p_num, p_den = _prod_one_plus_int(z_layers[0], d_loc_to_det[i], z0c_v)
            if y[i].numerator * (tq_dens[i] * p_den) < (tq_nums[i] * p_num) * y[i].denominator:
                return False, [], None
        return True, y, z_layers

    raise ValueError(f"unsupported KP form {form!r}")

def solve_orbit_bipartite_kp(
    model: FaultBundleModel,
    cfg: StageIConfig,
    *,
    stage1_receipt: dict[str, Any] | None = None,
    noise_model: str = "local-stochastic",
    form: str = "gint_quotient",
    loc_orbits: Sequence[Sequence[int]] | None = None,
    det_orbits: Sequence[Sequence[int]] | None = None,
    theta: Fraction | int | str | None = None,
    sub_order: int = 2,
    solver_denom: int = 10**12,
) -> dict[str, Any]:
    """Compute certified analytical upper bound U(p) >= Pr[logical failure] via orbit KP.

    Strict T-2 guarantees:
      - `q_l = p_l * retry_factors[l]` with ZERO `(1-p)` factors under `local-stochastic`.
      - `w_fail = cfg.w_min_surv(model) = t_core + 1`.
      - `r_int = cfg.r_int = max(r_trap, 2*r_ball - 1) + 1`.
      - Subtracts only exact G_int-connected low-order weight sums `W^conn` (`<= sub_order < w_fail`).
      - Returns exact Fraction `ler_hi_exact`, `dec30`, and `dec60` outward decimal strings.
    """
    nm = str(noise_model).lower()
    if nm not in ("local-stochastic", "ls", "iid-dep"):
        raise ValueError(f"INVALID-NOISE-MODEL: {noise_model!r}")
    # Normalize LS/IID-Dep: never use global (1-p)^M on non-complete G_int!
    w_fail = cfg.w_min_surv(model)
    r_int = cfg.r_int

    if stage1_receipt is not None:
        if stage1_receipt.get("schema") == SCHEMA_STAGE1_D2:
            verify_stage1_d2_completeness(model, cfg, stage1_receipt)
        s1_claim = stage1_receipt.get("claim", stage1_receipt)
        if int(s1_claim.get("w_min_surv", -1)) != w_fail or int(s1_claim.get("r_int", -1)) != r_int:
            raise ValueError("STAGE1-KP-BINDING-MISMATCH: Stage-I w_min_surv/r_int diverges from KP")

    lo_orbs = [[i] for i in range(model.n_locs)] if loc_orbits is None else [list(g) for g in loc_orbits]
    dt_orbs = [[j] for j in range(model.n_det)] if det_orbits is None else [list(g) for g in det_orbits]
    q_orb = [model.probs[grp[0]] * model.retry_factors[grp[0]] for grp in lo_orbs]

    loc_to_orb, det_to_orb, d_l2d, d_d2l = _verify_equitable_bipartite_orbits(model, lo_orbs, dt_orbs, q_orb)
    d_int = _gint_orbit_degrees(model, lo_orbs, loc_to_orb, r_int) if form == "gint_quotient" else None
    d_plans = _compile_row_plans(d_int) if d_int is not None else None

    if all(q == 0 for q in q_orb) and model.exhaustion_budget == 0:
        zero_f = Fraction(0, 1)
        return {
            "schema": SCHEMA_PERCOLATION,
            "bootloops": bootloops_provenance("ftqc_non_css"),
            "claim": {
                "model": model.name,
                "noise_model": nm,
                "form": form,
                "d_lb": cfg.d_lb,
                "t_core": cfg.t_core,
                "w_fail": w_fail,
                "r_comp": cfg.r_comp,
                "r_int": r_int,
                "theta": "1/1",
                "sub_order": min(int(sub_order), max(0, w_fail - 1)),
                "ler_hi_exact": "0/1",
                "ler_hi_dec30": format_outward_decimal(zero_f, 30),
                "ler_hi_dec60": format_outward_decimal(zero_f, 60),
                "exhaustion_budget": "0/1",
            },
            "witness": {
                "loc_orbits": lo_orbs,
                "det_orbits": dt_orbs,
                "q_orb": [str(q) for q in q_orb],
                "y_orb": ["0/1"] * len(lo_orbs),
                "w_conn_orb": ["0/1"] * len(lo_orbs),
                "z_layers": (
                    None
                    if form == "gint_quotient"
                    else [["0/1"] * len(dt_orbs) for _ in range(1 if form == "bipartite_r1" else r_int)]
                ),
                "d_loc_to_det": d_l2d,
                "d_det_to_loc": d_d2l,
                "d_int": d_int,
                "solver_denom": solver_denom,
            },
        }

    # Find strong valid theta >= 1 using fast coarse precision, then polish on precision ladder
    search_denom = min(int(solver_denom), 10**5)
    if theta is not None:
        th_cands = [(_to_fraction(theta, "theta"), None)]
        if th_cands[0][0] < 1:
            raise ValueError("theta must be >= 1")
    else:
        max_q = max(q_orb)
        th_grid = [Fraction(1, 1)]
        for exp in range(1, 32):
            cand = Fraction(1 << exp, 1)
            th_grid.append(cand)
            if cand * max_q > Fraction(1, 1):
                break
        best_ok: tuple[Fraction, list[Fraction] | None, list[list[Fraction]] | None] = (Fraction(1, 1), None, None)
        for idx_tc, tc in enumerate(th_grid):
            ok, yv, zv = _eval_kp_for_theta(d_l2d, d_d2l, d_int, q_orb, r_int, tc, form, search_denom, max_iters=60, plans=d_plans)
            if ok:
                best_ok = (tc, yv, zv)
            else:
                if idx_tc > 0 and best_ok[1] is not None:
                    lo = best_ok[0]
                    hi = tc
                    for _ in range(7):
                        mid = (lo + hi) * Fraction(1, 2)
                        if mid <= lo:
                            break
                        ok_m, y_m, z_m = _eval_kp_for_theta(
                            d_l2d, d_d2l, d_int, q_orb, r_int, mid, form, search_denom, max_iters=60, plans=d_plans
                        )
                        if ok_m:
                            best_ok = (mid, y_m, z_m)
                            lo = mid
                        else:
                            hi = mid
                break
        if best_ok[1] is None:
            th_cands = []
        else:
            th_edge = best_ok[0]
            seen_th: set[Fraction] = set()
            th_cands = []
            ratios = (
                (
                    (15, 16, None),
                    (7, 8, None),
                    (3, 4, None),
                    (1, 2, None),
                    (1, 1, best_ok[1]),
                )
                if len(lo_orbs) >= 256
                else (
                    (63, 64, None),
                    (31, 32, None),
                    (15, 16, None),
                    (7, 8, None),
                    (3, 4, None),
                    (1, 2, None),
                    (1, 1, best_ok[1]),
                )
            )
            for num_s, den_s, cy in ratios:
                th_try = max(Fraction(1, 1), th_edge * Fraction(num_s, den_s))
                if th_try not in seen_th:
                    seen_th.add(th_try)
                    th_cands.append((th_try, cy))
            if Fraction(1, 1) not in seen_th:
                th_cands.append((Fraction(1, 1), None))

    best_bound: Fraction | None = None
    best_payload: dict[str, Any] | None = None
    w_sub = min(int(sub_order), max(0, w_fail - 1))

    for cand_idx, (th, coarse_y) in enumerate(th_cands):
        tight_edge = (theta is None) and (len(lo_orbs) < 256) and (len(th_cands) > 1) and (cand_idx < 2)
        if int(solver_denom) <= search_denom:
            ok, y_orb, z_layers = _eval_kp_for_theta(
                d_l2d, d_d2l, d_int, q_orb, r_int, th, form, solver_denom, max_iters=500, plans=d_plans
            )
        else:
            cy0 = coarse_y
            if cy0 is None:
                c_cap = 90 if tight_edge else (60 if len(lo_orbs) >= 256 else 180)
                ok0, cy0, _ = _eval_kp_for_theta(
                    d_l2d, d_d2l, d_int, q_orb, r_int, th, form, search_denom, max_iters=c_cap, plans=d_plans
                )
                if not ok0:
                    continue
            rungs = [d for d in (10**10, 10**20, 10**40) if search_denom < d < int(solver_denom)] + [int(solver_denom)]
            cur_y = list(cy0)
            prev_d = search_denom
            ok = True
            y_orb = []
            z_layers = None
            rung_cap = 90 if tight_edge else (60 if len(lo_orbs) >= 256 else 180)
            for d_rung in rungs:
                seed_y = [
                    max(
                        round_up_denom(th * q_orb[i], d_rung),
                        round_down_denom(max(Fraction(0, 1), cur_y[i] - Fraction(10, prev_d)), d_rung),
                    )
                    for i in range(len(q_orb))
                ]
                ok, y_orb, z_layers = _eval_kp_for_theta(
                    d_l2d, d_d2l, d_int, q_orb, r_int, th, form, d_rung, max_iters=rung_cap, init_y=seed_y, plans=d_plans
                )
                if not ok and not tight_edge and len(lo_orbs) < 256:
                    ok, y_orb, z_layers = _eval_kp_for_theta(
                        d_l2d, d_d2l, d_int, q_orb, r_int, th, form, d_rung, max_iters=160, plans=d_plans
                    )
                if not ok:
                    break
                cur_y = y_orb
                prev_d = d_rung
        if not ok:
            continue
        if best_payload is not None:
            # Keep 63/64 or stop after finding first clean interior optimum
            pass
        inv_th_w = (th ** (-w_fail))
        w_conn_orb: list[Fraction] = []
        tot_u = model.exhaustion_budget
        for oi, grp in enumerate(lo_orbs):
            rep = grp[0]
            wc = _connected_gint_subweights(model, rep, q_orb, loc_to_orb, r_int, th, w_sub, d_int_row=(d_int[oi] if d_int is not None else None))
            wc_dn = round_down_denom(wc, solver_denom) if solver_denom else wc
            # Excess rooted mass after exact W^conn subtraction
            rem = y_orb[oi] - wc_dn
            if rem < 0:
                rem = Fraction(0, 1)
            w_conn_orb.append(wc_dn)
            term = Fraction(len(grp), 1) * inv_th_w * rem
            tot_u += term
        # Keep u_out exact Fraction (or round at high out_denom >= 10^65) so O(p^w_fail) scaling <1e-12 is preserved
        u_out = tot_u
        if best_bound is None or u_out < best_bound:
            best_bound = u_out
            best_payload = {
                "theta": th,
                "y_orb": y_orb,
                "w_conn_orb": w_conn_orb,
                "z_layers": z_layers,
                "u_out": u_out,
            }
        if theta is None:
            break

    if best_payload is None:
        raise ValueError(
            f"KP-INFEASIBLE: percolation KP did not converge at p_max={max(q_orb)} for form={form}"
        )

    u_val = best_payload["u_out"]
    return {
        "schema": SCHEMA_PERCOLATION,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "model": model.name,
            "noise_model": nm,
            "form": form,
            "d_lb": cfg.d_lb,
            "t_core": cfg.t_core,
            "w_fail": w_fail,
            "r_trap": cfg.r_trap,
            "r_ball": cfg.r_ball,
            "r_comp": cfg.r_comp,
            "r_int": r_int,
            "theta": f"{best_payload['theta'].numerator}/{best_payload['theta'].denominator}",
            "sub_order": w_sub,
            "ler_hi_exact": f"{u_val.numerator}/{u_val.denominator}",
            "ler_hi_dec30": format_outward_decimal(u_val, 30),
            "ler_hi_dec60": format_outward_decimal(u_val, 60),
            "exhaustion_budget": f"{model.exhaustion_budget.numerator}/{model.exhaustion_budget.denominator}",
            "stage1_sha256": digest(stage1_receipt["claim"]) if stage1_receipt is not None else "",
            **(
                {"stage1_d2_cert": stage1_receipt}
                if (stage1_receipt is not None and stage1_receipt.get("schema") == SCHEMA_STAGE1_D2)
                else {}
            ),
        },
        "witness": {
            "loc_orbits": lo_orbs,
            "det_orbits": dt_orbs,
            "q_orb": [f"{q.numerator}/{q.denominator}" for q in q_orb],
            "y_orb": [f"{yv.numerator}/{yv.denominator}" for yv in best_payload["y_orb"]],
            "w_conn_orb": [f"{wv.numerator}/{wv.denominator}" for wv in best_payload["w_conn_orb"]],
            "z_layers": (
                [[f"{zv.numerator}/{zv.denominator}" for zv in layer] for layer in best_payload["z_layers"]]
                if best_payload["z_layers"] is not None
                else None
            ),
            "d_loc_to_det": d_l2d,
            "d_det_to_loc": d_d2l,
            "d_int": d_int,
            "solver_denom": solver_denom,
        },
    }


def verify_bipartite_perc_witness(
    model: FaultBundleModel,
    cfg: StageIConfig,
    receipt: dict[str, Any],
    *,
    stage1_receipt: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Fail-closed <50ms pure-Python exact rational verifier for percolation KP witnesses."""
    if not isinstance(receipt, dict):
        raise ValueError("INVALID-SCHEMA: percolation receipt must be a JSON object")
    reject_floats(receipt, "percolation_receipt")
    if receipt.get("schema") not in (SCHEMA_PERCOLATION, SCHEMA_PERCOLATION_V2):
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_PERCOLATION!r} or {SCHEMA_PERCOLATION_V2!r}")
    claim = receipt["claim"]
    wit = receipt["witness"]
    if not isinstance(claim, dict) or not isinstance(wit, dict):
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: claim and witness must be objects")
    if claim.get("model") != model.name:
        raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: model {claim.get('model')!r} != {model.name!r}")

    w_fail = claim.get("w_fail")
    r_int = claim.get("r_int")
    t_core_cl = claim.get("t_core")
    d_lb_cl = claim.get("d_lb")
    if any(type(v) is not int for v in (w_fail, r_int, t_core_cl, d_lb_cl)):
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: w_fail/r_int/t_core/d_lb must be exact ints")
    if d_lb_cl != cfg.d_lb:
        raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: claim.d_lb {d_lb_cl} != {cfg.d_lb}")
    if w_fail != cfg.w_min_surv(model) or r_int != cfg.r_int or t_core_cl != cfg.t_core:
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: w_fail/r_int/t_core fails Stage-I invariant")
    if stage1_receipt is not None:
        if stage1_receipt.get("schema") == SCHEMA_STAGE1_D2:
            verify_stage1_d2_completeness(model, cfg, stage1_receipt)
        s1_sha = digest(stage1_receipt["claim"])
        if claim.get("stage1_sha256") != s1_sha:
            raise ValueError("STAGE1-KP-BINDING-MISMATCH: Stage-I receipt sha256 mismatch")
    elif isinstance(claim.get("stage1_d2_cert"), dict):
        d2c = claim["stage1_d2_cert"]
        verify_stage1_d2_completeness(model, cfg, d2c)
        if claim.get("stage1_sha256") != digest(d2c["claim"]):
            raise ValueError("STAGE1-KP-BINDING-MISMATCH: embedded stage1_d2_cert sha256 mismatch")

    theta = _to_fraction(claim["theta"], "theta")
    if theta < 1:
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: theta < 1")

    lo_orbs = wit["loc_orbits"]
    dt_orbs = wit["det_orbits"]
    q_orb = [_to_fraction(s, "q_orb") for s in wit["q_orb"]]
    y_orb = [_to_fraction(s, "y_orb") for s in wit["y_orb"]]
    w_conn_orb = [_to_fraction(s, "w_conn_orb") for s in wit["w_conn_orb"]]

    loc_to_orb, _, d_l2d, d_d2l = _verify_equitable_bipartite_orbits(model, lo_orbs, dt_orbs, q_orb)
    if wit["d_loc_to_det"] != d_l2d or wit["d_det_to_loc"] != d_d2l:
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: bipartite quotient degree matrix tampered")

    form = str(claim["form"])
    tq_list = [theta * q for q in q_orb]
    d_int_mat: list[list[int]] | None = None
    if form == "gint_quotient":
        d_int = _gint_orbit_degrees(model, lo_orbs, loc_to_orb, r_int)
        d_int_mat = d_int
        if wit.get("d_int") != d_int:
            raise ValueError("FORGED-BIPARTITE-KP-WITNESS: G_int orbit matrix tampered")
        prods_v = _eval_row_products(y_orb, d_int)
        for i in range(len(lo_orbs)):
            p_num, p_den = prods_v[i]
            if y_orb[i].numerator * (tq_list[i].denominator * p_den) < (tq_list[i].numerator * p_num) * y_orb[i].denominator:
                raise ValueError(
                    f"FORGED-BIPARTITE-KP-WITNESS: KP inequality violated at G_int orbit {i}"
                )
    elif form == "bipartite_r1":
        if r_int != 1 or not wit.get("z_layers"):
            raise ValueError("FORGED-BIPARTITE-KP-WITNESS: invalid bipartite_r1 witness")
        z = [_to_fraction(s, "z") for s in wit["z_layers"][0]]
        yc_v: dict[tuple[int, int], tuple[int, int]] = {}
        for j in range(len(dt_orbs)):
            p_num, p_den = _prod_one_plus_int(y_orb, d_d2l[j], yc_v)
            if z[j].numerator * p_den < (p_num - p_den) * z[j].denominator:
                raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: det orbit {j} z inequality fails")
        zc_v: dict[tuple[int, int], tuple[int, int]] = {}
        for i in range(len(lo_orbs)):
            p_num, p_den = _prod_one_plus_int(z, d_l2d[i], zc_v)
            if y_orb[i].numerator * (tq_list[i].denominator * p_den) < (tq_list[i].numerator * p_num) * y_orb[i].denominator:
                raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: loc orbit {i} y inequality fails")
    elif form == "bipartite_r_int":
        z_layers = [[_to_fraction(s, "z") for s in row] for row in (wit.get("z_layers") or [])]
        if len(z_layers) != r_int:
            raise ValueError("FORGED-BIPARTITE-KP-WITNESS: wrong z_layers count")
        w_nums: list[list[int]] = [[0] * len(lo_orbs) for _ in range(r_int)]
        w_dens: list[list[int]] = [[1] * len(lo_orbs) for _ in range(r_int)]
        for m in range(r_int - 1, -1, -1):
            for i in range(len(lo_orbs)):
                yi = y_orb[i]
                if m == r_int - 1:
                    w_nums[m][i] = yi.numerator
                    w_dens[m][i] = yi.denominator
                else:
                    p_num, p_den = _prod_one_plus_int(z_layers[m + 1], d_l2d[i])
                    w_nums[m][i] = yi.numerator * p_den + (p_num - p_den) * yi.denominator
                    w_dens[m][i] = yi.denominator * p_den
            for j in range(len(dt_orbs)):
                p_num, p_den = 1, 1
                for i, cnt in enumerate(d_d2l[j]):
                    if cnt:
                        d = w_dens[m][i]
                        s = d + w_nums[m][i]
                        p_num *= s if cnt == 1 else (s ** cnt)
                        p_den *= d if cnt == 1 else (d ** cnt)
                if z_layers[m][j].numerator * p_den < (p_num - p_den) * z_layers[m][j].denominator:
                    raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: layer {m} det {j} fails")
        for i in range(len(lo_orbs)):
            p_num, p_den = _prod_one_plus_int(z_layers[0], d_l2d[i])
            if y_orb[i].numerator * (tq_list[i].denominator * p_den) < (tq_list[i].numerator * p_num) * y_orb[i].denominator:
                raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: root loc {i} y fails")
    else:
        raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: unknown form {form!r}")

    # Verify exact connected low-order subtraction & total upper bound
    sub_order = int(claim["sub_order"])
    if sub_order > max(0, w_fail - 1):
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: sub_order >= w_fail forbidden")
    inv_th_w = theta ** (-w_fail)
    tot_u = _to_fraction(claim["exhaustion_budget"], "exhaustion_budget")
    if tot_u != model.exhaustion_budget:
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: exhaustion_budget mismatch")
    for oi, grp in enumerate(lo_orbs):
        wc_exact = _connected_gint_subweights(model, grp[0], q_orb, loc_to_orb, r_int, theta, sub_order, d_int_row=(d_int_mat[oi] if d_int_mat is not None else None))
        if w_conn_orb[oi] > wc_exact:
            raise ValueError(
                f"FORGED-BIPARTITE-KP-WITNESS: subtracted W^conn {w_conn_orb[oi]} exceeds exact {wc_exact}"
            )
        rem = y_orb[oi] - w_conn_orb[oi]
        if rem < 0:
            rem = Fraction(0, 1)
        tot_u += Fraction(len(grp), 1) * inv_th_w * rem

    ler_claimed = _to_fraction(claim["ler_hi_exact"], "ler_hi_exact")
    if ler_claimed < tot_u:
        raise ValueError(
            f"FORGED-BIPARTITE-KP-WITNESS: claimed ler_hi={ler_claimed} < verified {tot_u}"
        )
    if all(q == 0 for q in q_orb) and model.exhaustion_budget == 0 and ler_claimed != 0:
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: U(0/1) must equal 0/1")

    return {
        "verified": True,
        "w_fail": w_fail,
        "r_int": r_int,
        "ler_hi_exact": f"{ler_claimed.numerator}/{ler_claimed.denominator}",
        "dec30": format_outward_decimal(ler_claimed, 30),
        "dec60": format_outward_decimal(ler_claimed, 60),
    }
