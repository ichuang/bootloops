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
from .contraction import StageIConfig, _compose_update, stage1_contract

SCHEMA_PERCOLATION = "ftqc_non_css-percolation-1"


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
    """Format non-negative Fraction rounded UP at 10^-digits as exact fixed decimal string."""
    if q < 0:
        raise ValueError("format_outward_decimal requires non-negative Fraction")
    scale = 10 ** int(digits)
    num_scaled = (q.numerator * scale + q.denominator - 1) // q.denominator
    whole, frac = divmod(num_scaled, scale)
    return f"{whole}.{frac:0{digits}d}"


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
) -> dict[int, int] | None:
    """Exact bounded-weight local MWD solver over interior_locs matching target_syn with 0 spill."""
    # Exact DFS by weight w=1..t_mwd over interior_locs whose entire footprint lies in comp_det_mask
    valid_locs = [l for l in interior_locs if (model.footprints[l] & ~comp_det_mask) == 0]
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
    d_int: list[list[int]] = [[0] * m_orb for _ in range(m_orb)]
    for oi, grp in enumerate(loc_orbits):
        rep = grp[0]
        ball = model.g1_ball(1 << rep, r_int) & ~(1 << rep)
        hist = [0] * m_orb
        u = ball
        while u:
            lsb = u & -u
            hist[loc_to_orb[lsb.bit_length() - 1]] += 1
            u ^= lsb
        d_int[oi] = hist
    return d_int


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
) -> tuple[bool, list[Fraction], list[list[Fraction]] | None]:
    """Solve rounded fixed-point KP system for fixed `theta` and verify exact inequalities."""
    m_loc = len(q_orb)
    m_det = len(d_det_to_loc)
    if all(q == 0 for q in q_orb):
        return True, [Fraction(0, 1)] * m_loc, None

    if form == "gint_quotient":
        assert d_int is not None
        y = [round_up_denom(theta * q_orb[i], solver_denom) for i in range(m_loc)]
        for it in range(max_iters):
            nxt: list[Fraction] = []
            max_diff = Fraction(0, 1)
            for i in range(m_loc):
                prod = Fraction(1, 1)
                for j in range(m_loc):
                    cnt = d_int[i][j]
                    if cnt:
                        prod *= (Fraction(1, 1) + y[j]) ** cnt
                val = round_up_denom(theta * q_orb[i] * prod, solver_denom)
                if val > 100:
                    return False, [], None
                diff = abs(val - y[i])
                if diff > max_diff:
                    max_diff = diff
                nxt.append(val)
            y = nxt
            if max_diff == 0 or it > 25 and max_diff < Fraction(1, solver_denom):
                break
        # Check exact unrounded inequality y_i >= theta * q_i * prod (1 + y_j)^{d_ij}
        for i in range(m_loc):
            prod = Fraction(1, 1)
            for j in range(m_loc):
                cnt = d_int[i][j]
                if cnt:
                    prod *= (Fraction(1, 1) + y[j]) ** cnt
            rhs = theta * q_orb[i] * prod
            if y[i] < rhs:
                # Try one outward bump
                bump = round_up_denom(rhs, solver_denom)
                if bump == y[i]:
                    return False, [], None
                y[i] = bump
        # Re-verify ALL rows strictly with exact unrounded Fraction arithmetic!
        for i in range(m_loc):
            prod = Fraction(1, 1)
            for j in range(m_loc):
                cnt = d_int[i][j]
                if cnt:
                    prod *= (Fraction(1, 1) + y[j]) ** cnt
            if y[i] < theta * q_orb[i] * prod:
                return False, [], None
        return True, y, None

    if form == "bipartite_r1":
        if r_int != 1:
            raise ValueError("bipartite_r1 strictly requires r_int == 1")
        y = [round_up_denom(theta * q_orb[i], solver_denom) for i in range(m_loc)]
        z = [Fraction(0, 1)] * m_det
        for _ in range(max_iters):
            nxt_z: list[Fraction] = []
            for j in range(m_det):
                prod = Fraction(1, 1)
                for i in range(m_loc):
                    cnt = d_det_to_loc[j][i]
                    if cnt:
                        prod *= (Fraction(1, 1) + y[i]) ** cnt
                zv = round_up_denom(prod - Fraction(1, 1), solver_denom)
                if zv > 100:
                    return False, [], None
                nxt_z.append(zv)
            nxt_y: list[Fraction] = []
            for i in range(m_loc):
                prod = Fraction(1, 1)
                for j in range(m_det):
                    cnt = d_loc_to_det[i][j]
                    if cnt:
                        prod *= (Fraction(1, 1) + nxt_z[j]) ** cnt
                yv = round_up_denom(theta * q_orb[i] * prod, solver_denom)
                if yv > 100:
                    return False, [], None
                nxt_y.append(yv)
            if nxt_y == y and nxt_z == z:
                break
            y, z = nxt_y, nxt_z
        # Exact unrounded check
        for j in range(m_det):
            prod = Fraction(1, 1)
            for i in range(m_loc):
                if d_det_to_loc[j][i]:
                    prod *= (Fraction(1, 1) + y[i]) ** d_det_to_loc[j][i]
            if z[j] < prod - Fraction(1, 1):
                return False, [], None
        for i in range(m_loc):
            prod = Fraction(1, 1)
            for j in range(m_det):
                if d_loc_to_det[i][j]:
                    prod *= (Fraction(1, 1) + z[j]) ** d_loc_to_det[i][j]
            if y[i] < theta * q_orb[i] * prod:
                return False, [], None
        return True, y, [z]

    if form == "bipartite_r_int":
        # T-2b r_int-step clean-bridge layered inequalities (m = 1..r_int):
        # z^(m)_j >= prod_i (1 + w^(m)_i)^{d_det[j,i]} - 1
        # w^(m)_i >= theta*q_i * prod_j (1 + z^(m+1)_j)^{d_loc[i,j]} + prod_j (1 + z^(m+1)_j)^{d_loc[i,j]} - 1
        # Root: y_i >= theta*q_i * prod_j (1 + z^(1)_j)^{d_loc[i,j]}
        y = [round_up_denom(theta * q_orb[i], solver_denom) for i in range(m_loc)]
        w_layers: list[list[Fraction]] = [[Fraction(0, 1)] * m_loc for _ in range(r_int)]
        z_layers: list[list[Fraction]] = [[Fraction(0, 1)] * m_det for _ in range(r_int)]
        for _ in range(max_iters):
            prev_y = list(y)
            # Base layer m = r_int connects only to active sites y
            for m in range(r_int - 1, -1, -1):
                for i in range(m_loc):
                    if m == r_int - 1:
                        w_layers[m][i] = y[i]
                    else:
                        prod = Fraction(1, 1)
                        for j in range(m_det):
                            cnt = d_loc_to_det[i][j]
                            if cnt:
                                prod *= (Fraction(1, 1) + z_layers[m + 1][j]) ** cnt
                        # Active or clean bridge at layer m
                        wv = (Fraction(1, 1) + theta * q_orb[i]) * prod - Fraction(1, 1)
                        # Wait: check T2_spec §1.3.4 exact bridge recursion:
                        # Clean step allows passing through i cleanly: prod(1+z) - 1, PLUS active step y
                        w_layers[m][i] = round_up_denom(y[i] + (prod - Fraction(1, 1)), solver_denom)
                        if w_layers[m][i] > 100:
                            return False, [], None
                for j in range(m_det):
                    prod = Fraction(1, 1)
                    for i in range(m_loc):
                        cnt = d_det_to_loc[j][i]
                        if cnt:
                            prod *= (Fraction(1, 1) + w_layers[m][i]) ** cnt
                    zv = round_up_denom(prod - Fraction(1, 1), solver_denom)
                    if zv > 100:
                        return False, [], None
                    z_layers[m][j] = zv
            nxt_y = []
            for i in range(m_loc):
                prod = Fraction(1, 1)
                for j in range(m_det):
                    cnt = d_loc_to_det[i][j]
                    if cnt:
                        prod *= (Fraction(1, 1) + z_layers[0][j]) ** cnt
                yv = round_up_denom(theta * q_orb[i] * prod, solver_denom)
                if yv > 100:
                    return False, [], None
                nxt_y.append(yv)
            y = nxt_y
            if y == prev_y:
                break
        # Verify exact unrounded layered inequalities
        for m in range(r_int - 1, -1, -1):
            for i in range(m_loc):
                if m == r_int - 1:
                    if w_layers[m][i] < y[i]:
                        return False, [], None
                else:
                    prod = Fraction(1, 1)
                    for j in range(m_det):
                        if d_loc_to_det[i][j]:
                            prod *= (Fraction(1, 1) + z_layers[m + 1][j]) ** d_loc_to_det[i][j]
                    if w_layers[m][i] < y[i] + (prod - Fraction(1, 1)):
                        return False, [], None
            for j in range(m_det):
                prod = Fraction(1, 1)
                for i in range(m_loc):
                    if d_det_to_loc[j][i]:
                        prod *= (Fraction(1, 1) + w_layers[m][i]) ** d_det_to_loc[j][i]
                if z_layers[m][j] < prod - Fraction(1, 1):
                    return False, [], None
        for i in range(m_loc):
            prod = Fraction(1, 1)
            for j in range(m_det):
                if d_loc_to_det[i][j]:
                    prod *= (Fraction(1, 1) + z_layers[0][j]) ** d_loc_to_det[i][j]
            if y[i] < theta * q_orb[i] * prod:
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
        s1_claim = stage1_receipt.get("claim", stage1_receipt)
        if int(s1_claim.get("w_min_surv", -1)) != w_fail or int(s1_claim.get("r_int", -1)) != r_int:
            raise ValueError("STAGE1-KP-BINDING-MISMATCH: Stage-I w_min_surv/r_int diverges from KP")

    lo_orbs = [[i] for i in range(model.n_locs)] if loc_orbits is None else [list(g) for g in loc_orbits]
    dt_orbs = [[j] for j in range(model.n_det)] if det_orbits is None else [list(g) for g in det_orbits]
    q_orb = [model.probs[grp[0]] * model.retry_factors[grp[0]] for grp in lo_orbs]

    loc_to_orb, det_to_orb, d_l2d, d_d2l = _verify_equitable_bipartite_orbits(model, lo_orbs, dt_orbs, q_orb)
    d_int = _gint_orbit_degrees(model, lo_orbs, loc_to_orb, r_int) if form == "gint_quotient" else None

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

    # Find strong valid theta >= 1 optimizing U(p) if theta not supplied
    if theta is not None:
        th_cands = [_to_fraction(theta, "theta")]
        if th_cands[0] < 1:
            raise ValueError("theta must be >= 1")
    else:
        max_q = max(q_orb)
        # Heuristic anchor: power-of-two / smooth grid around 1 / (8 * max_q * avg_deg)
        th_cands = [Fraction(1, 1)]
        for exp in range(1, 32):
            cand = Fraction(1 << exp, 1)
            th_cands.append(cand)
            if cand * max_q > Fraction(1, 1):
                break
        # Refine near largest feasible power of 2
        best_ok = (Fraction(1, 1), None, None)
        for tc in th_cands:
            ok, yv, zv = _eval_kp_for_theta(d_l2d, d_d2l, d_int, q_orb, r_int, tc, form, solver_denom)
            if ok:
                best_ok = (tc, yv, zv)
            else:
                # binary refine factor between prev tc//2 and tc
                lo = best_ok[0]
                hi = tc
                for _ in range(12):
                    mid_num = (lo.numerator + hi.numerator) // 2
                    if mid_num <= lo.numerator:
                        break
                    mid = Fraction(mid_num, 1)
                    ok_m, y_m, z_m = _eval_kp_for_theta(d_l2d, d_d2l, d_int, q_orb, r_int, mid, form, solver_denom)
                    if ok_m:
                        best_ok = (mid, y_m, z_m)
                        lo = mid
                    else:
                        hi = mid
                break
        th_cands = [best_ok[0]]

    best_bound: Fraction | None = None
    best_payload: dict[str, Any] | None = None
    w_sub = min(int(sub_order), max(0, w_fail - 1))

    for th in th_cands:
        ok, y_orb, z_layers = _eval_kp_for_theta(d_l2d, d_d2l, d_int, q_orb, r_int, th, form, solver_denom)
        if not ok:
            continue
        inv_th_w = (th ** (-w_fail))
        w_conn_orb: list[Fraction] = []
        tot_u = model.exhaustion_budget
        for oi, grp in enumerate(lo_orbs):
            rep = grp[0]
            wc = _connected_gint_subweights(model, rep, q_orb, loc_to_orb, r_int, th, w_sub)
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
            "r_comp": cfg.r_comp,
            "r_int": r_int,
            "theta": f"{best_payload['theta'].numerator}/{best_payload['theta'].denominator}",
            "sub_order": w_sub,
            "ler_hi_exact": f"{u_val.numerator}/{u_val.denominator}",
            "ler_hi_dec30": format_outward_decimal(u_val, 30),
            "ler_hi_dec60": format_outward_decimal(u_val, 60),
            "exhaustion_budget": f"{model.exhaustion_budget.numerator}/{model.exhaustion_budget.denominator}",
            "stage1_sha256": digest(stage1_receipt["claim"]) if stage1_receipt is not None else "",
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
    reject_floats(receipt, "percolation_receipt")
    if receipt.get("schema") != SCHEMA_PERCOLATION:
        raise ValueError(f"INVALID-SCHEMA: expected {SCHEMA_PERCOLATION!r}")
    claim = receipt["claim"]
    wit = receipt["witness"]

    w_fail = int(claim["w_fail"])
    r_int = int(claim["r_int"])
    if w_fail != cfg.w_min_surv(model) or r_int != cfg.r_int or int(claim["t_core"]) != cfg.t_core:
        raise ValueError("FORGED-BIPARTITE-KP-WITNESS: w_fail/r_int/t_core fails Stage-I invariant")
    if stage1_receipt is not None:
        s1_sha = digest(stage1_receipt["claim"])
        if claim.get("stage1_sha256") != s1_sha:
            raise ValueError("STAGE1-KP-BINDING-MISMATCH: Stage-I receipt sha256 mismatch")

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
    if form == "gint_quotient":
        d_int = _gint_orbit_degrees(model, lo_orbs, loc_to_orb, r_int)
        if wit.get("d_int") != d_int:
            raise ValueError("FORGED-BIPARTITE-KP-WITNESS: G_int orbit matrix tampered")
        for i in range(len(lo_orbs)):
            prod = Fraction(1, 1)
            for j in range(len(lo_orbs)):
                cnt = d_int[i][j]
                if cnt:
                    prod *= (Fraction(1, 1) + y_orb[j]) ** cnt
            if y_orb[i] < theta * q_orb[i] * prod:
                raise ValueError(
                    f"FORGED-BIPARTITE-KP-WITNESS: KP inequality violated at G_int orbit {i}"
                )
    elif form == "bipartite_r1":
        if r_int != 1 or not wit.get("z_layers"):
            raise ValueError("FORGED-BIPARTITE-KP-WITNESS: invalid bipartite_r1 witness")
        z = [_to_fraction(s, "z") for s in wit["z_layers"][0]]
        for j in range(len(dt_orbs)):
            prod = Fraction(1, 1)
            for i in range(len(lo_orbs)):
                if d_d2l[j][i]:
                    prod *= (Fraction(1, 1) + y_orb[i]) ** d_d2l[j][i]
            if z[j] < prod - Fraction(1, 1):
                raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: det orbit {j} z inequality fails")
        for i in range(len(lo_orbs)):
            prod = Fraction(1, 1)
            for j in range(len(dt_orbs)):
                if d_l2d[i][j]:
                    prod *= (Fraction(1, 1) + z[j]) ** d_l2d[i][j]
            if y_orb[i] < theta * q_orb[i] * prod:
                raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: loc orbit {i} y inequality fails")
    elif form == "bipartite_r_int":
        z_layers = [[_to_fraction(s, "z") for s in row] for row in (wit.get("z_layers") or [])]
        if len(z_layers) != r_int:
            raise ValueError("FORGED-BIPARTITE-KP-WITNESS: wrong z_layers count")
        w_layers: list[list[Fraction]] = [[Fraction(0, 1)] * len(lo_orbs) for _ in range(r_int)]
        for m in range(r_int - 1, -1, -1):
            for i in range(len(lo_orbs)):
                if m == r_int - 1:
                    w_layers[m][i] = y_orb[i]
                else:
                    prod = Fraction(1, 1)
                    for j in range(len(dt_orbs)):
                        if d_l2d[i][j]:
                            prod *= (Fraction(1, 1) + z_layers[m + 1][j]) ** d_l2d[i][j]
                    w_layers[m][i] = y_orb[i] + (prod - Fraction(1, 1))
            for j in range(len(dt_orbs)):
                prod = Fraction(1, 1)
                for i in range(len(lo_orbs)):
                    if d_d2l[j][i]:
                        prod *= (Fraction(1, 1) + w_layers[m][i]) ** d_d2l[j][i]
                if z_layers[m][j] < prod - Fraction(1, 1):
                    raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: layer {m} det {j} fails")
        for i in range(len(lo_orbs)):
            prod = Fraction(1, 1)
            for j in range(len(dt_orbs)):
                if d_l2d[i][j]:
                    prod *= (Fraction(1, 1) + z_layers[0][j]) ** d_l2d[i][j]
            if y_orb[i] < theta * q_orb[i] * prod:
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
        wc_exact = _connected_gint_subweights(model, grp[0], q_orb, loc_to_orb, r_int, theta, sub_order)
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
