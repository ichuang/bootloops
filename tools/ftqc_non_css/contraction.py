"""Stage-I Sub-Diameter Contraction: Safe Peel, ConnSSF, Trapping Table, & LRAT Completeness.

Implements all certified T-1 invariants (Componentwise Zero-Spill Stage I,
r_comp = max(r_trap, 2*r_ball - 1), r_int = r_comp + 1, R_U_sep = max(r_comp+2, 2*r_ball+2),
out-of-S_j Pass-1 rollback, single-site SSF branches, and pure-Python LRAT verification
against unmodified `ftqc_codes.lrat.check`).
Zero IEEE-754 floats; Python 3.10+ stdlib + `fractions.Fraction` only.
"""

from __future__ import annotations

import hashlib
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Any, Iterator, Sequence

from ftqc.provenance import bootloops_provenance, digest, reject_floats
from ftqc_codes import lrat

from .bundle_dem import FaultBundleModel, _ceil_div
from .distance_lrat import run_cadical_lrat

SCHEMA_TRAPPING = "ftqc_non_css-trapping-1"


@dataclass(frozen=True)
class StageIConfig:
    """Validated Stage-I contraction configuration enforcing T-1/Erratum bounds."""

    d_lb: int
    t_core: int
    r_trap: int = 0
    r_ball: int = 0
    tau_peel: int = 0
    w_sp: int = 3
    use_peel: bool = True
    use_ssf: bool = True
    allow_single_branches: bool = True
    enable_rollback: bool = True
    w_ssf: int = 2
    require_complete_ball: bool = False

    def __post_init__(self) -> None:
        if int(self.d_lb) < 1:
            raise ValueError("INVALID-STAGE1-CONFIG: d_lb must be >= 1")
        t_c = int(self.t_core)
        if t_c < 0:
            raise ValueError("INVALID-STAGE1-CONFIG: t_core must be >= 0")
        if t_c > (int(self.d_lb) - 1) // 2:
            raise ValueError(
                f"DISTANCE-BUDGET-EXCEEDED: t_core={self.t_core} exceeds floor((d_lb-1)/2) for d_lb={self.d_lb}"
            )
        rt = max(1, t_c) if int(self.r_trap) == 0 else int(self.r_trap)
        if int(self.r_ball) == 0:
            rb = max(1, t_c) if self.require_complete_ball else max(1, (t_c + 1) // 2)
        else:
            rb = int(self.r_ball)
        object.__setattr__(self, "r_trap", rt)
        object.__setattr__(self, "r_ball", rb)
        if rt < 1 or rb < 1:
            raise ValueError("INVALID-STAGE1-CONFIG: r_trap and r_ball must be >= 1")
        if t_c >= 2 and rt < t_c:
            raise ValueError(
                f"INSUFFICIENT-TRAPPING-RADIUS: T-1 Erratum 2 requires r_trap >= t_core for t_core >= 2 (got r_trap={rt}, t_core={t_c})"
            )
        if self.require_complete_ball and t_c >= 1 and rb < t_c:
            raise ValueError(
                f"STAGE1-INCOMPLETE-BALL-REFUSED: Theorem D2 requires r_ball >= t_core (got r_ball={rb}, t_core={t_c})"
            )
        if self.use_ssf and int(self.r_trap) == 1 and not self.allow_single_branches:
            raise ValueError(
                "SINGLE-BRANCHES-REQUIRED: Erratum 3 requires allow_single_branches=True when r_trap=1"
            )

    @property
    def r_comp(self) -> int:
        return max(int(self.r_trap), 2 * int(self.r_ball) - 1)

    @property
    def r_int(self) -> int:
        return self.r_comp + 1

    @property
    def r_sep(self) -> int:
        return self.r_comp + 2

    @property
    def r_u_sep(self) -> int:
        return max(self.r_comp + 2, 2 * int(self.r_ball) + 2)

    def k_hub(self, model: FaultBundleModel) -> int:
        spar = model.sparsity_params()
        w_min = spar["w_min_chk"]
        mu = max(1, spar["mu_max"])
        if w_min <= int(self.tau_peel):
            return 1
        return _ceil_div(w_min - int(self.tau_peel), mu)

    def w_min_surv(self, model: FaultBundleModel) -> int:
        if self.enable_rollback or not self.use_peel:
            return int(self.t_core) + 1
        return min(int(self.t_core) + 1, self.k_hub(model))


def partition_detector_components(model: FaultBundleModel, syn_mask: int, cfg: StageIConfig) -> list[int]:
    """Split syndrome bits into D^{r_comp}-connected components FIRST (Zero-Spill isolation)."""
    return model.det_components(syn_mask, radius=cfg.r_comp)


def candidate_pool(model: FaultBundleModel, comp_det_mask: int, r_ball: int) -> list[int]:
    """Return sorted location indices whose footprints meet B_D(S_j, r_ball - 1)."""
    d_ball = int(comp_det_mask)
    d_adj = model.det_graph_adj
    frontier = d_ball
    for _ in range(int(r_ball) - 1):
        nxt = 0
        u = frontier
        while u:
            lsb = u & -u
            nxt |= d_adj[lsb.bit_length() - 1]
            u ^= lsb
        frontier = nxt & ~d_ball
        d_ball |= frontier
        if not frontier:
            break
    locs_mask = 0
    u = d_ball
    while u:
        lsb = u & -u
        locs_mask |= model.det_adj[lsb.bit_length() - 1]
        u ^= lsb
    out: list[int] = []
    v = locs_mask
    while v:
        lsb = v & -v
        out.append(lsb.bit_length() - 1)
        v ^= lsb
    return out


def _compose_update(hat: dict[int, int], delta: dict[int, int]) -> None:
    for loc, br in delta.items():
        if not br:
            continue
        nv = hat.get(loc, 0) ^ br
        if nv == 0:
            hat.pop(loc, None)
        else:
            hat[loc] = nv


def safe_peel_component(
    model: FaultBundleModel,
    comp_mask: int,
    pool: Sequence[int],
    cfg: StageIConfig,
) -> tuple[dict[int, int], int, bool]:
    """Pass 1: Safe Peel inside `(S_j, L_cand(S_j))` with optional rollback guard."""
    if not cfg.use_peel:
        return {}, comp_mask, False
    spar = model.sparsity_params()
    if spar["w_min_chk"] < cfg.w_sp:
        # Alt-1C clean bypass on low check degree
        return {}, comp_mask, False

    cur_s = int(comp_mask)
    hat: dict[int, int] = {}
    last_excess = 0
    spill_detected = False
    while cur_s:
        best_e = cfg.tau_peel
        best_moves: list[tuple[int, int, int]] = []
        for loc in pool:
            if loc in hat:
                continue
            for br in range(1, 1 << model.m_bits[loc]):
                sb = model.s_table[loc][br]
                if cfg.enable_rollback and (sb & ~comp_mask) != 0:
                    continue
                gain = (sb & cur_s).bit_count()
                cost_new = (sb & ~cur_s).bit_count()
                excess = gain - cost_new
                if excess > best_e:
                    best_e = excess
                    best_moves = [(loc, br, sb)]
                elif excess == best_e and excess > cfg.tau_peel:
                    best_moves.append((loc, br, sb))
        if len(best_moves) != 1 or best_e <= cfg.tau_peel:
            # Ambiguous or zero-excess stop
            if len(best_moves) > 1:
                last_excess = best_e
            else:
                last_excess = 0
            break
        loc, br, sb = best_moves[0]
        hat[loc] = br
        cur_s ^= sb
        last_excess = best_e

    if (cur_s & ~comp_mask) != 0:
        spill_detected = True
    if cur_s != 0 and hat and cfg.enable_rollback and (last_excess == 0 or spill_detected or True):
        # Roll back partial peel whenever Pass 1 does not eliminate component syndrome
        return {}, comp_mask, True
    return hat, cur_s, False


_GLOBAL_SSF_CACHE: dict[tuple[int, int], list[tuple[dict[int, int], int, int]]] = {}


def _global_ssf_bank(model: FaultBundleModel, max_f_cap: int) -> list[tuple[dict[int, int], int, int]]:
    key = (id(model), max_f_cap)
    cached = _GLOBAL_SSF_CACHE.get(key)
    if cached is not None:
        return cached
    bank: list[tuple[dict[int, int], int, int]] = []
    g1 = model.g1_adj
    seen_cfgs: set[tuple[tuple[int, int], ...]] = set()
    for g in model.dual_generators:
        g_in = sorted(g.keys())
        if not g_in:
            continue
        max_f = min(len(g_in), max_f_cap)
        for start in g_in:
            stack: list[tuple[list[int], int]] = [([start], 1 << start)]
            while stack:
                cur_locs, cur_mask = stack.pop()
                ckey = tuple((loc, g[loc]) for loc in sorted(cur_locs))
                if ckey not in seen_cfgs:
                    seen_cfgs.add(ckey)
                    s_val = 0
                    for loc in cur_locs:
                        s_val ^= model.s_table[loc][g[loc]]
                    if s_val != 0:
                        bank.append(({loc: g[loc] for loc in cur_locs}, s_val, cur_mask))
                if len(cur_locs) >= max_f:
                    continue
                nbr_mask = 0
                for loc in cur_locs:
                    nbr_mask |= g1[loc]
                for nxt in g_in:
                    if nxt > start and not ((cur_mask >> nxt) & 1) and ((nbr_mask >> nxt) & 1):
                        stack.append((cur_locs + [nxt], cur_mask | (1 << nxt)))
    if len(_GLOBAL_SSF_CACHE) > 64:
        _GLOBAL_SSF_CACHE.clear()
    _GLOBAL_SSF_CACHE[key] = bank
    return bank


def _iter_ssf_candidates(
    model: FaultBundleModel,
    comp_mask: int,
    pool: Sequence[int],
    pool_set: set[int],
    cfg: StageIConfig,
) -> list[tuple[dict[int, int], int]]:
    """Enumerate strictly component-contained ConnSSF sub-supports + single-site branches."""
    cands: list[tuple[dict[int, int], int]] = []
    not_comp = ~int(comp_mask)
    if cfg.allow_single_branches or int(cfg.r_trap) == 1:
        for loc in pool:
            for br in range(1, 1 << model.m_bits[loc]):
                sb = model.s_table[loc][br]
                if sb != 0 and (sb & not_comp) == 0:
                    cands.append(({loc: br}, sb))
    pool_mask = 0
    for loc in pool:
        pool_mask |= 1 << loc
    not_pool = ~pool_mask
    max_f_cap = max(3, int(cfg.t_core) + 1)
    for fcfg, s_val, lmask in _global_ssf_bank(model, max_f_cap):
        if (lmask & not_pool) == 0 and (s_val & not_comp) == 0:
            cands.append((fcfg, s_val))
    return cands


def connected_ssf_component(
    model: FaultBundleModel,
    comp_mask: int,
    cur_s: int,
    pool: Sequence[int],
    cfg: StageIConfig,
) -> tuple[dict[int, int], int]:
    """Pass 2: Exact zero-float Fraction-ratio Connected SSF inside S_j."""
    if not cfg.use_ssf or cur_s == 0:
        return {}, cur_s
    pool_set = set(pool)
    cands = _iter_ssf_candidates(model, comp_mask, pool, pool_set, cfg)
    hat2: dict[int, int] = {}
    rem_s = int(cur_s)
    while rem_s:
        cur_wt = rem_s.bit_count()
        best_ratio = Fraction(0, 1)
        best_pick: tuple[dict[int, int], int] | None = None
        for f_cfg, f_syn in cands:
            if (f_syn & ~rem_s) != 0:
                # Zero spill creation outside active syndrome rem_s!
                continue
            new_wt = (rem_s ^ f_syn).bit_count()
            drop = cur_wt - new_wt
            if drop <= 0:
                continue
            ratio = Fraction(drop, len(f_cfg))
            if ratio > best_ratio:
                best_ratio = ratio
                best_pick = (f_cfg, f_syn)
            elif ratio == best_ratio and best_pick is not None:
                if (len(f_cfg), tuple(sorted(f_cfg.items()))) < (
                    len(best_pick[0]),
                    tuple(sorted(best_pick[0].items())),
                ):
                    best_pick = (f_cfg, f_syn)
        if best_pick is None:
            break
        _compose_update(hat2, best_pick[0])
        rem_s ^= best_pick[1]
    return hat2, rem_s


def _canonicalize_syndrome_under_automorphisms(
    model: FaultBundleModel,
    det_mask: int,
    det_perms: Sequence[Sequence[int]] | None,
) -> tuple[int, int]:
    """Return `(canonical_det_mask, perm_idx)` using verified detector automorphisms (identity idx=-1)."""
    best = int(det_mask)
    best_idx = -1
    if not det_perms:
        return best, best_idx
    bits = []
    u = best
    while u:
        lsb = u & -u
        bits.append(lsb.bit_length() - 1)
        u ^= lsb
    for p_idx, dperm in enumerate(det_perms):
        cand = 0
        for b in bits:
            cand |= 1 << dperm[b]
        if cand < best:
            best = cand
            best_idx = p_idx
    return best, best_idx


def iter_gint_connected_faults(
    model: FaultBundleModel,
    max_w: int,
    r_int: int,
    *,
    allowed_locs: Sequence[int] | None = None,
    root_loc: int | None = None,
) -> Iterator[tuple[dict[int, int], int, int]]:
    """Yield `(cfg_dict, syn_mask, obs_mask)` for every (G^1_loc)^r_int-connected fault of wt <= max_w."""
    if int(max_w) <= 0:
        return
    if int(max_w) == 1:
        if root_loc is not None:
            cand_locs = [int(root_loc)] if (allowed_locs is None or int(root_loc) in set(allowed_locs)) else []
        else:
            cand_locs = list(range(model.n_locs)) if allowed_locs is None else sorted(set(int(x) for x in allowed_locs))
        for rl in cand_locs:
            s_rl = model.s_table[rl]
            o_rl = model.o_table[rl]
            for b in range(1, 1 << model.m_bits[rl]):
                yield {rl: b}, s_rl[b], o_rl[b]
        return
    locs = list(range(model.n_locs)) if allowed_locs is None else sorted(set(int(x) for x in allowed_locs))
    loc_set = set(locs)
    # Build r_int adjacency mask inside loc_set
    adj_r: dict[int, int] = {}
    for l in locs:
        adj_r[l] = model.g1_ball(1 << l, r_int) & ~(1 << l)
        # restrict to loc_set
        m = 0
        u = adj_r[l]
        while u:
            lsb = u & -u
            idx = lsb.bit_length() - 1
            if idx in loc_set:
                m |= lsb
            u ^= lsb
        adj_r[l] = m

    seen_subsets: set[int] = set()
    subsets: list[list[int]] = []
    starts = [int(root_loc)] if root_loc is not None else locs
    for s_loc in starts:
        if s_loc not in loc_set:
            continue
        stack: list[tuple[list[int], int]] = [([s_loc], 1 << s_loc)]
        while stack:
            cur_list, cur_mask = stack.pop()
            if cur_mask not in seen_subsets:
                seen_subsets.add(cur_mask)
                subsets.append(cur_list)
            if len(cur_list) >= max_w:
                continue
            nbr = 0
            for l in cur_list:
                nbr |= adj_r[l]
            min_bound = s_loc
            u = nbr & ~cur_mask
            while u:
                lsb = u & -u
                nxt = lsb.bit_length() - 1
                u ^= lsb
                if root_loc is None and nxt < s_loc:
                    continue
                nm = cur_mask | lsb
                if nm not in seen_subsets:
                    stack.append((cur_list + [nxt], nm))

    # Expand Cartesian product of nonzero branches over each connected support
    for supp in subsets:
        n_s = len(supp)
        br_ranges = [range(1, 1 << model.m_bits[l]) for l in supp]
        # Iterative product
        cur = [{}]
        for idx, l in enumerate(supp):
            nxt_list = []
            for d in cur:
                for b in br_ranges[idx]:
                    d2 = dict(d)
                    d2[l] = b
                    nxt_list.append(d2)
            cur = nxt_list
        for cfg in cur:
            yield cfg, model.syndrome(cfg), model.observable(cfg)


def build_trapping_table(
    model: FaultBundleModel,
    cfg: StageIConfig,
    *,
    root_locs: Sequence[int] | None = None,
) -> dict[int, tuple[dict[int, int], int]]:
    """Build verified minimal-weight Stage-I trapping table T_trap over G_int-connected faults <= t_core.

    Maps isolated component syndrome `s_j -> (minimal_fcfg, observable_action)` for every
    trapped or mis-corrected G_int-connected fault of weight <= t_core.
    Because wt(fcfg) <= t_core and 2*t_core < d_lb, conflicting minimal observables are
    impossible whenever d_lb <= d(code), and refuses with `AMBIGUOUS-TRAPPING-TABLE` otherwise.
    """
    r_int = cfg.r_int
    if root_locs is None and model.n_locs > 64:
        raise ValueError("build_trapping_table on large n requires orbit `root_locs` or local-ball construction")

    by_s: dict[int, list[tuple[int, dict[int, int], int]]] = {}
    if root_locs is None:
        fault_iter = iter_gint_connected_faults(model, cfg.t_core, r_int)
    else:
        # Local ball radius covers full connected component + candidate pool
        def _multi_root() -> Iterator[tuple[dict[int, int], int, int]]:
            if int(cfg.t_core) == 1:
                yield from iter_gint_connected_faults(model, 1, r_int, allowed_locs=root_locs)
                return
            for rl in root_locs:
                ball_mask = model.g1_ball(1 << rl, r_int * max(1, cfg.t_core))
                ball_locs = [q for q in range(model.n_locs) if (ball_mask >> q) & 1]
                yield from iter_gint_connected_faults(
                    model, cfg.t_core, r_int, allowed_locs=ball_locs, root_loc=rl
                )
        fault_iter = _multi_root()

    s1_memo: dict[int, tuple[int, int]] = {}
    for fcfg, s_full, _ in fault_iter:
        if s_full == 0:
            continue
        comps = partition_detector_components(model, s_full, cfg)
        if len(comps) != 1:
            continue
        s_j = comps[0]
        pool = candidate_pool(model, s_j, cfg.r_ball)
        if not set(fcfg.keys()).issubset(set(pool)):
            continue
        cached_s1 = s1_memo.get(s_j)
        if cached_s1 is None:
            hat1, cur1, _ = safe_peel_component(model, s_j, pool, cfg)
            hat2, s_rem = connected_ssf_component(model, s_j, cur1, pool, cfg)
            hat12 = dict(hat1)
            _compose_update(hat12, hat2)
            cached_s1 = (s_rem, model.observable(hat12))
            s1_memo[s_j] = cached_s1
        else:
            s_rem, hat12_obs = cached_s1
            if s_rem == 0 and hat12_obs == model.observable(fcfg):
                continue
            obs_full = model.observable(fcfg)
            by_s.setdefault(s_j, []).append((len(fcfg), dict(fcfg), obs_full))
            continue
        obs_full = model.observable(fcfg)
        if s_rem == 0 and cached_s1[1] == obs_full:
            continue
        by_s.setdefault(s_j, []).append((len(fcfg), dict(fcfg), obs_full))

    table: dict[int, tuple[dict[int, int], int]] = {}
    for s_key, items in by_s.items():
        items.sort(key=lambda x: (x[0], tuple(sorted(x[1].items()))))
        min_w = items[0][0]
        min_obs = {o for w, _, o in items if w == min_w}
        if len(min_obs) > 1:
            raise ValueError(
                f"AMBIGUOUS-TRAPPING-TABLE: syndrome {s_key} has conflicting minimal observables {sorted(min_obs)}"
            )
        table[s_key] = (items[0][1], items[0][2])
    return table


def stage1_contract(
    model: FaultBundleModel,
    syn_mask: int,
    cfg: StageIConfig,
    *,
    trap_table: dict[int, tuple[dict[int, int], int]] | None = None,
    zero_spill_commit: bool = True,
) -> dict[str, Any]:
    """Run Componentwise Zero-Spill Stage-I contraction on syndrome `syn_mask`."""
    comps = partition_detector_components(model, syn_mask, cfg)
    # Verify pairwise disjointness of candidate pools per T-1a(2)
    seen_pool: set[int] = set()
    hat_total: dict[int, int] = {}
    comp_reports: list[dict[str, Any]] = []

    for s_j in comps:
        pool = candidate_pool(model, s_j, cfg.r_ball)
        overlap = seen_pool.intersection(pool)
        if overlap:
            raise AssertionError(
                f"STAGE1-POOL-COLLISION: candidate pools overlap at {sorted(overlap)} violating R_sep={cfg.r_sep}"
            )
        seen_pool.update(pool)

        hat1, cur1, rolled_back = safe_peel_component(model, s_j, pool, cfg)
        hat2, rem_s = connected_ssf_component(model, s_j, cur1, pool, cfg)
        hat_j = dict(hat1)
        _compose_update(hat_j, hat2)

        table_hit = False
        if trap_table is not None and s_j in trap_table:
            t_corr, _ = trap_table[s_j]
            if set(t_corr.keys()).issubset(set(pool)) and model.syndrome(t_corr) == s_j:
                hat_j = dict(t_corr)
                table_hit = True

        s_hat_j = model.syndrome(hat_j)
        if zero_spill_commit and s_hat_j != s_j:
            committed_j: dict[int, int] = {}
        else:
            committed_j = hat_j
        _compose_update(hat_total, committed_j)
        comp_reports.append(
            {
                "comp_mask": s_j,
                "rolled_back_peel": rolled_back,
                "table_hit": table_hit,
                "committed": bool(committed_j or s_j == 0),
                "residual_after_j": s_j ^ model.syndrome(committed_j),
            }
        )

    s_res = int(syn_mask) ^ model.syndrome(hat_total)
    return {
        "hat": hat_total,
        "hat_obs": model.observable(hat_total),
        "s_res": s_res,
        "components": comp_reports,
        "w_min_surv": cfg.w_min_surv(model),
        "r_comp": cfg.r_comp,
        "r_int": cfg.r_int,
        "r_u_sep": cfg.r_u_sep,
    }


def _add_xor_cnf(clauses: list[list[int]], nvars_box: list[int], lits: Sequence[int]) -> int:
    if not lits:
        nvars_box[0] += 1
        z = nvars_box[0]
        clauses.append([-z])
        return z
    acc = int(lits[0])
    for x in lits[1:]:
        nvars_box[0] += 1
        z = nvars_box[0]
        clauses.append([acc, int(x), -z])
        clauses.append([-acc, -int(x), -z])
        clauses.append([-acc, int(x), z])
        clauses.append([acc, -int(x), z])
        acc = z
    return acc


def _add_sinz(clauses: list[list[int]], nvars_box: list[int], active_vars: Sequence[int], k: int) -> None:
    n = len(active_vars)
    if k >= n:
        return
    if k <= 0:
        for v in active_vars:
            clauses.append([-v])
        return
    if n == 1:
        return
    s: list[list[int]] = []
    for _ in range(n - 1):
        row = []
        for _ in range(k):
            nvars_box[0] += 1
            row.append(nvars_box[0])
        s.append(row)
    clauses.append([-active_vars[0], s[0][0]])
    for j in range(1, k):
        clauses.append([-s[0][j]])
    for i in range(1, n):
        yi = active_vars[i]
        if i < n - 1:
            clauses.append([-yi, s[i][0]])
            clauses.append([-s[i - 1][0], s[i][0]])
            for j in range(1, k):
                clauses.append([-yi, -s[i - 1][j - 1], s[i][j]])
                clauses.append([-s[i - 1][j], s[i][j]])
        clauses.append([-yi, -s[i - 1][k - 1]])


def build_trap_cnf(
    model: FaultBundleModel,
    cfg: StageIConfig,
    trap_table: dict[int, tuple[dict[int, int], int]],
    *,
    root_loc: int | None = None,
) -> tuple[str, dict[str, Any]]:
    """Build Phi_trap completeness CNF (full model or local G_int-ball anchored at `root_loc`).

    UNSAT proves every G_int-connected fault of weight 1..t_core is completely
    solved with zero observable error by Stage I + `trap_table`.
    """
    t_core = cfg.t_core
    r_int = cfg.r_int
    if root_loc is None:
        if model.n_locs > 64:
            raise ValueError("build_trap_cnf on large model requires root_loc")
        locs = list(range(model.n_locs))
        det_list = list(range(model.n_det))
    else:
        rl = int(root_loc)
        ball_mask = model.g1_ball(1 << rl, r_int * (t_core - 1))
        locs = [q for q in range(model.n_locs) if (ball_mask >> q) & 1]
        dmask = 0
        for q in locs:
            dmask |= model.footprints[q]
        det_list = [c for c in range(model.n_det) if (dmask >> c) & 1]

    obs_locs_mask = 0
    for q in locs:
        obs_locs_mask |= 1 << q
    if root_loc is not None and det_list:
        dmask_all = 0
        for c in det_list:
            dmask_all |= 1 << c
        for q in candidate_pool(model, dmask_all, cfg.r_ball):
            obs_locs_mask |= 1 << q
    for t_corr, _ in trap_table.values():
        for q in t_corr:
            obs_locs_mask |= 1 << q
    obs_list: list[int] = []
    omask_all = 0
    u_obs = obs_locs_mask
    while u_obs:
        lsb_obs = u_obs & -u_obs
        q_obs = lsb_obs.bit_length() - 1
        for ov in model.o_table[q_obs]:
            omask_all |= ov
        u_obs ^= lsb_obs
    obs_list = [k for k in range(model.n_obs) if (omask_all >> k) & 1]

    nvars_box = [0]
    clauses: list[list[int]] = []

    def nv() -> int:
        nvars_box[0] += 1
        return nvars_box[0]

    x_vars: dict[int, list[int]] = {}
    a_vars: list[int] = []
    loc_to_a: dict[int, int] = {}
    for l in locs:
        dim = model.m_bits[l]
        xs = [nv() for _ in range(dim)]
        x_vars[l] = xs
        if dim == 1:
            av = xs[0]
        else:
            av = nv()
            for x in xs:
                clauses.append([-x, av])
            clauses.append([-av, *xs])
        a_vars.append(av)
        loc_to_a[l] = av

    if root_loc is not None:
        clauses.append([loc_to_a[int(root_loc)]])
    else:
        clauses.append(a_vars)
    _add_sinz(clauses, nvars_box, a_vars, t_core)

    # G_int connectivity inside `locs` for t_core >= 2
    if t_core >= 2:
        loc_set = set(locs)
        g_int_adj: dict[int, list[int]] = {}
        for l in locs:
            nb_m = model.g1_ball(1 << l, r_int) & ~(1 << l)
            g_int_adj[l] = [u for u in locs if (nb_m >> u) & 1]
        d_vars: dict[int, list[int]] = {l: [nv() for _ in range(t_core)] for l in locs}
        if root_loc is not None:
            rl = int(root_loc)
            for l in locs:
                if l == rl:
                    clauses.append([d_vars[l][0]])
                else:
                    clauses.append([-d_vars[l][0]])
        else:
            for idx_l, l in enumerate(locs):
                clauses.append([-d_vars[l][0], a_vars[idx_l]])
                for u_idx in range(idx_l):
                    clauses.append([-d_vars[l][0], -a_vars[u_idx]])
                clauses.append([-a_vars[idx_l], *a_vars[:idx_l], d_vars[l][0]])
            clauses.append([d_vars[l][0] for l in locs])
        for h in range(1, t_core):
            for idx_l, l in enumerate(locs):
                clauses.append([-d_vars[l][h], a_vars[idx_l]])
                prev = [d_vars[u][h - 1] for u in g_int_adj[l]]
                clauses.append([-d_vars[l][h], *prev])
        for idx_l, l in enumerate(locs):
            clauses.append([-a_vars[idx_l], *d_vars[l]])

    # Detector & active observable XOR chains over `det_list` and `obs_list`
    S_vars = {}
    for c in det_list:
        terms = [
            x_vars[l][j]
            for l in locs
            for j in range(model.m_bits[l])
            if (model.s_table[l][1 << j] >> c) & 1
        ]
        S_vars[c] = _add_xor_cnf(clauses, nvars_box, terms)
    O_vars = {}
    for k in obs_list:
        terms = [
            x_vars[l][j]
            for l in locs
            for j in range(model.m_bits[l])
            if (model.o_table[l][1 << j] >> k) & 1
        ]
        O_vars[k] = _add_xor_cnf(clauses, nvars_box, terms)

    # Enumerate verified (s*, o_hat) solutions within scope
    d_ok: set[tuple[int, int]] = {(0, 0)}
    fault_iter = (
        iter_gint_connected_faults(model, t_core, r_int)
        if root_loc is None
        else iter_gint_connected_faults(model, t_core, r_int, allowed_locs=locs, root_loc=root_loc)
    )
    seen_s0: set[int] = set()
    for _, s0, _ in fault_iter:
        if s0 in seen_s0:
            continue
        seen_s0.add(s0)
        st1 = stage1_contract(model, s0, cfg, trap_table=trap_table, zero_spill_commit=True)
        if st1["s_res"] == 0:
            d_ok.add((s0, st1["hat_obs"]))

    for s_star, o_hat in sorted(d_ok):
        cl = [(-S_vars[c] if ((s_star >> c) & 1) else S_vars[c]) for c in det_list]
        cl.extend((-O_vars[k] if ((o_hat >> k) & 1) else O_vars[k]) for k in obs_list)
        clauses.append(cl)

    lines = [f"p cnf {nvars_box[0]} {len(clauses)}"]
    for cl in clauses:
        lines.append(" ".join(str(x) for x in cl) + " 0")
    cnf_text = "\n".join(lines) + "\n"
    meta = {
        "nvars": nvars_box[0],
        "nclauses": len(clauses),
        "root_loc": root_loc,
        "ok_syns": len(d_ok) - 1,
        "cnf_sha256": hashlib.sha256(cnf_text.encode("utf-8")).hexdigest(),
    }
    return cnf_text, meta


def prove_trapping_completeness_lrat(
    model: FaultBundleModel,
    cfg: StageIConfig,
    trap_table: dict[int, tuple[dict[int, int], int]],
    *,
    root_loc: int | None = None,
    cadical_bin: str | Path | None = None,
) -> tuple[dict[str, Any], str, bytes]:
    """Prove trapping completeness via CaDiCaL LRAT and unmodified ftqc_codes.lrat.check."""
    cnf_text, cnf_meta = build_trap_cnf(model, cfg, trap_table, root_loc=root_loc)
    unsat, proof_bytes, stats = run_cadical_lrat(cnf_text, cadical_bin=cadical_bin)
    if not unsat:
        raise ValueError(
            f"INCOMPLETE-TRAPPING-TABLE: Stage-I + trap_table failed LRAT completeness (root_loc={root_loc})"
        )
    rec = {
        "schema": SCHEMA_TRAPPING,
        "bootloops": bootloops_provenance("ftqc_non_css"),
        "claim": {
            "model": model.name,
            "t_core": cfg.t_core,
            "d_lb": cfg.d_lb,
            "r_trap": cfg.r_trap,
            "r_ball": cfg.r_ball,
            "r_comp": cfg.r_comp,
            "r_int": cfg.r_int,
            "w_min_surv": cfg.w_min_surv(model),
            "root_loc": root_loc,
            "table_size": len(trap_table),
            "cnf_sha256": cnf_meta["cnf_sha256"],
            "lrat_sha256": hashlib.sha256(proof_bytes).hexdigest(),
        },
        "diagnostics": {
            "cnf_meta": cnf_meta,
            "lrat_stats": stats,
        },
    }
    return rec, cnf_text, proof_bytes


def verify_trapping_completeness_lrat(
    model: FaultBundleModel,
    cfg: StageIConfig,
    trap_table: dict[int, tuple[dict[int, int], int]],
    receipt: dict[str, Any],
    proof_bytes: bytes,
) -> dict[str, Any]:
    """Fail-closed pure-Python verifier for Stage-I LRAT completeness via ftqc_codes.lrat.check."""
    reject_floats(receipt, "trapping_receipt")
    if receipt.get("schema") != SCHEMA_TRAPPING:
        raise ValueError("INVALID-SCHEMA")
    claim = receipt["claim"]
    if (
        int(claim["t_core"]) != cfg.t_core
        or int(claim["r_trap"]) != cfg.r_trap
        or int(claim["r_ball"]) != cfg.r_ball
        or int(claim["w_min_surv"]) != cfg.w_min_surv(model)
    ):
        raise ValueError("TRAPPING-PARAM-MISMATCH")
    root_loc = claim.get("root_loc")
    cnf_text, cnf_meta = build_trap_cnf(model, cfg, trap_table, root_loc=root_loc)
    if cnf_meta["cnf_sha256"] != claim["cnf_sha256"]:
        raise ValueError("INCOMPLETE-TRAPPING-TABLE: rebuilt trap CNF digest mismatch")
    if hashlib.sha256(proof_bytes).hexdigest() != claim["lrat_sha256"]:
        raise ValueError("LRAT-DIGEST-MISMATCH: proof bytes sha256 mismatch")
    stats = lrat.check(cnf_text, proof_bytes)
    return {
        "verified": True,
        "w_min_surv": cfg.w_min_surv(model),
        "r_int": cfg.r_int,
        "lrat_stats": stats,
    }


def enumerate_tanner_six_cycles(model: FaultBundleModel) -> list[tuple[int, int, int]]:
    """Enumerate all weight-3 Tanner 6-cycle location triples `{u, v, w}` in G^1_loc."""
    adj = [0] * model.n_det
    shared: list[dict[int, list[int]]] = [{} for _ in range(model.n_det)]
    for loc in range(model.n_locs):
        fp = model.footprints[loc]
        cs = []
        u = fp
        while u:
            lsb = u & -u
            cs.append(lsb.bit_length() - 1)
            u ^= lsb
        for i in range(len(cs)):
            c1 = cs[i]
            for j in range(i + 1, len(cs)):
                c2 = cs[j]
                adj[c1] |= 1 << c2
                adj[c2] |= 1 << c1
                shared[c1].setdefault(c2, []).append(loc)
                shared[c2].setdefault(c1, []).append(loc)

    triples: set[tuple[int, int, int]] = set()
    for c1 in range(model.n_det):
        m1 = adj[c1] & ~((1 << (c1 + 1)) - 1)
        u = m1
        while u:
            lsb = u & -u
            c2 = lsb.bit_length() - 1
            u ^= lsb
            m2 = m1 & adj[c2] & ~((1 << (c2 + 1)) - 1)
            v = m2
            while v:
                lsb2 = v & -v
                c3 = lsb2.bit_length() - 1
                v ^= lsb2
                for q12 in shared[c1][c2]:
                    for q23 in shared[c2][c3]:
                        if q12 == q23:
                            continue
                        for q13 in shared[c1][c3]:
                            if q13 != q12 and q13 != q23:
                                tr = tuple(sorted((q12, q23, q13)))
                                triples.add(tr)
    return sorted(triples)


SCHEMA_STAGE1_D2 = "ftqc_non_css-stage1-d2-1"


def local_mwd_stage1_solve(
    model: FaultBundleModel,
    comp_det_mask: int,
    cfg: StageIConfig,
    *,
    target_syn: int | None = None,
) -> dict[int, int] | None:
    """Theorem D2 unbounded-footprint Stage-I local MWD over candidate_pool(r_ball)."""
    t_lim = int(cfg.t_core)
    want = int(comp_det_mask if target_syn is None else target_syn)
    if want == 0:
        return {}
    if t_lim <= 0:
        return None
    pool = candidate_pool(model, comp_det_mask, int(cfg.r_ball))
    m = len(pool)
    for w_lim in range(1, t_lim + 1):
        found: list[dict[int, int]] = []

        def dfs(idx: int, rem_w: int, cur_s: int, assign: dict[int, int]) -> bool:
            if cur_s == want:
                found.append(dict(assign))
                return True
            if rem_w == 0 or idx >= m:
                return False
            for j in range(idx, m):
                loc = pool[j]
                for br in range(1, 1 << model.m_bits[loc]):
                    sb = model.s_table[loc][br]
                    assign[loc] = br
                    if dfs(j + 1, rem_w - 1, cur_s ^ sb, assign):
                        return True
                    del assign[loc]
            return False

        if dfs(0, w_lim, 0, {}):
            return found[0]
    return None


def certify_stage1_local_mwd_completeness(
    model: FaultBundleModel,
    cfg: StageIConfig,
    *,
    zero_spill_commit: bool = True,
) -> dict[str, Any]:
    """Certify Theorem D2 unconditional Stage-I completeness for exact local MWD."""
    t_c = int(cfg.t_core)
    d_lb = int(cfg.d_lb)
    r_trap = int(cfg.r_trap)
    r_ball = int(cfg.r_ball)
    r_comp = int(cfg.r_comp)
    r_int = int(cfg.r_int)
    if d_lb < 2 * t_c + 1:
        raise ValueError(
            f"DISTANCE-BUDGET-EXCEEDED: Theorem D2 requires d_lb >= 2*t_core+1 (got d_lb={d_lb}, t_core={t_c})"
        )
    if t_c >= 1 and r_ball < t_c:
        raise ValueError(
            f"STAGE1-INCOMPLETE-BALL-REFUSED: Theorem D2 requires r_ball >= t_core (got r_ball={r_ball}, t_core={t_c})"
        )
    if r_comp < max(r_trap, 2 * r_ball - 1):
        raise ValueError(
            f"STAGE1-INCOMPLETE-BALL-REFUSED: Theorem D2 requires r_comp >= max(r_trap, 2*r_ball-1) (got {r_comp})"
        )
    if not bool(zero_spill_commit):
        raise ValueError(
            "STAGE1-SPILL-UNPROTECTED: Theorem D2 requires zero_spill_commit=True"
        )
    if not (cfg.enable_rollback or not cfg.use_peel):
        raise ValueError(
            "UNVERIFIED-STAGE1-COMPLETENESS: Theorem D2 requires exact fallback/rollback (w_min_surv == t_core+1)"
        )
    w_surv = int(cfg.w_min_surv(model))
    if w_surv != t_c + 1:
        raise ValueError(
            f"UNVERIFIED-STAGE1-COMPLETENESS: w_min_surv={w_surv} != t_core+1={t_c + 1}"
        )
    return {
        "schema": SCHEMA_STAGE1_D2,
        "claim": {
            "model": model.name,
            "completeness_mode": "local_mwd_cert",
            "d_lb": d_lb,
            "t_core": t_c,
            "r_trap": r_trap,
            "r_ball": r_ball,
            "r_comp": r_comp,
            "r_int": r_int,
            "w_min_surv": w_surv,
            "zero_spill_commit": True,
            "verified": True,
        },
    }


def verify_stage1_d2_completeness(
    model: FaultBundleModel,
    cfg: StageIConfig,
    receipt: dict[str, Any],
) -> dict[str, Any]:
    """Fail-closed verifier for Theorem D2 Stage-I completeness certificates."""
    from ftqc.provenance import reject_floats

    if not isinstance(receipt, dict):
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: D2 receipt must be a JSON object")
    reject_floats(receipt, "stage1_d2_receipt")
    if receipt.get("schema") != SCHEMA_STAGE1_D2:
        raise ValueError(f"UNVERIFIED-STAGE1-COMPLETENESS: expected schema {SCHEMA_STAGE1_D2!r}")
    cl = receipt.get("claim")
    if not isinstance(cl, dict):
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: missing D2 claim")
    if cl.get("model") != model.name:
        raise ValueError(f"UNVERIFIED-STAGE1-COMPLETENESS: model {cl.get('model')!r} != {model.name!r}")
    if cl.get("completeness_mode") != "local_mwd_cert" or cl.get("verified") is not True:
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: completeness_mode/verified check failed")
    if cl.get("zero_spill_commit") is not True:
        raise ValueError("STAGE1-SPILL-UNPROTECTED: D2 receipt lacks zero_spill_commit=True")
    for k in ("d_lb", "t_core", "r_trap", "r_ball", "r_comp", "r_int", "w_min_surv"):
        if type(cl.get(k)) is not int:
            raise ValueError(f"UNVERIFIED-STAGE1-COMPLETENESS: {k} must be an exact int")
    t_c = int(cfg.t_core)
    if cl["t_core"] != t_c or cl["d_lb"] != int(cfg.d_lb) or cl["r_trap"] != int(cfg.r_trap):
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: Stage-I parameter mismatch vs cfg")
    if not bool(getattr(cfg, "require_complete_ball", False)):
        raise ValueError("STAGE1-INCOMPLETE-BALL-REFUSED: D2 requires cfg.require_complete_ball=True")
    if int(cl["d_lb"]) < 2 * t_c + 1:
        raise ValueError("DISTANCE-BUDGET-EXCEEDED: D2 receipt d_lb < 2*t_core+1")
    if t_c >= 1 and (int(cl["r_ball"]) < t_c or int(cfg.r_ball) < t_c):
        raise ValueError("STAGE1-INCOMPLETE-BALL-REFUSED: D2 requires r_ball >= t_core")
    if cl["r_ball"] != int(cfg.r_ball) or cl["r_comp"] != int(cfg.r_comp) or cl["r_int"] != int(cfg.r_int):
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: D2 radius mismatch vs cfg")
    if cl["r_comp"] < max(int(cfg.r_trap), 2 * int(cfg.r_ball) - 1):
        raise ValueError("STAGE1-INCOMPLETE-BALL-REFUSED: D2 r_comp too small")
    if cl["w_min_surv"] != int(cfg.w_min_surv(model)) or cl["w_min_surv"] != t_c + 1:
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: w_min_surv mismatch")
    return {"verified": True, "mode": "local_mwd_cert", "t_core": t_c, "r_ball": int(cfg.r_ball)}
