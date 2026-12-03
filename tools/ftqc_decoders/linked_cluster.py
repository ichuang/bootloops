"""Two-sided logical-error enclosures from a linked-cluster expansion, for localized decoders.

A decoder is *localized at detector range r* when it splits the fired detectors into groups,
two detectors being grouped when their distance in the detector graph (detectors adjacent
when one mechanism flips both) is at most r, decodes every group on its own with a base
decoder, and adds the predictions.  `decode_localized` wraps any base decoder this way.

Additivity.  Call two mechanisms adjacent when they share a detector, and let G^R be the
R-th power of that graph with R = r + 1.  If a fault set F has components C_1, ..., C_m in
G^R, then the residual of F under a localized decoder is the sum of the residuals of the
C_j.  Proof: a detector fired by C_i and one fired by C_j at detector distance k give
mechanisms of C_i and C_j at mechanism distance at most k + 1, so for i != j the fired
detectors are farther apart than r and are never grouped together; the groups of H(F) are
the groups of the H(C_j), and the base decoder is a function of the group alone.

Enclosure.  Let lambda = E[(-1)^(kappa . residual)] under independent faults of probability
p, activity x = p / (1 - p), M mechanisms, and D the maximal degree of G^R.  The numerator
and denominator of lambda are hard-core polymer gases of G^R-connected fault sets, the first
with the sign of each set as activity sign.  By the Kotecky-Preiss criterion (Commun. Math.
Phys. 103, 491, 1986) with the count (e D)^(n-1) of connected sets of size n through a
vertex, both logarithms converge for x <= x_R = 1 / (e (D + 1) + e^2 D), and with
theta = x / x_R <= 1 the clusters of total size at least s contribute at most M theta^s to
each.  Clusters without a failing set cancel.  Hence, if every connected set of size at
most t is corrected and S_m is the sum of x^|C| over failing connected sets of size at
most m,

    | log lambda + 2 S_m |  <=  2 M theta^min(m + 1, t + 2).

The parity-flip probability is (1 - lambda) / 2.  With y_lo = 2 S_m - remainder and
y_hi = 2 S_m + remainder, the bounds 1 - exp(-y) <= y and 1 - exp(-y) >= y - y^2 / 2 give
the enclosure.  The connected sets through size m are enumerated and decoded, so t and S_m
are computed, not assumed.

Arithmetic is exact in `fractions.Fraction`; printed bounds are rounded outward.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any, Iterator

from .bp_osd import DecodeResult
from .decimal_bounds import RefusalError, fraction_to_outward_strs, parse_exact_probability
from .dem import DecodingProblem, bit_positions

EULER_E_UPPER = Fraction(27183, 10000)


def _detector_neighbors(problem: DecodingProblem) -> list[set[int]]:
    nbrs: list[set[int]] = [set() for _ in range(problem.num_checks)]
    for col in problem.mech_detectors:
        dets = bit_positions(col)
        for d in dets:
            nbrs[d].update(dets)
    for d, s in enumerate(nbrs):
        s.discard(d)
    return nbrs


def _mechanism_power_graph(problem: DecodingProblem, radius: int) -> list[frozenset[int]]:
    """Adjacency of G^radius: mechanisms at distance 1..radius, adjacent when sharing a detector."""
    n_m = problem.num_mechanisms
    check_rows = problem.check_rows
    base_mask: list[int] = []
    for j in range(n_m):
        m = 0
        cur = problem.mech_detectors[j]
        while cur:
            lsb = cur & -cur
            m |= check_rows[lsb.bit_length() - 1]
            cur ^= lsb
        m &= ~(1 << j)
        base_mask.append(m)
    if radius <= 0:
        return [frozenset() for _ in range(n_m)]
    if radius == 1:
        return [frozenset(bit_positions(m)) for m in base_mask]
    out: list[frozenset[int]] = []
    for j in range(n_m):
        self_bit = 1 << j
        seen = base_mask[j] | self_bit
        frontier = base_mask[j]
        for _ in range(radius - 1):
            if not frontier:
                break
            nxt = 0
            cur = frontier
            while cur:
                lsb = cur & -cur
                nxt |= base_mask[lsb.bit_length() - 1]
                cur ^= lsb
            frontier = nxt & ~seen
            seen |= frontier
        out.append(frozenset(bit_positions(seen & ~self_bit)))
    return out


def syndrome_groups(problem: DecodingProblem, syndrome: int, detector_range: int,
                    _nbrs: list[set[int]] | None = None) -> list[int]:
    """Split a syndrome into groups of fired detectors linked at detector distance <= range."""
    if detector_range < 0:
        raise RefusalError("INVALID-DETECTOR-RANGE", "detector_range must be >= 0")
    nbrs = _nbrs if _nbrs is not None else _detector_neighbors(problem)
    fired = set(bit_positions(syndrome))
    groups = []
    while fired:
        root = min(fired)
        fired.discard(root)
        group = 1 << root
        todo = [root]
        while todo:
            d = todo.pop()
            ball, frontier = {d}, [d]
            for _ in range(detector_range):
                nxt = []
                for v in frontier:
                    for w in nbrs[v]:
                        if w not in ball:
                            ball.add(w)
                            nxt.append(w)
                frontier = nxt
            for w in ball & fired:
                fired.discard(w)
                group |= 1 << w
                todo.append(w)
        groups.append(group)
    return groups


def decode_localized(problem: DecodingProblem, syndrome: int, base: str | dict[str, Any] = "union_find",
                     detector_range: int = 1) -> DecodeResult:
    """Decode every group of fired detectors on its own with `base` and add the results."""
    from .effective_distance import run_decoder

    groups = syndrome_groups(problem, syndrome, detector_range)
    error = obs = 0
    converged = True
    for g in groups:
        r = run_decoder(problem, g, base)
        if r.converged and problem.syndrome_of(r.error_mask) == g:
            error ^= r.error_mask
            obs ^= r.observable_mask
        else:
            converged = False
    return DecodeResult(
        decoder="localized",
        error_mask=error,
        converged=converged,
        observable_mask=obs,
        hamming_weight=error.bit_count(),
        soft_weight=problem.soft_weight_of(error),
        stats={"groups": len(groups), "detector_range": detector_range,
               "base": base if isinstance(base, str) else base.get("algorithm")},
    )


def connected_sets(adj: list[frozenset[int]], max_size: int) -> Iterator[tuple[int, ...]]:
    """Every connected vertex set of size <= max_size, each exactly once."""

    def extend(sub: tuple[int, ...], ext: set[int], closed: set[int], root: int):
        yield sub
        if len(sub) == max_size:
            return
        ext = set(ext)
        while ext:
            w = ext.pop()
            new = {u for u in adj[w] if u > root and u not in closed}
            yield from extend(sub + (w,), ext | new, closed | new, root)

    for v in range(len(adj)):
        first = {u for u in adj[v] if u > v}
        yield from extend((v,), first, first | {v}, v)


class _Signs:
    def __init__(self, problem, base, detector_range, kappa):
        self.problem, self.base, self.r, self.kappa = problem, base, detector_range, kappa
        self.cache: dict[int, int] = {0: 0}

    def sign(self, faults) -> int:
        s = o = 0
        for i in faults:
            s ^= self.problem.mech_detectors[i]
            o ^= self.problem.mech_observables[i]
        if s not in self.cache:
            self.cache[s] = decode_localized(self.problem, s, self.base, self.r).observable_mask
        return -1 if ((o ^ self.cache[s]) & self.kappa).bit_count() & 1 else 1


def additivity_counterexample(problem: DecodingProblem, sign, radius: int, max_weight: int,
                              budget_cap: int = 200_000):
    """Search fault sets of weight <= max_weight for one whose sign is not the product of the
    signs of its components in G^radius.  `sign` maps a tuple of mechanisms to +1 or -1.
    Returns None or a dict with the set and its components."""
    from itertools import combinations

    adj = _mechanism_power_graph(problem, radius)
    seen = 0
    for w in range(2, max_weight + 1):
        for F in combinations(range(problem.num_mechanisms), w):
            seen += 1
            if seen > budget_cap:
                raise RefusalError("ADDITIVITY-BUDGET-EXCEEDED", f"more than {budget_cap} fault sets")
            left, comps = set(F), []
            while left:
                comp, todo = [], [left.pop()]
                while todo:
                    v = todo.pop()
                    comp.append(v)
                    for u in list(left):
                        if u in adj[v]:
                            left.discard(u)
                            todo.append(u)
                comps.append(tuple(sorted(comp)))
            if len(comps) < 2:
                continue
            prod = 1
            for c in comps:
                prod *= sign(c)
            if prod != sign(F):
                return {"faults": list(F), "components": [list(c) for c in sorted(comps)]}
    return None


def _solve_het_linked_kp(
    adj: list[frozenset[int]],
    activities: list[Fraction],
    s_rem: int,
    *,
    bisect_steps: int = 8,
) -> dict[str, Any]:
    """Solve & verify an exact-rational heterogeneous Kotecky-Preiss tree bound for linked clusters.

    Finds rational y_v >= 0, S_v = sum_{w in N[v]} y_w < 1, and contraction tau >= 1 such that:
        tau * x_v * prod_{w in N(v)} (1 + y_w) <= y_v * (1 - S_v)  for all v.
    Since e^(S_v) <= 1 / (1 - S_v) and -ln(1 - S_v) <= S_v / (1 - S_v) for S_v in [0, 1),
    setting e^(a({v})) = 1 / (1 - S_v) verifies the Kotecky-Preiss criterion with tau^|C| weights
    and yields remainder <= 2 * tau^(-s_rem) * sum_v S_v / (1 - S_v).
    """
    n = len(adj)
    if n == 0 or all(x <= 0 for x in activities):
        return {
            "converged": True,
            "tau": Fraction(1, 1),
            "tail_ub": Fraction(0, 1),
            "scale_factor": Fraction(0, 1),
        }

    def check_tau(tau: Fraction) -> tuple[bool, Fraction | None]:
        # Fixed-point damped rational iteration on y_v
        y = [min(Fraction(1, 4), 2 * tau * x) for x in activities]
        for _ in range(18):
            nxt: list[Fraction] = []
            max_sv = Fraction(0, 1)
            for v in range(n):
                sv = y[v]
                prod_nbr = Fraction(1, 1)
                for w in adj[v]:
                    sv += y[w]
                    prod_nbr *= (Fraction(1, 1) + y[w])
                if sv >= 1:
                    return False, None
                if sv > max_sv:
                    max_sv = sv
                yv_new = (tau * activities[v] * prod_nbr) / (Fraction(1, 1) - sv)
                nxt.append(Fraction((yv_new * 1_000_000_000).__ceil__(), 1_000_000_000))
            y = nxt
            # Verify exact rational inequality directly on quantized y
            ok = True
            sum_d = Fraction(0, 1)
            for v in range(n):
                sv = y[v]
                prod_nbr = Fraction(1, 1)
                for w in adj[v]:
                    sv += y[w]
                    prod_nbr *= (Fraction(1, 1) + y[w])
                if sv >= 1:
                    ok = False
                    break
                if tau * activities[v] * prod_nbr > y[v] * (Fraction(1, 1) - sv):
                    ok = False
                    break
                sum_d += sv / (Fraction(1, 1) - sv)
            if ok:
                tail = 2 * sum_d / (tau ** s_rem)
                return True, tail
        return False, None

    ok1, tail1 = check_tau(Fraction(1, 1))
    if not ok1 or tail1 is None:
        return {"converged": False, "tau": Fraction(0, 1), "tail_ub": None, "scale_factor": None}

    # Find largest feasible tau >= 1 (exponential + bisection)
    lo = Fraction(1, 1)
    best_tail = tail1
    hi = Fraction(2, 1)
    for _ in range(20):
        ok_h, t_h = check_tau(hi)
        if not ok_h or t_h is None:
            break
        lo = hi
        if t_h < best_tail:
            best_tail = t_h
        hi *= 2
    for _ in range(bisect_steps):
        mid = (lo + hi) / 2
        ok_m, t_m = check_tau(mid)
        if ok_m and t_m is not None:
            lo = mid
            if t_m < best_tail:
                best_tail = t_m
        else:
            hi = mid
    return {
        "converged": True,
        "tau": lo,
        "tail_ub": best_tail,
        "scale_factor": Fraction(1, 1) / lo,
    }


def enclose_linked_cluster(
    problem: DecodingProblem,
    base_decoder: str | dict[str, Any],
    physical_p: str | int | Fraction,
    *,
    detector_range: int = 1,
    max_cluster_size: int = 2,
    kappa: int = 1,
    budget_cap: int = 200_000,
    heterogeneous: bool = False,
    permutations: list[list[int]] | None = None,
    use_orbits: bool = False,
    digits: int = 30,
) -> dict[str, Any]:
    """Two-sided enclosure of the probability that the observable parity `kappa` is flipped
    after decoding with `base_decoder` localized at `detector_range`, under independent faults.

    Supports heterogeneous mechanism probabilities (`heterogeneous=True`) with exact-rational
    weighted Kotecky-Preiss convergence witnesses, and optional G-equivariant Burnside orbit
    compression (`use_orbits=True`, `permutations=[...]`).
    """
    from .cluster_cert import _mechanism_weights
    from .local_cluster_decoders import decode_equivariant_localized, generate_check_automorphism_group

    p = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    if max_cluster_size < 1:
        raise RefusalError("INVALID-CLUSTER-SIZE", "max_cluster_size must be >= 1")
    if kappa <= 0 or kappa >> problem.num_observables:
        raise RefusalError("INVALID-OBSERVABLE-MASK", "kappa must select at least one observable")
    radius = detector_range + 1
    adj = _mechanism_power_graph(problem, radius)
    M = problem.num_mechanisms
    degree = max(1, max((len(a) for a in adj), default=1))
    x_radius = 1 / (EULER_E_UPPER * (degree + 1) + EULER_E_UPPER ** 2 * degree)

    if heterogeneous:
        probs, _mm, _nn = _mechanism_weights(problem, p, "depolarizing")
        activities = [q / (Fraction(1, 1) - q) if q > 0 else Fraction(0, 1) for q in probs]
    else:
        x_hom = p / (1 - p)
        activities = [x_hom] * M
    x_max = max(activities, default=Fraction(0, 1))
    theta = x_max / x_radius

    failing = [Fraction(0, 1)] * (max_cluster_size + 1)
    failing_act = [Fraction(0, 1)] * (max_cluster_size + 1)
    total = 0

    if use_orbits:
        if permutations is None:
            raise RefusalError("FORGED-ORBIT-PERMUTATION", "use_orbits=True requires permutations")
        from ftqc_codes.interchange import transport_word
        group = generate_check_automorphism_group(problem, permutations)
        obs_kappa = 0
        for o_idx in range(problem.num_observables):
            if (kappa >> o_idx) & 1:
                obs_kappa ^= problem.observable_rows[o_idx]
        chk_pivots: dict[int, int] = {}
        for row in problem.check_rows:
            r = row
            while r:
                pb = r.bit_length() - 1
                if pb not in chk_pivots:
                    chk_pivots[pb] = r
                    break
                r ^= chk_pivots[pb]
        for g_inv in group["mech_invs"]:
            diff = obs_kappa ^ transport_word(obs_kappa, g_inv)
            while diff:
                pb = diff.bit_length() - 1
                if pb not in chk_pivots:
                    raise RefusalError(
                        "ORBIT-NOT-KAPPA-INVARIANT",
                        "Automorphism permutes logical observable parity kappa",
                    )
                diff ^= chk_pivots[pb]
        mech_to_orbit = group["mech_to_orbit"]
        orbits = group["orbits"]
        mech_perms = group["mech_perms"]
        orb_coset_reps: list[list[int]] = []
        for orb in orbits:
            r_a = int(orb["root"])
            seen_v: dict[int, int] = {}
            for g_idx, mp in enumerate(mech_perms):
                vv = mp[r_a]
                if vv not in seen_v:
                    seen_v[vv] = g_idx
            orb_coset_reps.append([seen_v[vv] for vv in orb["members"]])
        eq_cache: dict[int, tuple[int, bool]] = {0: (0, False)}

        def eq_obs(syn: int) -> tuple[int, bool]:
            if syn not in eq_cache:
                r = decode_equivariant_localized(
                    problem, syn, base_decoder, detector_range, group=group
                )
                eq_cache[syn] = (r.observable_mask, bool(r.stats.get("stabilizer_ambiguous", False)))
            return eq_cache[syn]

        def sign_eq_mask(mask: int) -> tuple[int, bool]:
            s = problem.syndrome_of(mask)
            o = problem.observable_of(mask)
            d_obs, ambig = eq_obs(s)
            sgn = -1 if ((o ^ d_obs) & kappa).bit_count() & 1 else 1
            return sgn, ambig

        def orb_extend(sub: tuple[int, ...], ext: set[int], closed: set[int], root_orb: int, root_v: int):
            nonlocal total
            total += 1
            if total > budget_cap:
                raise RefusalError(
                    "CLUSTER-BUDGET-EXCEEDED",
                    f"more than {budget_cap} orbit-compressed fault sets through size {max_cluster_size}",
                )
            mask = 0
            prod_x = Fraction(1, 1)
            n_min_o = 0
            for u in sub:
                mask |= 1 << u
                prod_x *= activities[u]
                if mech_to_orbit[u] == root_orb:
                    n_min_o += 1
            sgn, ambig = sign_eq_mask(mask)
            s_len = len(sub)
            if not ambig:
                if sgn < 0:
                    mult = Fraction(orbits[root_orb]["size"], n_min_o)
                    failing[s_len] += mult
                    failing_act[s_len] += mult * prod_x
            else:
                unit_mult = Fraction(1, n_min_o)
                for g_idx in orb_coset_reps[root_orb]:
                    mp = mech_perms[g_idx]
                    g_mask = 0
                    for u in sub:
                        g_mask |= 1 << mp[u]
                    g_sgn, _ = sign_eq_mask(g_mask)
                    if g_sgn < 0:
                        failing[s_len] += unit_mult
                        failing_act[s_len] += unit_mult * prod_x
            if s_len == max_cluster_size:
                return
            ext = set(ext)
            while ext:
                w = ext.pop()
                new = {u for u in adj[w] if u > root_v and mech_to_orbit[u] >= root_orb and u not in closed}
                orb_extend(sub + (w,), ext | new, closed | new, root_orb, root_v)

        for orb in orbits:
            v = int(orb["root"])
            root_orb = int(orb["orbit_id"])
            first = {u for u in adj[v] if u > v and mech_to_orbit[u] >= root_orb}
            orb_extend((v,), first, first | {v}, root_orb, v)
    else:
        signs = _Signs(problem, base_decoder, detector_range, kappa)
        for C in connected_sets(adj, max_cluster_size):
            total += 1
            if total > budget_cap:
                raise RefusalError("CLUSTER-BUDGET-EXCEEDED",
                                   f"more than {budget_cap} connected fault sets through size {max_cluster_size}")
            if signs.sign(C) < 0:
                failing[len(C)] += 1
                prod_x = Fraction(1, 1)
                for u in C:
                    prod_x *= activities[u]
                failing_act[len(C)] += prod_x

    failing_ints: dict[int, int] = {}
    for s in range(1, max_cluster_size + 1):
        if failing[s].denominator != 1:
            raise RefusalError("BURNSIDE-INTEGRALITY-ERROR", f"Non-integer Burnside count at size {s}")
        failing_ints[s] = failing[s].numerator
    first = next((s for s in range(1, max_cluster_size + 1) if failing_ints[s]), None)
    t = (first - 1) if first is not None else max_cluster_size
    s_rem = min(max_cluster_size + 1, t + 2)

    het_kp = _solve_het_linked_kp(adj, activities, s_rem) if heterogeneous else None
    scalar_converged = theta <= 1
    subthreshold = bool(het_kp["converged"]) if het_kp is not None else scalar_converged
    if not heterogeneous and het_kp is None and theta <= 1:
        # Scalar theorem holds
        subthreshold = True

    out: dict[str, Any] = {
        "mode": "linked_cluster",
        "evidence_kind": "analytical_linked_cluster_enclosure",
        "decoder": {
            "algorithm": "equivariant_localized" if use_orbits else "localized",
            "base": base_decoder,
            "detector_range": detector_range,
        },
        "observable_mask": kappa,
        "physical_p": f"{p.numerator}/{p.denominator}",
        "heterogeneous": heterogeneous,
        "orbit_compressed": use_orbits,
        "additivity": f"proved for a localized decoder at mechanism range {radius} (module docstring)",
        "mechanism_range": radius,
        "interaction_degree": degree,
        "connected_sets_decoded": total,
        "max_cluster_size": max_cluster_size,
        "failing_connected_sets_by_size": {str(s): failing_ints[s] for s in range(1, max_cluster_size + 1)},
        "corrected_through_size": t,
        "activity_radius": f"{x_radius.numerator}/{x_radius.denominator}",
        "theta": fraction_to_outward_strs(het_kp["scale_factor"], digits=digits)[1] if (het_kp and het_kp["converged"]) else fraction_to_outward_strs(theta, digits=digits)[1],
        "noise": "heterogeneous independent faults" if heterogeneous else "independent faults, the same probability on every mechanism",
    }
    if not subthreshold:
        out.update(subthreshold_condition_met=False, ler_lo="0", ler_hi="1")
        return out

    leading = sum((failing_act[s] for s in range(1, max_cluster_size + 1)), Fraction(0))
    rem_cands: list[Fraction] = []
    if theta <= 1:
        rem_cands.append(2 * M * (theta ** s_rem))
    if het_kp is not None and het_kp["tail_ub"] is not None:
        rem_cands.append(het_kp["tail_ub"])
    remainder = min(rem_cands)

    y_hi = 2 * leading + remainder
    y_lo = 2 * leading - remainder
    hi = min(Fraction(1, 2), y_hi / 2)
    lo = max(Fraction(0), (y_lo - y_lo * y_lo / 2) / 2) if y_lo > 0 else Fraction(0)
    if not 0 <= lo <= hi <= Fraction(1, 2):
        raise RefusalError("ENCLOSURE-ORDER", "computed bounds are not ordered")
    lo_str, _ = fraction_to_outward_strs(lo, digits=digits)
    _, hi_str = fraction_to_outward_strs(hi, digits=digits)
    out.update(
        subthreshold_condition_met=True,
        leading_sum=fraction_to_outward_strs(leading, digits=digits)[1],
        remainder=fraction_to_outward_strs(remainder, digits=digits)[1],
        ler_lo=lo_str,
        ler_hi=hi_str,
        lower_bound_nontrivial=lo > 0,
    )
    return out
