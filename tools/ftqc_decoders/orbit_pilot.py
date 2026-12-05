"""Stratified orbit-coordinate pilot validation, exact complete-graph masses, and Serfling bounds.

Zero `float` or `complex` literals or calls appear anywhere in this module.
"""

from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from math import lcm
from typing import Any

from .decimal_bounds import RefusalError, fraction_to_outward_strs
from .dem import DecodingProblem


def _poly_add_scaled(dst: list[list[int]], src: list[list[int]], scale: int, max_deg: int) -> None:
    for ka in range(max_deg + 1):
        row_s = src[ka]
        row_d = dst[ka]
        for kg in range(max_deg + 1 - ka):
            v = row_s[kg]
            if v:
                row_d[kg] += v * scale


def complete_graph_orbit_coord_masses(
    weights: list[Fraction],
    mech_to_orbit: list[int],
    orbit_root: int,
    orbit_size: int,
    orbit_idx: int,
    *,
    subshard_depth: int,
    subshard_mod: int,
    max_cluster_size: int,
) -> dict[str, Any]:
    """Compute exact rational checked counts & weights per coordinate on a complete graph K_N.

    Matches `eval_cluster_orbit_shard` coordinate-by-coordinate (`0..subshard_mod-1`)
    for `subshard_depth in (2, 3)` (and `4` on smaller orbits) with zero decoding.
    """
    if subshard_mod < 1:
        raise RefusalError("INVALID-SHARD-CONFIG", f"subshard_mod must be >= 1, got {subshard_mod}")
    if subshard_depth not in (2, 3, 4) or (subshard_depth >= 3 and max_cluster_size < subshard_depth):
        raise RefusalError("INVALID-SUBSHARD-DEPTH", f"Invalid depth={subshard_depth} for w={max_cluster_size}")

    n = len(weights)
    den_lcm = 1
    for w in weights:
        den_lcm = lcm(den_lcm, w.denominator)
    q_int = [int((w * den_lcm).numerator) for w in weights]

    elig = [u for u in range(orbit_root + 1, n) if mech_to_orbit[u] >= orbit_idx]
    m = len(elig)

    # Suffix bivariate DP: suf_w[pos][ka][kg] and suf_c[pos][ka][kg] for suffix elig[pos:]
    # Only need total degree up to max_deg = max_cluster_size - 1 (for depth >= 2, max_deg = max_cluster_size - 2)
    max_deg = max(0, max_cluster_size - 2)
    # Build suffix tables for pos = m down to 0
    suf_w: list[list[list[int]]] = [[[0] * (max_deg + 1) for _ in range(max_deg + 1)] for _ in range(m + 1)]
    suf_c: list[list[list[int]]] = [[[0] * (max_deg + 1) for _ in range(max_deg + 1)] for _ in range(m + 1)]
    suf_w[m][0][0] = 1
    suf_c[m][0][0] = 1
    for pos in range(m - 1, -1, -1):
        u = elig[pos]
        qu = q_int[u]
        in_a = mech_to_orbit[u] == orbit_idx
        prev_w = suf_w[pos + 1]
        prev_c = suf_c[pos + 1]
        cur_w = [row[:] for row in prev_w]
        cur_c = [row[:] for row in prev_c]
        for ka in range(max_deg + 1):
            for kg in range(max_deg + 1 - ka):
                vw = prev_w[ka][kg]
                vc = prev_c[ka][kg]
                if vw == 0 and vc == 0:
                    continue
                if in_a:
                    if ka + 1 + kg <= max_deg:
                        cur_w[ka + 1][kg] += vw * qu
                        cur_c[ka + 1][kg] += vc
                else:
                    if ka + kg + 1 <= max_deg:
                        cur_w[ka][kg + 1] += vw * qu
                        cur_c[ka][kg + 1] += vc
        suf_w[pos] = cur_w
        suf_c[pos] = cur_c

    # Mult LCM across cnt_in_a = 1..max_cluster_size
    mult_lcm = 1
    for d in range(1, max_cluster_size + 1):
        mult_lcm = lcm(mult_lcm, d)
    mult_scaled = [0] * (max_cluster_size + 1)
    for d in range(1, max_cluster_size + 1):
        mult_scaled[d] = (orbit_size * mult_lcm) // d

    # Accumulate integer numerators per (size, idx)
    cnt_nums = [[0] * subshard_mod for _ in range(max_cluster_size + 1)]
    wgt_nums = [[0] * subshard_mod for _ in range(max_cluster_size + 1)]

    # Size 1: (r_a,) at idx 0
    cnt_nums[1][0] += mult_scaled[1]
    wgt_nums[1][0] += mult_scaled[1] * q_int[orbit_root]

    qr = q_int[orbit_root]

    if subshard_depth == 2 and max_cluster_size >= 2:
        for bi, w in enumerate(elig):
            idx = bi % subshard_mod
            pa = 1 if mech_to_orbit[w] == orbit_idx else 0
            pw = qr * q_int[w]
            sw = suf_w[bi + 1]
            sc = suf_c[bi + 1]
            for ka in range(max_cluster_size - 1):
                for kg in range(max_cluster_size - 1 - ka):
                    s = 2 + ka + kg
                    ms = mult_scaled[1 + pa + ka]
                    cnt_nums[s][idx] += ms * sc[ka][kg]
                    wgt_nums[s][idx] += ms * pw * sw[ka][kg]

    elif subshard_depth == 3 and max_cluster_size >= 3:
        # Precompute suffix contribution per (pa_total in {0,1,2}, vi, s) for s >= 3
        pre_c = [[[0] * (max_cluster_size + 1) for _ in range(m)] for _ in range(3)]
        pre_w = [[[0] * (max_cluster_size + 1) for _ in range(m)] for _ in range(3)]
        for vi in range(m):
            v = elig[vi]
            qv = q_int[v]
            sw = suf_w[vi + 1]
            sc = suf_c[vi + 1]
            for pa_tot in range(3):
                for ka in range(max_cluster_size - 2):
                    for kg in range(max_cluster_size - 2 - ka):
                        s = 3 + ka + kg
                        ms = mult_scaled[1 + pa_tot + ka]
                        pre_c[pa_tot][vi][s] += ms * sc[ka][kg]
                        pre_w[pa_tot][vi][s] += ms * qv * sw[ka][kg]

        pair_idx = 0
        for bi, w in enumerate(elig):
            idx2 = bi % subshard_mod
            pa_w = 1 if mech_to_orbit[w] == orbit_idx else 0
            ms2 = mult_scaled[1 + pa_w]
            pw2 = qr * q_int[w]
            cnt_nums[2][idx2] += ms2
            wgt_nums[2][idx2] += ms2 * pw2
            for vi in range(bi + 1, m):
                idx3 = pair_idx % subshard_mod
                pa_tot = pa_w + (1 if mech_to_orbit[elig[vi]] == orbit_idx else 0)
                pc = pre_c[pa_tot][vi]
                pw = pre_w[pa_tot][vi]
                for s in range(3, max_cluster_size + 1):
                    cnt_nums[s][idx3] += pc[s]
                    wgt_nums[s][idx3] += pw2 * pw[s]
                pair_idx += 1

    elif subshard_depth == 4 and max_cluster_size >= 4:
        pre4_c = [[[0] * (max_cluster_size + 1) for _ in range(m)] for _ in range(4)]
        pre4_w = [[[0] * (max_cluster_size + 1) for _ in range(m)] for _ in range(4)]
        for ui in range(m):
            qu = q_int[elig[ui]]
            sw = suf_w[ui + 1]
            sc = suf_c[ui + 1]
            for pa_tot in range(4):
                for ka in range(max_cluster_size - 3):
                    for kg in range(max_cluster_size - 3 - ka):
                        s = 4 + ka + kg
                        ms = mult_scaled[1 + pa_tot + ka]
                        pre4_c[pa_tot][ui][s] += ms * sc[ka][kg]
                        pre4_w[pa_tot][ui][s] += ms * qu * sw[ka][kg]

        pair_idx = 0
        triple_idx = 0
        for bi, w in enumerate(elig):
            idx2 = bi % subshard_mod
            pa_w = 1 if mech_to_orbit[w] == orbit_idx else 0
            ms2 = mult_scaled[1 + pa_w]
            pw2 = qr * q_int[w]
            cnt_nums[2][idx2] += ms2
            wgt_nums[2][idx2] += ms2 * pw2
            for vi in range(bi + 1, m):
                idx3 = pair_idx % subshard_mod
                v = elig[vi]
                pa_wv = pa_w + (1 if mech_to_orbit[v] == orbit_idx else 0)
                ms3 = mult_scaled[1 + pa_wv]
                pw3 = pw2 * q_int[v]
                cnt_nums[3][idx3] += ms3
                wgt_nums[3][idx3] += ms3 * pw3
                pair_idx += 1
                for ui in range(vi + 1, m):
                    idx4 = triple_idx % subshard_mod
                    pa_tot = pa_wv + (1 if mech_to_orbit[elig[ui]] == orbit_idx else 0)
                    pc = pre4_c[pa_tot][ui]
                    pw = pre4_w[pa_tot][ui]
                    for s in range(4, max_cluster_size + 1):
                        cnt_nums[s][idx4] += pc[s]
                        wgt_nums[s][idx4] += pw3 * pw[s]
                    triple_idx += 1

    # Convert to exact Fractions
    checked_counts_by_idx: list[dict[int, Fraction]] = []
    checked_weights_by_idx: list[dict[int, Fraction]] = []
    for idx in range(subshard_mod):
        cc_map: dict[int, Fraction] = {}
        cw_map: dict[int, Fraction] = {}
        den_w = mult_lcm
        for s in range(1, max_cluster_size + 1):
            den_w *= den_lcm
            cc_map[s] = Fraction(cnt_nums[s][idx], mult_lcm)
            cw_map[s] = Fraction(wgt_nums[s][idx], den_w)
        checked_counts_by_idx.append(cc_map)
        checked_weights_by_idx.append(cw_map)

    return {
        "orbit_idx": orbit_idx,
        "subshard_depth": subshard_depth,
        "subshard_mod": subshard_mod,
        "max_cluster_size": max_cluster_size,
        "checked_counts_by_idx": checked_counts_by_idx,
        "checked_weights_by_idx": checked_weights_by_idx,
    }


def validate_pilot_manifest_and_shards(
    problem: DecodingProblem,
    manifest_coords: list[dict[str, Any]],
    shards: list[dict[str, Any]],
    *,
    target_size: int | None = None,
    require_complete: bool = False,
) -> list[dict[str, Any]]:
    """Validate a coordinate sample manifest and observed shards against forgery, drops, duplicates, and overlaps.

    Each manifest coordinate has keys `orbit_idx`, `subshard_depth`, `subshard_mod`, `subshard_idx`.
    Returns validated shards aligned 1-to-1 with manifest coordinates (or observed subset if `require_complete=False`).
    """
    p_sha = problem.canonical_sha256()

    seen_manifest: set[tuple[int, int, int, int]] = set()
    orbit_partition: dict[int, tuple[int, int]] = {}
    expected_map: dict[tuple[int, int, int, int], dict[str, Any]] = {}
    for entry in manifest_coords:
        orb = int(entry["orbit_idx"])
        dep = int(entry["subshard_depth"])
        mod = int(entry["subshard_mod"])
        idx = int(entry["subshard_idx"])
        if mod < 1 or idx < 0 or idx >= mod or dep not in (2, 3, 4):
            raise RefusalError("INVALID-MANIFEST-COORDINATE", f"Invalid coordinate {entry}")
        prev = orbit_partition.get(orb)
        if prev is not None and prev != (dep, mod):
            raise RefusalError(
                "MANIFEST-OVERLAP-ERROR",
                f"Overlapping partition scheme in orbit {orb}: {prev} vs {(dep, mod)}",
            )
        orbit_partition[orb] = (dep, mod)
        coord = (orb, dep, mod, idx)
        if coord in seen_manifest:
            raise RefusalError("MANIFEST-DUPLICATE-COORDINATE", f"Duplicate manifest coordinate {coord}")
        seen_manifest.add(coord)
        expected_map[coord] = entry

    observed_map: dict[tuple[int, int, int, int], dict[str, Any]] = {}
    for sh in shards:
        if sh.get("problem_sha256") != p_sha:
            raise RefusalError("SHARD-PROBLEM-MISMATCH", "Pilot shard problem_sha256 mismatch")
        os_ = int(sh["orbit_start"])
        oe_ = int(sh["orbit_end"])
        if oe_ != os_ + 1:
            raise RefusalError("INVALID-PILOT-SHARD", f"Expected single-orbit shard, got [{os_}, {oe_})")
        dep = int(sh.get("subshard_depth", 2))
        mod = int(sh.get("subshard_mod", 1))
        idx = int(sh.get("subshard_idx", 0))
        max_s = int(sh["max_cluster_size"])
        if target_size is not None and max_s < target_size:
            raise RefusalError("INVALID-CLUSTER-SIZE", f"Shard max_cluster_size={max_s} < target_size={target_size}")
        if target_size is not None and bool(sh.get("decode_failures_only", False)) and max_s == target_size:
            raise RefusalError(
                "DECODE-FAILURES-ONLY-FORBIDDEN",
                f"Shard {os_}/{dep}/{idx}/{mod} has decode_failures_only=True at target_size={target_size}",
            )
        prev = orbit_partition.get(os_)
        if prev is None:
            raise RefusalError("UNDECLARED-ORBIT-SHARD", f"Shard orbit {os_} not in manifest")
        if prev != (dep, mod):
            raise RefusalError(
                "SHARD-OVERLAP-ERROR",
                f"Shard orbit {os_} has (depth,mod)={(dep, mod)}, manifest expects {prev}",
            )
        coord = (os_, dep, mod, idx)
        if coord not in expected_map:
            raise RefusalError("UNDECLARED-COORDINATE-SHARD", f"Shard coordinate {coord} not in manifest")
        if coord in observed_map:
            raise RefusalError("SHARD-DUPLICATE-COORDINATE", f"Duplicate shard for coordinate {coord}")
        observed_map[coord] = sh

    if require_complete and len(observed_map) != len(expected_map):
        missing = sorted(expected_map.keys() - observed_map.keys())
        raise RefusalError("MANIFEST-COVERAGE-GAP", f"Missing {len(missing)} coordinates, first={missing[0]}")

    return [observed_map[c] for c in sorted(observed_map.keys())]


def serfling_upper_margin(
    strata_caps_and_counts: list[tuple[int, int, Fraction]],
    alpha: Fraction,
    *,
    digits: int = 30,
) -> Fraction:
    """Conservative rational upper margin for sum_h N_h (mu_h - Xbar_h) via Serfling (1974).

    Each tuple is `(N_h, n_h, R_h)` where `0 <= X_{h,i} <= R_h`, `1 <= n_h <= N_h`.
    Returns an exact Fraction upper-bounding sqrt((1/2) * ln(1/alpha) * sum_{n_h<N_h} N_h(N_h - n_h + 1)/n_h * R_h^2).
    """
    if alpha <= 0 or alpha >= 1:
        raise RefusalError("INVALID-ALPHA", f"alpha must lie in (0, 1), got {alpha}")

    var_proxy = Fraction(0, 1)
    for n_pop, n_samp, cap in strata_caps_and_counts:
        if n_pop < 1 or n_samp < 1 or n_samp > n_pop or cap < 0:
            raise RefusalError("INVALID-STRATUM-PARAMS", f"Invalid (N={n_pop}, n={n_samp}, R={cap})")
        if n_samp == n_pop or cap == 0:
            continue
        var_proxy += Fraction(n_pop * (n_pop - n_samp + 1), 2 * n_samp) * (cap * cap)

    if var_proxy == 0:
        return Fraction(0, 1)

    with localcontext() as ctx:
        ctx.prec = max(80, digits + 40)
        ctx.rounding = ROUND_CEILING
        inv_alpha_d = Decimal(alpha.denominator) / Decimal(alpha.numerator)
        ln_inv_alpha = inv_alpha_d.ln()
        vp_d = Decimal(var_proxy.numerator) / Decimal(var_proxy.denominator)
        rad = ln_inv_alpha * vp_d
        margin_d = rad.sqrt()
        # Convert rounded-up Decimal to exact Fraction
        return Fraction(margin_d)


def stratified_srswor_summary(
    strata_records: list[dict[str, Any]],
    total_population_mass: Fraction,
    *,
    alpha: Fraction = Fraction(1, 20),
    digits: int = 24,
) -> dict[str, Any]:
    """Compute exact deterministic bounds, unbiased SRSWOR estimator, variance, and Serfling CI.

    Each record in `strata_records` has:
      - `stratum_id`: str
      - `N_h`: int (population size of coordinates in stratum)
      - `n_h`: int (sampled completed coordinates in stratum, >= 1)
      - `cap_h`: Fraction (exact upper bound M_h^{max} on failing mass of any coordinate in stratum)
      - `checked_masses`: list[Fraction] (length n_h)
      - `failing_masses`: list[Fraction] (length n_h)
    """
    obs_checked = Fraction(0, 1)
    obs_failing = Fraction(0, 1)
    est_checked = Fraction(0, 1)
    est_failing = Fraction(0, 1)
    srswor_var_failing = Fraction(0, 1)
    caps_and_counts: list[tuple[int, int, Fraction]] = []

    for st in strata_records:
        n_pop = int(st["N_h"])
        n_samp = int(st["n_h"])
        cap_h = Fraction(st["cap_h"])
        cm = [Fraction(x) for x in st["checked_masses"]]
        fm = [Fraction(x) for x in st["failing_masses"]]
        if len(cm) != n_samp or len(fm) != n_samp:
            raise RefusalError("STRATUM-COUNT-MISMATCH", f"Stratum {st.get('stratum_id')} sample length != n_h")
        for x in fm:
            if x < 0 or x > cap_h:
                raise RefusalError("STRATUM-CAP-VIOLATION", f"Observed mass {x} outside [0, {cap_h}]")

        sum_c = sum(cm, Fraction(0, 1))
        sum_f = sum(fm, Fraction(0, 1))
        obs_checked += sum_c
        obs_failing += sum_f
        est_checked += Fraction(n_pop, n_samp) * sum_c
        est_failing += Fraction(n_pop, n_samp) * sum_f
        caps_and_counts.append((n_pop, n_samp, cap_h))

        if n_samp < n_pop and n_samp >= 2:
            mean_f = sum_f / n_samp
            ss = sum(((x - mean_f) ** 2 for x in fm), Fraction(0, 1))
            s2 = ss / (n_samp - 1)
            f_h = Fraction(n_samp, n_pop)
            srswor_var_failing += (Fraction(n_pop * n_pop, n_samp) * (Fraction(1, 1) - f_h)) * s2

    unchecked_mass = max(Fraction(0, 1), Fraction(total_population_mass) - obs_checked)
    det_lo = obs_failing
    det_hi = min(Fraction(total_population_mass), obs_failing + unchecked_mass)

    margin_1sided = serfling_upper_margin(caps_and_counts, alpha, digits=digits)
    margin_2sided = serfling_upper_margin(caps_and_counts, alpha / 2, digits=digits)
    serf_upper_1sided = min(det_hi, est_failing + margin_1sided)
    serf_lo = max(det_lo, est_failing - margin_2sided)
    serf_hi = min(det_hi, est_failing + margin_2sided)

    with localcontext() as ctx:
        ctx.prec = max(60, digits + 20)
        ctx.rounding = ROUND_CEILING
        se_d = (Decimal(srswor_var_failing.numerator) / Decimal(srswor_var_failing.denominator)).sqrt()
        srswor_se = Fraction(se_d)

    def _pack(v: Fraction) -> dict[str, str]:
        lo, hi = fraction_to_outward_strs(v, digits=digits)
        return {"exact": f"{v.numerator}/{v.denominator}", "lo": lo, "hi": hi}

    return {
        "total_population_mass": _pack(Fraction(total_population_mass)),
        "observed_checked_mass": _pack(obs_checked),
        "observed_failing_mass": _pack(obs_failing),
        "unchecked_mass": _pack(unchecked_mass),
        "deterministic_lo": _pack(det_lo),
        "deterministic_hi": _pack(det_hi),
        "estimated_checked_mass": _pack(est_checked),
        "estimated_failing_mass": _pack(est_failing),
        "srswor_variance_failing": _pack(srswor_var_failing),
        "srswor_se_failing": _pack(srswor_se),
        "serfling_alpha": f"{alpha.numerator}/{alpha.denominator}",
        "serfling_margin_1sided": _pack(margin_1sided),
        "serfling_upper_1sided": _pack(serf_upper_1sided),
        "serfling_margin_2sided": _pack(margin_2sided),
        "serfling_lo": _pack(serf_lo),
        "serfling_hi": _pack(serf_hi),
    }
