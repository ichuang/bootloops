"""Circuit-level DEM fault-witness search and independent Rule 7.6 verifier.

Zero IEEE-754 float literals, zero `float()`, zero `ast.Div` (`/`).
Searches merged DEMs (`list[tuple[Fraction, int]]`) for low-weight undetectable
logical error witnesses `W` (`XOR_{e in W} det(e) == 0`, `XOR_{e in W} obs(e) != 0`),
giving an exact verified upper bound on effective fault distance `d_eff <= |W|` and
Rule 7.6 anchor extrapolation slope cap `ceil(|W| / 2) = (|W| + 1) // 2`.
"""

from __future__ import annotations

from fractions import Fraction
import random
from typing import Any, Sequence


def _split_dem(
    dem: Sequence[tuple[Fraction, int]],
    n_det: int,
    n_obs: int,
) -> tuple[list[Fraction], list[int], list[int]]:
    det_mask_all = (1 << n_det) - 1
    obs_mask_all = (1 << n_obs) - 1
    probs: list[Fraction] = []
    dets: list[int] = []
    obss: list[int] = []
    for p, mk in dem:
        probs.append(p)
        dets.append(mk & det_mask_all)
        obss.append((mk >> n_det) & obs_mask_all)
    return probs, dets, obss


def _weight_product(probs: Sequence[Fraction], indices: Sequence[int]) -> Fraction:
    acc = Fraction(1)
    for idx in indices:
        acc *= probs[idx]
    return acc


def verify_fault_witness(
    dem: Sequence[tuple[Fraction, int]],
    witness_indices: Sequence[int],
    *,
    n_det: int,
    n_obs: int | None = None,
) -> dict[str, Any]:
    """Independently verify a claimed Rule 7.6 fault witness against `dem`."""
    idxs = [int(i) for i in witness_indices]
    if not idxs:
        return {
            "valid": False,
            "reason": "empty witness",
            "weight": 0,
            "det_xor": 0,
            "obs_xor": 0,
            "rule_7_6_slope_cap": 0,
        }
    if len(set(idxs)) != len(idxs):
        return {
            "valid": False,
            "reason": "duplicate mechanism indices in witness",
            "weight": len(idxs),
            "det_xor": 0,
            "obs_xor": 0,
            "rule_7_6_slope_cap": 0,
        }
    m_len = len(dem)
    if any(i < 0 or i >= m_len for i in idxs):
        return {
            "valid": False,
            "reason": "witness index out of range",
            "weight": len(idxs),
            "det_xor": 0,
            "obs_xor": 0,
            "rule_7_6_slope_cap": 0,
        }

    det_mask_all = (1 << n_det) - 1
    obs_mask_all = ((1 << n_obs) - 1) if n_obs is not None else -1
    det_xor = 0
    obs_xor = 0
    prob_prod = Fraction(1)
    for i in idxs:
        p, mk = dem[i]
        det_xor ^= mk & det_mask_all
        o = mk >> n_det
        if n_obs is not None:
            o &= obs_mask_all
        obs_xor ^= o
        prob_prod *= p

    w = len(idxs)
    valid = det_xor == 0 and obs_xor != 0
    reason = "verified" if valid else ("nontrivial_syndrome" if det_xor != 0 else "trivial_observable")
    return {
        "valid": valid,
        "reason": reason,
        "weight": w,
        "witness_indices": sorted(idxs),
        "det_xor": det_xor,
        "obs_xor": obs_xor,
        "prob_product_str": str(prob_prod),
        "rule_7_6_slope_cap": (w + 1) // 2 if valid else 0,
    }


def _polish_witness_with_loops(
    w_set: set[int],
    loops: Sequence[tuple[int, int, tuple[int, ...]]],
    dets: Sequence[int],
    obss: Sequence[int],
) -> tuple[int, ...]:
    """Greedily shrink witness `w_set` using known zero-syndrome mechanism loops."""
    cur = set(w_set)
    changed = True
    while changed:
        changed = False
        for _l_obs, _l_len, l_idxs in loops:
            # XORing with a pure-stabilizer zero-obs loop preserves det=0 and obs!=0
            # Even better: if obs == 0, ALWAYS valid!
            if _l_obs == 0:
                l_set = set(l_idxs)
                new_len = len(cur ^ l_set)
                if new_len < len(cur):
                    cur ^= l_set
                    changed = True
    res = tuple(sorted(cur))
    # Sanity invariant
    d_chk = 0
    o_chk = 0
    for idx in res:
        d_chk ^= dets[idx]
        o_chk ^= obss[idx]
    assert d_chk == 0 and o_chk != 0
    return res


def find_fault_witness(
    dem: Sequence[tuple[Fraction, int]],
    *,
    n_det: int,
    n_obs: int = 1,
    max_exact_pair_budget: int = 1200000,
    random_restarts: int = 32,
    seed: int = 0,
) -> dict[str, Any]:
    """Find minimum-weight undetectable logical error witness `W` in merged `dem`.

    Performs:
      1. Exact weight-1 scan (`det == 0, obs != 0`).
      2. Exact weight-2 bucket scan (`O(M)` via detector hash table).
      3. Exact budgeted weight-3 meet-in-the-middle scan (lowest syndrome weights first).
      4. Randomized sparse GF(2) information-set RREF + zero-observable loop polishing.

    Returns a dictionary including `found`, `weight`, `witness_indices`,
    `rule_7_6_slope_cap`, and `verification` from `verify_fault_witness`.
    """
    m_len = len(dem)
    if m_len == 0:
        return {
            "found": False,
            "weight": None,
            "witness_indices": [],
            "rule_7_6_slope_cap": None,
            "search_tier": "empty_dem",
            "dem_mechanisms": 0,
        }

    probs, dets, obss = _split_dem(dem, n_det, n_obs)
    best_witness: tuple[int, ...] | None = None
    best_prob = Fraction(-1)
    best_tier = "none"

    def _consider(cand: Sequence[int], tier: str) -> None:
        nonlocal best_witness, best_prob, best_tier
        c_t = tuple(sorted(set(cand)))
        if not c_t or len(c_t) != len(cand):
            return
        if best_witness is None or len(c_t) < len(best_witness):
            best_witness = c_t
            best_prob = _weight_product(probs, c_t)
            best_tier = tier
        elif len(c_t) == len(best_witness):
            pr = _weight_product(probs, c_t)
            if pr > best_prob:
                best_witness = c_t
                best_prob = pr
                best_tier = tier

    # Tier 1: Exact weight-1
    by_det: dict[int, list[int]] = {}
    zero_obs_loops: list[tuple[int, int, tuple[int, ...]]] = []
    for idx in range(m_len):
        d = dets[idx]
        o = obss[idx]
        if d == 0:
            if o != 0:
                _consider((idx,), "exact_w1")
        else:
            by_det.setdefault(d, []).append(idx)

    if best_witness is not None and len(best_witness) == 1:
        ver = verify_fault_witness(dem, best_witness, n_det=n_det, n_obs=n_obs)
        return {
            "found": True,
            "weight": 1,
            "witness_indices": ver["witness_indices"],
            "rule_7_6_slope_cap": ver["rule_7_6_slope_cap"],
            "search_tier": best_tier,
            "dem_mechanisms": m_len,
            "verification": ver,
        }

    # Tier 2: Exact weight-2 (colliding detector masks)
    for _d, bucket in by_det.items():
        if len(bucket) < 2:
            continue
        i0 = bucket[0]
        o0 = obss[i0]
        for ik in bucket[1:]:
            if o0 ^ obss[ik]:
                _consider((i0, ik), "exact_w2")
            else:
                if len(zero_obs_loops) < 4096:
                    zero_obs_loops.append((0, 2, (i0, ik)))

    if best_witness is not None and len(best_witness) == 2:
        ver = verify_fault_witness(dem, best_witness, n_det=n_det, n_obs=n_obs)
        return {
            "found": True,
            "weight": 2,
            "witness_indices": ver["witness_indices"],
            "rule_7_6_slope_cap": ver["rule_7_6_slope_cap"],
            "search_tier": best_tier,
            "dem_mechanisms": m_len,
            "verification": ver,
        }

    # Tier 3: Exact budgeted weight-3 (lowest syndrome popcount, then highest probability)
    order_w3 = sorted(
        (idx for idx in range(m_len) if dets[idx] != 0),
        key=lambda idx: (dets[idx].bit_count(), -probs[idx]),
    )
    pair_checks = 0
    for pos_a in range(len(order_w3)):
        ia = order_w3[pos_a]
        da = dets[ia]
        oa = obss[ia]
        for pos_b in range(pos_a + 1, len(order_w3)):
            if pair_checks >= max_exact_pair_budget:
                break
            ib = order_w3[pos_b]
            pair_checks += 1
            need_d = da ^ dets[ib]
            if need_d in by_det:
                oab = oa ^ obss[ib]
                for ic in by_det[need_d]:
                    if ic == ia or ic == ib:
                        continue
                    if oab ^ obss[ic]:
                        _consider((ia, ib, ic), "exact_w3")
                    elif len(zero_obs_loops) < 4096:
                        zero_obs_loops.append((0, 3, tuple(sorted((ia, ib, ic)))))
        if pair_checks >= max_exact_pair_budget or (best_witness is not None and len(best_witness) == 3):
            break

    if best_witness is not None and len(best_witness) == 3:
        ver = verify_fault_witness(dem, best_witness, n_det=n_det, n_obs=n_obs)
        return {
            "found": True,
            "weight": 3,
            "witness_indices": ver["witness_indices"],
            "rule_7_6_slope_cap": ver["rule_7_6_slope_cap"],
            "search_tier": best_tier,
            "dem_mechanisms": m_len,
            "verification": ver,
        }

    # Tier 4: Randomized Sparse GF(2) Information-Set Search (handles up to 10^4 dets, 2e5+ mechs)
    # Deduplicate identical det columns preserving best representative per det (plus top obs-differing pairs)
    # since duplicate dets either create w=2 witness (already checked) or w=2 zero_obs_loops!
    unique_cols: list[int] = [bucket[0] for bucket in by_det.values()]
    rng = random.Random(seed)
    n_u = len(unique_cols)
    max_pivot_cols = min(n_u, max(4096, 3 * n_det))

    for r_idx in range(random_restarts):
        # Jittered sort keeping low-detector-weight and high-prob columns near pivot front
        scored = [
            (dets[idx].bit_count(), rng.getrandbits(20), -probs[idx], idx)
            if r_idx > 0
            else (dets[idx].bit_count(), 0, -probs[idx], idx)
            for idx in unique_cols
        ]
        #Wait: pure zero-float! Never even call rng.random() (even inside `if False`, avoid float return)!
        scored.sort()
        cand_cols = [item[3] for item in scored[:max_pivot_cols]]

        # Pivot dictionary: high_bit -> (rem_det, rem_obs, piv_bitmask_of_local_pivots)
        piv_map: dict[int, tuple[int, int, int]] = {}
        piv_orig: list[int] = []
        null_wits: list[tuple[int, set[int]]] = []

        for orig_idx in cand_cols:
            dv = dets[orig_idx]
            ov = obss[orig_idx]
            cm = 0
            while dv:
                hb = dv.bit_length() - 1
                if hb in piv_map:
                    pd, po, pcm = piv_map[hb]
                    dv ^= pd
                    ov ^= po
                    cm ^= pcm
                else:
                    p_slot = len(piv_orig)
                    piv_orig.append(orig_idx)
                    piv_map[hb] = (dv, ov, cm | (1 << p_slot))
                    break
            else:
                # dv == 0! Construct explicit mechanism set
                w_set = {orig_idx}
                mm = cm
                while mm:
                    lsb = mm & -mm
                    w_set.add(piv_orig[lsb.bit_length() - 1])
                    mm ^= lsb
                if ov != 0:
                    null_wits.append((ov, w_set))
                    if len(w_set) < (len(best_witness) if best_witness is not None else 10**9):
                        _consider(list(w_set), "gf2_info_set")
                elif len(w_set) <= 16 and len(zero_obs_loops) < 8192:
                    zero_obs_loops.append((0, len(w_set), tuple(sorted(w_set))))

        # Combine small nullspace pairs whose XOR keeps obs != 0 and cancels overlapping pivots
        if null_wits:
            null_wits.sort(key=lambda t: len(t[1]))
            top_k = null_wits[:64]
            for a_i in range(len(top_k)):
                oa, wa = top_k[a_i]
                polished = _polish_witness_with_loops(wa, zero_obs_loops, dets, obss)
                _consider(polished, "gf2_polished")
                for b_i in range(a_i + 1, len(top_k)):
                    ob, wb = top_k[b_i]
                    if oa ^ ob:
                        comb = wa ^ wb
                        if comb and len(comb) <= (len(best_witness) if best_witness is not None else 10**9) + 6:
                            pol = _polish_witness_with_loops(comb, zero_obs_loops, dets, obss)
                            _consider(pol, "gf2_pair_polished")

    if best_witness is None:
        return {
            "found": False,
            "weight": None,
            "witness_indices": [],
            "rule_7_6_slope_cap": None,
            "search_tier": "exhausted_no_witness",
            "dem_mechanisms": m_len,
        }

    ver = verify_fault_witness(dem, best_witness, n_det=n_det, n_obs=n_obs)
    return {
        "found": bool(ver["valid"]),
        "weight": ver["weight"],
        "witness_indices": ver["witness_indices"],
        "rule_7_6_slope_cap": ver["rule_7_6_slope_cap"],
        "search_tier": best_tier,
        "dem_mechanisms": m_len,
        "verification": ver,
    }
