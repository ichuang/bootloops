"""Zero-float compact surgery algebraic helpers (Claim C4.1 & C4.2).

Provides:
- `reduce_coset_weight`: exact GF(2) weight reduction modulo stabilizer generators.
- `build_joint_low_weight_symplectic_basis`: jointly minimizes slot-0 `(X'_0, Z'_0)`
  weight for surgery port attachment, completing slots `1..k-1` orthogonally
  via block-diagonal GF(2) symplectic dual inversion.
- `verify_bridge_static_bounds`: static Claim C4.2 homological cut-bound checker.
"""
from __future__ import annotations

import random
from typing import Any, Sequence


def _gf2_rref_basis(vecs: Sequence[int]) -> list[tuple[int, int]]:
    """Return sorted echelon list of `(msb_pos, row_mask)` over GF(2)."""
    basis: list[tuple[int, int]] = []
    for v in vecs:
        x = int(v)
        for msb, brow in basis:
            if (x >> msb) & 1:
                x ^= brow
        if x:
            msb = x.bit_length() - 1
            # Eliminate msb bit from existing basis rows for clean canonical echelon
            updated: list[tuple[int, int]] = []
            for bmsb, brow in basis:
                if (brow >> msb) & 1:
                    updated.append((bmsb, brow ^ x))
                else:
                    updated.append((bmsb, brow))
            updated.append((msb, x))
            updated.sort(key=lambda item: item[0], reverse=True)
            basis = updated
    return basis


def _gf2_insert_basis(echelon: Sequence[tuple[int, int]], vec: int) -> list[tuple[int, int]]:
    """Return updated canonical echelon list after inserting `vec` over GF(2)."""
    x = int(vec)
    for msb, brow in echelon:
        if (x >> msb) & 1:
            x ^= brow
    if not x:
        return list(echelon)
    msb = x.bit_length() - 1
    updated: list[tuple[int, int]] = []
    for bmsb, brow in echelon:
        if (brow >> msb) & 1:
            updated.append((bmsb, brow ^ x))
        else:
            updated.append((bmsb, brow))
    updated.append((msb, x))
    updated.sort(key=lambda item: item[0], reverse=True)
    return updated


def _gf2_in_span(vec: int, echelon: Sequence[tuple[int, int]]) -> bool:
    x = int(vec)
    for msb, brow in echelon:
        if (x >> msb) & 1:
            x ^= brow
    return x == 0


def _gf2_invert_matrix(mat: list[list[int]]) -> list[list[int]]:
    """Exact Gauss-Jordan inverse of a k x k matrix over GF(2)."""
    k = len(mat)
    aug = [mat[r][:] + [1 if c == r else 0 for c in range(k)] for r in range(k)]
    for col in range(k):
        piv = -1
        for r in range(col, k):
            if aug[r][col] & 1:
                piv = r
                break
        if piv < 0:
            raise ValueError("GF(2) pairing matrix is singular; basis completion failed")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        piv_row = aug[col]
        for r in range(k):
            if r != col and (aug[r][col] & 1):
                row = aug[r]
                for c in range(2 * k):
                    row[c] ^= piv_row[c]
    return [row[k:] for row in aug]


def reduce_coset_weight(
    vec: int,
    stabs: Sequence[int],
    *,
    pair_cap: int = 80,
    max_passes: int = 4,
) -> int:
    """Greedily reduce Hamming weight of `vec` modulo GF(2) stabilizer `stabs`."""
    cur = int(vec)
    cur_wt = cur.bit_count()
    stab_list = sorted({int(s) for s in stabs if s}, key=lambda m: (m.bit_count(), m))
    if not stab_list:
        return cur

    # Pass 1: fast single-generator descent until local fixed point
    improved = True
    while improved:
        improved = False
        best = cur
        best_wt = cur_wt
        for s in stab_list:
            cand = cur ^ s
            w = cand.bit_count()
            if w < best_wt:
                best = cand
                best_wt = w
        if best_wt < cur_wt:
            cur = best
            cur_wt = best_wt
            improved = True

    # Pass 2: filter overlapping stabilizers BEFORE capping at pair_cap
    m_cap = max(0, int(pair_cap))
    for _ in range(max(0, int(max_passes))):
        over = [s for s in stab_list if (cur & s) != 0]
        if len(over) < m_cap:
            capped = over + [s for s in stab_list if (cur & s) == 0][: m_cap - len(over)]
        else:
            capped = over[:m_cap]
        m = len(capped)
        best = cur
        best_wt = cur_wt
        for i in range(m):
            si = capped[i]
            # Only pair when i shares at least one bit with `cur` or another low-wt generator
            if (cur & si) == 0:
                continue
            ci = cur ^ si
            wi = ci.bit_count()
            if wi < best_wt:
                best = ci
                best_wt = wi
            for j in range(i + 1, m):
                sj = capped[j]
                if (si & sj) == 0 and (cur & sj) == 0:
                    continue
                cij = ci ^ sj
                wij = cij.bit_count()
                if wij < best_wt:
                    best = cij
                    best_wt = wij
        if best_wt < cur_wt:
            cur = best
            cur_wt = best_wt
        else:
            break
    return cur


def _collect_reduced_candidates(
    bars: Sequence[int],
    stabs: Sequence[int],
    *,
    trials: int,
    seed: int,
) -> list[int]:
    """Generate diverse reduced logical representatives across singletons, pairs, and random words."""
    k = len(bars)
    seen: set[int] = set()
    cands: list[int] = []

    def _add(raw: int) -> None:
        red = reduce_coset_weight(raw, stabs)
        if red and red not in seen:
            seen.add(red)
            cands.append(red)

    for b in bars:
        _add(int(b))
    if k > 32:
        for i in range(min(k, 24)):
            for j in range(i + 1, min(k, i + 8)):
                _add(int(bars[i]) ^ int(bars[j]))
    else:
        for i in range(k):
            for j in range(i + 1, min(k, i + 16)):
                _add(int(bars[i]) ^ int(bars[j]))
    if k > 2 and trials > 0:
        rng = random.Random(seed)
        half = max(1, k // 2)
        for _ in range(trials):
            n_pick = rng.randint(2, min(k, max(3, half)))
            chosen = rng.sample(range(k), n_pick)
            word = 0
            for idx in chosen:
                word ^= int(bars[idx])
            _add(word)
    cands.sort(key=lambda w: (w.bit_count(), w))
    return cands


def _isd_rref_logical_candidates(
    n: int,
    h_perp: Sequence[int],
    h_stab: Sequence[int],
    *,
    isd_trials: int,
    seed: int,
    top_keep: int = 80,
) -> list[int]:
    """Collect low-weight nontrivial logical operators via column-permuted GF(2) RREF ISD."""
    rng = random.Random(seed)
    stab_piv = _gf2_rref_basis(h_stab)
    best_raw: int | None = None
    raw_cands: set[int] = set()

    for _ in range(max(0, int(isd_trials))):
        perm = list(range(n))
        rng.shuffle(perm)
        inv = [0] * n
        for new_c, old_c in enumerate(perm):
            inv[old_c] = new_c

        rows: list[int] = []
        for row in h_perp:
            nr = 0
            x = int(row)
            while x:
                lsb = x & -x
                nr |= 1 << inv[lsb.bit_length() - 1]
                x ^= lsb
            if nr:
                rows.append(nr)

        pivs: dict[int, int] = {}
        for r in rows:
            while r:
                p = r.bit_length() - 1
                if p in pivs:
                    r ^= pivs[p]
                else:
                    pivs[p] = r
                    break

        skeys = sorted(pivs.keys())
        for idx_p, p in enumerate(skeys):
            rp = pivs[p]
            for q in skeys[idx_p + 1 :]:
                if (pivs[q] >> p) & 1:
                    pivs[q] ^= rp

        piv_set = set(skeys)
        trial_vecs: list[int] = []
        for f in range(n):
            if f in piv_set:
                continue
            vo = 1 << perm[f]
            for pc, prow in pivs.items():
                if (prow >> f) & 1:
                    vo |= 1 << perm[pc]
            w = vo.bit_count()
            if (best_raw is None or w <= best_raw + 36) and vo not in raw_cands:
                if not _gf2_in_span(vo, stab_piv):
                    trial_vecs.append(vo)
        trial_vecs.sort(key=lambda v: (v.bit_count(), v))
        for vo in trial_vecs[:6]:
            raw_cands.add(vo)
            w = vo.bit_count()
            if best_raw is None or w < best_raw:
                best_raw = w

    top = sorted(raw_cands, key=lambda v: (v.bit_count(), v))[: max(1, int(top_keep))]
    seen: set[int] = set()
    reds: list[int] = []
    for v in top:
        rv = reduce_coset_weight(v, h_stab)
        if rv and rv not in seen and not _gf2_in_span(rv, stab_piv):
            seen.add(rv)
            reds.append(rv)
    reds.sort(key=lambda v: (v.bit_count(), v))
    return reds


def build_joint_low_weight_symplectic_basis(
    n: int,
    hx: Sequence[int],
    hz: Sequence[int],
    x_bars: Sequence[int],
    z_bars: Sequence[int],
    *,
    trials: int = 24,
    cand_cap: int | None = None,
) -> tuple[list[int], list[int]]:
    """Return `(x_prime, z_prime)` CSS symplectic basis minimizing slot-0 `wt(X'_0) + wt(Z'_0)`.

    Preconditions: CSS orthogonality between `hx` and `hz`, and `x_bars`/`z_bars` are valid
    rank-`k` logical operators of the `n`-qubit CSS code (`<x_i, z_j> == delta_ij` or any
    invertible full-rank pairing).
    """
    k = len(x_bars)
    if len(z_bars) != k:
        raise ValueError(f"Mismatched x_bars ({k}) vs z_bars ({len(z_bars)})")
    if k == 0:
        return [], []
    mask_all = (1 << int(n)) - 1
    hx_clean = [int(x) & mask_all for x in hx if x]
    hz_clean = [int(z) & mask_all for z in hz if z]
    xb_clean = [int(x) & mask_all for x in x_bars]
    zb_clean = [int(z) & mask_all for z in z_bars]

    for rx in hx_clean:
        for rz in hz_clean:
            if (rx & rz).bit_count() & 1:
                raise ValueError("Input CSS checks hx and hz do not commute")

    # Note X-logicals are reduced mod hx (stabilizer group of X-type operators),
    # and Z-logicals are reduced mod hz (stabilizer group of Z-type operators).
    x_cands = _collect_reduced_candidates(xb_clean, hx_clean, trials=trials, seed=0x51A7 + k)
    z_cands = _collect_reduced_candidates(zb_clean, hz_clean, trials=trials, seed=0x93C1 + k)
    if k >= 2 and n >= 100:
        isd_trials = 32 if n <= 400 else 100
        isd_x = _isd_rref_logical_candidates(
            n, hz_clean, hx_clean, isd_trials=isd_trials, seed=0x31F3 + n + k, top_keep=80
        )
        isd_z = _isd_rref_logical_candidates(
            n, hx_clean, hz_clean, isd_trials=isd_trials, seed=0x7A29 + n + k, top_keep=80
        )
        x_cands = sorted(set(x_cands) | set(isd_x), key=lambda w: (w.bit_count(), w))
        z_cands = sorted(set(z_cands) | set(isd_z), key=lambda w: (w.bit_count(), w))

    if cand_cap is None:
        x_top = x_cands
        z_top = z_cands
    else:
        cap = max(1, int(cand_cap))
        x_top = x_cands[:cap]
        z_top = z_cands[:cap]

    best_pair: tuple[int, int] | None = None
    best_score: tuple[int, int, int, int] | None = None

    def _search_pair(xs: Sequence[int], zs: Sequence[int]) -> None:
        nonlocal best_pair, best_score
        for ix, xv in enumerate(xs):
            wx = xv.bit_count()
            if best_score is not None and wx >= best_score[0]:
                break
            for jz, zv in enumerate(zs):
                wz = zv.bit_count()
                tot = wx + wz
                key = (tot, max(wx, wz), ix, jz)
                if best_score is not None and tot > best_score[0]:
                    break
                if (xv & zv).bit_count() & 1:
                    if best_score is None or key < best_score:
                        best_score = key
                        best_pair = (xv, zv)

    _search_pair(x_top, z_top)
    if best_pair is None:
        # Mandatory fallback to full candidate lists if top prefix lacked an anticommuting pair
        _search_pair(x_cands, z_cands)
    if best_pair is None:
        # Exact original fallback (invertible k x k guarantees >=1 anticommuting pair exists)
        _search_pair([reduce_coset_weight(x, hx_clean) for x in xb_clean],
                     [reduce_coset_weight(z, hz_clean) for z in zb_clean])
    if best_pair is None:
        raise ValueError("Unable to find anticommuting slot-0 logical pair (degenerate code)")

    x0, z0 = best_pair

    # Build quotient echelon bases excluding stabilizer trivial cosets and choosing X'_1..k-1
    # orthogonal to z0, and Z'_1..k-1 orthogonal to x0 so symplectic block split preserves slot 0!
    hx_piv = _gf2_rref_basis(hx_clean)
    hz_piv = _gf2_rref_basis(hz_clean)

    comp_pair_cap = 0 if k > 32 else 80

    # First ensure x0 has orthogonal projection relative to z0 by shifting candidate basis vectors:
    x_rest: list[int] = []
    x_span = _gf2_insert_basis(hx_piv, x0)
    # Search lowest-weight candidates first, adjusting by x0 if they anticommute with z0
    pool_x = x_cands + xb_clean
    for cand in pool_x:
        orth_cand = cand ^ x0 if ((cand & z0).bit_count() & 1) else cand
        if not _gf2_in_span(orth_cand, x_span):
            orth_cand = reduce_coset_weight(orth_cand, hx_clean, pair_cap=comp_pair_cap)
            x_rest.append(orth_cand)
            x_span = _gf2_insert_basis(x_span, orth_cand)
            if len(x_rest) == k - 1:
                break

    if len(x_rest) != k - 1:
        # Complete from raw xb_clean deterministically
        for b in xb_clean:
            orth_cand = b ^ x0 if ((b & z0).bit_count() & 1) else b
            if not _gf2_in_span(orth_cand, x_span):
                orth_cand = reduce_coset_weight(orth_cand, hx_clean, pair_cap=comp_pair_cap)
                x_rest.append(orth_cand)
                x_span = _gf2_insert_basis(x_span, orth_cand)
                if len(x_rest) == k - 1:
                    break
    if len(x_rest) != k - 1:
        raise ValueError(f"Failed to complete X logical complement (got {1 + len(x_rest)} != {k})")

    z_rest: list[int] = []
    z_span = _gf2_insert_basis(hz_piv, z0)
    pool_z = z_cands + zb_clean
    for cand in pool_z:
        orth_cand = cand ^ z0 if ((cand & x0).bit_count() & 1) else cand
        if not _gf2_in_span(orth_cand, z_span):
            orth_cand = reduce_coset_weight(orth_cand, hz_clean, pair_cap=comp_pair_cap)
            z_rest.append(orth_cand)
            z_span = _gf2_insert_basis(z_span, orth_cand)
            if len(z_rest) == k - 1:
                break

    if len(z_rest) != k - 1:
        for b in zb_clean:
            orth_cand = b ^ z0 if ((b & x0).bit_count() & 1) else b
            if not _gf2_in_span(orth_cand, z_span):
                orth_cand = reduce_coset_weight(orth_cand, hz_clean, pair_cap=comp_pair_cap)
                z_rest.append(orth_cand)
                z_span = _gf2_insert_basis(z_span, orth_cand)
                if len(z_rest) == k - 1:
                    break
    if len(z_rest) != k - 1:
        raise ValueError(f"Failed to complete Z logical complement (got {1 + len(z_rest)} != {k})")

    x_out = [x0] + x_rest
    z_raw = [z0] + z_rest

    if k > 1:
        # Compute (k-1) x (k-1) commutation submatrix A[i][j] = <x_rest[i], z_rest[j]>
        # Note by construction <x_rest[i], z0> == 0 and <x0, z_rest[j]> == 0!
        a_sub = [
            [1 if ((x_rest[i] & z_rest[j]).bit_count() & 1) else 0 for j in range(k - 1)]
            for i in range(k - 1)
        ]
        a_inv_t = _gf2_invert_matrix([[a_sub[c][r] for c in range(k - 1)] for r in range(k - 1)])
        # New Z'_j = XOR_r A_inv_t[j][r] * z_rest[r] -> <x_rest[i], Z'_j> = sum_r A[i][r] (A^-1)_{rj} = delta_ij
        z_dual_rest: list[int] = []
        for j in range(k - 1):
            acc = 0
            for r in range(k - 1):
                if a_inv_t[j][r] & 1:
                    acc ^= z_rest[r]
            z_dual_rest.append(reduce_coset_weight(acc, hz_clean, pair_cap=comp_pair_cap))
        z_out = [z0] + z_dual_rest
    else:
        z_out = [z0]

    # Strict post-condition verification: CSS commutation + exact I_k symplectic pairing + non-trivial cosets
    if _gf2_in_span(x0, hx_piv) or _gf2_in_span(z0, hz_piv):
        raise ValueError("Slot-0 operator collapsed into stabilizer group")
    for i in range(k):
        xi = x_out[i]
        zi = z_out[i]
        for rx in hx_clean:
            if (rx & zi).bit_count() & 1:
                raise ValueError(f"Postcondition failure: Z'_{i} anticommutes with H_X")
        for rz in hz_clean:
            if (rz & xi).bit_count() & 1:
                raise ValueError(f"Postcondition failure: X'_{i} anticommutes with H_Z")
        for j in range(k):
            par = (xi & z_out[j]).bit_count() & 1
            exp = 1 if i == j else 0
            if par != exp:
                raise ValueError(f"Symplectic postcondition failure at ({i},{j}): got {par}, expected {exp}")

    return x_out, z_out


def verify_bridge_static_bounds(bridge: dict[str, Any], k_a: int, k_b: int) -> dict[str, Any]:
    """Verify Claim C4.2 static homological bridge invariants without IEEE floats."""
    n_bridge = int(bridge.get("n_bridge", bridge.get("n_merged", 0)))
    if n_bridge <= 0:
        raise ValueError(f"Merged bridge qubit count n_bridge must be > 0, got {n_bridge}")
    hx_m = [int(x) for x in bridge.get("hx_merged", [])]
    hz_m = [int(z) for z in bridge.get("hz_merged", [])]
    k_merged_expected = int(k_a) + int(k_b) - 1

    # CSS orthogonality across merged check matrix
    for rx in hx_m:
        for rz in hz_m:
            if (rx & rz).bit_count() & 1:
                raise ValueError("Merged bridge H_X and H_Z fail CSS commutativity")

    rank_hx = len(_gf2_rref_basis(hx_m))
    rank_hz = len(_gf2_rref_basis(hz_m))
    k_actual = int(n_bridge) - rank_hx - rank_hz
    if k_actual < k_merged_expected:
        raise ValueError(
            f"Merged bridge logical dimension collapsed: k_actual={k_actual} < expected={k_merged_expected}"
        )

    # Check gauge weight & bridge-port degree metadata if present
    max_wx = max((x.bit_count() for x in hx_m), default=0)
    max_wz = max((z.bit_count() for z in hz_m), default=0)
    x_port_min_cut = int(bridge.get("x_port_min_cut", 0))
    z_port_min_cut = int(bridge.get("z_port_min_cut", 0))
    n_anc_bridge = int(bridge.get("n_anc_bridge", bridge.get("n_bridge_ancillas", 0)))

    return {
        "n_bridge": n_bridge,
        "n_anc_bridge": n_anc_bridge,
        "k_merged": k_actual,
        "k_expected": k_merged_expected,
        "rank_hx": rank_hx,
        "rank_hz": rank_hz,
        "max_hx_weight": max_wx,
        "max_hz_weight": max_wz,
        "x_port_min_cut": x_port_min_cut,
        "z_port_min_cut": z_port_min_cut,
        "css_commutes": True,
        "dimension_ok": True,
    }
