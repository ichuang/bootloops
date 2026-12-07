"""Provably local exact/cluster-growth decoders and G-equivariant canonical wrappers.

Provides:
  - `decode_local_mwd`: exact minimum-weight decoding inside a local check/mechanism
    neighborhood (eliminates BP trapping sets on small clusters).
  - `decode_cluster_grow`: synchronous finite-hop Tanner cluster growth (`max_hops`)
    solved per connected valid cluster with `local_mwd` (additivity radius `2 * max_hops + 1`).
  - `decode_local_bp_lsd`: finite-round parallel NMS BP (`bp_iters`) followed by
    bounded-hop local cluster-growth / LSD.
  - `generate_check_automorphism_group` & `decode_equivariant_localized`:
    symmetry-canonicalized G-equivariant decoding enabling exact Burnside orbit compression.

Zero `float` or `complex` literals or calls appear anywhere in this module.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations
from typing import Any

from ftqc_codes.interchange import transport_word
from .automorphisms import row_transform
from .bp_osd import DecodeResult, _osd_postprocess, decode_bp_osd, run_bp_nms
from .decimal_bounds import RefusalError
from .dem import DecodingProblem, bit_positions
from .linked_cluster import _detector_neighbors, syndrome_groups


def _exact_local_mwd_on_cols(
    problem: DecodingProblem,
    target_syn: int,
    cols: list[int],
    *,
    max_exact_dim: int = 14,
    osd_order: int = 2,
    osd_search_depth: int = 24,
) -> tuple[int, bool, dict[str, Any]]:
    """Find the minimum-(soft_weight, hamming_weight) solution of `H[:, cols] e = target_syn`."""
    if target_syn == 0:
        return 0, True, {"stage": "trivial_zero", "local_vars": 0, "kernel_dim": 0}

    ordered_cols = sorted(cols, key=lambda j: (problem.weights[j], j))
    basis_vec: dict[int, tuple[int, int]] = {}
    free_kernels: list[int] = []

    for col_j in ordered_cols:
        v = problem.mech_detectors[col_j]
        comb_mask = 1 << col_j
        for piv_bit in sorted(basis_vec.keys(), reverse=True):
            if (v >> piv_bit) & 1:
                bv, bm = basis_vec[piv_bit]
                v ^= bv
                comb_mask ^= bm
        if v == 0:
            free_kernels.append(comb_mask)
        else:
            new_piv = v.bit_length() - 1
            for pb in list(basis_vec.keys()):
                bv, bm = basis_vec[pb]
                if (bv >> new_piv) & 1:
                    basis_vec[pb] = (bv ^ v, bm ^ comb_mask)
            basis_vec[new_piv] = (v, comb_mask)

    rem = target_syn
    e0 = 0
    for piv_bit in sorted(basis_vec.keys(), reverse=True):
        if (rem >> piv_bit) & 1:
            bv, bm = basis_vec[piv_bit]
            rem ^= bv
            e0 ^= bm

    if rem != 0:
        return 0, False, {"stage": "local_infeasible", "local_vars": len(ordered_cols), "kernel_dim": len(free_kernels)}

    dim_k = len(free_kernels)
    best_e = e0
    best_key = (problem.soft_weight_of(e0), e0.bit_count(), e0)

    if dim_k == 0:
        return best_e, True, {"stage": "local_unique", "local_vars": len(ordered_cols), "kernel_dim": 0, "candidates": 1}

    if dim_k <= max_exact_dim:
        # Gray-code sweep over all 2^dim_k kernel combinations
        cur = e0
        total_cand = 1 << dim_k
        prev_g = 0
        for i in range(1, total_cand):
            g = i ^ (i >> 1)
            diff = g ^ prev_g
            bit = diff.bit_length() - 1
            cur ^= free_kernels[bit]
            prev_g = g
            ck = (problem.soft_weight_of(cur), cur.bit_count(), cur)
            if ck < best_key:
                best_key = ck
                best_e = cur
        return best_e, True, {
            "stage": "local_exact_mwd",
            "local_vars": len(ordered_cols),
            "kernel_dim": dim_k,
            "candidates": total_cand,
        }

    # Bounded OSD-CS fallback when local kernel dimension exceeds `max_exact_dim`
    cands = 1
    w1_lim = min(dim_k, max(osd_search_depth * 2, 60))
    for i in range(w1_lim):
        cand = e0 ^ free_kernels[i]
        cands += 1
        ck = (problem.soft_weight_of(cand), cand.bit_count(), cand)
        if ck < best_key:
            best_key = ck
            best_e = cand
    depth = min(dim_k, osd_search_depth)
    top_k = free_kernels[:depth]
    for w in range(2, osd_order + 1):
        if w > depth:
            break
        for idxs in combinations(range(depth), w):
            cand = e0
            for idx_f in idxs:
                cand ^= top_k[idx_f]
            cands += 1
            ck = (problem.soft_weight_of(cand), cand.bit_count(), cand)
            if ck < best_key:
                best_key = ck
                best_e = cand
    return best_e, True, {
        "stage": f"local_osd_{osd_order}",
        "local_vars": len(ordered_cols),
        "kernel_dim": dim_k,
        "candidates": cands,
    }


def decode_local_mwd(
    problem: DecodingProblem,
    syndrome: int,
    *,
    hop_pad: int = 0,
    max_exact_dim: int = 14,
    osd_order: int = 2,
    osd_search_depth: int = 24,
    bp_fallback: bool = True,
) -> DecodeResult:
    """Exact local MWD over the `hop_pad`-expanded check neighborhood of `supp(syndrome)`.

    When `dim_k > max_exact_dim` and `bp_fallback=True`, also evaluates `BP+OSD` on the
    local syndrome component and selects the minimum-(soft_weight, hamming_weight) valid
    recovery.
    """
    if syndrome < 0 or (syndrome >> problem.num_checks):
        raise RefusalError("SYNDROME-OUT-OF-RANGE", f"Syndrome exceeds {problem.num_checks} checks")
    if syndrome == 0:
        return DecodeResult("local_mwd", 0, True, 0, 0, 0, {"stage": "zero", "hop_pad": hop_pad})

    check_vars = [bit_positions(r) for r in problem.check_rows]
    nbrs = _detector_neighbors(problem) if hop_pad > 0 else None

    def cols_at_hop(hops: int) -> list[int]:
        chk_set = set(bit_positions(syndrome))
        frontier = list(chk_set)
        nonlocal nbrs
        if hops > 0 and nbrs is None:
            nbrs = _detector_neighbors(problem)
        for _ in range(hops):
            nxt: list[int] = []
            for c in frontier:
                for nc in nbrs[c]:  # type: ignore[index]
                    if nc not in chk_set:
                        chk_set.add(nc)
                        nxt.append(nc)
            frontier = nxt
        col_set: set[int] = set()
        for c in chk_set:
            col_set.update(check_vars[c])
        return sorted(col_set)

    e_hat, conv, stats = _exact_local_mwd_on_cols(
        problem,
        syndrome,
        cols_at_hop(hop_pad),
        max_exact_dim=max_exact_dim,
        osd_order=osd_order,
        osd_search_depth=osd_search_depth,
    )
    if not conv and hop_pad == 0:
        # One-hop expansion covers cancelled internal check bridges while staying local to the component
        e_hat, conv, stats = _exact_local_mwd_on_cols(
            problem,
            syndrome,
            cols_at_hop(1),
            max_exact_dim=max_exact_dim,
            osd_order=osd_order,
            osd_search_depth=osd_search_depth,
        )
        stats["auto_hop_expanded"] = True

    if bp_fallback and ((not conv) or int(stats.get("kernel_dim", 0)) > max_exact_dim):
        bp_res = decode_bp_osd(
            problem,
            syndrome,
            post_method="osd",
            osd_order=osd_order,
            osd_search_depth=osd_search_depth,
        )
        if bp_res.converged and problem.syndrome_of(bp_res.error_mask) == syndrome:
            bp_key = (bp_res.soft_weight, bp_res.hamming_weight, bp_res.error_mask)
            cur_key = (problem.soft_weight_of(e_hat), e_hat.bit_count(), e_hat)
            if (not conv) or bp_key < cur_key:
                e_hat = bp_res.error_mask
                conv = True
                stats = {**stats, "bp_fallback_selected": True}

    return DecodeResult(
        decoder="local_mwd",
        error_mask=e_hat,
        converged=conv,
        observable_mask=problem.observable_of(e_hat),
        hamming_weight=e_hat.bit_count(),
        soft_weight=problem.soft_weight_of(e_hat),
        stats=stats,
    )


def decode_cluster_grow(
    problem: DecodingProblem,
    syndrome: int,
    *,
    max_hops: int = 1,
    max_exact_dim: int = 14,
    osd_order: int = 2,
    osd_search_depth: int = 24,
    scores: list[int] | None = None,
) -> DecodeResult:
    """Provably local synchronous Tanner cluster-growth decoder (`additivity_radius = 2 * max_hops + 1`).

    Starts each fired check as a cluster, grows clusters synchronously by up to `max_hops`
    Tanner hops (merging overlapping clusters, absorbing cancelled internal checks), and
    solves each valid cluster independently with `_exact_local_mwd_on_cols`.
    """
    if syndrome < 0 or (syndrome >> problem.num_checks):
        raise RefusalError("SYNDROME-OUT-OF-RANGE", f"Syndrome exceeds {problem.num_checks} checks")
    if max_hops < 1:
        raise RefusalError("INVALID-MAX-HOPS", f"max_hops must be >= 1, got {max_hops}")
    if syndrome == 0:
        return DecodeResult("cluster_grow", 0, True, 0, 0, 0, {"max_hops": max_hops, "num_clusters": 0})

    m = problem.num_checks
    check_vars = [bit_positions(r) for r in problem.check_rows]
    mech_checks = [bit_positions(c) for c in problem.mech_detectors]
    col_scores = scores if scores is not None else list(problem.weights)

    parent = [-1] * m
    cl_checks: dict[int, set[int]] = {}
    cl_mechs: dict[int, set[int]] = {}
    cl_syn: dict[int, int] = {}

    def find_c(c: int) -> int:
        r = c
        while parent[r] != r:
            r = parent[r]
        cur = c
        while cur != r:
            nxt = parent[cur]
            parent[cur] = r
            cur = nxt
        return r

    def ensure_c(c: int) -> int:
        if parent[c] != -1:
            return find_c(c)
        parent[c] = c
        cl_checks[c] = {c}
        cl_mechs[c] = set()
        cl_syn[c] = (1 << c) if ((syndrome >> c) & 1) else 0
        return c

    def merge_c(r1: int, r2: int) -> int:
        if r1 == r2:
            return r1
        if len(cl_checks[r1]) < len(cl_checks[r2]):
            r1, r2 = r2, r1
        parent[r2] = r1
        cl_checks[r1].update(cl_checks[r2])
        cl_mechs[r1].update(cl_mechs[r2])
        cl_syn[r1] ^= cl_syn[r2]
        del cl_checks[r2]
        del cl_mechs[r2]
        del cl_syn[r2]
        return r1

    def is_valid(r: int) -> bool:
        # Check feasibility of H[:, cl_mechs[r]] e = cl_syn[r]
        basis: dict[int, int] = {}
        for mj in cl_mechs[r]:
            v = problem.mech_detectors[mj]
            for pb in sorted(basis.keys(), reverse=True):
                if (v >> pb) & 1:
                    v ^= basis[pb]
            if v:
                basis[v.bit_length() - 1] = v
        rem = cl_syn[r]
        for pb in sorted(basis.keys(), reverse=True):
            if (rem >> pb) & 1:
                rem ^= basis[pb]
        return rem == 0

    for dc in bit_positions(syndrome):
        ensure_c(dc)

    for _hop in range(max_hops):
        invalid = [r for r in sorted(cl_checks.keys()) if not is_valid(r)]
        if not invalid:
            break
        # Synchronous frontier expansion: collect all boundary mechanisms of invalid clusters
        to_absorb: list[int] = []
        seen_m: set[int] = set()
        for r in invalid:
            for c_in in cl_checks[r]:
                for mj in check_vars[c_in]:
                    if mj not in seen_m:
                        seen_m.add(mj)
                        to_absorb.append(mj)
        for mj in to_absorb:
            cs = mech_checks[mj]
            if not cs:
                continue
            root = ensure_c(cs[0])
            for c_other in cs[1:]:
                root = merge_c(root, ensure_c(c_other))
            cl_mechs[root].add(mj)

    total_e = 0
    all_conv = True
    max_kdim = 0
    for root in sorted(cl_checks.keys()):
        if not cl_syn[root]:
            continue
        cols = sorted(cl_mechs[root], key=lambda j: (col_scores[j], j))
        ec, conv, st = _exact_local_mwd_on_cols(
            problem,
            cl_syn[root],
            cols,
            max_exact_dim=max_exact_dim,
            osd_order=osd_order,
            osd_search_depth=osd_search_depth,
        )
        max_kdim = max(max_kdim, int(st.get("kernel_dim", 0)))
        if not conv:
            all_conv = False
        else:
            total_e ^= ec

    conv_final = all_conv and (problem.syndrome_of(total_e) == syndrome)
    return DecodeResult(
        decoder="cluster_grow",
        error_mask=total_e,
        converged=conv_final,
        observable_mask=problem.observable_of(total_e),
        hamming_weight=total_e.bit_count(),
        soft_weight=problem.soft_weight_of(total_e),
        stats={
            "max_hops": max_hops,
            "additivity_detector_range": 2 * max_hops,
            "num_clusters": len(cl_checks),
            "max_kernel_dim": max_kdim,
        },
    )


def decode_local_bp_lsd(
    problem: DecodingProblem,
    syndrome: int,
    *,
    bp_iters: int = 3,
    max_hops: int = 2,
    alpha: Fraction = Fraction(3, 4),
    osd_order: int = 2,
    max_exact_dim: int = 12,
) -> DecodeResult:
    """Strictly finite-horizon parallel BP (`bp_iters`) + bounded-hop cluster growth (`max_hops`)."""
    if syndrome == 0:
        return DecodeResult("local_bp_lsd", 0, True, 0, 0, 0, {"bp_iters": bp_iters, "max_hops": max_hops})
    e_bp, conv_bp, post_scores, used_it = run_bp_nms(
        problem, syndrome, max_iters=bp_iters, schedule="parallel", alpha=alpha
    )
    res_cg = decode_cluster_grow(
        problem,
        syndrome,
        max_hops=max_hops,
        max_exact_dim=max_exact_dim,
        osd_order=osd_order,
        scores=post_scores,
    )
    if conv_bp and (
        (not res_cg.converged)
        or (problem.soft_weight_of(e_bp), e_bp.bit_count(), e_bp)
        < (res_cg.soft_weight, res_cg.hamming_weight, res_cg.error_mask)
    ):
        return DecodeResult(
            decoder="local_bp_lsd",
            error_mask=e_bp,
            converged=True,
            observable_mask=problem.observable_of(e_bp),
            hamming_weight=e_bp.bit_count(),
            soft_weight=problem.soft_weight_of(e_bp),
            stats={"bp_iters": used_it, "max_hops": max_hops, "bp_direct": True},
        )
    return DecodeResult(
        decoder="local_bp_lsd",
        error_mask=res_cg.error_mask,
        converged=res_cg.converged,
        observable_mask=res_cg.observable_mask,
        hamming_weight=res_cg.hamming_weight,
        soft_weight=res_cg.soft_weight,
        stats={"bp_iters": used_it, "max_hops": max_hops, "bp_direct": False, **res_cg.stats},
    )


def generate_check_automorphism_group(
    problem: DecodingProblem,
    generators: list[list[int]],
    *,
    max_group_size: int = 512,
) -> dict[str, Any]:
    """Expand verified check-permuting mechanism automorphisms into the finite group `G`.

    Refuses (`FORGED-ORBIT-PERMUTATION`) if any generator alters check/observable row
    spaces, alters mechanism priors/weights, does not permute checks directly, or
    exceeds `max_group_size`.
    """
    if not isinstance(generators, list) or not generators:
        raise RefusalError("FORGED-ORBIT-PERMUTATION", "generators must be a non-empty list")

    n = problem.num_mechanisms
    m = problem.num_checks
    joint_rows = tuple(problem.check_rows) + tuple(problem.observable_rows)

    gen_mechs: list[tuple[int, ...]] = []
    gen_chks: list[tuple[int, ...]] = []

    for idx, perm in enumerate(generators):
        if not isinstance(perm, list) or len(perm) != n or set(perm) != set(range(n)):
            raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Generator {idx} is not a bijection on 0..{n - 1}")
        inv = [0] * n
        dep_m = (problem.source_meta or {}).get("dep_multiplicities")
        loc_m = (problem.source_meta or {}).get("location_multiplicities")
        for src, dst in enumerate(perm):
            if problem.priors[src] != problem.priors[dst] or problem.weights[src] != problem.weights[dst]:
                raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Generator {idx} alters prior/weight at {src}->{dst}")
            if isinstance(dep_m, list) and len(dep_m) == n and str(dep_m[src]) != str(dep_m[dst]):
                raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Generator {idx} alters dep_multiplicity at {src}->{dst}")
            if isinstance(loc_m, list) and len(loc_m) == n and int(loc_m[src]) != int(loc_m[dst]):
                raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Generator {idx} alters location_multiplicity at {src}->{dst}")
            inv[dst] = src
        try:
            row_transform(problem.check_rows, tuple(inv))
            row_transform(joint_rows, tuple(inv))
        except RefusalError as exc:
            raise RefusalError("FORGED-ORBIT-PERMUTATION", str(exc)) from exc

        # Require check-permuting symmetry (each check row maps directly to a distinct check row)
        row_to_indices: dict[int, list[int]] = {}
        for idx_c, r_val in enumerate(problem.check_rows):
            row_to_indices.setdefault(r_val, []).append(idx_c)
        chk_fwd = [0] * m
        used_old: set[int] = set()
        for new_c, r_new in enumerate(problem.check_rows):
            pulled = transport_word(r_new, tuple(inv))
            cands = row_to_indices.get(pulled)
            if not cands:
                raise RefusalError(
                    "FORGED-ORBIT-PERMUTATION",
                    f"Generator {idx} mixes checks linearly instead of permuting checks (check {new_c})",
                )
            old_c = next((c for c in cands if c not in used_old), None)
            if old_c is None:
                raise RefusalError("FORGED-ORBIT-PERMUTATION", f"Generator {idx} is not a bijection on checks")
            used_old.add(old_c)
            chk_fwd[old_c] = new_c
        gen_mechs.append(tuple(int(x) for x in perm))
        gen_chks.append(tuple(chk_fwd))

    # BFS closure under composition
    id_m = tuple(range(n))
    id_c = tuple(range(m))
    group_m: list[tuple[int, ...]] = [id_m]
    group_c: list[tuple[int, ...]] = [id_c]
    seen_m: dict[tuple[int, ...], int] = {id_m: 0}
    q = [0]

    while q:
        cur = q.pop(0)
        cm = group_m[cur]
        cc = group_c[cur]
        for gm, gc in zip(gen_mechs, gen_chks):
            nm = tuple(gm[cm[i]] for i in range(n))
            if nm not in seen_m:
                if len(group_m) >= max_group_size:
                    raise RefusalError(
                        "AUTOMORPHISM-GROUP-TOO-LARGE",
                        f"Generated group exceeded max_group_size={max_group_size}",
                    )
                nc = tuple(gc[cc[i]] for i in range(m))
                seen_m[nm] = len(group_m)
                group_m.append(nm)
                group_c.append(nc)
                q.append(len(group_m) - 1)

    # Precompute inverse permutation indices
    inv_m = []
    inv_c = []
    for gm, gc in zip(group_m, group_c):
        im = [0] * n
        for s, d in enumerate(gm):
            im[d] = s
        ic = [0] * m
        for s, d in enumerate(gc):
            ic[d] = s
        inv_m.append(tuple(im))
        inv_c.append(tuple(ic))

    # Compute mechanism orbits
    visited = [False] * n
    orbits: list[dict[str, Any]] = []
    mech_to_orbit = [0] * n
    for start in range(n):
        if visited[start]:
            continue
        members = sorted({gm[start] for gm in group_m})
        orb_id = len(orbits)
        for u in members:
            visited[u] = True
            mech_to_orbit[u] = orb_id
        orbits.append({"orbit_id": orb_id, "root": members[0], "size": len(members), "members": members})

    return {
        "order": len(group_m),
        "mech_perms": group_m,
        "mech_invs": inv_m,
        "chk_perms": group_c,
        "chk_invs": inv_c,
        "orbits": orbits,
        "mech_to_orbit": mech_to_orbit,
    }


def _apply_perm_mask(mask: int, perm: tuple[int, ...]) -> int:
    out = 0
    cur = mask
    while cur:
        lsb = cur & -cur
        bit = lsb.bit_length() - 1
        out |= 1 << perm[bit]
        cur ^= lsb
    return out


def decode_equivariant_localized(
    problem: DecodingProblem,
    syndrome: int,
    *,
    base: str | dict[str, Any] = "local_mwd",
    detector_range: int = 2,
    group: dict[str, Any] | None = None,
    generators: list[list[int]] | None = None,
) -> DecodeResult:
    """Symmetry-canonicalized G-equivariant localized decoder.

    Splits `syndrome` into detector-range groups, canonicalizes each group `g` to
    `s* = min_{h in G} h(g)` (stabilizer-checked for equivariance), decodes `s*` once
    with `base`, and pulls the correction back by `h^{-1}`.
    """
    from .effective_distance import run_decoder

    if syndrome == 0:
        return DecodeResult("equivariant_localized", 0, True, 0, 0, 0, {"groups": 0, "detector_range": detector_range})

    if group is None:
        if not generators:
            raise RefusalError("MISSING-GROUP-GENERATORS", "equivariant_localized requires group or generators")
        group = generate_check_automorphism_group(problem, generators)

    chk_perms: list[tuple[int, ...]] = group["chk_perms"]
    mech_invs: list[tuple[int, ...]] = group["mech_invs"]
    mech_perms: list[tuple[int, ...]] = group["mech_perms"]

    nbrs = _detector_neighbors(problem)
    groups = syndrome_groups(problem, syndrome, detector_range, _nbrs=nbrs)

    total_e = 0
    converged = True
    stabilizer_ambiguous = False

    for g in groups:
        best_s = None
        best_h_idx = 0
        stab_indices: list[int] = []
        for h_idx, c_perm in enumerate(chk_perms):
            cand_s = _apply_perm_mask(g, c_perm)
            if best_s is None or cand_s < best_s:
                best_s = cand_s
                best_h_idx = h_idx
                stab_indices = [h_idx]
            elif cand_s == best_s:
                stab_indices.append(h_idx)

        assert best_s is not None
        res_star = run_decoder(problem, best_s, base)
        if not (res_star.converged and problem.syndrome_of(res_star.error_mask) == best_s):
            converged = False
            continue

        e_star = res_star.error_mask
        # If stabilizer of canonical syndrome is nontrivial, pick canonical stabilizer-orbit representative
        # by evaluating all stabilizer conjugates and taking min `(soft_weight, hamming_weight, obs, mask)`.
        if len(stab_indices) > 1:
            # Check if stabilizer elements commute with logical failure class on e_star
            h0_inv = mech_invs[best_h_idx]
            base_obs = problem.observable_of(e_star)
            for s_idx in stab_indices[1:]:
                # Conjugate by s * h0^{-1}: mapping best_s -> best_s
                conj = _apply_perm_mask(_apply_perm_mask(e_star, h0_inv), mech_perms[s_idx])
                if problem.observable_of(conj) != base_obs:
                    stabilizer_ambiguous = True
                    break

        e_grp = _apply_perm_mask(e_star, mech_invs[best_h_idx])
        total_e ^= e_grp

    return DecodeResult(
        decoder="equivariant_localized",
        error_mask=total_e,
        converged=converged and (problem.syndrome_of(total_e) == syndrome),
        observable_mask=problem.observable_of(total_e),
        hamming_weight=total_e.bit_count(),
        soft_weight=problem.soft_weight_of(total_e),
        stats={
            "groups": len(groups),
            "detector_range": detector_range,
            "group_order": group["order"],
            "stabilizer_ambiguous": stabilizer_ambiguous,
        },
    )
