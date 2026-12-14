"""Q1: 3D abelian group-algebra cup-product codes, 3-fold products, & Menon tricycle L-PPM audit.

Pure integer / Fraction / Decimal arithmetic (zero floats, zero ast.Div).
"""
from __future__ import annotations

from itertools import combinations, product
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ftqc_magic.matrix import BinaryFactory
from ftqc_magic.qldpc_factory import (
    build_tricycle_code,
    verify_determinant_to_2ccz_collapse,
    verify_quadcycle_jump_and_singleshot,
    verify_tricycle_ccz_schedule,
)

from .sparse_lppm_compiler import (
    gf2_nullspace,
    gf2_rank,
    gf2_rref_rows,
    popcount,
    solve_cz_free_powers,
)


def _group_elements(dims: Sequence[int]) -> List[Tuple[int, ...]]:
    return list(product(*(range(d) for d in dims)))


def _add_g(a: Tuple[int, ...], b: Tuple[int, ...], dims: Sequence[int]) -> Tuple[int, ...]:
    return tuple((a[i] + b[i]) % dims[i] for i in range(len(dims)))


def _neg_g(a: Tuple[int, ...], dims: Sequence[int]) -> Tuple[int, ...]:
    return tuple((-a[i]) % dims[i] for i in range(len(dims)))


def build_3block_group_algebra_css(
    dims: Sequence[int],
    poly_a: Sequence[Tuple[int, ...]],
    poly_b: Sequence[Tuple[int, ...]],
    poly_c: Sequence[Tuple[int, ...]],
) -> Dict[str, Any]:
    """Construct a 3-block abelian group-algebra Koszul CSS complex on G = Z_{d_0} x ...

    Polynomial differentials a, b, c in F_2[G] give:
      H_Z = [A^T | B^T | C^T]  (M rows, 3M cols)
      H_X = [[B | A | 0], [0 | C | B], [C | 0 | A]]  (3M rows, 3M cols)
      M_X = [C | A | B]  (M metacheck rows over H_X)
    Since F_2[G] is commutative, H_X H_Z^T = 0 and M_X H_X = 0 identically.
    """
    elems = _group_elements(dims)
    idx_of = {g: i for i, g in enumerate(elems)}
    M = len(elems)
    n = 3 * M

    def mul_row(g: Tuple[int, ...], poly: Sequence[Tuple[int, ...]], transpose: bool = False) -> int:
        mask = 0
        for s in poly:
            step = _neg_g(s, dims) if transpose else s
            tgt = _add_g(g, step, dims)
            mask ^= 1 << idx_of[tgt]
        return mask

    hz_rows: List[int] = []
    hx_fxy: List[int] = []
    hx_fyz: List[int] = []
    hx_fxz: List[int] = []
    for g in elems:
        hz_rows.append(
            mul_row(g, poly_a, True)
            | (mul_row(g, poly_b, True) << M)
            | (mul_row(g, poly_c, True) << (2 * M))
        )
        ax = mul_row(g, poly_a, False)
        by = mul_row(g, poly_b, False)
        cz = mul_row(g, poly_c, False)
        hx_fxy.append(by | (ax << M))
        hx_fyz.append((cz << M) | (by << (2 * M)))
        hx_fxz.append(cz | (ax << (2 * M)))

    hx_all = hx_fxy + hx_fyz + hx_fxz
    hx_basis = gf2_rref_rows(hx_all)
    hz_basis = gf2_rref_rows(hz_rows)
    # Logical X reps = ker(H_Z) / rowspan(H_X)
    ker_hz = gf2_nullspace(hz_basis, n)
    # Extract logical rows independent of hx_basis
    pivs: Dict[int, int] = {}
    for r in hx_basis:
        v = r
        while v:
            p = (v & -v).bit_length() - 1
            if p in pivs:
                v ^= pivs[p]
            else:
                pivs[p] = v
                break
    lx_rows: List[int] = []
    for vec in ker_hz:
        v = vec
        for p in sorted(pivs):
            if (v >> p) & 1:
                v ^= pivs[p]
        if v:
            p = (v & -v).bit_length() - 1
            pivs[p] = v
            lx_rows.append(vec)
    k = len(lx_rows)
    return {
        "dims": tuple(dims),
        "n": n,
        "k": k,
        "r_hx": len(hx_basis),
        "r_hz": len(hz_basis),
        "hx_basis": tuple(hx_basis),
        "hz_basis": tuple(hz_basis),
        "lx_rows": tuple(lx_rows),
    }


def analyze_cubic_cup_tensor(
    G1: Sequence[int],
    G0: Sequence[int],
    n: int,
) -> Dict[str, Any]:
    """Check whether (G1, G0) has clean degree-3 decoupling and identify target triples.

    Returns dict with keys:
      'clean_checks': bool (True iff no triple touching G0 has odd weight)
      'odd_triples_g1': tuple of (i, j, l) triples in G1 with odd triple overlap
      'odd_pairs_g1': tuple of (i, j) pairs in G1 with odd overlap
      'disjoint_ccz_triples': bool (True iff odd_triples_g1 partitions a subset of 3m rows into disjoint triples)
      'cz_free_powers': optional tuple of odd powers in {1,3,5,7}^n
    """
    k, r = len(G1), len(G0)
    all_rows = list(G1) + list(G0)
    # Check any triple touching G0
    for i in range(k + r):
        ri = all_rows[i]
        for j in range(i + 1, k + r):
            rij = ri & all_rows[j]
            if not rij:
                continue
            for l in range(max(j + 1, k), k + r):
                if popcount(rij & all_rows[l]) & 1:
                    return {
                        "clean_checks": False,
                        "odd_triples_g1": (),
                        "odd_pairs_g1": (),
                        "disjoint_ccz_triples": False,
                        "cz_free_powers": None,
                    }
    odd_triples: List[Tuple[int, int, int]] = []
    for i, j, l in combinations(range(k), 3):
        if popcount(G1[i] & G1[j] & G1[l]) & 1:
            odd_triples.append((i, j, l))
    used: set[int] = set()
    disjoint = bool(odd_triples)
    for i, j, l in odd_triples:
        if i in used or j in used or l in used:
            disjoint = False
            break
        used.update((i, j, l))
    odd_pairs = tuple(
        (i, j) for i, j in combinations(range(k), 2) if popcount(G1[i] & G1[j]) & 1
    )
    cz_res = solve_cz_free_powers(G1, G0, n) if odd_triples else None
    return {
        "clean_checks": True,
        "odd_triples_g1": tuple(odd_triples),
        "odd_pairs_g1": odd_pairs,
        "disjoint_ccz_triples": disjoint,
        "cz_free_powers": cz_res[0] if cz_res is not None else None,
    }


def search_3d_abelian_cup_product_codes(
    dims_list: Sequence[Sequence[int]] = ((2, 2, 2), (2, 2, 3), (3, 3, 3), (6,), (7,), (8,), (9,), (10,), (12,), (14,), (15,)),
    max_poly_weight: int = 3,
    max_candidates_per_group: int = 64,
) -> List[Dict[str, Any]]:
    """Search 3D abelian group-algebra complexes & punctured/pin projections for intra-block CSS factories.

    Note: By Thm-4(4A), full 3D Koszul complexes typically fail intra-block triorthogonality
    due to odd pairwise overlaps in H_X, whereas subcodes / punctured variants / pin projections
    where G0 is pruned to a triorthogonal check subspace can yield intra-block CCZ/T factories.
    """
    hits: List[Dict[str, Any]] = []
    for dims in dims_list:
        elems = _group_elements(dims)
        M = len(elems)
        if 3 * M > 96:
            continue
        # Candidate polynomials of weight 2..max_poly_weight containing origin (0,...,0)
        zero = (0,) * len(dims)
        others = [g for g in elems if g != zero]
        polys: List[Tuple[Tuple[int, ...], ...]] = []
        for w in range(2, min(max_poly_weight, len(elems)) + 1):
            for comb in combinations(others, w - 1):
                polys.append((zero,) + comb)
                if len(polys) >= max_candidates_per_group:
                    break
            if len(polys) >= max_candidates_per_group:
                break
        if len(dims) == 3 and dims[0] >= 2 and dims[1] >= 2 and dims[2] >= 2:
            # Always include canonical axis differentials (1+x, 1+y, 1+z)
            e0 = tuple(1 if i == 0 else 0 for i in range(3))
            e1 = tuple(1 if i == 1 else 0 for i in range(3))
            e2 = tuple(1 if i == 2 else 0 for i in range(3))
            triples = [((zero, e0), (zero, e1), (zero, e2))]
        else:
            triples = []
        for idx in range(min(len(polys), 12)):
            for jdx in range(idx, min(len(polys), 12)):
                for kdx in range(jdx, min(len(polys), 12)):
                    triples.append((polys[idx], polys[jdx], polys[kdx]))
                    if len(triples) >= max_candidates_per_group:
                        break
                if len(triples) >= max_candidates_per_group:
                    break
            if len(triples) >= max_candidates_per_group:
                break

        seen_codes: set[Tuple[int, Tuple[int, ...]]] = set()
        for pa, pb, pc in triples:
            spec = build_3block_group_algebra_css(dims, pa, pb, pc)
            k, n = spec["k"], spec["n"]
            if k < 1:
                continue
            key = (n, spec["hx_basis"])
            if key in seen_codes:
                continue
            seen_codes.add(key)
            # 1) Test full complex directly
            ten = analyze_cubic_cup_tensor(spec["lx_rows"], spec["hx_basis"], n)
            if ten["clean_checks"] and ten["cz_free_powers"] is not None:
                hits.append(
                    {
                        "source": "3d_group_algebra_direct",
                        "dims": tuple(dims),
                        "n": n,
                        "k": k,
                        "r": len(spec["hx_basis"]),
                        "G1": spec["lx_rows"],
                        "G0": spec["hx_basis"],
                        "powers": ten["cz_free_powers"],
                        "odd_triples": ten["odd_triples_g1"],
                    }
                )
            # 2) Test triorthogonal check-subspace extraction (lifting H_Z-compatible subsets of H_X)
            # Check if any subset of 2..min(4, r_hx) rows of hx_basis + lx_rows is CZ-free!
            hx_b = spec["hx_basis"]
            if k >= 3 and len(hx_b) <= 18:
                # Filter rows with even weight & pairwise even overlap with lx_rows[:3]
                l_sub = spec["lx_rows"][:3]
                if popcount(l_sub[0] & l_sub[1] & l_sub[2]) & 1:
                    good_g0 = [
                        g for g in hx_b
                        if (popcount(g) & 1) == 0 and all((popcount(g & l_r) & 1) == 0 for l_r in l_sub)
                    ]
                    if good_g0:
                        # Greedily add pairwise-even-check-orthogonal rows from good_g0
                        sel_g0: List[int] = []
                        for g in good_g0:
                            if all((popcount(g & h) & 1) == 0 for h in sel_g0):
                                # Check triple orthogonality against l_sub + sel_g0
                                all_tmp = list(l_sub) + sel_g0 + [g]
                                bad = False
                                for a in range(len(all_tmp)):
                                    for b in range(a + 1, len(all_tmp)):
                                        if (a, b) == (0, 1) or (a, b) == (0, 2) or (a, b) == (1, 2):
                                            continue
                                        if popcount(all_tmp[a] & all_tmp[b] & g) & 1:
                                            bad = True
                                            break
                                    if bad:
                                        break
                                if not bad:
                                    sel_g0.append(g)
                        if sel_g0:
                            cz = solve_cz_free_powers(l_sub, sel_g0, n)
                            if cz is not None:
                                hits.append(
                                    {
                                        "source": "3d_group_algebra_subcheck",
                                        "dims": tuple(dims),
                                        "n": n,
                                        "k": 3,
                                        "r": len(sel_g0),
                                        "G1": l_sub,
                                        "G0": tuple(sel_g0),
                                        "powers": cz[0],
                                        "odd_triples": ((0, 1, 2),),
                                    }
                                )
    return hits


def audit_menon_tricycle_lppm(Lx: int = 2, Ly: int = 2, Lz: int = 2) -> Dict[str, Any]:
    """Audit Menon et al. 3D tricycle -> 4D quadcycle construction under Unified L-PPM."""
    tri = build_tricycle_code(Lx, Ly, Lz)
    sched_naive = verify_tricycle_ccz_schedule(tri, ccz_schedule="naive_depth2")
    sched_fan = verify_tricycle_ccz_schedule(tri, ccz_schedule="fanout_depth1")
    quad = verify_quadcycle_jump_and_singleshot(min(Lx, Ly, Lz))
    collapse = verify_determinant_to_2ccz_collapse()
    hx_basis = gf2_rref_rows(tri.hx_rows)
    hz_basis = gf2_rref_rows(tri.hz_rows)
    odd_hx_pairs = sum(
        1 for i, j in combinations(range(len(hx_basis)), 2) if popcount(hx_basis[i] & hx_basis[j]) & 1
    )
    return {
        "Lx": Lx,
        "Ly": Ly,
        "Lz": Lz,
        "n_per_block": tri.n_qubits,
        "rank_hx": len(hx_basis),
        "rank_hz": len(hz_basis),
        "k_per_block": tri.n_qubits - len(hx_basis) - len(hz_basis),
        "odd_hx_basis_pairs": odd_hx_pairs,
        "intra_block_raw_t_legal": False,
        "inter_block_3_blocks_qubits": 3 * tri.n_qubits,
        "fanout_7_blocks_qubits": 7 * sched_fan["qubits_per_block"],
        "quadcycle_4d_qubits": quad["quadcycle_4d_qubits"],
        "naive_effective_distance": sched_naive["effective_circuit_distance"],
        "fanout_effective_distance": sched_fan["effective_circuit_distance"],
        "collapse_target": collapse["output_target"],
    }
