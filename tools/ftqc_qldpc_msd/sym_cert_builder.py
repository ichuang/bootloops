"""Zero-float symmetry certificate builder & independent 80-digit evaluator.

Constructs and verifies `error_model.symmetry` certificates matching
`custom_msd_arithmetic_competition/verifier/core/{symmetry.py, regular_orbit.py, rm_counts.py}`:
  - `symmetric_tail_upper_bound` (RM2, regular_summand, or direct r <= 28 + t-transitivity)
  - `regular_orbit_macwilliams` (cyclic regular summand with multiplicity-1 direct complement)
  - `reviewed_enumerator` (RM2 Sloane-Berlekamp exact upper bound)
  - `slot_marginals` (verified slot-span transitivity)

Pure Python stdlib; zero IEEE-754 float literals or `ast.Div` (`/`).
"""
from __future__ import annotations

from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
from itertools import combinations, product
import math
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ftqc_lppm_factories.exact_math import DECIMAL_PREC, frac_div, parse_exact_fraction
from ftqc_qldpc_msd.sparse_lppm_compiler import gf2_rank, gf2_rref_rows, popcount


def apply_perm_to_row(row: int, perm: Sequence[int]) -> int:
    """Apply input column permutation `perm[old_idx] = new_idx` to an n-bit row mask."""
    out = 0
    cur = int(row)
    while cur:
        bit = cur & -cur
        out |= 1 << perm[bit.bit_length() - 1]
        cur ^= bit
    return out


def is_valid_perm(perm: Sequence[int], n: int) -> bool:
    return (
        isinstance(perm, (list, tuple))
        and len(perm) == n
        and all(type(j) is int for j in perm)
        and sorted(perm) == list(range(n))
    )


def verify_generators(
    generators: Sequence[Sequence[int]],
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    *,
    transitivity: int = 0,
    max_tuples: int = 1_000_000,
) -> Tuple[bool, str]:
    """Verify every generator preserves C0 = span(g0) and C = span(g0 + g1), plus t-transitivity."""
    if not isinstance(generators, (list, tuple)) or len(generators) > 64:
        return False, "expected a list of at most 64 generators"
    checks = gf2_rref_rows(g0)
    full = gf2_rref_rows(list(g0) + list(g1))
    for idx, perm in enumerate(generators):
        if not is_valid_perm(perm, n):
            return False, f"generator {idx} is not a valid permutation of 0..{n-1}"
        for label, rows in (("C0", checks), ("C", full)):
            if gf2_rank(rows + [apply_perm_to_row(v, perm) for v in rows]) != len(rows):
                return False, f"generator {idx} does not preserve {label}"
    if type(transitivity) is not int or not 0 <= transitivity <= min(3, n):
        return False, f"invalid transitivity {transitivity!r}"
    if transitivity:
        target = math.perm(n, transitivity)
        if target > max_tuples:
            return False, f"ordered tuple orbit {target} exceeds limit {max_tuples}"
        start = tuple(range(transitivity))
        seen = {start}
        queue = [start]
        for pt in queue:
            for perm in generators:
                img = tuple(perm[i] for i in pt)
                if img not in seen:
                    seen.add(img)
                    queue.append(img)
        if len(seen) != target:
            return False, f"claimed {transitivity}-transitivity failed ({len(seen)} != {target})"
    return True, "ok"


def verify_slot_transitivity(
    g1: Sequence[int],
    g0: Sequence[int],
    slices: Sequence[Sequence[int]],
    generators: Sequence[Sequence[int]],
) -> Tuple[bool, List[int]]:
    """Verify all output slot spans C0 + span(slot_s) are equivalent under `generators`."""
    if not slices:
        return False, []
    spans = [gf2_rref_rows(list(g0) + [g1[j] for j in sl]) for sl in slices]
    if len({len(sp) for sp in spans}) != 1:
        return False, []
    seen = {0}
    queue = [0]
    for i in queue:
        for perm in generators:
            img = [apply_perm_to_row(v, perm) for v in spans[i]]
            for j, sp in enumerate(spans):
                if j not in seen and gf2_rank(sp + img) == len(sp):
                    seen.add(j)
                    queue.append(j)
    if len(seen) != len(spans):
        return False, []
    return True, spans[0]


def _gf2_msb_basis(rows: Sequence[int]) -> List[int]:
    """MSB-pivoted GF(2) row basis matching `custom_audit.gf2_row_basis`."""
    piv: Dict[int, int] = {}
    for r in rows:
        v = int(r)
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                break
    return [piv[k] for k in sorted(piv)]


def _orbit_polynomial(e: int, d: int, perm: Sequence[int]) -> Optional[int]:
    """Return primitive minimal polynomial bitmask of degree d if perm is regular on span(e, ...)."""
    tagged: List[int] = []
    word = e
    for i in range(d + 1):
        tagged.append((word << (d + 1)) | (1 << i))
        word = apply_perm_to_row(word, perm)
    rels = [row for row in _gf2_msb_basis(tagged) if (row >> (d + 1)) == 0]
    if len(rels) != 1 or rels[0].bit_length() != d + 1:
        return None
    mu = rels[0]
    coeffs = 1
    for length in range(1, 1 << d):
        coeffs <<= 1
        if coeffs & (1 << d):
            coeffs ^= mu
        if coeffs == 1:
            return mu if length == (1 << d) - 1 else None
    return None


def _apply_poly(word: int, mu: int, d: int, perm: Sequence[int]) -> int:
    img = 0
    cur = word
    for i in range(d + 1):
        if (mu >> i) & 1:
            img ^= cur
        cur = apply_perm_to_row(cur, perm)
    return img


def check_regular_complement(
    rows: Sequence[int],
    n: int,
    perm: Sequence[int],
    summand_basis: Sequence[int],
) -> Optional[Tuple[int, List[int], List[int]]]:
    """Check `D = V (+) W` (`regular_orbit.py` conditions) and return `(mu, V, W)` or `None`."""
    code = gf2_rref_rows(rows)
    space = gf2_rref_rows(summand_basis)
    d = len(space)
    if not 1 <= d <= 16 or len(code) - d > 24:
        return None
    if not is_valid_perm(perm, n):
        return None
    if gf2_rank(code + space) != len(code):
        return None
    if gf2_rank(code + [apply_perm_to_row(v, perm) for v in code]) != len(code):
        return None
    if gf2_rank(space + [apply_perm_to_row(v, perm) for v in space]) != d:
        return None
    e = space[0]
    mu = _orbit_polynomial(e, d, perm)
    if mu is None:
        return None
    comp = gf2_rref_rows([_apply_poly(row, mu, d, perm) for row in code])
    if len(comp) + d != len(code):
        return None
    if gf2_rank(comp + space) != len(code):
        return None
    if gf2_rank(comp + [apply_perm_to_row(v, perm) for v in comp]) != len(comp):
        return None
    return mu, space, comp


def _coset_hist(basis_rows: Sequence[int], n: int, offset: int) -> List[int]:
    weights = [0] * (n + 1)
    word = int(offset)
    weights[popcount(word)] = 1
    for i in range(1, 1 << len(basis_rows)):
        word ^= basis_rows[(i & -i).bit_length() - 1]
        weights[popcount(word)] += 1
    return weights


def regular_hist_exact(
    rows: Sequence[int], n: int, perm: Sequence[int], summand_basis: Sequence[int]
) -> List[int]:
    """Compute exact weight distribution of span(rows) via regular-orbit decomposition."""
    res = check_regular_complement(rows, n, perm, summand_basis)
    if res is None:
        raise ValueError("regular_summand failed direct-sum complement check")
    _, space, comp = res
    d = len(space)
    e = space[0]
    base = _coset_hist(comp, n, 0)
    shifted = _coset_hist(comp, n, e)
    mult = (1 << d) - 1
    hist = [a + mult * b for a, b in zip(base, shifted)]
    if hist[0] != 1 or sum(hist) != (1 << len(gf2_rref_rows(rows))):
        raise ValueError("invalid regular-orbit word count")
    return hist


def macwilliams_dual_exact(hist: Sequence[int]) -> List[int]:
    """Exact integer MacWilliams transform of a binary linear code weight histogram."""
    if not hist or hist[0] != 1 or any(type(c) is not int or c < 0 for c in hist):
        raise ValueError("invalid binary weight distribution")
    n = len(hist) - 1
    size = sum(hist)
    if size & (size - 1) or size > (1 << n):
        raise ValueError("invalid code size")
    dual = [0] * (n + 1)
    for i, count in enumerate(hist):
        if count:
            prev, cur = 0, 1
            for w in range(n + 1):
                dual[w] += count * cur
                prev, cur = cur, ((n - 2 * i) * cur - (n - w + 1) * prev) // (w + 1)
    for w, total in enumerate(dual):
        q_val, rem = divmod(total, size)
        if rem or total < 0:
            raise ValueError("negative or nonintegral dual weight count")
        dual[w] = q_val
    if sum(dual) * size != (1 << n):
        raise ValueError("invalid dual size")
    return dual


def rm2_weight_hist(m: int) -> List[int]:
    """Exact Sloane-Berlekamp weight distribution of RM(2, m) for 2 <= m <= 12."""
    if type(m) is not int or not 2 <= m <= 12:
        raise ValueError("RM2 requires 2 <= m <= 12")
    forms = {0: 1}
    for j in range(m):
        larger: Dict[int, int] = {}
        for rank, count in forms.items():
            same = 1 << rank
            larger[rank] = larger.get(rank, 0) + count * same
            if rank < j:
                larger[rank + 2] = larger.get(rank + 2, 0) + count * ((1 << j) - same)
        forms = larger
    n = 1 << m
    hist = [0] * (n + 1)
    for rank, count in forms.items():
        offset = 1 << (m - 1 - (rank >> 1))
        hist[(n >> 1) - offset] += count << rank
        hist[(n >> 1) + offset] += count << rank
        hist[n >> 1] += 2 * count * (n - (1 << rank))
    return hist


def rm2_canonical_rows(m: int) -> List[int]:
    n = 1 << m
    variables = [sum(1 << x for x in range(n) if (x >> i) & 1) for i in range(m)]
    return [(1 << n) - 1] + variables + [a & b for a, b in combinations(variables, 2)]


def rm2_counts_exact(
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    m: int,
    coords: Sequence[int],
    *,
    split: bool = True,
) -> Tuple[List[int], List[int], Optional[Tuple[int, int]]]:
    """Independent zero-float RM(2,m) check, dual enumerator, and weight-8 3-flat split."""
    if type(m) is not int or not 2 <= m <= 12 or type(n) is not int or n != (1 << m):
        raise ValueError("RM2 requires 2 <= m <= 12 and n = 2^m")
    if split and not 3 <= m <= 11:
        raise ValueError("RM2 flat counting requires 3 <= m <= 11")
    if not is_valid_perm(coords, n):
        raise ValueError("RM2 coords must be a bijection onto 0..n-1")

    def relabel(row: int) -> int:
        return sum(1 << x for j, x in enumerate(coords) if (row >> j) & 1)

    canonical = rm2_canonical_rows(m)
    r = len(canonical)
    checks = gf2_rref_rows([relabel(row) for row in g0])
    if len(checks) != r or gf2_rank(checks + canonical) != r:
        raise ValueError("check span is not RM(2,m) in declared coordinates")
    hist = rm2_weight_hist(m)
    accepted = macwilliams_dual_exact(hist)
    if not split:
        return hist, accepted, None

    logicals = gf2_rref_rows([relabel(row) for row in g1])
    full = gf2_rref_rows(checks + logicals)
    variables = [sum(1 << x for x in range(n) if (x >> i) & 1) for i in range(m)]
    for i, mask in enumerate(variables):
        step = 1 << i
        images = [((row & mask) >> step) | ((row & ~mask) << step) for row in logicals]
        if gf2_rank(full + images) != len(full):
            raise ValueError("RM2 full span is not translation invariant")

    rows = checks + logicals
    cols = [sum(((row >> x) & 1) << i for i, row in enumerate(rows)) for x in range(n)]
    chk_mask = (1 << r) - 1
    through_origin = 0
    harmful = 0
    for pivots in combinations(range(m), 3):
        choices = [
            [v for v in range(1 << p, n, 2 << p) if all(q == p or not (v & (1 << q)) for q in pivots)]
            for p in pivots
        ]
        for u, v, w in product(*choices):
            syn = (
                cols[0]
                ^ cols[u]
                ^ cols[v]
                ^ cols[u ^ v]
                ^ cols[w]
                ^ cols[u ^ w]
                ^ cols[v ^ w]
                ^ cols[u ^ v ^ w]
            )
            if syn & chk_mask:
                raise ValueError("3-flat failed RM2 acceptance")
            through_origin += 1
            if syn:
                harmful += 1
    scale = n >> 3
    total = through_origin * scale
    if total != accepted[8]:
        raise ValueError("incomplete weight-eight count")
    a8 = harmful * scale
    return hist, accepted, (a8, total - a8)


def build_rm2_symmetry_cert(
    g1: Sequence[int],
    g0: Sequence[int],
    m: int,
    *,
    coords: Optional[Sequence[int]] = None,
    method: str = "symmetric_tail_upper_bound",
    max_d: int = 8,
    extra_generators: Sequence[Sequence[int]] = (),
) -> Dict[str, Any]:
    """Build and self-verify an `RM2` `error_model` config for `custom_msd_arithmetic_competition`."""
    n = 1 << m
    coord_list = list(range(n)) if coords is None else list(coords)
    inv_coord = [0] * n
    for j, x in enumerate(coord_list):
        inv_coord[x] = j
    trans_gens = [[inv_coord[coord_list[j] ^ (1 << i)] for j in range(n)] for i in range(m)]
    gens = trans_gens + [list(g) for g in extra_generators]
    if method == "reviewed_enumerator":
        rm2_counts_exact(g1, g0, n, m, coord_list, split=False)
        return {
            "method": "reviewed_enumerator",
            "marginal_mode": "q_max",
            "symmetry": {
                "reviewed_enumerator": {"family": "RM2", "m": m, "coords": coord_list},
            },
        }
    if method != "symmetric_tail_upper_bound":
        raise ValueError(f"Unsupported RM2 method {method!r}")
    ok, msg = verify_generators(gens, g1, g0, n, transitivity=1)
    if not ok:
        raise ValueError(f"RM2 generator check failed: {msg}")
    rm2_counts_exact(g1, g0, n, m, coord_list, split=(max_d >= 8))
    return {
        "method": "symmetric_tail_upper_bound",
        "max_d": int(max_d),
        "marginal_mode": "q_max",
        "symmetry": {
            "generators": gens,
            "transitivity": 1,
            "reviewed_enumerator": {"family": "RM2", "m": m, "coords": coord_list},
        },
    }


def _primitive_polys_gf2(d: int) -> List[int]:
    """Return all primitive polynomials of degree d over GF(2) (for small d <= 8)."""
    if d == 1:
        return [0b11]
    n = (1 << d) - 1
    out: List[int] = []
    for mid in range(0, 1 << (d - 1)):
        poly = (1 << d) | (mid << 1) | 1
        # Check period == 2^d - 1
        cur = 1
        ok = True
        for step in range(1, n + 1):
            cur <<= 1
            if cur & (1 << d):
                cur ^= poly
            if cur == 1:
                if step != n:
                    ok = False
                break
        else:
            ok = False
        if ok:
            out.append(poly)
    return out


def _nullspace_of_poly_perm(code_basis: Sequence[int], poly: int, d: int, perm: Sequence[int]) -> List[int]:
    """Return basis of ker(poly(perm)|_code) using exact GF(2) elimination."""
    r = len(code_basis)
    pivs: Dict[int, Tuple[int, int]] = {}
    ker: List[int] = []
    for idx, vec in enumerate(code_basis):
        img = _apply_poly(vec, poly, d, perm)
        cur = img
        comb = 1 << idx
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                px, pc = pivs[lsb]
                cur ^= px
                comb ^= pc
            else:
                pivs[lsb] = (cur, comb)
                break
        else:
            out_v = 0
            for b in range(r):
                if (comb >> b) & 1:
                    out_v ^= code_basis[b]
            ker.append(out_v)
    return gf2_rref_rows(ker)


def find_regular_summand(
    generators: Sequence[Sequence[int]],
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    *,
    slices: Optional[Sequence[Sequence[int]]] = None,
    slot_marginals: bool = False,
    hint_basis: Optional[Sequence[int]] = None,
) -> Optional[Tuple[int, List[int], int]]:
    """Find a multiplicity-1 cyclic regular summand `(gen_idx, basis_rows, dim)` satisfying S4.3'.

    Inspects cyclic-orbit subspaces inside `C0` for every generator and verifies
    direct-sum complement existence across `C0`, `C`, and (if `slot_marginals`) `C0 + slot_0`.
    """
    c0_basis = gf2_rref_rows(g0)
    r = len(c0_basis)
    c_full = list(g0) + list(g1)
    slot0_space: Optional[List[int]] = None
    if slot_marginals:
        if not slices:
            return None
        ok_slot, slot0_space = verify_slot_transitivity(g1, g0, slices, generators)
        if not ok_slot:
            return None

    for g_idx, perm in enumerate(generators):
        if not is_valid_perm(perm, n):
            continue
        # 0. Try hint_basis if provided
        if hint_basis:
            vb = gf2_rref_rows(hint_basis)
            if (check_regular_complement(g0, n, perm, vb) is not None
                    and check_regular_complement(c_full, n, perm, vb) is not None
                    and (not slot_marginals or (slot0_space is not None and check_regular_complement(slot0_space, n, perm, vb) is not None))):
                return g_idx, vb, len(vb)

        # 1. Determine coordinate cycle lengths of `perm` matching 2^d - 1
        seen_c = [False] * n
        cand_ds: Set[int] = set()
        for j in range(n):
            if seen_c[j]:
                continue
            cur = j
            clen = 0
            while not seen_c[cur]:
                seen_c[cur] = True
                cur = perm[cur]
                clen += 1
            if clen >= 3 and ((clen + 1) & clen) == 0:
                d_c = (clen + 1).bit_length() - 1
                if 1 <= d_c <= 16:
                    cand_ds.add(d_c)

        # 2. For d <= 8 matching coordinate cycle length, directly check ker(mu(perm)|_C0)
        for d_c in sorted(cand_ds):
            if d_c <= 8:
                for mu in _primitive_polys_gf2(d_c):
                    ker_v = _nullspace_of_poly_perm(c0_basis, mu, d_c, perm)
                    if len(ker_v) == d_c:
                        if (check_regular_complement(g0, n, perm, ker_v) is not None
                                and check_regular_complement(c_full, n, perm, ker_v) is not None
                                and (not slot_marginals or (slot0_space is not None and check_regular_complement(slot0_space, n, perm, ker_v) is not None))):
                            return g_idx, ker_v, d_c

        # 3. Fallback: direct orbit check on single rows and pairs of c0_basis
        seen_e: Set[int] = set()
        candidates = list(c0_basis)
        for a, b in combinations(c0_basis[:min(r, 12)], 2):
            candidates.append(a ^ b)
        for seed_vec in candidates:
            if seed_vec == 0 or seed_vec in seen_e:
                continue
            orbit = [seed_vec]
            cur = apply_perm_to_row(seed_vec, perm)
            while cur != seed_vec and len(orbit) <= 65536:
                orbit.append(cur)
                cur = apply_perm_to_row(cur, perm)
            if cur != seed_vec:
                continue
            period = len(orbit)
            if period < 1 or ((period + 1) & period) != 0:
                continue
            d = (period + 1).bit_length() - 1
            if not 1 <= d <= 16:
                continue
            v_basis = gf2_rref_rows(orbit)
            if len(v_basis) != d:
                continue
            for o_vec in orbit:
                seen_e.add(o_vec)
            if check_regular_complement(g0, n, perm, v_basis) is None:
                continue
            if check_regular_complement(c_full, n, perm, v_basis) is None:
                continue
            if slot_marginals and slot0_space is not None:
                if check_regular_complement(slot0_space, n, perm, v_basis) is None:
                    continue
            return g_idx, v_basis, d
    return None


def build_cyclic_symmetry_cert(
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    slices: Sequence[Sequence[int]],
    generators: Sequence[Sequence[int]],
    *,
    transitivity: int = 0,
    prefer_regular: bool = True,
    slot_marginals: bool = True,
    max_d: int = 6,
) -> Dict[str, Any]:
    """Build a verified cyclic/transitive `error_model` dict adhering to S4.3'."""
    ok, msg = verify_generators(generators, g1, g0, n, transitivity=transitivity)
    if not ok:
        raise ValueError(f"Generator verification failed: {msg}")
    if slot_marginals:
        ok_slot, slot0 = verify_slot_transitivity(g1, g0, slices, generators)
        if not ok_slot:
            raise ValueError("Slots are not transitive under supplied generators")
    else:
        slot0 = []

    reg = find_regular_summand(
        generators, g1, g0, n, slices=slices, slot_marginals=slot_marginals
    ) if prefer_regular else None

    r_rank = gf2_rank(g0)
    k_rank = gf2_rank(list(g0) + list(g1)) - r_rank
    if reg is not None:
        g_idx, v_basis, _ = reg
        v_strs = ["".join(str((row >> j) & 1) for j in range(n)) for row in v_basis]
        sym_obj: Dict[str, Any] = {
            "generators": [list(g) for g in generators],
            "transitivity": int(transitivity),
            "regular_summand": {"generator": g_idx, "basis": v_strs},
        }
        if slot_marginals:
            sym_obj["slot_marginals"] = True
        return {
            "method": "regular_orbit_macwilliams",
            "marginal_mode": "q_max",
            "symmetry": sym_obj,
        }

    # Fallback: direct enumeration up to rank 28 (for slot_marginals, slot0 <= 28; C0 <= 28)
    if r_rank > 28 or (slot_marginals and len(slot0) > 28):
        raise ValueError(
            f"No regular summand found and rank exceeds 28 (r={r_rank}, slot0={len(slot0)})"
        )
    sym_fb: Dict[str, Any] = {
        "generators": [list(g) for g in generators],
        "transitivity": int(transitivity),
    }
    if slot_marginals:
        sym_fb["slot_marginals"] = True
    return {
        "method": "symmetric_tail_upper_bound",
        "max_d": min(n, int(max_d)),
        "marginal_mode": "q_max",
        "symmetry": sym_fb,
    }


def _fault_counts_fixed(
    g1: Sequence[int], g0: Sequence[int], n: int, weight: int, fixed: int = 0
) -> Tuple[int, int]:
    """Meet-in-the-middle accepted (harmful, harmless) count containing 0..fixed-1."""
    g0_b = gf2_rref_rows(g0)
    r = len(g0_b)
    rows = list(g0_b) + list(g1)
    cols = [sum(((row >> j) & 1) << i for i, row in enumerate(rows)) for j in range(n)]
    chk_mask = (1 << r) - 1
    offset = 0
    if fixed:
        for c in cols[:fixed]:
            offset ^= c
        cols = cols[fixed:]
        weight -= fixed
        n -= fixed
    if weight == 0:
        return int(offset != 0 and (offset & chk_mask) == 0), int(offset == 0)
    if weight == 1:
        harmless = sum(1 for c in cols if c == offset)
        harmful = sum(1 for c in cols if ((c ^ offset) & chk_mask) == 0 and c != offset)
        return harmful, harmless
    left = weight >> 1
    right = weight - left
    chk_cnt: Dict[int, int] = {}
    full_cnt: Dict[int, int] = {}
    harmful = 0
    harmless = 0
    for p in range(left, n - right + 1):
        end = p - 1
        if left - 1 == 0:
            syn_iter = [0]
        else:
            syn_iter = []
            for idxs in combinations(range(end), left - 1):
                s = 0
                for idx in idxs:
                    s ^= cols[idx]
                syn_iter.append(s)
        for syn in syn_iter:
            syn ^= cols[end] ^ offset
            chk = syn & chk_mask
            full_cnt[syn] = full_cnt.get(syn, 0) + 1
            chk_cnt[chk] = chk_cnt.get(chk, 0) + 1
        if right - 1 == 0:
            r_iter = [0]
        else:
            r_iter = []
            for idxs in combinations(range(p + 1, n), right - 1):
                s = 0
                for idx in idxs:
                    s ^= cols[idx]
                r_iter.append(s)
        for syn in r_iter:
            syn ^= cols[p]
            chk = syn & chk_mask
            acc = chk_cnt.get(chk, 0)
            if acc:
                hl = full_cnt.get(syn, 0)
                harmless += hl
                harmful += acc - hl
    return harmful, harmless


def evaluate_symmetric_error_80d(
    em: Dict[str, Any],
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    slices: Sequence[Sequence[int]],
    p_str: str = "1e-3",
) -> Dict[str, Any]:
    """Zero-float 80-digit evaluation matching `verifier/core/symmetry.py`."""
    method = em["method"]
    cert = em.get("symmetry", {})
    gens = cert.get("generators", [])
    t = cert.get("transitivity", 0)
    ok, msg = verify_generators(gens, g1, g0, n, transitivity=t)
    if not ok:
        raise ValueError(msg)
    slots = cert.get("slot_marginals", False)
    rm = "reviewed_enumerator" in cert
    cyclic = "regular_summand" in cert
    if (rm and cyclic) or (method == "regular_orbit_macwilliams" and not cyclic) or (method == "reviewed_enumerator" and not rm):
        raise ValueError("method and enumerator certificate disagree")

    if cyclic:
        reg = cert["regular_summand"]
        perm = gens[reg["generator"]]
        v_rows = [sum((1 << j) for j, ch in enumerate(s) if ch == "1") for s in reg["basis"]]
        def enum_fn(code: Sequence[int]) -> List[int]:
            return regular_hist_exact(code, n, perm, v_rows)
    else:
        def enum_fn(code: Sequence[int]) -> List[int]:
            basis = gf2_rref_rows(code)
            if len(basis) > 28:
                raise ValueError("direct histogram rank > 28")
            return _coset_hist(basis, n, 0)

    leading: Optional[Tuple[int, int]] = None
    cut = em.get("max_d")
    if method == "symmetric_tail_upper_bound":
        if cut is None:
            cut = min(n, 8 if rm else 6)
    if rm:
        spec = cert["reviewed_enumerator"]
        split = (method == "symmetric_tail_upper_bound") and (cut >= 8)
        _, accepted, leading = rm2_counts_exact(g1, g0, n, spec["m"], spec["coords"], split=split)
    else:
        accepted = macwilliams_dual_exact(enum_fn(g0))

    upper = list(accepted)
    upper[0] = 0
    lower = [0] * (n + 1)
    if method == "regular_orbit_macwilliams":
        harmless_dist = macwilliams_dual_exact(enum_fn(list(g0) + list(g1)))
        upper = lower = [a - h for a, h in zip(accepted, harmless_dist)]
        if min(upper) < 0:
            raise ValueError("inconsistent weight counts")
    elif method == "symmetric_tail_upper_bound":
        for w in range(1, int(cut) + 1):
            if not accepted[w]:
                continue
            if w == 8 and leading is not None:
                a, h = leading
            else:
                fixed = min(w, t)
                raw_a, raw_h = _fault_counts_fixed(g1, g0, n, w, fixed=fixed)
                num_scale = math.perm(n, fixed)
                den_scale = math.perm(w, fixed)
                a, rem_a = divmod(raw_a * num_scale, den_scale)
                h, rem_h = divmod(raw_h * num_scale, den_scale)
                if rem_a or rem_h:
                    raise ValueError("nonintegral orbit count")
            if a + h != accepted[w]:
                raise ValueError("fault count disagrees with dual enumerator")
            upper[w] = lower[w] = a
            if a:
                break

    marginal = None
    if slots:
        ok_slot, slot0 = verify_slot_transitivity(g1, g0, slices, gens)
        if not ok_slot:
            raise ValueError("could not prove slot transitivity")
        slot_hl = macwilliams_dual_exact(enum_fn(slot0))
        marginal = [a - h for a, h in zip(accepted, slot_hl)]

    p_dec = Decimal(p_str)
    with localcontext() as ctx:
        ctx.prec = DECIMAL_PREC + 16
        def masses(rounding: Any, *dists: Sequence[int]) -> List[Decimal]:
            ctx.rounding = rounding
            q = Decimal(1) - p_dec
            out = [Decimal(0)] * len(dists)
            for w, cnt in enumerate(accepted):
                if not cnt:
                    continue
                term = (p_dec ** w if w else Decimal(1)) * (q ** (n - w))
                for j, dist in enumerate(dists):
                    out[j] += term * Decimal(dist[w])
            return out
        pa_lo, harm_lo = masses(ROUND_FLOOR, accepted, lower)
        pa_hi, harm_hi, slot_hi = masses(ROUND_CEILING, accepted, upper, marginal or upper)
        ctx.prec = DECIMAL_PREC
        ctx.rounding = ROUND_CEILING
        block = min(Decimal(1), ctx.divide(harm_hi, pa_lo))
        slot = min(block, ctx.divide(slot_hi, pa_lo))
        ctx.rounding = ROUND_FLOOR
        pa_out = +pa_lo
        p_lb = ctx.divide(harm_lo, pa_hi)
        d_z = next((i for i, c in enumerate(lower) if c), None)
    if all(len(sl) == 1 for sl in slices):
        slot = min(slot, Decimal("0.5"))
    return {
        "p_acc": str(pa_out),
        "P_block": str(block),
        "q_max": str(slot),
        "P_block_lower": str(p_lb),
        "d_Z": d_z,
        "A_d": lower[d_z] if d_z else 0,
    }
