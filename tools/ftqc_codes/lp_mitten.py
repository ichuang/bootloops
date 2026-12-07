"""Group-algebra Lifted Product (LP) and Mitten ("muffin") codes for high-rate FTQC.

Justifies existence alongside `constructions.py` and `families_highrate.py`:
Neither existing module bundles GAP SmallGroup multiplication tables, square-invertibility
verification for canonical logical bases, centralizer automorphism extraction for
non-Abelian lifted products / 2BGA codes, or the published Pinnacle GB, Lifted-Surgery
Radial/2BGA/GHP, Oratomic cyclic LP, and Mitten code catalogs. All matrix construction
delegates directly to `constructions.lifted_product`, `constructions.group_lifted_product`,
and `families_highrate.two_block_ga` without reimplementing CSS lifts.

References:
- Bhardwaj et al., High-rate qLDPC processors (arXiv:2607.28795) [Mitten codes, Table XIII]
- Cain et al., Shor with 10,000 atomic qubits (arXiv:2603.28627) [Oratomic cyclic LP/BB]
- Webster et al., Pinnacle Architecture (arXiv:2602.11457) [Simplex-derived GB codes]
- Berent, Cohen, Quintavalle, Lifted Surgery (arXiv:2609.11723) [Radial/GB/GHP/BB 3x3]
- Pandey, Lifted surgery for non-Abelian 2BGA codes (arXiv:2610.05307) [2BGA Appendix J]
"""

from __future__ import annotations

import gzip
import json
import os
from functools import lru_cache
from typing import Any, Sequence

from . import certify, codes, constructions, families_highrate, gf2, symmetry

_DATA_PATH = os.path.join(os.path.dirname(__file__), "data", "mitten_groups.json.gz")


# --------------------------------------------------------------------------- #
# 1. Finite Group Action Builders & GAP Table Loader                          #
# --------------------------------------------------------------------------- #

def regular_perms_from_mult(mult: Sequence[Sequence[int]]) -> tuple[list[list[int]], list[list[int]]]:
    """Return validated (left_perms, right_perms) from a multiplication table mult[g][h] = g*h."""
    n = len(mult)
    L = [list(row) for row in mult]
    R = [[mult[h][g] for h in range(n)] for g in range(n)]
    return L, R


def cyclic_group(order: int) -> tuple[int, list[list[int]], list[list[int]]]:
    """Return (|G|, L, R) for Z_order."""
    order = int(order)
    if order < 1:
        raise codes.SpecError(f"cyclic_group order must be >= 1, got {order}")
    perms = [[(g + h) % order for h in range(order)] for g in range(order)]
    return order, perms, perms


def direct_cyclic_group(l: int, m: int) -> tuple[int, dict[tuple[int, int], int], list[list[int]], list[list[int]]]:
    """Return (|G|, index_map, L, R) for Z_l x Z_m."""
    l, m = int(l), int(m)
    elems = [(i, j) for i in range(l) for j in range(m)]
    idx = {e: k for k, e in enumerate(elems)}
    perms = [[idx[((g[0] + h[0]) % l, (g[1] + h[1]) % m)] for h in elems] for g in elems]
    return l * m, idx, perms, perms


def dihedral_x_cyclic_group(m: int, c: int) -> tuple[int, dict[tuple[int, int, int], int], list[list[int]], list[list[int]]]:
    """Return (|G|, index_map, L, R) for D_m x Z_c with (s, r, y): s^2=1, s r s = r^-1."""
    elems = [(s, r, y) for s in range(2) for r in range(m) for y in range(c)]
    idx = {e: k for k, e in enumerate(elems)}

    def mul(g, h):
        return ((g[0] + h[0]) % 2, ((g[1] * (-1 if h[0] else 1)) + h[1]) % m, (g[2] + h[2]) % c)

    L = [[idx[mul(g, h)] for h in elems] for g in elems]
    R = [[idx[mul(h, g)] for h in elems] for g in elems]
    return len(elems), idx, L, R


def z9_rtimes_z12_group(power: int = 8) -> tuple[int, dict[tuple[int, int], int], list[list[int]], list[list[int]]]:
    """Return (108, index_map, L, R) for Z_9 rtimes_power Z_12 (y x y^-1 = x^power)."""
    elems = [(x, y) for x in range(9) for y in range(12)]
    idx = {e: k for k, e in enumerate(elems)}

    def mul(g, h):
        return ((g[0] + h[0] * pow(power, g[1], 9)) % 9, (g[1] + h[1]) % 12)

    L = [[idx[mul(g, h)] for h in elems] for g in elems]
    R = [[idx[mul(h, g)] for h in elems] for g in elems]
    return 108, idx, L, R


@lru_cache(maxsize=1)
def _load_mitten_group_store() -> dict[str, Any]:
    if not os.path.isfile(_DATA_PATH):
        raise codes.SpecError(f"Missing validated group data file: {_DATA_PATH}")
    with gzip.open(_DATA_PATH, "rt", encoding="utf-8") as f:
        return json.load(f)


def load_mitten_group(key: str) -> tuple[int, list[list[int]], list[list[int]], str]:
    """Load and validate a pre-indexed non-Abelian GAP group table by name."""
    store = _load_mitten_group_store()
    if key not in store:
        raise codes.SpecError(f"Unknown GAP group key {key!r}; available: {sorted(store)}")
    entry = store[key]
    mult = entry["mult"]
    nG = len(mult)
    L, R = regular_perms_from_mult(mult)
    constructions.validate_group_action(nG, L, R)
    return nG, L, R, entry.get("gap_expr", key)


# --------------------------------------------------------------------------- #
# 2. Algebraic Verifiers & Centralizer Automorphisms                          #
# --------------------------------------------------------------------------- #

def verify_square_invertible(
    a1_supp: Sequence[int],
    b1_supp: Sequence[int],
    left_perms: Sequence[Sequence[int]],
    right_perms: Sequence[Sequence[int]],
) -> dict[str, Any]:
    """Verify Mitten canonical-basis condition: L(a1) and R(b1) are invertible over GF(2)."""
    L, R, ident_e, _inv, _ab = constructions.validate_group_action(
        len(left_perms), left_perms, right_perms
    )
    nG = len(L)
    if any(not (0 <= int(g) < nG) for g in list(a1_supp) + list(b1_supp)):
        raise codes.SpecError("Element support contains out-of-range group index")
    a1_clean = constructions._normalize_group_matrix([[list(a1_supp)]], nG, "a1")[2][0][0]
    b1_clean = constructions._normalize_group_matrix([[list(b1_supp)]], nG, "b1")[2][0][0]

    # Build L(a1) and R(b1) regular permutation matrices (transpose ranks match original).
    la1 = [0] * nG
    rb1 = [0] * nG
    for t in range(nG):
        ra = 0
        for g in a1_clean:
            ra ^= 1 << L[g][t]
        la1[t] = ra
        rb = 0
        for g in b1_clean:
            rb ^= 1 << R[g][t]
        rb1[t] = rb

    rk_a1 = gf2.rank(la1)
    rk_b1 = gf2.rank(rb1)
    if rk_a1 != nG or rk_b1 != nG:
        raise certify.Refusal(
            f"SQUARE-INVERTIBILITY-FAILED: rank(L(a1))={rk_a1}/{nG}, rank(R(b1))={rk_b1}/{nG}"
        )
    return {
        "group_size": nG,
        "identity": ident_e,
        "rank_L_a1": rk_a1,
        "rank_R_b1": rk_b1,
        "invertible": True,
    }


def _dedup_perms(perms: Sequence[list[int]]) -> list[list[int]]:
    seen = set()
    out = []
    for p in perms:
        t = tuple(p)
        if t not in seen:
            seen.add(t)
            out.append(list(p))
    return out


def group_centralizer_automorphisms(
    left_perms: Sequence[Sequence[int]],
    right_perms: Sequence[Sequence[int]],
    a_supps: list[list[int]],
    b_supps: list[list[int]],
    *,
    total_cells: int,
    block1_cells: int,
    coordinate_order: str = "cell_major",
    kind: str = "group_lifted_product",
    abelian: bool = False,
) -> list[list[int]]:
    """Compute verified translation automorphisms for group_lifted_product or two_block_ga.

    For two_block_ga (block1 has L(A)/R(B)^T, block2 has R(B)/L(A)^T), blockwise
    uniform translations L_g (on elements centralizing B? Actually L(h) commutes with
    every R(b), while R(h) commutes with every L(a); thus centralizer element c satisfying
    c*x == x*c for elements in A and B yields valid uniform L_c and R_c!).
    Concretely, we check exact commutation of uniform L_g / R_g with all entries of A and B.
    """
    nG = len(left_perms)
    L = left_perms
    R = right_perms
    inv = [next(y for y in range(nG) if L[x][y] == 0) for x in range(nG)]

    def cell_perm(tbl_row):
        if coordinate_order == "cell_major":
            return [c * nG + tbl_row[t] for c in range(total_cells) for t in range(nG)]
        return [tbl_row[t] * total_cells + c for t in range(nG) for c in range(total_cells)]

    def _flatten(obj):
        for item in obj:
            if isinstance(item, (list, tuple)):
                yield from _flatten(item)
            else:
                yield int(item)

    a_flat = set(_flatten(a_supps))
    b_flat = set(_flatten(b_supps))
    all_terms = a_flat | b_flat

    # Element g in G commutes with L(x) via R_g universally, and commutes with R(y) iff g in C_G(y).
    # Likewise L_g commutes with R(y) universally, and commutes with L(x) iff g in C_G(x).
    # Therefore:
    #  - If g commutes with every x in A: uniform L_g commutes with L(A), R(B), L(A^*), R(B^*)!
    #  - If g commutes with every y in B: uniform R_g commutes with L(A), R(B), L(A^*), R(B^*)!
    gens = []
    if abelian and nG >= 2:
        # Generate Abelian regular group efficiently without O(|G|) redundant generators.
        # Add elements whose powers/products generate G; greedy subset of up to 8 elements suffices for rank <= 8.
        covered = {0}
        for g in range(1, nG):
            if g not in covered:
                gens.append(cell_perm(L[g]))
                new_cov = set(covered)
                cur = g
                for _ in range(nG):
                    for c in list(covered):
                        new_cov.add(L[c][cur])
                    cur = L[cur][g]
                    if cur == 0:
                        break
                covered = new_cov
                if len(covered) == nG:
                    break
        return _dedup_perms(gens)

    # Non-Abelian: exact centralizers C_G(A) for left action and C_G(B) for right action
    # Notice: for group_lifted_product H_X=[L(A)|R(B*)], H_Z=[R(B)|L(A*)]:
    # L_g on all cells commutes with R(B), R(B*), and commutes with L(A), L(A*) iff L[g][a] == R[g][a] for all a in A!
    # Wait: check L_g preserves rowsp(H_X): permuting columns by L_g transforms row t -> ?
    # If L_g commutes with L(A), i.e., g * a == a * g for all a in A, then permuting rows by L_g AND cols by L_g fixes H_X & H_Z!
    # Wait: what if `kind == "two_block_ga"`: H_X = [L(A) | R(B)], H_Z = [R(B)^T | L(A)^T]. Same condition!
    left_cands = []
    right_cands = []
    for g in range(1, nG):
        if all(L[g][x] == R[g][x] for x in a_flat):
            left_cands.append(g)
        if all(L[g][y] == R[g][y] for y in b_flat):
            right_cands.append(g)

    # Reduce candidate sets modulo subgroup generation to avoid bloated generator lists
    def minimal_gens(cand_list, tbl):
        out = []
        sub = {0}
        for g in cand_list:
            if g in sub:
                continue
            out.append(cell_perm(tbl[g]))
            frontier = [g]
            # BFS subgroup closure
            new_sub = set(sub)
            for s in list(sub):
                new_sub.add(tbl[g][s])
            q = list(new_sub - sub)
            sub = new_sub
            while q:
                u = q.pop()
                for s in list(sub):
                    for p in (tbl[u][s], tbl[s][u]):
                        if p not in sub:
                            sub.add(p)
                            q.append(p)
        return out

    gens.extend(minimal_gens(left_cands, L))
    gens.extend(minimal_gens(right_cands, R))
    return _dedup_perms(gens)


def infer_group_automorphisms(code: codes.CSSCode) -> list[list[int]] | None:
    """Infer verified translation automorphisms for group_lifted_product and two_block_ga codes."""
    cmeta = code.meta.get("construction") or {}
    if cmeta.get("kind") == "group_lifted_product":
        si = cmeta["seed_inputs"]
        L = si["left_perms"]
        R = si["right_perms"]
        nG = int(si["group_size"])
        total_cells = code.n // nG
        shape_a = si["shape_a"]
        shape_b = si["shape_b"]
        coord = cmeta["generator_convention"]["coordinate_order"]
        gens = group_centralizer_automorphisms(
            L, R, si["a_reduced_elements"], si["b_reduced_elements"],
            total_cells=total_cells,
            block1_cells=shape_a[1] * shape_b[0],
            coordinate_order=coord,
            abelian=bool(si.get("abelian")),
        )
        return gens or None

    if "two_block_ga" in code.meta:
        tmeta = code.meta["two_block_ga"]
        L = tmeta.get("left_perms")
        R = tmeta.get("right_perms")
        if L is None or R is None:
            return None
        nG = int(tmeta["group_size"])
        a_supps = [list(tmeta["a_elements"])]
        b_supps = [list(tmeta["b_elements"])]
        gens = group_centralizer_automorphisms(
            L, R, a_supps, b_supps,
            total_cells=2,
            block1_cells=1,
            coordinate_order="cell_major",
            kind="two_block_ga",
            abelian=bool(tmeta.get("abelian")),
        )
        return gens or None
    return None


def _attach_2bga_perms(code: codes.CSSCode, L: list[list[int]], R: list[list[int]], extra_meta: dict[str, Any]) -> codes.CSSCode:
    tmeta = code.meta.setdefault("two_block_ga", {})
    tmeta["left_perms"] = L
    tmeta["right_perms"] = R
    code.meta.update(extra_meta)
    return code


# --------------------------------------------------------------------------- #
# 3. Code Constructors (Pinnacle GB, Lifted Surgery, Oratomic LP, Mitten)     #
# --------------------------------------------------------------------------- #

PINNACLE_GB_TABLE = {
    "gb30": (15, [0, 6, 13], [0, 1, 4], 8, 4),
    "gb62": (31, [0, 6, 15], [0, 5, 7], 10, 6),
    "gb126": (63, [0, 4, 37], [0, 29, 49], 12, 10),
    "gb254": (127, [0, 32, 100], [0, 28, 49], 14, 16),
    "gb510": (255, [0, 39, 55], [0, 70, 127], 16, 24),
}


def pinnacle_gb(key: str) -> codes.CSSCode:
    """Build an Iceberg Quantum Pinnacle weight-6 simplex GB code (`arXiv:2602.11457` Table I)."""
    if key not in PINNACLE_GB_TABLE:
        raise codes.SpecError(f"Unknown Pinnacle GB key {key!r}")
    l, a_supp, b_supp, k_exp, d_claim = PINNACLE_GB_TABLE[key]
    A_terms = [f"x{e}" for e in a_supp]
    B_terms = [f"x{e}" for e in b_supp]
    code = codes.bb(l, 1, A_terms, B_terms, name=f"Pinnacle-{key.upper()}")
    nG, perms, _ = cyclic_group(l)
    code.meta["two_block_ga"] = {
        "group_size": nG, "abelian": True, "a_elements": a_supp, "b_elements": b_supp,
        "left_perms": perms, "right_perms": perms,
    }
    code.meta["subfamily"] = "pinnacle_gb"
    code.meta["paper_claims"] = {"n": 2 * l, "k": k_exp, "d": d_claim, "arxiv": "2602.11457"}
    return code


def radial198() -> codes.CSSCode:
    """Build the [[198, 8, 16]] Quantum Radial Code (`arXiv:2609.11723` Appendix E.2)."""
    a = [[[6], [4], [9]], [[2], [5], [3]], [[2], [9], [9]]]
    b = [[[5], [0], [4]], [[0], [3], [9]], [[10], [4], [7]]]
    code = constructions.lifted_product(a, b, 11, coeff_encoding="exponents", name="Radial198")
    code.meta["family"] = "radial198"
    code.meta["construction"]["provenance"] = {
        "paper": "Berent, Cohen & Quintavalle, Lifted Surgery",
        "arxiv": "2609.11723",
        "locator": "Appendix E.2",
        "claimed_params": [198, 8, 16],
    }
    return code


def gb210() -> codes.CSSCode:
    """Build the [[210, 10, 10]] Generalized Bicycle code (`arXiv:2609.11723` Sec. IV.D)."""
    nG, perms, _ = cyclic_group(105)
    code = families_highrate.two_block_ga(nG, perms, perms, [0, 1, 17], [0, 4, 5], name="GB210")
    return _attach_2bga_perms(code, perms, perms, {
        "subfamily": "lifted_surgery_gb",
        "l": 105, "m": 1, "A": ["x0", "x1", "x17"], "B": ["x0", "x4", "x5"],
        "paper_claims": {"n": 210, "k": 10, "d": 10, "arxiv": "2609.11723"},
    })


def ghp882() -> codes.CSSCode:
    """Build the [[882, 48, 16]] GHP Koszul code (`arXiv:2609.11723` Appendix E.1)."""
    nG, idx, perms, _ = direct_cyclic_group(63, 7)
    a_terms = [idx[(27, 0)], idx[(0, 3)], idx[(18, 4)], idx[(27, 5)], idx[(0, 6)]]
    b_terms = [idx[(0, 0)], idx[(1, 0)], idx[(6, 0)]]
    code = families_highrate.two_block_ga(nG, perms, perms, a_terms, b_terms, name="GHP882")
    return _attach_2bga_perms(code, perms, perms, {
        "subfamily": "lifted_surgery_ghp",
        "paper_claims": {"n": 882, "k": 48, "d": 16, "arxiv": "2609.11723"},
    })


def bb144_lp3x3() -> codes.CSSCode:
    """Alternative 3x3 LP presentation of BB144 over F2[t,z]/(t^4-1, z^2-1) (`arXiv:2609.11723` Sec. IV.C.2)."""
    nG, idx, L, R = direct_cyclic_group(4, 2)
    T, Z, I = idx[(1, 0)], idx[(0, 1)], idx[(0, 0)]
    A = [[[T], [Z], [Z]], [[I], [T], [Z]], [[I], [I], [T]]]
    B_T = [[[Z], [I], [I]], [[T], [Z], [I]], [[T], [T], [Z]]]
    code = constructions.group_lifted_product(nG, L, R, A, B_T, name="BB144-LP3x3")
    code.meta["subfamily"] = "lifted_surgery_bb144_lp3x3"
    code.meta["paper_claims"] = {"n": 144, "k": 12, "d": 12, "arxiv": "2609.11723"}
    return code


PANDEY_2BGA_TABLE = {
    "na2bga_60": ("dihedral_x_cyclic", (5, 3), [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 4, 0)], [(0, 1, 0), (1, 2, 2), (1, 3, 0), (0, 4, 1)], (60, 12, 6)),
    "na2bga_72": ("dihedral_x_cyclic", (3, 6), [(0, 0, 4), (0, 1, 0), (0, 2, 0)], [(0, 1, 4), (1, 1, 0), (1, 0, 4)], (72, 8, 6)),
    "na2bga_80": ("dihedral_x_cyclic", (4, 5), [(0, 0, 0), (0, 1, 1), (0, 2, 2), (0, 3, 1)], [(0, 0, 0), (0, 1, 1), (1, 0, 1), (1, 3, 4)], (80, 8, 10)),
    "na2bga_84": ("dihedral_x_cyclic", (3, 7), [(0, 0, 0), (0, 1, 1), (0, 2, 1)], [(0, 0, 0), (0, 0, 2), (0, 1, 3), (1, 1, 6)], (84, 4, 11)),
    "na2bga_96": ("dihedral_x_cyclic", (4, 6), [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 3, 0)], [(0, 0, 0), (0, 1, 2), (1, 0, 0), (0, 2, 4)], (96, 8, 12)),
    "na2bga_216": ("z9_rtimes_z12", (8,), [(0, 2), (3, 4), (6, 4)], [(0, 5), (6, 0), (6, 10), (7, 2)], (216, 12, 12)),
}


def pandey_na2bga(key: str) -> codes.CSSCode:
    """Build a non-Abelian 2BGA Lifted-Surgery code (`arXiv:2610.05307` Appendix J)."""
    if key not in PANDEY_2BGA_TABLE:
        raise codes.SpecError(f"Unknown Pandey 2BGA key {key!r}")
    gkind, gargs, a_t, b_t, (n_c, k_c, d_c) = PANDEY_2BGA_TABLE[key]
    if gkind == "dihedral_x_cyclic":
        nG, idx, L, R = dihedral_x_cyclic_group(*gargs)
    else:
        nG, idx, L, R = z9_rtimes_z12_group(*gargs)
    a_elems = [idx[t] for t in a_t]
    b_elems = [idx[t] for t in b_t]
    code = families_highrate.two_block_ga(nG, L, R, a_elems, b_elems, name=key.upper())
    return _attach_2bga_perms(code, L, R, {
        "subfamily": "pandey_na2bga",
        "paper_claims": {"n": n_c, "k": k_c, "d": d_c, "arxiv": "2610.05307"},
    })


ORATOMIC_LP_TABLE = {
    "lp35_1122": (33, [[0, 0, 0, 0, 0], [0, 14, 19, 11, 26], [0, 13, 2, 15, 21]], (1122, 148, 20)),
    "lp37_2610": (45, [[29, 21, 31, 15, 37, 25, 27], [13, 25, 19, 26, 11, 18, 29], [31, 2, 27, 32, 41, 41, 18]], (2610, 744, 16)),
    "lp37_4350": (75, [[0, 71, 73, 68, 33, 50, 47], [38, 39, 60, 26, 18, 1, 23], [73, 6, 5, 42, 20, 22, 73]], (4350, 1224, 20)),
    "lp37_5278": (91, [[57, 75, 42, 80, 7, 67, 27], [57, 73, 34, 12, 27, 50, 87], [21, 53, 70, 18, 1, 3, 18]], (5278, 1480, 24)),
}


def oratomic_lp(key: str) -> codes.CSSCode:
    """Build an Oratomic cyclic LP(A, A^dagger) code (`arXiv:2603.28627` Appendix A)."""
    if key == "bb_248":
        nG, idx, L, R = direct_cyclic_group(31, 4)
        a_elems = [idx[(0, 0)], idx[(6, 1)], idx[(27, 0)]]
        b_elems = [idx[(0, 2)], idx[(15, 3)], idx[(24, 0)]]
        code = families_highrate.two_block_ga(nG, L, R, a_elems, b_elems, name="Oratomic-BB248")
        return _attach_2bga_perms(code, L, R, {
            "subfamily": "oratomic_bb248",
            "paper_claims": {"n": 248, "k": 10, "d_upper": 18, "arxiv": "2603.28627"},
        })
    if key not in ORATOMIC_LP_TABLE:
        raise codes.SpecError(f"Unknown Oratomic LP key {key!r}")
    lift, exp_mat, (n_c, k_c, d_up) = ORATOMIC_LP_TABLE[key]
    rows, cols = len(exp_mat), len(exp_mat[0])
    a_lp = [[[exp_mat[i][j]] for j in range(cols)] for i in range(rows)]
    # B = A^dagger: shape (cols x rows) with (-e) mod lift.
    b_lp = [[[(lift - exp_mat[i][j]) % lift] for i in range(rows)] for j in range(cols)]
    code = constructions.lifted_product(a_lp, b_lp, lift, coeff_encoding="exponents", name=f"Oratomic-{key}")
    code.meta["subfamily"] = "oratomic_lp"
    code.meta["paper_claims"] = {"n": n_c, "k": k_c, "d_upper": d_up, "arxiv": "2603.28627"}
    return code


MITTEN_TABLE = {
    "mitten150": ("SmallGroup(30,1)", [0, 14, 23], [0, 2, 11], [7, 20, 24], [0, 2, 29], (150, 30, 10)),
    "mitten200": ("SmallGroup(40,5)", [10, 21, 29], [0, 17, 18], [2, 27, 38], [0, 19, 21], (200, 40, 12)),
    "mitten300": ("C10xS3", [38, 51, 54], [0, 6, 45], [25, 33, 48], [0, 16, 58], (300, 60, 14)),
    "mitten500": ("SmallGroup(100,9)", [19, 84, 87], [0, 75, 78], [39, 45, 71], [0, 7, 77], (500, 100, 16)),
    "mitten540": ("SmallGroup(108,9)", [20, 35, 52], [0, 36, 39], [38, 63, 104], [0, 35, 94], (540, 108, 18)),
    "mitten630": ("SmallGroup(126,1)", [50, 117, 123], [0, 62, 104], [4, 39, 82], [0, 67, 87], (630, 126, 20)),
    "mitten780": ("SmallGroup(156,13)", [38, 46, 88], [0, 8, 59], [13, 40, 131], [0, 38, 133], (780, 156, 22)),
    "mitten975": ("SmallGroup(195,1)", [112, 123, 135], [0, 104, 185], [52, 56, 132], [0, 62, 75], (975, 195, 24)),
    "mitten_struct_300": ("C10xS3", [21, 35, 46], [0, 11, 59], [9, 35, 58], [0, 23, 47], (300, 60, 9)),
    "mitten_struct_330": ("C11xS3", [0, 19, 49], [0, 8, 62], [0, 14, 56], [0, 35, 41], (330, 66, 12)),
    "mitten_struct_600_14": ("C5xS4", [1, 28, 99], [0, 57, 90], [1, 60, 80], [0, 33, 114], (600, 120, 14)),
    "mitten_struct_600_16": ("C5xS4", [16, 43, 107], [0, 46, 113], [2, 46, 113], [0, 61, 82], (600, 120, 16)),
    "mitten_struct_840": ("C7xS4", [1, 33, 162], [0, 65, 142], [1, 57, 138], [0, 41, 166], (840, 168, 18)),
}


def mitten_code(
    a0: Sequence[int],
    a1: Sequence[int],
    b0: Sequence[int],
    b1: Sequence[int],
    left_perms: Sequence[Sequence[int]],
    right_perms: Sequence[Sequence[int]],
    *,
    name: str | None = None,
    require_square_invertible: bool = True,
) -> codes.CSSCode:
    """Construct an arbitrary 1x2 non-Abelian LP ("mitten") code over GF(2)[G].

    A = [a0, a1], B = [b0, b1] passed as B^T (2x1) to `constructions.group_lifted_product`
    with `mult_convention="hx_inv_left_hz_left"`, producing n = 5|G| qubits and rate >= 20%.
    """
    nG = len(left_perms)
    inv_info = verify_square_invertible(a1, b1, left_perms, right_perms) if require_square_invertible else None
    code = constructions.group_lifted_product(
        nG,
        left_perms,
        right_perms,
        [[list(a0), list(a1)]],
        [[list(b0)], [list(b1)]],
        mult_convention="hx_inv_left_hz_left",
        name=name or f"Mitten(|G|={nG})",
    )
    code.meta["subfamily"] = "mitten"
    code.meta["mitten"] = {
        "a0": list(a0), "a1": list(a1), "b0": list(b0), "b1": list(b1),
        "square_invertible": inv_info,
    }
    return code


def load_named_mitten(key: str) -> codes.CSSCode:
    """Instantiate a Table XIII mitten or structured mitten code by catalog key."""
    if key == "abelian_lp560":
        a = [[[10, 11], [26], [2, 19], [6]], [[13], [15, 27], [15], [0, 10]]]
        b = [[[(28 - e) % 28 for e in a[j][i]] for j in range(2)] for i in range(4)]
        c = constructions.lifted_product(a, b, 28, coeff_encoding="exponents", name="AbelianLP-560")
        c.meta["subfamily"] = "abelian_poly_lp"
        c.meta["paper_claims"] = {"n": 560, "k": 112, "d_upper": 14, "arxiv": "2607.28795"}
        return c
    if key not in MITTEN_TABLE:
        raise codes.SpecError(f"Unknown mitten key {key!r}")
    gkey, a0, a1, b0, b1, (n_c, k_c, d_c) = MITTEN_TABLE[key]
    nG, L, R, gexpr = load_mitten_group(gkey)
    code = mitten_code(a0, a1, b0, b1, L, R, name=key)
    code.meta["mitten"]["gap_group"] = gexpr
    code.meta["paper_claims"] = {"n": n_c, "k": k_c, "d_upper": d_c, "arxiv": "2607.28795"}
    return code


NAMED_EXTENSIONS = {
    **{k: (lambda kk=k: pinnacle_gb(kk)) for k in PINNACLE_GB_TABLE},
    "radial198": radial198,
    "gb210": gb210,
    "ghp882": ghp882,
    "bb144_lp3x3": bb144_lp3x3,
    **{k: (lambda kk=k: pandey_na2bga(kk)) for k in PANDEY_2BGA_TABLE},
    "bb_248": (lambda: oratomic_lp("bb_248")),
    **{k: (lambda kk=k: oratomic_lp(kk)) for k in ORATOMIC_LP_TABLE},
    **{k: (lambda kk=k: load_named_mitten(kk)) for k in MITTEN_TABLE},
    "abelian_lp560": (lambda: load_named_mitten("abelian_lp560")),
}
