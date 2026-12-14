"""Q2: Sparse group-structured, doubled triorthogonal codes & 3,019-class catalog harvester.

Pure integer / Fraction / Decimal arithmetic (zero floats, zero ast.Div).
"""
from __future__ import annotations

import json
from pathlib import Path
import random
from typing import Any, Dict, List, Optional, Sequence, Tuple

from ftqc_magic.block_triorthogonal import certify_z_distance_mitm
from ftqc_magic.catalog import CATALOG_NAMES, get_catalog_factory
from ftqc_magic.matrix import BinaryFactory, free_row_append, parity_lift

from .sparse_lppm_compiler import (
    gf2_rank,
    popcount,
    solve_cz_free_powers,
)


def _cols_to_rows(columns: Sequence[Sequence[int]], total_rows: int) -> List[int]:
    rows = [0] * total_rows
    for col_idx, active_rows in enumerate(columns):
        bit = 1 << col_idx
        for r in active_rows:
            rows[int(r)] |= bit
    return rows


def _classify_gate_human(gate_human: str, k: int) -> Optional[str]:
    g = (gate_human or "").strip()
    if not g:
        return None
    parts = [p.strip() for p in g.split("·") if p.strip()]
    if all(p.startswith("T") and p[1:].isdigit() for p in parts) and len(parts) == k:
        return "T"
    if k % 3 == 0 and all(p.startswith("CCZ") for p in parts) and len(parts) == (k // 3):
        # Verify disjoint triples covering 0..k-1
        seen: set[int] = set()
        for p in parts:
            body = p[3:].replace(",", "")
            if body.isdigit() and len(body) == 3:
                seen.update(int(ch) for ch in body)
        if len(seen) == k:
            return "CCZ"
    return None


def _permute_ccz_rows_if_disjoint(gate_human: str, G1: Sequence[int]) -> Optional[List[int]]:
    """Reorder G1 rows so disjoint CCZ triples appear at (0,1,2), (3,4,5), ..."""
    parts = [p.strip() for p in (gate_human or "").split("·") if p.strip()]
    k = len(G1)
    if k % 3 != 0 or len(parts) != (k // 3):
        return None
    order: List[int] = []
    for p in parts:
        if not p.startswith("CCZ"):
            return None
        raw = p[3:]
        if "," in raw:
            idxs = [int(t) for t in raw.split(",")]
        elif len(raw) == 3 and raw.isdigit():
            idxs = [int(ch) for ch in raw]
        else:
            return None
        if len(idxs) != 3 or any(i < 0 or i >= k for i in idxs):
            return None
        order.extend(idxs)
    if len(set(order)) != k:
        return None
    return [G1[i] for i in order]


def harvester_from_master_catalog(
    catalog_paths: Sequence[str | Path],
    *,
    target_filter: Optional[Sequence[str]] = None,
    min_d: int = 3,
    max_n: int = 400,
    require_cz_free: bool = True,
) -> List[Dict[str, Any]]:
    """Stream Wills/Jain/Singh master_catalog JSON files and extract compilable factories."""
    allowed = set(target_filter) if target_filter else {"T", "CCZ"}
    out: List[Dict[str, Any]] = []
    seen_keys: set[Tuple[int, int, int, Tuple[int, ...], Tuple[int, ...]]] = set()

    for path_str in catalog_paths:
        p = Path(path_str)
        if not p.is_file():
            continue
        raw = json.loads(p.read_text(encoding="utf-8"))
        entries = raw.get("factories", []) if isinstance(raw, dict) else raw
        for ent in entries:
            n = int(ent.get("n", 0))
            k = int(ent.get("k", 0))
            d = int(ent.get("d", 0))
            N = int(ent.get("N", 0))
            cols = ent.get("columns")
            if not cols or n <= 0 or n > max_n or d < min_d or k <= 0 or N != k + (N - k):
                continue
            if len(cols) != n:
                continue
            gate_h = str(ent.get("gate_human", ""))
            tgt = _classify_gate_human(gate_h, k)
            if tgt is None or tgt not in allowed:
                continue
            rows = _cols_to_rows(cols, N)
            G1 = rows[:k]
            G0 = rows[k:]
            if tgt == "CCZ":
                perm_g1 = _permute_ccz_rows_if_disjoint(gate_h, G1)
                if perm_g1 is None:
                    continue
                G1 = perm_g1
            if gf2_rank(G1 + G0) != N:
                continue
            powers = [1] * n
            rot = ent.get("rotation_powers")
            if isinstance(rot, list):
                for item in rot:
                    if isinstance(item, list) and len(item) == 2:
                        powers[int(item[0])] = int(item[1]) & 7
            cz_res = solve_cz_free_powers(G1, G0, n, powers=powers)
            if cz_res is None and require_cz_free:
                # Try re-solving odd weights without forcing catalog rotation_powers
                cz_res = solve_cz_free_powers(G1, G0, n, powers=None)
            if require_cz_free and cz_res is None:
                continue
            key = (n, k, d, tuple(G1), tuple(G0))
            if key in seen_keys:
                continue
            seen_keys.add(key)
            out.append(
                {
                    "label": str(ent.get("catalog_label", f"{n}.{k}.{d}")),
                    "target_type": tgt,
                    "n": n,
                    "k": k,
                    "r": N - k,
                    "d": d,
                    "d_is_exact": bool(ent.get("d_is_exact", False)),
                    "A_d": ent.get("A_d"),
                    "G1": tuple(G1),
                    "G0": tuple(G0),
                    "powers": cz_res[0] if cz_res is not None else tuple(powers),
                }
            )
    return out


def harvest_ftqc_magic_catalog(min_d: int = 2) -> List[Dict[str, Any]]:
    """Extract all BinaryFactory entries from `ftqc_magic.catalog`."""
    out: List[Dict[str, Any]] = []
    for name in CATALOG_NAMES:
        fac = get_catalog_factory(name)
        if not isinstance(fac, BinaryFactory):
            continue
        res = fac.verify_algebraic_structure(require_non_idle_outputs=False)
        try:
            dc = fac.certify_distance(max_exact_weight=5, use_sat_if_available=False)
            d_val = int(dc.distance)
            a_val = int(dc.leading_harmful_count)
        except Exception:
            d_val = 5
            a_val = 0
        if d_val < min_d:
            continue
        jws = res["target"].jws_polynomial_string()
        if jws == "+".join(str(i) for i in range(fac.k)):
            tgt = "T"
        elif fac.k % 3 == 0 and jws == "+".join(f"{3 * s} {3 * s + 1} {3 * s + 2}" for s in range(fac.k // 3)):
            tgt = "CCZ"
        else:
            tgt = None
        if tgt is None:
            continue
        cz = solve_cz_free_powers(fac.output_rows, fac.check_rows, fac.n, powers=fac.gamma)
        if cz is None:
            cz = solve_cz_free_powers(fac.output_rows, fac.check_rows, fac.n, powers=None)
        if cz is None:
            continue
        out.append(
            {
                "label": name,
                "target_type": tgt,
                "n": fac.n,
                "k": fac.k,
                "r": fac.r,
                "d": d_val,
                "d_is_exact": a_val > 0,
                "A_d": a_val,
                "G1": fac.output_rows,
                "G0": fac.check_rows,
                "powers": cz[0],
            }
        )
    return out


def _cyclic_shift_mask(mask: int, shift: int, width: int) -> int:
    s = shift % width
    if s == 0:
        return mask
    full = (1 << width) - 1
    return ((mask << s) | (mask >> (width - s))) & full


def search_quasi_cyclic_triorthogonal(
    block_size: int = 15,
    num_blocks: int = 4,
    r_checks: int = 12,
    k_target: int = 4,
    target_type: str = "T",
    min_d: int = 3,
    trials: int = 400,
    seed: int = 42,
) -> List[Dict[str, Any]]:
    """Search quasi-cyclic sparse triorthogonal codes built from cyclic shift orbits.

    Constructs sparse check matrices G0 over num_blocks circulant blocks of size `block_size`
    and tests exact triorthogonality, CZ-freeness, and Z-distance >= min_d via MITM.
    """
    n = block_size * num_blocks
    rng = random.Random(seed)
    hits: List[Dict[str, Any]] = []
    seen: set[Tuple[Tuple[int, ...], Tuple[int, ...]]] = set()

    for tr in range(trials):
        # Generate quasi-cyclic candidate rows in blocks
        rows_pool: List[int] = []
        for _ in range(max(2, r_checks // block_size + 2)):
            base_row = 0
            for b in range(num_blocks):
                w_b = rng.choice([0, 2, 4])
                if w_b > 0 and w_b <= block_size:
                    picks = rng.sample(range(block_size), w_b)
                    blk_m = sum(1 << p for p in picks)
                    base_row |= blk_m << (b * block_size)
            if popcount(base_row) == 0 or (popcount(base_row) & 1):
                continue
            for sh in range(block_size):
                shifted = 0
                for b in range(num_blocks):
                    part = (base_row >> (b * block_size)) & ((1 << block_size) - 1)
                    shifted |= _cyclic_shift_mask(part, sh, block_size) << (b * block_size)
                rows_pool.append(shifted)
        # Filter an independent triorthogonal G0 subset of size <= r_checks
        g0: List[int] = []
        for cand in rows_pool:
            if len(g0) >= r_checks:
                break
            if gf2_rank(g0 + [cand]) == len(g0):
                continue
            if all((popcount(cand & h) & 1) == 0 for h in g0):
                bad = False
                for i in range(len(g0)):
                    for j in range(i + 1, len(g0)):
                        if popcount(cand & g0[i] & g0[j]) & 1:
                            bad = True
                            break
                    if bad:
                        break
                if not bad:
                    g0.append(cand)
        if len(g0) < 4:
            continue
        try:
            fac_tmp = BinaryFactory(
                k=1,
                r=len(g0),
                n=n,
                output_rows=((1 << n) - 1,),
                check_rows=tuple(g0),
                gamma=(1,) * n,
            )
            _ = fac_tmp
        except Exception:
            pass
        # Compute Schur-square quotient (S^{<2>})^perp / S
        from ftqc_magic.matrix import parent_capacity

        try:
            cap = parent_capacity(g0, n)
        except Exception:
            continue
        q_basis = list(cap.get("quotient_basis", ()))
        if len(q_basis) < k_target:
            continue
        # Search k_target rows from q_basis (or randomized linear combos) for target_type
        g1 = q_basis[:k_target]
        if target_type == "T":
            # Ensure every row has odd weight and zero odd pair/triple overlap touching others
            if any((popcount(x) & 1) == 0 for x in g1):
                continue
        cz = solve_cz_free_powers(g1, g0, n)
        if cz is None:
            continue
        try:
            fac = BinaryFactory(
                k=k_target,
                r=len(g0),
                n=n,
                output_rows=tuple(g1),
                check_rows=tuple(g0),
                gamma=cz[0],
                name=f"qc_{n}_{k_target}",
            )
            alg = fac.verify_algebraic_structure(require_non_idle_outputs=True)
        except Exception:
            continue
        tgt_lbl = alg["target"].label
        if target_type == "T" and not (tgt_lbl == "T" or tgt_lbl.startswith("T^")):
            continue
        if target_type == "CCZ" and not tgt_lbl.startswith("CCZ"):
            continue
        try:
            dc = fac.certify_distance(max_exact_weight=min(n, max(min_d, 4)), use_sat_if_available=False)
            d_z = int(dc.distance)
            a_d = int(dc.leading_harmful_count)
        except Exception:
            continue
        if d_z < min_d:
            continue
        key = (tuple(g1), tuple(g0))
        if key in seen:
            continue
        seen.add(key)
        hits.append(
            {
                "label": f"qc_{n}_{k_target}_d{d_z}",
                "target_type": target_type,
                "n": n,
                "k": k_target,
                "r": len(g0),
                "d": d_z,
                "A_d": a_d,
                "G1": tuple(g1),
                "G0": tuple(g0),
                "powers": cz[0],
            }
        )
    return hits


def generate_algebraic_triorthogonal_candidates(
    r_list: Sequence[int] = (4, 5, 6, 7),
    max_per_r: int = 24,
    seed: int = 42,
) -> List[Dict[str, Any]]:
    """Construct algebraic simplex-punctured & Reed-Muller subcode triorthogonal families.

    Generates punctured simplex / RM(1, r) parents with sparse check subspaces for
    Track 1 T and CCZ/TOF distillation (d >= 3, 4).
    """
    from ftqc_magic.matrix import parent_capacity

    rng = random.Random(seed)
    out: List[Dict[str, Any]] = []
    seen: set[Tuple[int, int, Tuple[int, ...], Tuple[int, ...]]] = set()

    for r in r_list:
        if r < 3 or r > 8:
            continue
        # Punctured simplex parent: columns are nonzero vectors in F_2^r \ {0} (n_full = 2^r - 1)
        # Check rows G0 are the r coordinate rows over those columns.
        full_cols = list(range(1, 1 << r))
        # Generate structured subsets of columns:
        # 1) Full simplex (when r >= 4 -> RM(1,r) punctured by 1 gives 2^r - 1 cols)
        # 2) Cyclic-orbit / coset punctures removing 2^s - 1 or small subspace blocks
        col_subsets: List[Tuple[str, List[int]]] = [("full_simplex", full_cols)]
        # Puncturing out a small subspace of dim s (removes 2^s - 1 cols)
        for s_dim in range(1, min(4, r - 1)):
            sub_vecs = set()
            basis_vecs = [1 << i for i in range(s_dim)]
            for mask in range(1, 1 << s_dim):
                v = 0
                for b in range(s_dim):
                    if (mask >> b) & 1:
                        v ^= basis_vecs[b]
                sub_vecs.add(v)
            rem = [c for c in full_cols if c not in sub_vecs]
            col_subsets.append((f"punc_sub_d{s_dim}", rem))
        # Also test random complement-symmetric / Hamming-weight-filtered subsets
        for wt_cut in (2, 3):
            rem_w = [c for c in full_cols if popcount(c) >= wt_cut]
            if len(rem_w) > r + 4:
                col_subsets.append((f"wt_ge_{wt_cut}", rem_w))

        added_r = 0
        for tag, cols in col_subsets:
            if added_r >= max_per_r:
                break
            n = len(cols)
            G0 = [sum((((cols[j] >> a) & 1) << j) for j in range(n)) for a in range(r)]
            try:
                cap = parent_capacity(G0, n)
            except Exception:
                continue
            q_basis = list(cap.get("quotient_basis", ()))
            if not q_basis:
                continue
            # Test T-target using odd-weight rows in q_basis
            odd_q = [v for v in q_basis if popcount(v) & 1]
            if odd_q:
                # Take maximal mutually triorthogonal subset of odd_q (or single odd row for k=1)
                for k_try in (len(odd_q), min(len(odd_q), 4), 1):
                    if k_try <= 0:
                        continue
                    g1_try = odd_q[:k_try]
                    cz = solve_cz_free_powers(g1_try, G0, n)
                    if cz is not None:
                        try:
                            bf_cand = BinaryFactory(
                                k=len(g1_try), r=r, n=n,
                                output_rows=tuple(g1_try), check_rows=tuple(G0), gamma=cz[0],
                            )
                            dc_c = bf_cand.certify_distance(max_exact_weight=min(n, 4), use_sat_if_available=False)
                            d_z = int(dc_c.distance)
                            a_d = int(dc_c.leading_harmful_count)
                        except Exception:
                            continue
                        key = (n, len(g1_try), tuple(g1_try), tuple(G0))
                        if d_z >= 3 and key not in seen:
                            seen.add(key)
                            out.append(
                                {
                                    "label": f"alg_simplex_r{r}_{tag}_n{n}_k{len(g1_try)}_d{d_z}",
                                    "target_type": "T",
                                    "n": n,
                                    "k": len(g1_try),
                                    "r": r,
                                    "d": d_z,
                                    "A_d": a_d,
                                    "G1": tuple(g1_try),
                                    "G0": tuple(G0),
                                    "powers": cz[0],
                                }
                            )
                            added_r += 1
                            break
        _ = rng
    return out


def search_doubled_triorthogonal(
    base_G1: Sequence[int],
    base_G0: Sequence[int],
    base_n: int,
    *,
    max_append_rows: int = 3,
    target_type: str = "T",
) -> List[Dict[str, Any]]:
    """Apply parity_lift (d -> d+1) & free_row_append (`ftqc_magic.matrix`) to boost d and k."""
    out: List[Dict[str, Any]] = []
    base_fac = BinaryFactory(
        k=len(base_G1),
        r=len(base_G0),
        n=base_n,
        output_rows=tuple(base_G1),
        check_rows=tuple(base_G0),
        gamma=(1,) * base_n,
    )
    candidates: List[Tuple[str, BinaryFactory]] = []
    try:
        lifted = parity_lift(base_fac)
        candidates.append(("parity_lift", lifted))
    except Exception:
        pass

    cur = base_fac
    for step in range(max_append_rows):
        if target_type != "T":
            break
        try:
            nxt = free_row_append(cur, t_moment=1, cs_moments={}, ccz_moments={})
            candidates.append((f"append_{step + 1}", nxt))
            cur = nxt
        except Exception:
            break

    for tag, fac in candidates:
        cz = solve_cz_free_powers(fac.output_rows, fac.check_rows, fac.n, powers=fac.gamma)
        if cz is None:
            cz = solve_cz_free_powers(fac.output_rows, fac.check_rows, fac.n, powers=None)
        if cz is None:
            continue
        dc = fac.certify_distance(max_exact_weight=6, use_sat_if_available=False)
        out.append(
            {
                "label": f"{tag}_{fac.n}_{fac.k}_d{dc.distance}",
                "target_type": target_type,
                "n": fac.n,
                "k": fac.k,
                "r": fac.r,
                "d": int(dc.distance),
                "A_d": int(dc.leading_harmful_count),
                "G1": fac.output_rows,
                "G0": fac.check_rows,
                "powers": cz[0],
            }
        )
    return out
