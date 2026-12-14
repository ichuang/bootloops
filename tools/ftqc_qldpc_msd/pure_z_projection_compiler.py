"""Zero-float Pure Z-Projection Direct-Readout L-PPM Compiler (S5).

Compiles arbitrary CZ-free CSS / triorthogonal `(G1, G0)` factories (including
`RM(2,9)` r=46, `RM(2,8)` r=37 with non-uniform w_j in {1,3,5,7}, and cyclic
codes) using pure-Z PPMs for H = ker([G1|I ; G0|0]), right inverse R (H R = I),
same-cycle `post_clif` X/S^w fixups (`t_free == last_ppm`), lazy RAW_T entry,
and 3-flat coset-partition basis selection.

Pure Python stdlib; zero IEEE-754 float literals or `ast.Div` (`/`).
"""
from __future__ import annotations

from itertools import combinations, product
import random
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

from ftqc_lppm_factories.compiler import _compress_css_schedule_retiming, _schedule_volume
from ftqc_qldpc_msd.rm2_exterior_packer import TargetSpec, make_ideal_state_json
from ftqc_qldpc_msd.sparse_lppm_compiler import (
    gf2_invert_submatrix,
    gf2_nullspace,
    gf2_rank,
    gf2_rref_rows,
    popcount,
    solve_cz_free_powers,
    xor_expr,
)
from ftqc_qldpc_msd.sym_cert_builder import build_rm2_symmetry_cert, rm2_canonical_rows


def _is_rm2_check_code(g0: Sequence[int], n: int) -> Optional[int]:
    """Return `m` if span(g0) == RM(2, m) in standard 0..2^m-1 coords, else None."""
    if n < 8 or (n & (n - 1)) != 0:
        return None
    m = n.bit_length() - 1
    if not 3 <= m <= 11:
        return None
    canon = rm2_canonical_rows(m)
    b0 = gf2_rref_rows(g0)
    if len(b0) == len(canon) and gf2_rank(b0 + canon) == len(canon):
        return m
    return None


def _enumerate_rm2_3flats_by_syndrome(
    g1: Sequence[int], m: int
) -> Tuple[List[Tuple[int, int]], Dict[int, List[Tuple[int, int]]]]:
    """Enumerate all 3-spaces U <= F_2^m through 0 grouped by G1 syndrome.

    Returns `(harmless_coset_blocks, by_syndrome)` where each entry is `(base_vec, syndrome)`
    and for each 3-space U we store `(U_pts_tuple, base_vec)`.
    """
    n = 1 << m
    k = len(g1)
    cols = [sum(((row >> x) & 1) << i for i, row in enumerate(g1)) for x in range(n)]
    harmless: List[Tuple[int, int]] = []
    by_syn: Dict[int, List[Tuple[int, Tuple[int, ...]]]] = {}
    for pivots in combinations(range(m), 3):
        choices = [
            [v for v in range(1 << p, n, 2 << p) if all(q == p or not (v & (1 << q)) for q in pivots)]
            for p in pivots
        ]
        for u, v, w in product(*choices):
            pts = (0, u, v, u ^ v, w, u ^ w, v ^ w, u ^ v ^ w)
            syn = (
                cols[0] ^ cols[u] ^ cols[v] ^ cols[u ^ v]
                ^ cols[w] ^ cols[u ^ w] ^ cols[v ^ w] ^ cols[u ^ v ^ w]
            )
            vec0 = 0
            for pt in pts:
                vec0 |= 1 << pt
            if syn == 0:
                harmless.append((vec0, pivots[0] | (pivots[1] << 4) | (pivots[2] << 8)))
            else:
                lst = by_syn.get(syn)
                if lst is None:
                    by_syn[syn] = [(vec0, pts)]
                elif len(lst) < 4:
                    lst.append((vec0, pts))
    return harmless, by_syn


def _all_coset_translates(vec0: int, m: int, limit: int = 64) -> List[int]:
    """Generate all disjoint translates of 3-space indicator `vec0` under F_2^m XOR shifts."""
    n = 1 << m
    # Compute orthogonal/complement shifts via greedy disjointness: 2^(m-3) translates exist
    translates = [vec0]
    used = vec0
    # Find points not yet covered; for a 3-space U through 0, shifting by any x not in U gives a disjoint coset!
    pts0 = [j for j in range(n) if (vec0 >> j) & 1]
    for c in range(1, n):
        if (used >> c) & 1:
            continue
        t_vec = 0
        for p in pts0:
            t_vec |= 1 << (p ^ c)
        translates.append(t_vec)
        used |= t_vec
        if len(translates) >= limit:
            break
    return translates


def _build_rm_pure_z_basis(
    g1: Sequence[int],
    g0: Sequence[int],
    m: int,
    rng: random.Random,
    *,
    precomputed_flats: Optional[Tuple[List[Tuple[int, int]], Dict[int, List[Tuple[int, Tuple[int, ...]]]]]] = None,
) -> Tuple[List[int], List[List[int]]]:
    """Construct sparse pure-Z basis H of ker([G1|I ; G0|0]) and preferred disjoint coset groups.

    Returns `(h_rows, coset_groups)` over `n + k` bits, where `len(h_rows) == n - r`.
    """
    n = 1 << m
    k = len(g1)
    r = len(gf2_rref_rows(g0))
    n_tot = n + k
    c_perp_dim = n - r - k

    if precomputed_flats is None:
        harmless, by_syn = _enumerate_rm2_3flats_by_syndrome(g1, m)
    else:
        harmless_orig, by_syn = precomputed_flats
        harmless = list(harmless_orig)
    rng.shuffle(harmless)

    # 1. Greedily add full coset blocks (disjoint weight-8 checks!) to build C^perp up to rank(H_8 cap C^perp)
    pivs: Dict[int, int] = {}
    c_perp_rows: List[int] = []
    coset_groups: List[List[int]] = []

    def try_add_cperp(vec: int) -> bool:
        cur = vec
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                cur ^= pivs[lsb]
            else:
                pivs[lsb] = cur
                c_perp_rows.append(vec)
                return True
        return False

    for vec0, _ in harmless:
        if len(c_perp_rows) >= c_perp_dim:
            break
        block = _all_coset_translates(vec0, m, limit=(n >> 3))
        added_block: List[int] = []
        for tv in block:
            if try_add_cperp(tv):
                added_block.append(tv)
                if len(c_perp_rows) >= c_perp_dim:
                    break
        if added_block:
            coset_groups.append(added_block)

    # 2. If rank(H_8 cap C^perp) < c_perp_dim, complete with weight-12/14/16 pairs U1 ^ U2 of matching syndrome!
    if len(c_perp_rows) < c_perp_dim:
        syn_keys = [sk for sk, lst in by_syn.items() if len(lst) >= 2]
        rng.shuffle(syn_keys)
        pair_cands: List[Tuple[int, int]] = []
        for sk in syn_keys:
            lst = by_syn[sk]
            n_l = min(len(lst), 20)
            for idx_a in range(n_l):
                va, _ = lst[idx_a]
                for idx_b in range(idx_a + 1, min(idx_a + 8, n_l)):
                    vb, _ = lst[idx_b]
                    dv = va ^ vb
                    wt = popcount(dv)
                    if 8 <= wt <= 16:
                        pair_cands.append((wt, dv))
            if len(pair_cands) >= 2000:
                break
        pair_cands.sort(key=lambda x: x[0])
        for _, dv0 in pair_cands[:400]:
            if len(c_perp_rows) >= c_perp_dim:
                break
            # Try disjoint translates of dv0 as well!
            pts_dv = [j for j in range(n) if (dv0 >> j) & 1]
            blk_pair: List[int] = []
            used_p = 0
            for c in range(n):
                if (used_p >> c) & 1:
                    continue
                tv = 0
                for p in pts_dv:
                    tv |= 1 << (p ^ c)
                if (tv & used_p) == 0 and try_add_cperp(tv):
                    blk_pair.append(tv)
                    used_p |= tv
                    if len(c_perp_rows) >= c_perp_dim:
                        break
            if blk_pair:
                coset_groups.append(blk_pair)

    # 3. Fallback RREF completion if any rank still missing (with greedy pairwise weight reduction)
    if len(c_perp_rows) < c_perp_dim:
        full_cperp = gf2_nullspace(list(g0) + list(g1), n)
        for v in sorted(full_cperp, key=popcount):
            if try_add_cperp(v):
                coset_groups.append([v])
                if len(c_perp_rows) >= c_perp_dim:
                    break

    # 4. Readout rows: for each output i, prefer a weight-8 3-flat with syn == (1 << i), else min-wt nullspace row
    g_ext = [g1[i] | (1 << (n + i)) for i in range(k)] + list(g0)
    readout_rows: List[int] = []
    # Fallback nullspace for readout masks
    h_full_ns = gf2_nullspace(g_ext, n_tot)
    readout_fallback: Dict[int, int] = {}
    for row in sorted(h_full_ns, key=popcount):
        hi = row >> n
        if popcount(hi) == 1:
            oi = hi.bit_length() - 1
            if oi not in readout_fallback:
                readout_fallback[oi] = row

    for i in range(k):
        bit_i = 1 << i
        cands_i = by_syn.get(bit_i, [])
        if cands_i:
            vec0, _ = cands_i[rng.randrange(len(cands_i))]
            # Pick a random translate of vec0 (all 2^(m-3) translates are weight-8 readouts for i!)
            translates = _all_coset_translates(vec0, m, limit=(n >> 3))
            chosen = translates[rng.randrange(len(translates))] | (1 << (n + i))
            readout_rows.append(chosen)
        elif i in readout_fallback:
            readout_rows.append(readout_fallback[i])
        else:
            # Solve directly for a single readout mask with bit (n+i) == 1
            # Every row of h_full_ns orthogonal to C_0 and matching e_i exists since [G1; G0] has full rank
            piv_h: Dict[int, int] = {}
            for row in h_full_ns:
                cur = row
                while cur:
                    msb = cur.bit_length() - 1
                    if msb in piv_h:
                        cur ^= piv_h[msb]
                    else:
                        piv_h[msb] = cur
                        break
            target_row = piv_h.get(n + i)
            if target_row is None:
                raise ValueError(f"Could not find readout mask for output {i}")
            # Reduce target_row modulo c_perp_rows to lower input weight
            for cp in c_perp_rows:
                if popcount(target_row ^ cp) < popcount(target_row):
                    target_row ^= cp
            readout_rows.append(target_row)

    h_rows = c_perp_rows + readout_rows
    if len(h_rows) != n - r or gf2_rank(h_rows) != n - r:
        raise ValueError("Pure-Z basis H failed rank check")
    return h_rows, coset_groups + [[r_row] for r_row in readout_rows]


def _reduce_hz_rows(rows: List[int], rng: random.Random, passes: int = 4) -> List[int]:
    """Lightweight pairwise XOR weight reduction preserving span."""
    out = list(rows)
    m = len(out)
    for _ in range(passes):
        order = list(range(m))
        rng.shuffle(order)
        improved = False
        for i in order:
            wi = popcount(out[i])
            if wi <= 8:
                continue
            for j in range(m):
                if i == j:
                    continue
                cand = out[i] ^ out[j]
                wc = popcount(cand)
                if wc < wi:
                    out[i] = cand
                    wi = wc
                    improved = True
        if not improved:
            break
    return out


def _pack_pure_z_cycles(
    h_rows: Sequence[int],
    coset_groups: Sequence[Sequence[int]],
    n: int,
    k: int,
    rng: random.Random,
    *,
    separate_readout_tail: bool = True,
) -> List[List[int]]:
    """Pack pure-Z PPM rows into disjoint parallel cycles, favoring coset blocks & late readouts."""
    row_to_idx = {r: i for i, r in enumerate(h_rows)}
    c_perp_cnt = len(h_rows) - k
    pure_cycles: List[List[int]] = []
    # First pack pure checks from coset blocks when disjoint, then greedy fill remaining pure checks
    placed = [False] * len(h_rows)
    for grp in coset_groups:
        idxs = [row_to_idx[r] for r in grp if r in row_to_idx and row_to_idx[r] < c_perp_cnt and not placed[row_to_idx[r]]]
        if len(idxs) < 2:
            continue
        # Try to merge into an existing cycle or open a new cycle
        rem = []
        cur_cyc: List[int] = []
        used = 0
        for idx in idxs:
            mask = h_rows[idx]
            if (used & mask) == 0:
                cur_cyc.append(idx)
                used |= mask
                placed[idx] = True
            else:
                rem.append(idx)
        if cur_cyc:
            pure_cycles.append(cur_cyc)

    rem_pure = [i for i in range(c_perp_cnt) if not placed[i]]
    rem_pure.sort(key=lambda i: (popcount(h_rows[i]), rng.random()))
    cyc_used = [sum(h_rows[i] for i in cyc) for cyc in pure_cycles]
    for idx in rem_pure:
        mask = h_rows[idx]
        best_c = None
        for ci, u in enumerate(cyc_used):
            if (u & mask) == 0:
                best_c = ci
                break
        if best_c is not None:
            pure_cycles[best_c].append(idx)
            cyc_used[best_c] |= mask
        else:
            pure_cycles.append([idx])
            cyc_used.append(mask)

    # Sort pure cycles by decreasing size/density in the middle so inputs enter staggered and leave fast
    pure_cycles.sort(key=lambda cyc: (-len(cyc), sum(popcount(h_rows[i]) for i in cyc)))

    # Readout PPMs (indices c_perp_cnt .. len(h_rows)-1): pack greedily at end (or into pure cycles if non-overlapping)
    readout_idxs = list(range(c_perp_cnt, len(h_rows)))
    readout_idxs.sort(key=lambda i: (popcount(h_rows[i]), rng.random()))
    readout_cycles: List[List[int]] = []
    r_used: List[int] = []
    for idx in readout_idxs:
        mask = h_rows[idx]
        placed_r = False
        if not separate_readout_tail:
            # Allow readout in later pure cycles if disjoint
            for ci in range(len(pure_cycles) - 1, max(-1, len(pure_cycles) - 3), -1):
                if (cyc_used[ci] & mask) == 0:
                    pure_cycles[ci].append(idx)
                    cyc_used[ci] |= mask
                    placed_r = True
                    break
        if not placed_r:
            for ri, u in enumerate(r_used):
                if (u & mask) == 0:
                    readout_cycles[ri].append(idx)
                    r_used[ri] |= mask
                    placed_r = True
                    break
            if not placed_r:
                readout_cycles.append([idx])
                r_used.append(mask)
    return pure_cycles + readout_cycles


def _solve_right_inverse_for_pack(
    h_rows: Sequence[int],
    pack: Sequence[Sequence[int]],
    n: int,
    k: int,
) -> Optional[List[int]]:
    """Solve `H R = I` preferring output columns and latest-retiring input columns so `t_free == last_ppm`."""
    m = len(h_rows)
    n_tot = n + k
    last_ppm = [0] * n_tot
    for tc, cyc in enumerate(pack, 1):
        for r_idx in cyc:
            cur = h_rows[r_idx]
            while cur:
                lsb = (cur & -cur).bit_length() - 1
                if tc > last_ppm[lsb]:
                    last_ppm[lsb] = tc
                cur ^= 1 << lsb

    # Order columns: outputs (n..n+k-1) first, then inputs sorted by descending last_ppm!
    col_prio = list(range(n, n_tot)) + sorted(range(n), key=lambda q: (-last_ppm[q], q))
    # Find m linearly independent columns of H in col_prio order
    col_masks = [0] * n_tot
    for r_idx, row in enumerate(h_rows):
        cur = row
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            col_masks[lsb] |= 1 << r_idx
            cur ^= 1 << lsb

    pivs: Dict[int, int] = {}
    chosen_cols: List[int] = []
    for c in col_prio:
        v = col_masks[c]
        cur = v
        while cur:
            lsb = (cur & -cur).bit_length() - 1
            if lsb in pivs:
                cur ^= pivs[lsb]
            else:
                pivs[lsb] = cur
                chosen_cols.append(c)
                break
        if len(chosen_cols) == m:
            break
    if len(chosen_cols) != m:
        return None
    sub_inv = gf2_invert_submatrix(h_rows, chosen_cols)
    if sub_inv is None:
        return None
    # sub_inv[j] is row j of (H[:, chosen_cols])^-1, i.e., which PPM outcomes s_0..s_{m-1} drive qubit chosen_cols[j]!
    c_exprs = [0] * n_tot
    for j, q in enumerate(chosen_cols):
        c_exprs[q] = sub_inv[j]
    return c_exprs


def _emit_pure_z_schedule(
    fid: str,
    desc: str,
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    spec: TargetSpec,
    h_rows: Sequence[int],
    pack: Sequence[Sequence[int]],
    c_exprs: Sequence[int],
    w_pow: Sequence[int],
    input_source: str,
    error_model_cfg: Dict[str, Any],
    copies: int = 1,
) -> Tuple[Dict[str, Any], Dict[str, int]]:
    """Build complete `lppm-factory-v1` JSON using same-cycle `post_clif` X/S^w retirement."""
    k = len(g1)
    r = len(g0)
    m = len(h_rows)
    n_tot = n + k
    q_names = [f"x{j}" for j in range(n)] + [f"o{i}" for i in range(k)]

    first_ppm = [0] * n_tot
    last_ppm = [0] * n_tot
    ppm_cyc = [0] * m
    for tc, cyc in enumerate(pack, 1):
        for r_idx in cyc:
            ppm_cyc[r_idx] = tc
            cur = h_rows[r_idx]
            while cur:
                lsb = (cur & -cur).bit_length() - 1
                if first_ppm[lsb] == 0:
                    first_ppm[lsb] = tc
                last_ppm[lsb] = tc
                cur ^= 1 << lsb

    # Every input qubit must appear in at least one PPM; if any unused (rare), assign cycle 1
    for q in range(n_tot):
        if first_ppm[q] == 0:
            first_ppm[q] = 1
            last_ppm[q] = 1

    # Compute exact fixup timing for input qubits 0..n-1
    fix_cyc = [0] * n
    fix_is_pre = [False] * n
    for q in range(n):
        dep_mask = c_exprs[q]
        if dep_mask:
            max_dep = max(ppm_cyc[s] for s in range(m) if (dep_mask >> s) & 1)
            # If max_dep < last_ppm[q], fixup executes in `post_clif` of `last_ppm[q]` -> ZERO extra cycles!
            if max_dep < last_ppm[q]:
                fix_cyc[q] = last_ppm[q]
                fix_is_pre[q] = False
            else:
                fix_cyc[q] = max_dep + 1
                fix_is_pre[q] = True
        else:
            fix_cyc[q] = last_ppm[q]
            fix_is_pre[q] = False

    t_z_end = len(pack)
    t_run = max([t_z_end] + fix_cyc)
    # Also check if any output needs terminal local Clifford (e.g. TOF H) -> happens at t_run
    out_terminal_gates: Dict[int, str] = {h_i: "H" for h_i in spec.hadamard_indices}

    cycles_dict: Dict[int, Dict[str, Any]] = {
        t: {"t": t, "alloc": [], "pre_clif": [], "ppms": [], "post_clif": [], "meas": []}
        for t in range(1, t_run + 1)
    }

    for q in range(n):
        tc = first_ppm[q]
        if input_source == "RAW_T":
            cycles_dict[tc]["alloc"].append({"op": "RAW_T", "q": q_names[q], "input_port": 0, "input_idx": q})
        else:
            cycles_dict[tc]["alloc"].append({"op": "MAGIC_IN", "qubits": [q_names[q]], "state_type": "T", "input_port": 0, "input_idx": q})
        diff_w = (w_pow[q] - 1) & 7
        if diff_w:
            gates = []
            if diff_w & 4:
                gates.append("Z")
            if (diff_w & 3) == 2:
                gates.append("S")
            elif (diff_w & 3) == 1 or (diff_w & 3) == 3:
                raise ValueError("Input power must be odd")
            if len(gates) == 1:
                cycles_dict[tc]["pre_clif"].append({"op": "LOCAL_CLIF", "q": q_names[q], "gate": gates[0]})
            elif len(gates) > 1:
                cycles_dict[tc]["pre_clif"].append({"op": "LOCAL_CLIF", "q": q_names[q], "gate": gates})

    for i in range(k):
        tc = first_ppm[n + i]
        cycles_dict[tc]["alloc"].append({"op": "INIT", "q": q_names[n + i], "basis": "+"})

    sz_names = [f"h{s}" for s in range(m)]
    for tc, cyc in enumerate(pack, 1):
        for s_idx in cyc:
            pauli = {q_names[idx]: "Z" for idx in range(n_tot) if (h_rows[s_idx] >> idx) & 1}
            cycles_dict[tc]["ppms"].append({"op": "PPM", "pauli": pauli, "out": sz_names[s_idx]})

    for q in range(n):
        dep_mask = c_exprs[q]
        tf = fix_cyc[q]
        if dep_mask:
            cond = xor_expr([sz_names[s] for s in range(m) if (dep_mask >> s) & 1])
            s_gate = "S" if (w_pow[q] & 3) == 1 else "Sdg"
            slot = "pre_clif" if fix_is_pre[q] else "post_clif"
            cycles_dict[tf][slot].append({"op": "LOCAL_CLIF", "q": q_names[q], "gate": ["X", s_gate], "cond": cond})
        cycles_dict[tf]["meas"].append({"op": "MEAS_1Q", "q": q_names[q], "basis": "X", "out": f"m{q}"})

    # Apply output X fixups for any output bit whose c_exprs[n+i] is nonzero via `output_pauli_frame`
    # Wait: if an output wire appears in a check BEFORE t_run and has c_exprs[n+i] nonzero,
    # Wait: X on o_i commutes with ALL Z-PPMs ONLY up to flipping Z-PPM sign! Wait: in Z-projection,
    # an X fixup on o_i applied at the END (output_pauli_frame) is identical to applying X after all Z-PPMs
    # because o_i starts in |+>, has NO T/S gates, and its ONLY interaction is Z-PPMs!
    # Double check: X_{o_i} after Z-PPMs is purely in output_pauli_frame!
    mx_names = [f"m{q}" for q in range(n)]
    d1c_flips = [1 if ((sum(w_pow[q] for q in range(n) if (g0[a] >> q) & 1) & 7) == 4) else 0 for a in range(r)]
    d1o_linear = [sum(w_pow[q] for q in range(n) if (g1[i] >> q) & 1) & 7 for i in range(k)]
    is_t_target = (spec.name == "T") or spec.name.endswith("xT")
    d1o_flips = [0] * k
    if is_t_target:
        for i in range(k):
            lin = d1o_linear[i]
            if lin == 1:
                pass
            elif lin == 3:
                out_terminal_gates[i] = "Sdg"
            elif lin == 5:
                d1o_flips[i] = 1
            elif lin == 7:
                out_terminal_gates[i] = "S"
            else:
                raise ValueError(f"Expected odd linear T weight on output {i}, got {lin}")
    else:
        for i in range(k):
            if d1o_linear[i] not in (0, 4):
                raise ValueError(f"Expected linear coeff 0 or 4 mod 8 on output {i}, got {d1o_linear[i]}")
            d1o_flips[i] = 1 if d1o_linear[i] == 4 else 0

    for i, gt in sorted(out_terminal_gates.items()):
        cycles_dict[t_run]["post_clif"].append({"op": "LOCAL_CLIF", "q": q_names[n + i], "gate": gt})

    frame: Dict[str, Dict[str, str]] = {}
    for i in range(k):
        x_bits = c_exprs[n + i]
        x_terms = [sz_names[s] for s in range(m) if (x_bits >> s) & 1]
        z_terms = [mx_names[q] for q in range(n) if (g1[i] >> q) & 1]
        if d1o_flips[i]:
            z_terms.append("1")
        if out_terminal_gates.get(i) in ("S", "Sdg"):
            z_terms = z_terms + x_terms
        x_str = xor_expr(x_terms)
        z_str = xor_expr(z_terms)
        if out_terminal_gates.get(i) == "H":
            frame[q_names[n + i]] = {"X": z_str, "Z": x_str}
        else:
            frame[q_names[n + i]] = {"X": x_str, "Z": z_str}

    syn_checks = [
        {"name": f"chk_{a}", "expr": xor_expr(([mx_names[q] for q in range(n) if (g0[a] >> q) & 1]) + (["1"] if d1c_flips[a] else []))}
        for a in range(r)
    ]

    cycles = []
    for t in range(1, t_run + 1):
        cobj: Dict[str, Any] = {"t": t}
        for key in ("alloc", "pre_clif", "ppms", "post_clif", "meas"):
            if cycles_dict[t][key]:
                cobj[key] = cycles_dict[t][key]
        cycles.append(cobj)

    # Build canonical `outputs` matching `factory_credit.py`
    if copies == 1:
        states_meta = [
            {
                "state_type": spec.name,
                "qubits": [q_names[n + i] for i in range(k)],
                "ideal_state": make_ideal_state_json(spec),
            }
        ]
    else:
        unit_w = spec.width // copies
        unit_name = spec.name.split("x", 1)[1] if "x" in spec.name and spec.name.split("x", 1)[0].isdigit() else spec.name
        unit_triples = [(a, b, c) for a, b, c in spec.triples if a < unit_w and b < unit_w and c < unit_w]
        unit_hads = [h for h in spec.hadamard_indices if h < unit_w]
        unit_spec = TargetSpec(unit_name, unit_w, tuple(unit_triples), tuple(unit_hads), spec.reviewed, spec.ccz_ref // copies)
        unit_ideal = make_ideal_state_json(unit_spec)
        states_meta = [
            {
                "state_type": unit_name,
                "qubits": [q_names[n + c * unit_w + j] for j in range(unit_w)],
                "ideal_state": unit_ideal,
            }
            for c in range(copies)
        ]

    em = dict(error_model_cfg)
    em["generator_matrix"] = {
        "G1": ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g1],
        "G0": ["".join("1" if (row >> j) & 1 else "0" for j in range(n)) for row in g0],
    }

    fac: Dict[str, Any] = {
        "id": fid,
        "description": desc,
        "code_type": "triorthogonal",
        "inputs": [{"port": 0, "state_type": "T", "width": 1, "count": n, "source": input_source}],
        "outputs": {"m_F": len(states_meta), "states": states_meta},
        "error_model": em,
        "schedule": {
            "T_run": t_run,
            "output_qubits": [q_names[n + i] for i in range(k)],
            "cycles": cycles,
            "output_pauli_frame": frame,
            "syndrome_checks": syn_checks,
        },
    }
    v_run, t_out, w_peak = _schedule_volume(fac)
    return fac, {"V_run": v_run, "T_run": t_out, "W_peak": w_peak, "z_layers": len(pack)}


def compile_pure_z_projection_lppm(
    fid: str,
    desc: str,
    g1: Sequence[int],
    g0: Sequence[int],
    n: int,
    spec: TargetSpec,
    *,
    powers: Optional[Sequence[int]] = None,
    input_source: str = "RAW_T",
    error_model_cfg: Optional[Dict[str, Any]] = None,
    copies: int = 1,
    restarts: int = 16,
    seed: int = 42,
    run_retimer: bool = True,
) -> Optional[Tuple[Dict[str, Any], Dict[str, int]]]:
    """Compile `(G1, G0)` using Pure Z-Projection Direct Readout and minimize `V_run`."""
    k = len(g1)
    r = len(gf2_rref_rows(g0))
    cz = solve_cz_free_powers(g1, g0, n, powers=powers)
    if cz is None:
        return None
    w_pow, _ = cz

    rm_m = _is_rm2_check_code(g0, n)
    if error_model_cfg is None:
        if rm_m is not None:
            error_model_cfg = build_rm2_symmetry_cert(g1, g0, rm_m, method="symmetric_tail_upper_bound", max_d=8)
        else:
            error_model_cfg = {"method": "macwilliams_exact" if k + r <= 22 else "accepted_tail_upper_bound", "marginal_mode": "q_max"}

    rng = random.Random(seed)
    best_fac: Optional[Dict[str, Any]] = None
    best_st: Optional[Dict[str, int]] = None
    best_key: Optional[Tuple[int, int, int]] = None

    if rm_m is not None:
        pre_flats = _enumerate_rm2_3flats_by_syndrome(g1, rm_m)
        for r_idx in range(restarts):
            h_rows, coset_grps = _build_rm_pure_z_basis(g1, g0, rm_m, rng, precomputed_flats=pre_flats)
            if r_idx % 2 == 1:
                h_rows = _reduce_hz_rows(h_rows, rng, passes=2)
            pack = _pack_pure_z_cycles(h_rows, coset_grps, n, k, rng, separate_readout_tail=(r_idx % 3 != 2))
            c_exprs = _solve_right_inverse_for_pack(h_rows, pack, n, k)
            if c_exprs is None:
                continue
            fac, st = _emit_pure_z_schedule(
                fid, desc, g1, g0, n, spec, h_rows, pack, c_exprs, w_pow, input_source, error_model_cfg, copies=copies
            )
            key = (st["V_run"], st["T_run"], st["W_peak"])
            if best_key is None or key < best_key:
                best_key = key
                best_fac = fac
                best_st = st
    else:
        g_ext = [g1[i] | (1 << (n + i)) for i in range(k)] + list(gf2_rref_rows(g0))
        h_base = gf2_nullspace(g_ext, n + k)
        for r_idx in range(restarts):
            h_rows = _reduce_hz_rows(h_base, rng, passes=6)
            pack = _pack_pure_z_cycles(h_rows, [[r_row] for r_row in h_rows], n, k, rng, separate_readout_tail=(r_idx % 2 == 0))
            c_exprs = _solve_right_inverse_for_pack(h_rows, pack, n, k)
            if c_exprs is None:
                continue
            fac, st = _emit_pure_z_schedule(
                fid, desc, g1, g0, n, spec, h_rows, pack, c_exprs, w_pow, input_source, error_model_cfg, copies=copies
            )
            key = (st["V_run"], st["T_run"], st["W_peak"])
            if best_key is None or key < best_key:
                best_key = key
                best_fac = fac
                best_st = st

    if best_fac is not None and run_retimer and n < 256:
        try:
            retimed = _compress_css_schedule_retiming(best_fac, restarts=min(16, max(4, restarts)), seed=seed + 777)
            vr, tr, wr = _schedule_volume(retimed)
            if (vr, tr, wr) < best_key:  # type: ignore[operator]
                best_fac = retimed
                best_st = {"V_run": vr, "T_run": tr, "W_peak": wr, "z_layers": best_st["z_layers"]}  # type: ignore[index]
        except Exception:
            pass

    if best_fac is None or best_st is None:
        return None
    return best_fac, best_st
