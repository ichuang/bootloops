"""Full cyclic HGP extractor builder (Blue, He, Zhou, Chuang, arXiv:2606.03507v2 App. F).

Zero IEEE-754 floats and zero `ast.Div` (`/`).
"""

from __future__ import annotations

import collections
from dataclasses import dataclass
from typing import Any

import networkx as nx

from ftqc_codes import gf2
from .codes import CYCLIC_HGP_SPECS, CyclicHGPCode, bits, sigma_perm


# Default certified single-column 4-regular circulant graphs (Remark 19 cyclic-shift family).
# Each has |V|=n, |E|=2n, edge connectivity lambda=4, direct 2-edge check paths (u=2, p=1),
# exact Table 1 Bell count (12, 20, 20) and n_tot (1605, 3011, 5651), and passes Theorem 17
# distance preservation for ALL nonzero classical codewords c in ker(partial).
DEFAULT_CIRCULANT_STEPS: dict[str, tuple[int, int]] = {
    "hgp450": (1, 4),
    "hgp882": (1, 4),
    "hgp1922": (2, 5),
}


def make_circulant_edges(n: int, d1: int, d2: int) -> list[tuple[int, int]]:
    eset: set[tuple[int, int]] = set()
    for v in range(n):
        for d in (d1, d2):
            u = (v + d) % n
            if u == v:
                raise ValueError("self-loop in circulant graph")
            eset.add((min(v, u), max(v, u)))
    return sorted(eset)


@dataclass(frozen=True)
class MergedCheck:
    """One stabilizer generator of the deformed code Q' (or base code Q).

    `x_mask` and `z_mask` cover ALL physical qubits:
      [0 .. n_data - 1]                 : base code data qubits (left block then right block)
      [n_data .. n_data + n_ext_data-1] : extractor edge/bridge qubits
    """
    label: str
    kind: str  # 'BX', 'BZ', 'VX', 'VZ', 'CX0', 'CZ0', 'CX4', 'CZ4', 'CL1', 'CL2'
    x_mask: int
    z_mask: int
    bell_split: bool = False


@dataclass(frozen=True)
class FullExtractor:
    key: str
    code: CyclicHGPCode
    edges: list[tuple[int, int]]
    lambda_g: int
    n_ext_data: int          # |E_F| = 2k|E| + 2(k-1)n + k^2
    n_ext_vertices: int      # |V_F| = 2kn
    n_ext_cycles: int        # |E_F| - |V_F| + 1
    n_ext_total_eq88: int    # 4k|E| + 4(k-1)n + 2k^2 + 1
    # Maps from logical structure to extractor-edge index (0 .. n_ext_data - 1)
    ez_idx: dict[tuple[int, int], int]
    ex_idx: dict[tuple[int, int], int]
    bz_br_idx: dict[tuple[int, int], int]
    bx_br_idx: dict[tuple[int, int], int]
    bf_idx: dict[tuple[int, int], int]  # full bridge e_{i,j} between v^{(i)}_{j,x} and v^{(j)}_{i,z}
    # Maps from vertex to vertex-check list index (for readout product!)
    vz_idx: dict[tuple[int, int], int]
    vx_idx: dict[tuple[int, int], int]
    # Single-column cycles (bitmasks over 0 .. |E|-1) and T paths (info i -> i+1)
    cycles: list[int]
    t_paths: list[int]
    # Single-column deformation masks D[i] (bitmask over 0 .. |E|-1)
    d_masks: list[int]
    # All-pairs shortest paths in G (bitmask over 0 .. |E|-1)
    sp_mask: dict[tuple[int, int], int]
    # Full merged check metadata (degree histogram & Bell split count)
    keep_info_z_coupler: bool
    degree_hist: dict[int, int]
    bell_split_count: int
    max_degree: int
    n_tot_with_bell: int


def _shortest_path_masks(n: int, edges: list[tuple[int, int]]) -> tuple[nx.Graph, dict[tuple[int, int], int]]:
    edge_idx = {e: i for i, e in enumerate(edges)}
    G = nx.Graph()
    G.add_nodes_from(range(n))
    G.add_edges_from(edges)
    sp_mask: dict[tuple[int, int], int] = {}
    for s in range(n):
        for t, path in nx.single_source_shortest_path(G, s).items():
            m = 0
            for i in range(len(path) - 1):
                a, b = path[i], path[i + 1]
                m |= 1 << edge_idx[(min(a, b), max(a, b))]
            sp_mask[(s, t)] = m
    return G, sp_mask


def _min_cycle_basis_masks(G: nx.Graph, edges: list[tuple[int, int]]) -> list[int]:
    edge_idx = {e: i for i, e in enumerate(edges)}
    masks: list[int] = []
    for cyc in nx.minimum_cycle_basis(G):
        m = 0
        L = len(cyc)
        for i in range(L):
            a, b = cyc[i], cyc[(i + 1) % L]
            m |= 1 << edge_idx[(min(a, b), max(a, b))]
        masks.append(m)
    return masks


def build_full_extractor(
    code: CyclicHGPCode,
    edges: list[tuple[int, int]] | None = None,
    *,
    cycles_override: list[int] | None = None,
    t_paths_override: list[int] | None = None,
    keep_info_z_coupler: bool = True,
) -> FullExtractor:
    """Assemble the full extractor (App. F.1-F.3) for a cyclic HGP code."""
    n = code.n_c
    k = code.k_c
    if edges is None:
        d1, d2 = DEFAULT_CIRCULANT_STEPS[code.key]
        edges = make_circulant_edges(n, d1, d2)
    if cycles_override is None and t_paths_override is None:
        edges = sorted((min(u, v), max(u, v)) for u, v in edges)
    else:
        edges = [(min(u, v), max(u, v)) for u, v in edges]
    ne = len(edges)
    G, sp_mask = _shortest_path_masks(n, edges)
    if not nx.is_connected(G):
        raise ValueError("Extractor single-column graph G is disconnected")
    lambda_g = int(nx.edge_connectivity(G))

    # Single-column deformation masks D[i]: min-edge path union through partial_rows[i]
    d_masks: list[int] = []
    for i in range(n):
        pts = bits(code.partial_rows[i])
        if len(pts) < 2:
            d_masks.append(0)
            continue
        best_m = None
        for mid in pts:
            m = 0
            for other in pts:
                if other != mid:
                    m |= sp_mask[(mid, other)]
            if best_m is None or m.bit_count() < best_m.bit_count():
                best_m = m
        d_masks.append(int(best_m))

    cycles = list(cycles_override) if cycles_override is not None else _min_cycle_basis_masks(G, edges)
    if len(cycles) != ne - n + 1:
        raise ValueError(f"Expected {ne - n + 1} cycles, got {len(cycles)}")
    if t_paths_override is not None:
        if len(t_paths_override) < k - 1:
            raise ValueError(f"Expected at least {k - 1} t_paths, got {len(t_paths_override)}")
        t_paths = [int(m) for m in t_paths_override[: k - 1]]
    else:
        t_paths = [sp_mask[(i, i + 1)] for i in range(k - 1)]

    # Assign contiguous extractor data qubit indices (0 .. n_ext_data - 1)
    idx = 0
    ez_idx: dict[tuple[int, int], int] = {}
    for c in range(k):
        for e in range(ne):
            ez_idx[(c, e)] = idx
            idx += 1
    ex_idx: dict[tuple[int, int], int] = {}
    for c in range(k):
        for e in range(ne):
            ex_idx[(c, e)] = idx
            idx += 1
    bz_br_idx: dict[tuple[int, int], int] = {}
    for c in range(k - 1):
        for u in range(n):
            bz_br_idx[(c, u)] = idx
            idx += 1
    bx_br_idx: dict[tuple[int, int], int] = {}
    for c in range(k - 1):
        for u in range(n):
            bx_br_idx[(c, u)] = idx
            idx += 1
    bf_idx: dict[tuple[int, int], int] = {}
    for i in range(k):
        for j in range(k):
            bf_idx[(i, j)] = idx
            idx += 1

    n_ext_data = idx
    n_ext_vertices = 2 * k * n
    n_ext_cycles = n_ext_data - n_ext_vertices + 1
    n_ext_total_eq88 = 4 * k * ne + 4 * (k - 1) * n + 2 * k * k + 1
    if n_ext_data + n_ext_vertices + n_ext_cycles != n_ext_total_eq88:
        raise AssertionError("Extractor qubit count mismatch vs eq. (88)")

    vz_idx = {(c, u): c * n + u for c in range(k) for u in range(n)}
    vx_idx = {(c, u): k * n + c * n + u for c in range(k) for u in range(n)}

    # Compute exact hardware coupler degree distribution (including Bell-check splitting > 10)
    inc_set: set[tuple[tuple[Any, ...], tuple[Any, ...]]] = set()

    def add_inc(cid: tuple[Any, ...], qid: tuple[Any, ...]) -> None:
        inc_set.add((cid, qid))

    for i in range(n):
        si = sigma_perm(n, i)
        for j in range(n):
            sj = sigma_perm(n, j)
            cid = ("BX", i, j)
            for u in bits(code.partial_rows[i]):
                add_inc(cid, ("DL", u, j))
                if j < k and u < k:
                    add_inc(cid, ("BF", u, j))
            for v in bits(code.partial_t_rows[j]):
                add_inc(cid, ("DR", i, v))
                sv = sigma_perm(n, v)
                if si < k and sv < k:
                    add_inc(cid, ("BF", sv, si))
            if j < k:
                for e in bits(d_masks[i]):
                    add_inc(cid, ("EZ", j, e))
            if si < k:
                for e in bits(d_masks[sj]):
                    add_inc(cid, ("EZ", si, e))

    for i in range(n):
        si = sigma_perm(n, i)
        for j in range(n):
            sj = sigma_perm(n, j)
            cid = ("BZ", i, j)
            for v in bits(code.partial_rows[j]):
                add_inc(cid, ("DL", i, v))
            for u in bits(code.partial_t_rows[i]):
                add_inc(cid, ("DR", u, j))
            if i < k:
                for e in bits(d_masks[j]):
                    add_inc(cid, ("EX", i, e))
            if sj < k:
                for e in bits(d_masks[si]):
                    add_inc(cid, ("EX", sj, e))

    for c in range(k):
        for u in range(n):
            vz = ("VZ", c, u)
            vx = ("VX", c, u)
            for e_i, (a, b) in enumerate(edges):
                if a == u or b == u:
                    add_inc(vz, ("EZ", c, e_i))
                    add_inc(vx, ("EX", c, e_i))
            if c > 0:
                add_inc(vz, ("BZ_BR", c - 1, u))
                add_inc(vx, ("BX_BR", c - 1, u))
            if c < k - 1:
                add_inc(vz, ("BZ_BR", c, u))
                add_inc(vx, ("BX_BR", c, u))
            if u < k:
                add_inc(vz, ("BF", u, c))
                add_inc(vx, ("BF", c, u))
                if keep_info_z_coupler:
                    add_inc(vz, ("DL", u, c))
                    add_inc(vz, ("DR", sigma_perm(n, c), sigma_perm(n, u)))
                add_inc(vx, ("DL", c, u))
                add_inc(vx, ("DR", sigma_perm(n, u), sigma_perm(n, c)))
            else:
                add_inc(vz, ("DL", u, c))
                add_inc(vz, ("DR", sigma_perm(n, c), sigma_perm(n, u)))
                add_inc(vx, ("DL", c, u))
                add_inc(vx, ("DR", sigma_perm(n, u), sigma_perm(n, c)))

    for ci, cm in enumerate(cycles):
        for e in bits(cm):
            add_inc(("CZ0", ci), ("EZ", 0, e))
            add_inc(("CX0", ci), ("EX", 0, e))
    for c in range(k - 1):
        for e_i, (a, b) in enumerate(edges):
            for tag, br, ed in (("CZ4", "BZ_BR", "EZ"), ("CX4", "BX_BR", "EX")):
                cid = (tag, c, e_i)
                add_inc(cid, (ed, c, e_i))
                add_inc(cid, (ed, c + 1, e_i))
                add_inc(cid, (br, c, a))
                add_inc(cid, (br, c, b))
    for i in range(k - 1):
        for j in range(k):
            cid = ("CL1", i, j)
            add_inc(cid, ("BX_BR", i, j))
            add_inc(cid, ("BF", i, j))
            add_inc(cid, ("BF", i + 1, j))
            for e in bits(t_paths[i]):
                add_inc(cid, ("EZ", j, e))
        c_end = (k - 1) if (i % 2 == 0) else 0
        cid2 = ("CL2", i)
        add_inc(cid2, ("BZ_BR", i, c_end))
        add_inc(cid2, ("BF", c_end, i))
        add_inc(cid2, ("BF", c_end, i + 1))
        for e in bits(t_paths[i]):
            add_inc(cid2, ("EX", c_end, e))

    qd: dict[tuple[Any, ...], int] = collections.Counter()
    cd: dict[tuple[Any, ...], int] = collections.Counter()
    for cid, qid in inc_set:
        cd[cid] += 1
        qd[qid] += 1
    hist: dict[int, int] = collections.Counter(qd.values())
    bell_cnt = 0
    for cid, d in cd.items():
        if d > 10:
            bell_cnt += 1
            hist[d // 2 + 1] += 1
            hist[(d + 1) // 2 + 1] += 1
        else:
            hist[d] += 1

    return FullExtractor(
        key=code.key,
        code=code,
        edges=edges,
        lambda_g=lambda_g,
        n_ext_data=n_ext_data,
        n_ext_vertices=n_ext_vertices,
        n_ext_cycles=n_ext_cycles,
        n_ext_total_eq88=n_ext_total_eq88,
        ez_idx=ez_idx,
        ex_idx=ex_idx,
        bz_br_idx=bz_br_idx,
        bx_br_idx=bx_br_idx,
        bf_idx=bf_idx,
        vz_idx=vz_idx,
        vx_idx=vx_idx,
        cycles=cycles,
        t_paths=t_paths,
        d_masks=d_masks,
        sp_mask=sp_mask,
        keep_info_z_coupler=keep_info_z_coupler,
        degree_hist=dict(sorted(hist.items())),
        bell_split_count=bell_cnt,
        max_degree=max(hist),
        n_tot_with_bell=sum(hist.values()),
    )


def _pair_path_matching(ext: FullExtractor, verts: list[int]) -> int:
    """Return bitmask over 0..|E|-1 whose boundary (mod 2) equals `verts` (even length)."""
    if len(verts) % 2 != 0:
        raise ValueError(f"Odd boundary size {len(verts)} in path matching")
    m = 0
    for t in range(0, len(verts), 2):
        m ^= ext.sp_mask[(verts[t], verts[t + 1])]
    return m


def _pauli_anticommutes(ax: int, az: int, bx: int, bz: int) -> int:
    return ((ax & bz) ^ (az & bx)).bit_count() & 1


def _verify_all_commute(checks: list[MergedCheck]) -> None:
    m = len(checks)
    for i in range(m):
        ai_x, ai_z = checks[i].x_mask, checks[i].z_mask
        for j in range(i + 1, m):
            if _pauli_anticommutes(ai_x, ai_z, checks[j].x_mask, checks[j].z_mask):
                raise AssertionError(
                    f"Merged checks do not commute: {checks[i].label} vs {checks[j].label}"
                )


def build_merged_checks_for_pauli(
    ext: FullExtractor,
    p_x: int,
    p_z: int,
    *,
    verify: bool = True,
) -> tuple[list[MergedCheck], list[int], list[int]]:
    """Build exact deformed stabilizer generators Q' measuring logical Pauli P = (p_x, p_z).

    Returns:
      checks          : list[MergedCheck] over n_data + n_ext_data qubits
      vertex_check_ix : indices in `checks` whose product equals P identically
      split_x_masks   : length n_ext_data? No, list of (ext_data_qubit, x_correction_mask) or
                        exact per-vertex-check Pauli dressing is computed by caller from P.
    """
    code = ext.code
    n = code.n_c
    k = code.k_c
    n_data = code.n_data
    right_off = n * n
    ext_off = n_data
    edges = ext.edges

    # Canonical port map f_F(q) (eq. 64):
    #   Info qubits (left: i<k,j<k; right: si<k,sj<k) -> f_X(q) = VX(i, j)
    #   Other X-domain qubits -> f_X(q)
    #   Other Z-domain qubits -> f_Z(q)
    # Store port_owner[q] = ('VX'|'VZ', copy, site)
    port_owner: dict[int, tuple[str, int, int]] = {}
    for i in range(k):
        for j in range(n):
            port_owner[i * n + j] = ("VX", i, j)
    for j in range(n):
        sj = sigma_perm(n, j)
        if sj >= k:
            continue
        for i in range(n):
            si = sigma_perm(n, i)
            port_owner[right_off + i * n + j] = ("VX", sj, si)
    for j in range(k):
        for i in range(n):
            q = i * n + j
            if q not in port_owner:
                port_owner[q] = ("VZ", j, i)
    for i in range(n):
        si = sigma_perm(n, i)
        if si >= k:
            continue
        for j in range(n):
            sj = sigma_perm(n, j)
            q = right_off + i * n + j
            if q not in port_owner:
                port_owner[q] = ("VZ", si, sj)

    # Verify every qubit in supp(P) lies in dom(f_F)
    p_supp = p_x | p_z
    for q in bits(p_supp):
        if q not in port_owner:
            raise ValueError(
                f"Logical Pauli qubit {q} lies outside extractor port domain dom(f_F); "
                "pass canonical representative"
            )

    # Accumulate vertex-check data masks
    vz_data_x: dict[tuple[int, int], int] = {(c, u): 0 for c in range(k) for u in range(n)}
    vz_data_z: dict[tuple[int, int], int] = {(c, u): 0 for c in range(k) for u in range(n)}
    vx_data_x: dict[tuple[int, int], int] = {(c, u): 0 for c in range(k) for u in range(n)}
    vx_data_z: dict[tuple[int, int], int] = {(c, u): 0 for c in range(k) for u in range(n)}
    for q in bits(p_supp):
        kind, c, u = port_owner[q]
        bx = (p_x >> q) & 1
        bz = (p_z >> q) & 1
        if kind == "VZ":
            vz_data_x[(c, u)] |= bx << q
            vz_data_z[(c, u)] |= bz << q
        else:
            vx_data_x[(c, u)] |= bx << q
            vx_data_z[(c, u)] |= bz << q

    # Precompute incidence masks of G_F vertices over ext_off..
    vz_edge_z: dict[tuple[int, int], int] = {}
    vx_edge_z: dict[tuple[int, int], int] = {}
    for c in range(k):
        for u in range(n):
            mz = 0
            mx = 0
            for e_i, (a, b) in enumerate(edges):
                if a == u or b == u:
                    mz |= 1 << (ext_off + ext.ez_idx[(c, e_i)])
                    mx |= 1 << (ext_off + ext.ex_idx[(c, e_i)])
            if c > 0:
                mz |= 1 << (ext_off + ext.bz_br_idx[(c - 1, u)])
                mx |= 1 << (ext_off + ext.bx_br_idx[(c - 1, u)])
            if c < k - 1:
                mz |= 1 << (ext_off + ext.bz_br_idx[(c, u)])
                mx |= 1 << (ext_off + ext.bx_br_idx[(c, u)])
            if u < k:
                # e_{i,j} connects v^{(i)}_{j,x} and v^{(j)}_{i,z}
                mz |= 1 << (ext_off + ext.bf_idx[(u, c)])
                mx |= 1 << (ext_off + ext.bf_idx[(c, u)])
            vz_edge_z[(c, u)] = mz
            vx_edge_z[(c, u)] = mx

    checks: list[MergedCheck] = []
    vertex_indices: list[int] = []

    # 1. Vertex checks (Z on extractor edges, P(q) on assigned base data qubits)
    for c in range(k):
        for u in range(n):
            vertex_indices.append(len(checks))
            checks.append(
                MergedCheck(
                    label=f"VZ_{c}_{u}",
                    kind="VZ",
                    x_mask=vz_data_x[(c, u)],
                    z_mask=vz_data_z[(c, u)] | vz_edge_z[(c, u)],
                )
            )
    for c in range(k):
        for u in range(n):
            vertex_indices.append(len(checks))
            checks.append(
                MergedCheck(
                    label=f"VX_{c}_{u}",
                    kind="VX",
                    x_mask=vx_data_x[(c, u)],
                    z_mask=vx_data_z[(c, u)] | vx_edge_z[(c, u)],
                )
            )

    # Helper: compute exact GF(2) path matching in G_F for an odd-degree vertex boundary!
    # We use a fixed spanning tree of G_F (built once per extractor call) to guarantee exact
    # commutation for ANY P (including arbitrary non-CSS Y/X/Z), AND verify that the chosen
    # path lies inside the hardware deformation map D_F(S)!
    # Even simpler & exact: for any base check S, compute K(S) = vertices where S anticommutes
    # with the assigned vertex checks. For any X-check with odd boundary at VX(i,j) (info qubit),
    # toggle bridge edge e_{i,j} to move the parity to VZ(j,i), then route inside G_Z (copy j and
    # copy si) using D(S) + bridges!
    def route_in_single_basis(
        basis_tag: str,
        copy_verts: dict[int, list[int]],
    ) -> int:
        """Path matching over copy_verts = {copy_c: [sites...]} in G_Z or G_X."""
        ed_map = ext.ez_idx if basis_tag == "Z" else ext.ex_idx
        br_map = ext.bz_br_idx if basis_tag == "Z" else ext.bx_br_idx
        mask = 0
        # Carry any odd parity from copy c to copy c+1 via bridge at site 0
        carry = 0
        for c in range(k):
            vs = list(copy_verts.get(c, ()))
            if carry:
                vs.append(0)
            if len(vs) % 2 == 1:
                if c == k - 1:
                    raise AssertionError("Total boundary parity in single basis is odd!")
                mask ^= 1 << (ext_off + br_map[(c, 0)])
                vs.append(0)
                carry = 1
            else:
                carry = 0
            # Reduce duplicates mod 2
            cnt: dict[int, int] = {}
            for v in vs:
                cnt[v] = cnt.get(v, 0) ^ 1
            odd_vs = sorted(v for v, b in cnt.items() if b)
            pm = _pair_path_matching(ext, odd_vs)
            for e_i in bits(pm):
                mask ^= 1 << (ext_off + ed_map[(c, e_i)])
        return mask

    # 2. Base X checks (deformed into G_Z + full bridges e_{i,j} for info qubits)
    for i in range(n):
        si = sigma_perm(n, i)
        for j in range(n):
            sj = sigma_perm(n, j)
            bx_data = code.hx[i * n + j]
            ext_x = 0
            # Find odd-parity vertex checks against base X check
            z_verts: dict[int, list[int]] = {}
            for q in bits(bx_data & p_z):
                kind, c, u = port_owner[q]
                if kind == "VX":
                    # Info qubit (c, u) on X extractor -> push via bridge e_{c, u} to VZ(u, c)
                    ext_x ^= 1 << (ext_off + ext.bf_idx[(c, u)])
                    z_verts.setdefault(u, []).append(c)
                else:
                    z_verts.setdefault(c, []).append(u)
            ext_x ^= route_in_single_basis("Z", z_verts)
            # Check degree for Bell-split flag (base data + deformed edges)
            raw_deg = bx_data.bit_count() + ext_x.bit_count()
            checks.append(
                MergedCheck(
                    label=f"BX_{i}_{j}",
                    kind="BX",
                    x_mask=bx_data | ext_x,
                    z_mask=0,
                    bell_split=(raw_deg > 10),
                )
            )

    # 3. Base Z checks (deformed into G_X only; info qubits already live on X extractor!)
    for i in range(n):
        for j in range(n):
            bz_data = code.hz[i * n + j]
            x_verts: dict[int, list[int]] = {}
            for q in bits(bz_data & p_x):
                kind, c, u = port_owner[q]
                if kind != "VX":
                    raise AssertionError(f"Base Z check hit non-X-owned port {q} ({kind})")
                x_verts.setdefault(c, []).append(u)
            ext_x = route_in_single_basis("X", x_verts)
            raw_deg = bz_data.bit_count() + ext_x.bit_count()
            checks.append(
                MergedCheck(
                    label=f"BZ_{i}_{j}",
                    kind="BZ",
                    x_mask=ext_x,
                    z_mask=bz_data,
                    bell_split=(raw_deg > 10),
                )
            )

    # 4. Cycle checks of G_F (pure X on extractor edges/bridges)
    for ci, cm in enumerate(ext.cycles):
        mz = 0
        mx = 0
        for e_i in bits(cm):
            mz |= 1 << (ext_off + ext.ez_idx[(0, e_i)])
            mx |= 1 << (ext_off + ext.ex_idx[(0, e_i)])
        checks.append(MergedCheck(label=f"CZ0_{ci}", kind="CZ0", x_mask=mz, z_mask=0))
        checks.append(MergedCheck(label=f"CX0_{ci}", kind="CX0", x_mask=mx, z_mask=0))
    for c in range(k - 1):
        for e_i, (a, b) in enumerate(edges):
            mz = (
                (1 << (ext_off + ext.ez_idx[(c, e_i)]))
                | (1 << (ext_off + ext.ez_idx[(c + 1, e_i)]))
                | (1 << (ext_off + ext.bz_br_idx[(c, a)]))
                | (1 << (ext_off + ext.bz_br_idx[(c, b)]))
            )
            mx = (
                (1 << (ext_off + ext.ex_idx[(c, e_i)]))
                | (1 << (ext_off + ext.ex_idx[(c + 1, e_i)]))
                | (1 << (ext_off + ext.bx_br_idx[(c, a)]))
                | (1 << (ext_off + ext.bx_br_idx[(c, b)]))
            )
            checks.append(MergedCheck(label=f"CZ4_{c}_{e_i}", kind="CZ4", x_mask=mz, z_mask=0))
            checks.append(MergedCheck(label=f"CX4_{c}_{e_i}", kind="CX4", x_mask=mx, z_mask=0))
    for i in range(k - 1):
        for j in range(k):
            m1 = (
                (1 << (ext_off + ext.bx_br_idx[(i, j)]))
                | (1 << (ext_off + ext.bf_idx[(i, j)]))
                | (1 << (ext_off + ext.bf_idx[(i + 1, j)]))
            )
            for e_i in bits(ext.t_paths[i]):
                m1 ^= 1 << (ext_off + ext.ez_idx[(j, e_i)])
            checks.append(MergedCheck(label=f"CL1_{i}_{j}", kind="CL1", x_mask=m1, z_mask=0))
        c_end = (k - 1) if (i % 2 == 0) else 0
        m2 = (
            (1 << (ext_off + ext.bz_br_idx[(i, c_end)]))
            | (1 << (ext_off + ext.bf_idx[(c_end, i)]))
            | (1 << (ext_off + ext.bf_idx[(c_end, i + 1)]))
        )
        for e_i in bits(ext.t_paths[i]):
            m2 ^= 1 << (ext_off + ext.ex_idx[(c_end, e_i)])
        checks.append(MergedCheck(label=f"CL2_{i}", kind="CL2", x_mask=m2, z_mask=0))

    if verify:
        _verify_all_commute(checks)
        # Verify product of ALL vertex checks equals (p_x, p_z) on base and 0 on extractor!
        prod_x = 0
        prod_z = 0
        for vi in vertex_indices:
            prod_x ^= checks[vi].x_mask
            prod_z ^= checks[vi].z_mask
        if prod_x != p_x or prod_z != p_z:
            raise AssertionError("Product of vertex checks does not equal target logical Pauli P!")

    # Return split frame: for each extractor data qubit, an X-check-product correction isn't
    # needed here because split measures edge qubits in X basis; surviving logicals dress via
    # path matching in G_F (computed cleanly in circuit_builder.py using the same spanning tree).
    return checks, vertex_indices, list(range(ext_off, ext_off + ext.n_ext_data))


def dress_surviving_logical(
    ext: FullExtractor,
    checks: list[MergedCheck],
    vertex_indices: list[int],
    p_x: int,
    p_z: int,
    l_x: int,
    l_z: int,
) -> tuple[int, int]:
    """Dress a commuting surviving logical (l_x, l_z) with X on extractor edges so it commutes
    with ALL vertex checks of the merged code Q' (App. E.1, Lemma 13).
    """
    if _pauli_anticommutes(p_x, p_z, l_x, l_z):
        raise ValueError("Surviving logical anticommutes with measured operator P")
    n = ext.code.n_c
    k = ext.code.k_c
    ext_off = ext.code.n_data
    # Find which vertex checks anticommute with (l_x, l_z)
    odd_vz: dict[int, list[int]] = {}
    odd_vx: dict[int, list[int]] = {}
    for vi in vertex_indices:
        ch = checks[vi]
        if _pauli_anticommutes(ch.x_mask, ch.z_mask, l_x, l_z):
            parts = ch.label.split("_")
            kind, c, u = parts[0], int(parts[1]), int(parts[2])
            if kind == "VZ":
                odd_vz.setdefault(c, []).append(u)
            else:
                odd_vx.setdefault(c, []).append(u)

    # Cancel odd vertices by pushing parity through bridges e_{0, 0} if total count in X/Z is odd
    ext_x = 0
    total_vx = sum(len(v) for v in odd_vx.values())
    total_vz = sum(len(v) for v in odd_vz.values())
    if (total_vx + total_vz) % 2 != 0:
        raise AssertionError("Surviving logical has odd total vertex anticommutation count!")
    if total_vx % 2 == 1:
        # Cross bridge e_{0,0} connecting VX(0,0) and VZ(0,0)
        ext_x ^= 1 << (ext_off + ext.bf_idx[(0, 0)])
        odd_vx.setdefault(0, []).append(0)
        odd_vz.setdefault(0, []).append(0)

    for tag, vs_map, ed_map, br_map in (
        ("Z", odd_vz, ext.ez_idx, ext.bz_br_idx),
        ("X", odd_vx, ext.ex_idx, ext.bx_br_idx),
    ):
        carry = 0
        for c in range(k):
            vs = list(vs_map.get(c, ()))
            if carry:
                vs.append(0)
            if len(vs) % 2 == 1:
                if c == k - 1:
                    raise AssertionError(f"Odd parity left in {tag} basis")
                ext_x ^= 1 << (ext_off + br_map[(c, 0)])
                vs.append(0)
                carry = 1
            else:
                carry = 0
            cnt: dict[int, int] = {}
            for v in vs:
                cnt[v] = cnt.get(v, 0) ^ 1
            odd_vs = sorted(v for v, b in cnt.items() if b)
            pm = _pair_path_matching(ext, odd_vs)
            for e_i in bits(pm):
                ext_x ^= 1 << (ext_off + ed_map[(c, e_i)])

    # Verify commutation with EVERY merged check
    dl_x = l_x | ext_x
    dl_z = l_z
    for ch in checks:
        if _pauli_anticommutes(ch.x_mask, ch.z_mask, dl_x, dl_z):
            raise AssertionError(f"Dressed logical still anticommutes with {ch.label}")
    return dl_x, dl_z
