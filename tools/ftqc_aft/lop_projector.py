"""Active-epoch Logical Observable Pullback (LOP) projector & Peierls certifier (`AFT-1-v7`, `AFT-2-v2`).

Implements:
  - Active block-epoch multigraph G_pull^st(O) with Condition 0-3 checks
  - Zero Cycle Holonomy and canonical plaquette alignment on active CX layers
  - Spanning-tree transport of both sheet stabilizers and terminal logical strings
    over `epoch_comps` (`SPEC.md` ERRATUM 6)
  - Strict graphlike RecordModel extraction (depolarizing & local-stochastic MGF)
  - Exact rational `ftqc_aft-circuit-1` receipt emission without floats or `ast.Div`.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
from typing import Any

from ftqc.provenance import bootloops_provenance, canonical, digest
from ftqc_compose.tails import SIG, up
from ftqc_decoders.decimal_bounds import parse_exact_probability
from ftqc_decoders.matching_peierls import MatchingGraph, certify_matching_peierls
from ftqc_faults.audit.circuit import Circuit
from ftqc_faults.audit.record_model import RecordModel

from . import SCHEMA_CIRCUIT
from .circuits import build_aft_surface_circuit, rot_rc


_RATE_KEYS = ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")


def _rat_str(val: Fraction) -> str:
    return f"{val.numerator}/{val.denominator}"


def _rat_up_str(val: Fraction) -> str:
    return "0" if val == 0 else str(up(val, SIG))


def _loc_op_rate_class(op: Any) -> str:
    name = getattr(op, "name", "")
    if name == "I":
        return "p_idle"
    if name in ("R", "RX"):
        return "p_prep"
    if name in ("M", "MX"):
        return "p_meas"
    if len(getattr(op, "qs", ())) >= 2:
        return "p_2q"
    return "p_1q"


def _parse_rates_map(raw: dict[str, Any] | None) -> dict[str, Fraction] | None:
    if raw is None:
        return None
    if not isinstance(raw, dict):
        raise ValueError("NOISE-RATE-MISMATCH: noise_rates must be a dict")
    missing = [k for k in _RATE_KEYS if k not in raw]
    extra = [k for k in raw if k not in _RATE_KEYS]
    if missing or extra:
        raise ValueError(f"NOISE-RATE-MISMATCH: missing={missing} extra={extra}")
    return {
        k: parse_exact_probability(raw[k], allow_zero=True, allow_one=False, max_half=True)
        for k in _RATE_KEYS
    }


def _check_cx_plaquette_alignment(
    d: int,
    rk_c: int,
    rk_t: int,
    swap_c: bool,
    swap_t: bool,
    pair_map: dict[int, int],
    stride: int,
    plaqs: list[Any],
) -> bool:
    """Verify Condition 3 bijective tracked canonical plaquette correspondence."""
    qpair = {k % stride: v % stride for k, v in pair_map.items()}
    sc_sets: dict[str, set[frozenset[int]]] = {"X": set(), "Z": set()}
    st_sets: dict[str, set[frozenset[int]]] = {"X": set(), "Z": set()}
    for ax, _, cells in plaqs:
        sup_c = frozenset(
            rot_rc(q // d, q % d, d, rk_c)[0] * d + rot_rc(q // d, q % d, d, rk_c)[1]
            for q in cells.values()
        )
        sup_t = frozenset(
            rot_rc(q // d, q % d, d, rk_t)[0] * d + rot_rc(q // d, q % d, d, rk_t)[1]
            for q in cells.values()
        )
        ax_c = ("Z" if ax == "X" else "X") if swap_c else ax
        ax_t = ("Z" if ax == "X" else "X") if swap_t else ax
        mapped_c = frozenset(qpair[q] for q in sup_c)
        if ax_c != ax_t or mapped_c != sup_t:
            return False
        sc_sets[ax_c].add(mapped_c)
        st_sets[ax_t].add(sup_t)
    return (sc_sets["X"] == st_sets["X"]) and (sc_sets["Z"] == st_sets["Z"])


def analyze_active_epoch_pullback(
    spec: dict[str, Any],
    *,
    raise_on_error: bool = True,
) -> dict[str, Any]:
    """Analyze Conditions 0-3 over active block-epoch multigraph G_pull^st(O)."""
    d = int(spec["d"])
    blocks = int(spec["blocks"])
    stride = int(spec["stride"])
    n_q = int(spec["n_q"])
    gate_by_layer = {g[0]: g for g in spec["epoch_gates"]}

    layer_rots: list[list[int]] = []
    layer_raw_swaps: list[list[bool]] = []
    cur_r = [0] * blocks
    cur_raw = [False] * blocks
    for li in range(len(spec["layers"])):
        layer_rots.append(list(cur_r))
        layer_raw_swaps.append(list(cur_raw))
        g = gate_by_layer.get(li)
        if g and g[1] == "H":
            if spec.get("raw_h_no_perm", False):
                cur_raw[g[2]] = not cur_raw[g[2]]
            else:
                cur_r[g[2]] = (cur_r[g[2]] + 1) % 4

    cur_sec = ["I"] * blocks
    for b, ax in spec["terminal_obs"]:
        cur_sec[b] = ax if cur_sec[b] == "I" else ("Y" if cur_sec[b] != ax else cur_sec[b])
    pull_adj: dict[int, set[int]] = {b: set() for b in range(blocks)}
    non_css = any(s == "Y" for s in cur_sec)
    mixed_sector_cx = False
    plaquette_mismatch = False
    cycle_holonomy_mismatch = False
    prep_meas_mismatch = bool(spec.get("obs_basis_mismatch", False))

    node_meta: list[tuple[int, int]] = []
    cur_node: list[int | None] = [None] * blocks
    term_node_of: dict[int, int] = {}
    end_ax_map: dict[int, str] = {b: ax for b, ax in spec["terminal_obs"]}
    for b in sorted(end_ax_map):
        nid = len(node_meta)
        node_meta.append((b, len(spec["layers"])))
        cur_node[b] = nid
        term_node_of[b] = nid
    epoch_edges: list[tuple[int, int, tuple[int, ...], tuple[int, ...]]] = []
    active_support_by_layer: dict[int, int] = {}

    def _cx_combine(existing: str, propagated: str) -> str:
        if existing == "I":
            return propagated
        if existing == propagated:
            return "I"
        return "Y"

    for li in range(len(spec["layers"]) - 1, -1, -1):
        active_support_by_layer[li] = sum(1 for s in cur_sec if s != "I")
        g = gate_by_layer.get(li)
        if not g:
            continue
        if g[1] == "H":
            b = g[2]
            if cur_sec[b] == "X":
                cur_sec[b] = "Z"
            elif cur_sec[b] == "Z":
                cur_sec[b] = "X"
        elif g[1] in ("S", "SDG"):
            b = g[2]
            if cur_sec[b] == "X":
                cur_sec[b] = "Y"
                non_css = True
        elif g[1] == "CX":
            c_blk, t_blk, pair_map = g[2], g[3], g[4]
            sc, st = cur_sec[c_blk], cur_sec[t_blk]
            if sc != "I" or st != "I":
                if not _check_cx_plaquette_alignment(
                    d,
                    layer_rots[li][c_blk],
                    layer_rots[li][t_blk],
                    layer_raw_swaps[li][c_blk],
                    layer_raw_swaps[li][t_blk],
                    pair_map,
                    stride,
                    spec["plaqs"],
                ):
                    plaquette_mismatch = True
                active_pair = {s for s in (sc, st) if s != "I"}
                if len(active_pair) > 1 or "Y" in active_pair:
                    mixed_sector_cx = True
                if sc == "X" or st == "Z" or sc == "Y" or st == "Y":
                    pull_adj[c_blk].add(t_blk)
                    pull_adj[t_blk].add(c_blk)
                    if cur_node[c_blk] is None:
                        cur_node[c_blk] = len(node_meta)
                        node_meta.append((c_blk, li))
                    if cur_node[t_blk] is None:
                        cur_node[t_blk] = len(node_meta)
                        node_meta.append((t_blk, li))
                    fwdp = tuple(pair_map[c_blk * stride + q] % stride for q in range(n_q))
                    invp_arr = [0] * n_q
                    for q_c, q_t in enumerate(fwdp):
                        invp_arr[q_t] = q_c
                    epoch_edges.append((int(cur_node[c_blk]), int(cur_node[t_blk]), fwdp, tuple(invp_arr)))
                new_sc, new_st = sc, st
                if sc in ("X", "Y"):
                    new_st = _cx_combine(new_st, "X")
                if st in ("Z", "Y"):
                    new_sc = _cx_combine(new_sc, "Z")
                if new_sc == "Y" or new_st == "Y":
                    non_css = True
                cur_sec[c_blk], cur_sec[t_blk] = new_sc, new_st
                if new_sc == "I":
                    cur_node[c_blk] = None
                elif cur_node[c_blk] is None:
                    cur_node[c_blk] = len(node_meta)
                    node_meta.append((c_blk, li))
                if new_st == "I":
                    cur_node[t_blk] = None
                elif cur_node[t_blk] is None:
                    cur_node[t_blk] = len(node_meta)
                    node_meta.append((t_blk, li))

    for b, sec in enumerate(cur_sec):
        if sec == "Y":
            non_css = True
        elif sec in ("X", "Z") and sec != spec["prep_bases"][b]:
            prep_meas_mismatch = True

    n_nodes = len(node_meta)
    hol_adj: dict[int, list[tuple[int, tuple[int, ...]]]] = {i: [] for i in range(n_nodes)}
    for u, v, fwdp, invp_a in epoch_edges:
        hol_adj[u].append((v, fwdp))
        hol_adj[v].append((u, invp_a))

    term_node_to_b = {nid: b for b, nid in term_node_of.items()}
    epoch_comps: list[dict[str, Any]] = []
    seen_nodes: set[int] = set()
    for b in sorted(end_ax_map):
        start_nid = term_node_of[b]
        if start_nid in seen_nodes:
            continue
        anchor_perm = tuple(range(n_q))
        phys_from_anchor: dict[int, tuple[int, ...]] = {start_nid: anchor_perm}
        seen_nodes.add(start_nid)
        qh = deque([start_nid])
        comp_nids: list[int] = []
        while qh:
            u = qh.popleft()
            comp_nids.append(u)
            pu = phys_from_anchor[u]
            for v, perm_uv in hol_adj[u]:
                cand = tuple(perm_uv[x] for x in pu)
                if v not in seen_nodes:
                    seen_nodes.add(v)
                    phys_from_anchor[v] = cand
                    qh.append(v)
                elif phys_from_anchor[v] != cand:
                    cycle_holonomy_mismatch = True
                    plaquette_mismatch = True
        term_bs = sorted(term_node_to_b[nid] for nid in comp_nids if nid in term_node_to_b)
        epoch_comps.append({
            "anchor": b,
            "term_blocks": term_bs,
            "term_axes": {tb: end_ax_map[tb] for tb in term_bs},
            "term_phys_from_anchor": {tb: phys_from_anchor[term_node_of[tb]] for tb in term_bs},
            "all_blocks": sorted({node_meta[nid][0] for nid in comp_nids}),
        })
    for nid in range(n_nodes):
        if nid in seen_nodes:
            continue
        phys_from_anchor = {nid: tuple(range(n_q))}
        seen_nodes.add(nid)
        qh = deque([nid])
        while qh:
            u = qh.popleft()
            pu = phys_from_anchor[u]
            for v, perm_uv in hol_adj[u]:
                cand = tuple(perm_uv[x] for x in pu)
                if v not in seen_nodes:
                    seen_nodes.add(v)
                    phys_from_anchor[v] = cand
                    qh.append(v)
                elif phys_from_anchor[v] != cand:
                    cycle_holonomy_mismatch = True
                    plaquette_mismatch = True

    active_end_blocks = sorted(end_ax_map)
    comps: list[list[int]] = []
    seen_b: set[int] = set()
    for b in active_end_blocks:
        if b in seen_b:
            continue
        qb = deque([b])
        seen_b.add(b)
        members: list[int] = []
        while qb:
            u = qb.popleft()
            members.append(u)
            for v in sorted(pull_adj[u]):
                if v not in seen_b:
                    seen_b.add(v)
                    qb.append(v)
        comps.append(sorted(members))

    # Per-observable individual pullback so multiple terminal_obs never under-report via product cancellation
    per_obs_max_support = 0
    for ob_b, ob_ax in spec["terminal_obs"]:
        o_sec = ["I"] * blocks
        o_sec[ob_b] = ob_ax
        ob_sup = 1
        for li in range(len(spec["layers"]) - 1, -1, -1):
            ob_sup = max(ob_sup, sum(1 for s in o_sec if s != "I"))
            g = gate_by_layer.get(li)
            if not g:
                continue
            if g[1] == "H":
                gb = g[2]
                if o_sec[gb] == "X":
                    o_sec[gb] = "Z"
                elif o_sec[gb] == "Z":
                    o_sec[gb] = "X"
            elif g[1] in ("S", "SDG"):
                gb = g[2]
                if o_sec[gb] in ("X", "Y"):
                    o_sec[gb] = "Y" if o_sec[gb] == "X" else "X"
                    non_css = True
            elif g[1] == "CX":
                cb, tb, _pm = g[2], g[3], g[4]
                sc, st = o_sec[cb], o_sec[tb]
                if sc != "I" or st != "I":
                    ap = {s for s in (sc, st) if s != "I"}
                    if len(ap) > 1 or "Y" in ap:
                        mixed_sector_cx = True
                    nsc, nst = sc, st
                    if sc in ("X", "Y"):
                        nst = _cx_combine(nst, "X")
                    if st in ("Z", "Y"):
                        nsc = _cx_combine(nsc, "Z")
                    if nsc == "Y" or nst == "Y":
                        non_css = True
                    o_sec[cb], o_sec[tb] = nsc, nst
        ob_sup = max(ob_sup, sum(1 for s in o_sec if s != "I"))
        if ob_sup > per_obs_max_support:
            per_obs_max_support = ob_sup
        for bb, sec in enumerate(o_sec):
            if sec == "Y":
                non_css = True
            elif sec in ("X", "Z") and sec != spec["prep_bases"][bb]:
                prep_meas_mismatch = True

    if raise_on_error:
        if non_css:
            raise ValueError("AFT-NON-CSS-PULLBACK: observable pullback produces Y support on a code block")
        if prep_meas_mismatch:
            raise ValueError("AFT-PREP-MEAS-MISMATCH: observable pullback incompatible with prep/meas bases")
        if mixed_sector_cx:
            raise ValueError("AFT-MIXED-SECTOR-HYPEREDGE: active CX couples X and Z sectors; route via Rule P-B cluster_cert")
        if cycle_holonomy_mismatch:
            raise ValueError("AFT-CYCLE-HOLONOMY-VIOLATION: closed pullback cycle has nontrivial physical holonomy")
        if plaquette_mismatch:
            raise ValueError("AFT-PLAQUETTE-MISALIGNMENT: active CX or H_rot violates canonical plaquette correspondence")

    return {
        "layer_rots": layer_rots,
        "layer_raw_swaps": layer_raw_swaps,
        "pull_adj": pull_adj,
        "comps": comps,
        "epoch_comps": epoch_comps,
        "active_support_by_layer": active_support_by_layer,
        "max_active_support": max(max(active_support_by_layer.values(), default=0), per_obs_max_support),
        "non_css": non_css,
        "mixed_sector_cx": mixed_sector_cx,
        "plaquette_mismatch": plaquette_mismatch,
        "cycle_holonomy_mismatch": cycle_holonomy_mismatch,
        "prep_meas_mismatch": prep_meas_mismatch,
    }


def extract_lop_matching_graph(
    spec: dict[str, Any],
    p: str | int | Fraction = "1/10000",
    *,
    noise_model: str = "IID-Dep",
    noise_rates: dict[str, Any] | None = None,
    mgf_mode: str | None = None,
    split_hyperedges: bool = False,
    single_block_override: bool = False,
    strict_checks: bool = True,
) -> dict[str, Any]:
    """Extract strict graphlike LOP MatchingGraph using RecordModel & certify via matching_peierls."""
    if split_hyperedges:
        raise ValueError("AFT-UNSOUND-HYPEREDGE-SPLIT: hyperedge splitting is forbidden under surface_lop")
    if single_block_override:
        raise ValueError("AFT-LOP-WEIGHT-UNDERCOUNT: overriding multi-block |S(t)|=1 is forbidden")
    if noise_model not in ("IID-Dep", "LS"):
        raise ValueError(f"noise_model must be 'IID-Dep' or 'LS', got {noise_model!r}")

    dec_noise = "depolarizing" if noise_model == "IID-Dep" else "local-stochastic"
    eff_mgf = ("bernoulli" if noise_model == "IID-Dep" else "legacy") if mgf_mode is None else str(mgf_mode).lower()
    if eff_mgf == "bernoulli" and noise_model != "IID-Dep":
        raise ValueError("BERNOULLI-LS-FORBIDDEN: mgf_mode='bernoulli' requires IID-Dep noise")

    p_frac = parse_exact_probability(p, allow_zero=True, allow_one=False, max_half=True)
    rates_map = _parse_rates_map(noise_rates)

    d = int(spec["d"])
    blocks = int(spec["blocks"])
    stride = int(spec["stride"])
    gate_by_layer = {g[0]: g for g in spec["epoch_gates"]}
    se_layers = {rec[6] for rec in spec["recs"] if rec[0] == "SE"}

    pb = analyze_active_epoch_pullback(spec, raise_on_error=strict_checks)
    layer_rots = pb["layer_rots"]
    epoch_comps = pb["epoch_comps"]

    if int(spec.get("se_rounds_count", 0)) < 1 and strict_checks:
        raise ValueError("AFT-DISTANCE-COLLAPSE: surface_lop requires r_se >= 1 SE rounds per active epoch")

    se_by_phys: dict[tuple[int, int, str, frozenset[int]], int] = {}
    for r_i, rec in enumerate(spec["recs"]):
        if rec[0] == "SE":
            _, _, _, b, p_idx, ax, li, _ = rec
            rk = layer_rots[li][b] if spec.get("se_follows_rot", True) else 0
            _, _, cells = spec["plaqs"][p_idx]
            supp = frozenset(
                rot_rc(q // d, q % d, d, rk)[0] * d + rot_rc(q // d, q % d, d, rk)[1]
                for q in cells.values()
            )
            se_by_phys[(li, b, ax, supp)] = r_i

    final_by_phys: dict[int, dict[int, tuple[str, int]]] = {b: {} for b in range(blocks)}
    for r_i, rec in enumerate(spec["recs"]):
        if rec[0] == "FINAL":
            _, _, _, b, qp, ax, _, _ = rec
            final_by_phys[b][qp] = (ax, r_i)

    end_ax_map: dict[int, str] = {b: ax for b, ax in spec["terminal_obs"]}
    cr_end = spec["final_rots"]
    transport_map: dict[int, tuple[int, tuple[int, ...]]] = {}
    can_transport = not (
        pb["plaquette_mismatch"]
        or pb["cycle_holonomy_mismatch"]
        or pb["mixed_sector_cx"]
        or pb["non_css"]
        or pb["prep_meas_mismatch"]
    )
    if can_transport:
        for ecomp in epoch_comps:
            b0 = ecomp["anchor"]
            ax0 = ecomp["term_axes"][b0]
            eff_rk0 = (cr_end[b0] - (1 if ax0 == "X" else 0)) % 4
            for tb in ecomp["term_blocks"]:
                transport_map[tb] = (eff_rk0, ecomp["term_phys_from_anchor"][tb])

    # SPEC.md ERRATUM 6: iterate Condition 4 LOP sheet seeds over `epoch_comps`
    detectors: list[list[int]] = []
    for ecomp in epoch_comps:
        term_bs = ecomp["term_blocks"]
        if not term_bs:
            continue
        seeds = (
            [[b] for b in term_bs]
            if (pb["mixed_sector_cx"] and len({end_ax_map[b] for b in term_bs}) > 1)
            else [term_bs]
        )
        for seed in seeds:
            for pax, _, cells in spec["plaqs"]:
                if pax != "Z":
                    continue
                active: dict[int, tuple[str, set[frozenset[int]]]] = {}
                final_recs: list[int] = []
                for b in seed:
                    ax_b = end_ax_map[b]
                    if b in transport_map:
                        eff_rk0, perm_b = transport_map[b]
                        supp0 = (
                            rot_rc(q // d, q % d, d, eff_rk0)[0] * d
                            + rot_rc(q // d, q % d, d, eff_rk0)[1]
                            for q in cells.values()
                        )
                        supp_b = frozenset(perm_b[q0] for q0 in supp0)
                    else:
                        eff_rk = (cr_end[b] - (1 if ax_b == "X" else 0)) % 4
                        supp_b = frozenset(
                            rot_rc(q // d, q % d, d, eff_rk)[0] * d
                            + rot_rc(q // d, q % d, d, eff_rk)[1]
                            for q in cells.values()
                        )
                    active[b] = (ax_b, {supp_b})
                    for qp in supp_b:
                        if qp in final_by_phys[b] and final_by_phys[b][qp][0] == ax_b:
                            final_recs.append(final_by_phys[b][qp][1])
                prev: list[int] | None = final_recs if final_recs else None
                for li in range(len(spec["layers"]) - 1, -1, -1):
                    if li in se_layers and active:
                        cur_r: list[int] = []
                        ok_all = True
                        for b, (ax_b, supps) in sorted(active.items()):
                            for sb in sorted(supps, key=lambda s: tuple(sorted(s))):
                                r_hit = se_by_phys.get((li, b, ax_b, sb))
                                if r_hit is None:
                                    ok_all = False
                                    break
                                cur_r.append(r_hit)
                            if not ok_all:
                                break
                        if ok_all and cur_r:
                            if prev is not None:
                                detectors.append(sorted(set(prev) ^ set(cur_r)))
                            prev = cur_r
                    g = gate_by_layer.get(li)
                    if not g:
                        continue
                    if g[1] == "H" and g[2] in active:
                        ax_b, supps = active[g[2]]
                        active[g[2]] = ("Z" if ax_b == "X" else "X", supps)
                    elif g[1] == "CX":
                        cb, tb, pm = g[2], g[3], g[4]
                        invp = {v % stride: k % stride for k, v in pm.items()}
                        fwdp = {k % stride: v % stride for k, v in pm.items()}
                        if tb in active and active[tb][0] == "Z":
                            mapped = {frozenset(invp.get(q, q) for q in sb) for sb in active[tb][1]}
                            if cb in active:
                                if active[cb][0] == "Z":
                                    new_s = active[cb][1] ^ mapped
                                    if new_s:
                                        active[cb] = ("Z", new_s)
                                    else:
                                        del active[cb]
                            else:
                                active[cb] = ("Z", mapped)
                        if cb in active and active[cb][0] == "X":
                            mapped = {frozenset(fwdp.get(q, q) for q in sb) for sb in active[cb][1]}
                            if tb in active:
                                if active[tb][0] == "X":
                                    new_s = active[tb][1] ^ mapped
                                    if new_s:
                                        active[tb] = ("X", new_s)
                                    else:
                                        del active[tb]
                            else:
                                active[tb] = ("X", mapped)
                if prev is not None and active:
                    if all(spec["prep_bases"][b] == ax_b for b, (ax_b, _) in active.items()):
                        detectors.append(sorted(set(prev)))

    circ = Circuit(spec["layers"], detectors=detectors, observables=[list(spec["obs_recs"])], outputs=[], name=spec["name"])
    try:
        rm = RecordModel(circ)
    except ValueError as exc:
        if strict_checks:
            raise ValueError(f"AFT-PLAQUETTE-MISALIGNMENT: non-deterministic LOP circuit ({exc})") from exc
        return {
            "name": spec["name"],
            "deterministic": False,
            "error": str(exc),
            "comps": pb["comps"],
            "epoch_comps": epoch_comps,
            "non_css": pb["non_css"],
            "mixed_sector_cx": pb["mixed_sector_cx"],
            "plaquette_mismatch": pb["plaquette_mismatch"],
            "cycle_holonomy_mismatch": pb["cycle_holonomy_mismatch"],
            "prep_meas_mismatch": pb["prep_meas_mismatch"],
        }

    max_wdet = 0
    edge_probs_acc: dict[tuple[int, int, int], Fraction] = {}
    edge_wit: dict[tuple[int, int, int], list[Any]] = {}
    undet_prob_acc = Fraction(0, 1)
    nd = int(rm.nd)

    for loc_idx, group in enumerate(rm.groups):
        k_modes = len(group)
        if k_modes == 0:
            continue
        loc_op = rm.locations[loc_idx][2]
        loc_p = rates_map[_loc_op_rate_class(loc_op)] if rates_map is not None else p_frac
        loc_ec: dict[tuple[int, int, int], int] = {}
        loc_u = False
        for lbl in sorted(group):
            sig = int(group[lbl])
            df = sig & rm.mask
            of = (sig >> nd) & 1
            wd = df.bit_count()
            if wd > max_wdet:
                max_wdet = wd
            if wd == 0:
                if of == 1:
                    loc_u = True
            elif wd == 1:
                ek = (-1, df.bit_length() - 1, of)
                loc_ec[ek] = loc_ec.get(ek, 0) + 1
                edge_wit.setdefault(ek, [loc_idx, lbl])
            elif wd == 2:
                b0 = (df & -df).bit_length() - 1
                b1 = (df ^ (1 << b0)).bit_length() - 1
                ek = (min(b0, b1), max(b0, b1), of)
                loc_ec[ek] = loc_ec.get(ek, 0) + 1
                edge_wit.setdefault(ek, [loc_idx, lbl])
        for ek, cnt in loc_ec.items():
            # Under LS, full loc_p per location touching ek (never divide by k_modes)
            w_loc = Fraction(cnt, k_modes) if noise_model == "IID-Dep" else Fraction(1, 1)
            edge_probs_acc[ek] = edge_probs_acc.get(ek, Fraction(0, 1)) + w_loc * loc_p
        if loc_u:
            u_w = Fraction(1, k_modes) if noise_model == "IID-Dep" else Fraction(1, 1)
            undet_prob_acc += u_w * loc_p

    if max_wdet > 2:
        if strict_checks:
            raise ValueError(f"NON-GRAPHLIKE-MECHANISM: max_wdet={max_wdet} > 2 under LOP extraction")
        return {
            "name": spec["name"],
            "deterministic": True,
            "graphlike": False,
            "max_wdet": max_wdet,
            "comps": pb["comps"],
            "epoch_comps": epoch_comps,
            "non_css": pb["non_css"],
            "mixed_sector_cx": pb["mixed_sector_cx"],
            "plaquette_mismatch": pb["plaquette_mismatch"],
            "cycle_holonomy_mismatch": pb["cycle_holonomy_mismatch"],
            "prep_meas_mismatch": pb["prep_meas_mismatch"],
        }

    edge_probs = {k: min(Fraction(1, 1), v) for k, v in sorted(edge_probs_acc.items())}
    undet_prob = min(Fraction(1, 1), undet_prob_acc)
    # MatchingGraph contract: edge_witness must include every key in edge_probs
    edge_wit_full = {k: ([edge_wit[k]] if k in edge_wit else []) for k in edge_probs}
    mg = MatchingGraph(
        name=spec["name"],
        num_detectors=nd,
        edge_probs=edge_probs,
        undetectable_logical_prob=undet_prob,
        edge_witness=edge_wit_full,
        undetectable_witness=[],
        num_locations=len(rm.locations),
        noise_model=dec_noise,
        sector="LOP",
        obs_index=0,
        circuit_sha256=circ.sha256(),
    )
    res_mp = certify_matching_peierls(mg, mgf_mode=eff_mgf)
    raw_d_circ = res_mp["d_circ"]
    d_circ = 0 if raw_d_circ is None else int(raw_d_circ)
    if strict_checks and d_circ < d:
        raise ValueError(f"AFT-DISTANCE-COLLAPSE: circuit distance d_circ={d_circ} < d={d}")

    rho_ub_frac = Fraction(res_mp.get("rho_ub_exact", res_mp.get("rho_ub", "0")))
    ler_hi_frac = Fraction(res_mp["ler_hi_exact"])

    return {
        "name": spec["name"],
        "deterministic": True,
        "graphlike": True,
        "max_wdet": max_wdet,
        "d_circ": d_circ,
        "nd": nd,
        "edges": len(edge_probs),
        "num_locations": len(rm.locations),
        "ticks": len(circ.ticks),
        "comps": pb["comps"],
        "epoch_comps": epoch_comps,
        "max_active_support": pb["max_active_support"],
        "ler_hi": ler_hi_frac,
        "rho_ub": rho_ub_frac,
        "tail_ub": ler_hi_frac,
        "subthreshold": bool(res_mp["subthreshold_condition_met"]),
        "non_css": pb["non_css"],
        "mixed_sector_cx": pb["mixed_sector_cx"],
        "plaquette_mismatch": pb["plaquette_mismatch"],
        "cycle_holonomy_mismatch": pb["cycle_holonomy_mismatch"],
        "prep_meas_mismatch": pb["prep_meas_mismatch"],
        "mg": mg,
        "circuit": circ,
        "peierls_res": res_mp,
    }


def certify_lop_circuit(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify an AFT surface-LOP circuit JSON spec and return canonical `ftqc_aft-circuit-1` receipt."""
    if not isinstance(spec, dict):
        raise ValueError("circuit spec must be a dict")
    d = int(spec["distance"])
    blocks = int(spec.get("blocks", 1))
    prep_bases = list(spec.get("prep_bases", ["Z"] * blocks))
    ops = [tuple(x) for x in spec.get("ops", [("SE", 1)])]
    meas_bases = list(spec.get("meas_bases", ["Z"] * blocks))
    terminal_obs = [(int(b), str(ax)) for b, ax in spec.get("terminal_obs", [(0, "Z")])]
    noise_model = str(spec.get("noise_model", "IID-Dep"))
    p_val = spec.get("physical_p", "1/10000")

    cspec = build_aft_surface_circuit(
        d,
        blocks,
        prep_bases,
        ops,
        meas_bases,
        terminal_obs,
        bad_hooks=bool(spec.get("bad_hooks", False)),
        tracked_coords=bool(spec.get("tracked_coords", True)),
        se_follows_rot=bool(spec.get("se_follows_rot", True)),
        raw_h_no_perm=bool(spec.get("raw_h_no_perm", False)),
        transpose_cx=bool(spec.get("transpose_cx", False)),
        phys_cx180=bool(spec.get("phys_cx180", False)),
        transport_obs=bool(spec.get("transport_obs", True)),
        with_spectator_idles=bool(spec.get("with_spectator_idles", True)),
        name=str(spec.get("name", f"aft_surface_d{d}_b{blocks}")),
    )
    res = extract_lop_matching_graph(
        cspec,
        p=p_val,
        noise_model=noise_model,
        noise_rates=spec.get("noise_rates"),
        mgf_mode=spec.get("mgf_mode"),
        split_hyperedges=bool(spec.get("split_hyperedges", False)),
        single_block_override=bool(spec.get("single_block_override", False)),
        strict_checks=bool(spec.get("strict_checks", True)),
    )
    mg: MatchingGraph = res["mg"]
    out: dict[str, Any] = {
        "schema": SCHEMA_CIRCUIT,
        "input_sha256": digest(spec),
        "bootloops": bootloops_provenance("ftqc_aft", dependencies=("ftqc_codes", "ftqc_faults", "ftqc_decoders")),
        "result": {
            "status": "proved",
            "name": res["name"],
            "distance": d,
            "blocks": blocks,
            "r_se": int(spec.get("r_se", cspec["se_rounds_count"])),
            "active_support_size": res["max_active_support"],
            "noise_model": noise_model,
            "physical_p": str(parse_exact_probability(p_val, allow_zero=True, allow_one=False, max_half=True)),
            "d_circ": res["d_circ"],
            "max_wdet": res["max_wdet"],
            "num_detectors": res["nd"],
            "num_edges": res["edges"],
            "num_locations": res["num_locations"],
            "window_ticks": res["ticks"],
            "physical_qubits_per_block": int(cspec["stride"]),
            "subthreshold": res["subthreshold"],
            "ler_hi_exact": _rat_str(res["ler_hi"]),
            "ler_hi_upper": _rat_up_str(res["ler_hi"]),
            "rho_ub_exact": _rat_str(res["rho_ub"]),
            "rho_ub_upper": _rat_up_str(res["rho_ub"]),
            "circuit_sha256": mg.circuit_sha256,
        },
    }
    if bool(spec.get("include_witness", False)):
        out["witness"] = {
            "kind": "matching_graph_exact",
            "num_detectors": mg.num_detectors,
            "undetectable_logical_prob": _rat_str(mg.undetectable_logical_prob),
            "edges": [
                [u, v, obs, _rat_str(prob)]
                for (u, v, obs), prob in sorted(mg.edge_probs.items())
            ],
        }
    return out
