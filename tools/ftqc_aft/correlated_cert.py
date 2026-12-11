"""Correlated global/causal decoding certificates (`AFT-3-v6`, `Rule P-A / P-B`).

Implements:
  - Exact rational Resolvent Sub-Harmonic CW Partition (`1 + T_glob u <= u`) for
    global/causal equal-weight LOP MWPM across arbitrary overlapping buffered windows
    and heterogeneous per-location `IID-Dep`/`LS` rates
  - $O(K)$ seam-pinned periodic template certificate verification
  - Exact algebraic witness verification (`verify_stored_aft_witness`)
  - `Rule P-B` unsplit hypergraph routing exclusively through `ftqc_decoders.cluster_cert`
    while strictly forbidding `hypergraph_peierls` (`AFT-MWD-CEILING-FORBIDDEN`).

Zero IEEE-754 floats and zero ast.Div operators.
"""

from __future__ import annotations

from fractions import Fraction
import math
from typing import Any

from ftqc_compose.tails import SIG, up
from ftqc_decoders.cluster_cert import (
    RefusalError as ClusterRefusal,
    certify_cluster_peierls,
    problem_from_circuit_for_cluster,
    require_local_decoder,
)
from ftqc_decoders.decimal_bounds import parse_exact_probability
from ftqc_decoders.dem import DecodingProblem
from ftqc_decoders.matching_peierls import (
    MatchingGraph,
    certify_matching_peierls,
    verify_collatz_wielandt_witness,
)
from ftqc_faults.audit.circuit import Circuit

from .circuits import build_aft_qldpc_gadget_circuit, build_aft_surface_circuit
from .lop_projector import _loc_op_rate_class, _parse_rates_map


def _ceil_div(num: int, den: int) -> int:
    if den <= 0:
        raise ValueError("denominator must be positive")
    return (num + den - 1) // den


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    if den == 0:
        raise ZeroDivisionError("division by zero")
    return Fraction(num.numerator * den.denominator, num.denominator * den.numerator)


def _rat_str(val: Fraction) -> str:
    return f"{val.numerator}/{val.denominator}"


def _rat_up_str(val: Fraction) -> str:
    return "0" if val == 0 else str(up(val, SIG))


def check_forbidden_mwd_ceiling(obj: Any, path: str = "spec") -> None:
    """Recursively refuse `hypergraph_peierls` or `optimal_mwd_theoretical_ceiling` (`C101`)."""
    banned = {"hypergraph_peierls", "optimal_mwd_theoretical_ceiling"}
    if isinstance(obj, dict):
        for k, v in obj.items():
            if str(k) in banned:
                raise ValueError(f"AFT-MWD-CEILING-FORBIDDEN: forbidden key {k!r} at {path}")
            if isinstance(v, str) and v in banned:
                raise ValueError(f"AFT-MWD-CEILING-FORBIDDEN: forbidden value {v!r} at {path}.{k}")
            check_forbidden_mwd_ceiling(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            if isinstance(item, str) and item in banned:
                raise ValueError(f"AFT-MWD-CEILING-FORBIDDEN: forbidden item {item!r} at {path}[{idx}]")
            check_forbidden_mwd_ceiling(item, f"{path}[{idx}]")


def certify_windowed_global_cw(
    full_mg: MatchingGraph,
    window_specs: list[dict[str, Any]],
    *,
    s: Fraction = Fraction(30, 1),
    mgf_mode: str = "bernoulli",
    l_cap: int = 16,
    seam_pinned: bool = False,
) -> dict[str, Any]:
    """AFT-3-v6 Part A Resolvent Sub-Harmonic CW Partition certificate for Global/Causal MWPM."""
    if s <= Fraction(1, 1):
        raise ValueError(f"Chernoff parameter s must be > 1, got {s}")
    if l_cap < 2:
        raise ValueError(f"l_cap must be >= 2, got {l_cap}")
    mgf_norm = mgf_mode.lower()
    if mgf_norm not in ("bernoulli", "legacy"):
        raise ValueError(f"Unknown mgf_mode {mgf_mode!r}")
    if mgf_norm == "bernoulli" and full_mg.noise_model != "depolarizing":
        raise ValueError("BERNOULLI-LS-FORBIDDEN: mgf_mode='bernoulli' requires depolarizing noise")

    if not window_specs:
        raise ValueError("AFT-UNPAID-WINDOW-CUT: window_specs cannot be empty")

    all_full_edges = set(full_mg.edge_probs.keys())
    owned_union: set[tuple[int, int, int]] = set()
    for ws in window_specs:
        if "buffer_rounds" in ws and "distance" in ws:
            if int(ws["buffer_rounds"]) < int(ws["distance"]) and (
                bool(ws.get("has_open_seam", False)) or bool(ws.get("leaf_nodes"))
            ):
                raise ValueError(
                    f"AFT-UNPAID-WINDOW-CUT: window {ws.get('name', '')!r} buffer_rounds="
                    f"{ws['buffer_rounds']} < distance={ws['distance']}"
                )
        ce = set(ws["commit_edges"])
        if owned_union & ce:
            raise ValueError("AFT-UNPAID-WINDOW-CUT: window commit_edges overlap")
        owned_union |= ce
    if owned_union != all_full_edges:
        raise ValueError("AFT-UNPAID-WINDOW-CUT: commit_edges do not disjointly partition all global edges")

    t = s * s

    def _edge_a(q: Fraction) -> Fraction:
        w = (Fraction(1, 1) - q + q * t) if mgf_norm == "bernoulli" else (Fraction(1, 1) + q * t)
        return _frac_div(w, s)

    a_glob = {ek: _edge_a(q) for ek, q in full_mg.edge_probs.items()}
    dir_states: list[tuple[int, int, tuple[int, int, int]]] = []
    out_from_v: dict[int, list[tuple[int, int, tuple[int, int, int]]]] = {}
    for ek in sorted(all_full_edges):
        u, v, _ = ek
        if u == -1:
            dir_states.extend([(-1, v, ek), (v, -1, ek)])
            out_from_v.setdefault(v, []).append((v, -1, ek))
        else:
            dir_states.extend([(u, v, ek), (v, u, ek)])
            out_from_v.setdefault(u, []).append((u, v, ek))
            out_from_v.setdefault(v, []).append((v, u, ek))

    idx_glob = {st: i for i, st in enumerate(dir_states)}
    n_st = len(dir_states)
    nbrs: list[list[tuple[int, Fraction]]] = [[] for _ in range(n_st)]
    for i, (_u, v, ek) in enumerate(dir_states):
        if v == -1:
            continue
        for st_n in out_from_v.get(v, ()):
            if st_n[2] != ek:
                nbrs[i].append((idx_glob[st_n], a_glob[st_n[2]]))

    seam_idxs: list[int] = []
    if seam_pinned:
        seam_edges: set[tuple[int, int, int]] = set()
        for ws in window_specs:
            seam_edges.update(ws.get("seam_edges", ()))
        if seam_edges:
            seam_idxs = [i for i, st in enumerate(dir_states) if st[2] in seam_edges]

    # Solve u >= 1 + T u via exact integer upward fixed-point iteration (+ monotone seam projection)
    scale_shift = 30
    scale_base = 1 << scale_shift
    u_int = [scale_base] * n_st
    a_scaled = [
        [_ceil_div((a_val * scale_base).numerator, (a_val * scale_base).denominator) for _, a_val in adj]
        for adj in nbrs
    ]
    diverged = False
    for _ in range(60):
        v_int = [scale_base] * n_st
        for i in range(n_st):
            if nbrs[i]:
                tot = sum(a_sc * u_int[j] for (j, _), a_sc in zip(nbrs[i], a_scaled[i]))
                v_int[i] = scale_base + _ceil_div(tot, scale_base)
        if seam_idxs:
            c0_int = max(v_int[i] for i in seam_idxs)
            for i in seam_idxs:
                v_int[i] = c0_int
        if max(v_int, default=scale_base) > (scale_base << 40):
            diverged = True
            break
        if v_int == u_int:
            break
        u_int = v_int

    if diverged:
        return {
            "certified": False,
            "rho_glob": Fraction(1, 1),
            "eps_local_sum": Fraction(1, 1),
            "eps_escape_sum": Fraction(0, 1),
            "bound": Fraction(1, 1),
            "windows": [
                {
                    "name": ws["name"],
                    "d_circ": certify_matching_peierls(ws["local_mg"], mgf_mode=mgf_norm)["d_circ"],
                    "eps_local": Fraction(1, 1),
                    "eps_escape_tail": Fraction(0, 1),
                }
                for ws in window_specs
            ],
        }

    u_rat = [Fraction(val + max(1, val >> 10), scale_base) for val in u_int]
    if seam_idxs:
        c0_rat = max(u_rat[i] for i in seam_idxs)
        for i in seam_idxs:
            u_rat[i] = c0_rat

    tu_rat = [Fraction(0, 1)] * n_st
    rho_glob = Fraction(0, 1)
    for i in range(n_st):
        if nbrs[i]:
            tu = sum((a_val * u_rat[j] for j, a_val in nbrs[i]), Fraction(0, 1))
            tu_rat[i] = tu
            if Fraction(1, 1) + tu > u_rat[i]:
                return {
                    "certified": False,
                    "rho_glob": Fraction(1, 1),
                    "eps_local_sum": Fraction(1, 1),
                    "eps_escape_sum": Fraction(0, 1),
                    "bound": Fraction(1, 1),
                    "windows": [
                        {
                            "name": ws["name"],
                            "d_circ": certify_matching_peierls(ws["local_mg"], mgf_mode=mgf_norm)["d_circ"],
                            "eps_local": Fraction(1, 1),
                            "eps_escape_tail": Fraction(0, 1),
                        }
                        for ws in window_specs
                    ],
                }
            r_i = _frac_div(tu, u_rat[i])
            if r_i > rho_glob:
                rho_glob = r_i

    dp_shift = 60
    dp_base = 1 << dp_shift

    def _to_up(fr: Fraction) -> int:
        return _ceil_div((fr * dp_base).numerator, (fr * dp_base).denominator)

    a_glob_up = {ek: _to_up(val) for ek, val in a_glob.items()}
    window_reports: list[dict[str, Any]] = []
    total_local = Fraction(0, 1)
    total_escape = Fraction(0, 1)

    for ws in window_specs:
        lmg: MatchingGraph = ws["local_mg"]
        res_loc = certify_matching_peierls(lmg, mgf_mode=mgf_norm)
        eps_loc = Fraction(res_loc["ler_hi_exact"])
        total_local += eps_loc
        leaf_nodes = set(ws["leaf_nodes"])
        vmap = ws["local_to_global_v"]

        int_edges_glob: set[tuple[int, int, int]] = set()
        for u_l, v_l, of_l in lmg.edge_probs:
            if u_l in leaf_nodes or v_l in leaf_nodes:
                continue
            ug = -1 if u_l == -1 else vmap[u_l]
            vg = -1 if v_l == -1 else vmap[v_l]
            gek = (
                (-1, vg if ug == -1 else ug, of_l)
                if (ug == -1 or vg == -1)
                else (min(ug, vg), max(ug, vg), of_l)
            )
            int_edges_glob.add(gek)
        if not set(ws["commit_edges"]) <= int_edges_glob:
            raise ValueError(
                f"AFT-UNPAID-WINDOW-CUT: window {ws['name']!r} commit_edges not contained in E_int(W_m)"
            )

        cur_dp: dict[tuple[int, int, tuple[int, int, int]], int] = {}
        for gek in sorted(ws["commit_edges"]):
            ug_e, vg_e, _ = gek
            if ug_e == -1 and vg_e == -1:
                continue
            orients = (
                [(-1, vg_e)]
                if ug_e == -1
                else ([(ug_e, vg_e), (vg_e, ug_e)] if vg_e != -1 else [(-1, ug_e)])
            )
            for x_g, y_g in orients:
                if y_g == -1:
                    continue
                opp = Fraction(1, 1) if x_g == -1 else u_rat[idx_glob[(y_g, x_g, gek)]]
                st_g = (x_g, y_g, gek)
                cur_dp[st_g] = cur_dp.get(st_g, 0) + _to_up(opp * a_glob[gek])

        eps_esc = Fraction(0, 1)
        for _step in range(1, l_cap):
            nxt_dp: dict[tuple[int, int, tuple[int, int, int]], int] = {}
            for (_p_g, z_g, pek), wt_up in cur_dp.items():
                for st_n in out_from_v.get(z_g, ()):
                    _, nz_g, nek = st_n
                    if nek == pek:
                        continue
                    if nek not in int_edges_glob:
                        # First exit outside E_int(W_m): covers L'=0 bulk returns via u[st_n]
                        tail_node = Fraction(1, 1) if nz_g == -1 else u_rat[idx_glob[st_n]]
                        eps_esc += Fraction(wt_up, dp_base) * a_glob[nek] * tail_node
                    elif nz_g != -1:
                        prod_up = _ceil_div(wt_up * a_glob_up[nek], dp_base)
                        nxt_dp[st_n] = nxt_dp.get(st_n, 0) + prod_up
            cur_dp = nxt_dp
            if not cur_dp:
                break
        for st_g, wt_up in cur_dp.items():
            eps_esc += Fraction(wt_up, dp_base) * tu_rat[idx_glob[st_g]]

        total_escape += eps_esc
        window_reports.append({
            "name": ws["name"],
            "d_circ": int(res_loc["d_circ"] or 0),
            "eps_local": eps_loc,
            "eps_escape_tail": eps_esc,
        })

    bound = min(Fraction(1, 1), total_local + total_escape + full_mg.undetectable_logical_prob)
    return {
        "certified": True,
        "rho_glob": rho_glob,
        "eps_local_sum": total_local,
        "eps_escape_sum": total_escape,
        "bound": bound,
        "windows": window_reports,
        "resolvent_witness": {
            "s": _rat_str(s),
            "mgf_mode": mgf_norm,
            "u_rat": [_rat_str(val) for val in u_rat],
        },
    }


def verify_resolvent_witness(
    full_mg: MatchingGraph,
    s: Fraction,
    u_rat: list[Fraction],
    *,
    mgf_mode: str = "bernoulli",
) -> Fraction:
    """Independently check Resolvent Sub-Harmonic inequalities `1 + T_glob u <= u` and return `rho_glob`."""
    if s <= Fraction(1, 1):
        raise ValueError("AFT-RESOLVENT-UNVERIFIED: s must be > 1")
    mgf_norm = mgf_mode.lower()
    if mgf_norm == "bernoulli" and full_mg.noise_model != "depolarizing":
        raise ValueError("BERNOULLI-LS-FORBIDDEN: Bernoulli resolvent requires depolarizing noise")
    t = s * s
    all_full_edges = set(full_mg.edge_probs.keys())
    dir_states: list[tuple[int, int, tuple[int, int, int]]] = []
    out_from_v: dict[int, list[tuple[int, int, tuple[int, int, int]]]] = {}
    a_glob: dict[tuple[int, int, int], Fraction] = {}
    for ek in sorted(all_full_edges):
        q = full_mg.edge_probs[ek]
        w = (Fraction(1, 1) - q + q * t) if mgf_norm == "bernoulli" else (Fraction(1, 1) + q * t)
        a_glob[ek] = _frac_div(w, s)
        u, v, _ = ek
        if u == -1:
            dir_states.extend([(-1, v, ek), (v, -1, ek)])
            out_from_v.setdefault(v, []).append((v, -1, ek))
        else:
            dir_states.extend([(u, v, ek), (v, u, ek)])
            out_from_v.setdefault(u, []).append((u, v, ek))
            out_from_v.setdefault(v, []).append((v, u, ek))

    if len(u_rat) != len(dir_states):
        raise ValueError(
            f"AFT-RESOLVENT-UNVERIFIED: witness length {len(u_rat)} != directed edge count {len(dir_states)}"
        )
    idx_glob = {st: i for i, st in enumerate(dir_states)}
    rho_glob = Fraction(0, 1)
    for i, (_u, v, ek) in enumerate(dir_states):
        if u_rat[i] < Fraction(1, 1):
            raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: u[{i}]={u_rat[i]} < 1")
        if v == -1:
            continue
        tu = Fraction(0, 1)
        for st_n in out_from_v.get(v, ()):
            if st_n[2] != ek:
                tu += a_glob[st_n[2]] * u_rat[idx_glob[st_n]]
        if Fraction(1, 1) + tu > u_rat[i]:
            raise ValueError(
                f"AFT-RESOLVENT-UNVERIFIED: sub-harmonic inequality violated at {i}: 1+{tu} > {u_rat[i]}"
            )
        r_i = _frac_div(tu, u_rat[i])
        if r_i > rho_glob:
            rho_glob = r_i
    return rho_glob


def _certify_surface_cw_single_sector(
    *,
    sector_axis: str,
    d: int,
    num_rounds: int,
    commit_ends: list[int],
    buffer_rounds: int,
    p: str | int | Fraction,
    noise_model: str,
    mgf_mode: str | None,
    s: Fraction | None,
    l_cap: int | None,
    seam_pinned: bool,
) -> dict[str, Any]:
    """Build and CW-certify a multi-window single-sector (Z or X) memory partition using AFT-3-v6."""
    if buffer_rounds < d:
        raise ValueError(f"AFT-UNPAID-WINDOW-CUT: buffer_rounds={buffer_rounds} < d={d}")
    if noise_model not in ("IID-Dep", "LS"):
        raise ValueError(f"noise_model must be 'IID-Dep' or 'LS', got {noise_model!r}")
    eff_mgf = ("bernoulli" if noise_model == "IID-Dep" else "legacy") if mgf_mode is None else mgf_mode.lower()
    if eff_mgf == "bernoulli" and noise_model != "IID-Dep":
        raise ValueError("BERNOULLI-LS-FORBIDDEN: Bernoulli requires IID-Dep")

    ax_s = sector_axis.upper()
    if ax_s not in ("Z", "X"):
        raise ValueError(f"CW sector_axis must be 'Z' or 'X', got {sector_axis!r}")
    p_frac = parse_exact_probability(p, allow_zero=True, allow_one=False, max_half=True)
    sp = build_aft_surface_circuit(
        d,
        1,
        [ax_s],
        [("SE", num_rounds)],
        [ax_s],
        [(0, ax_s)],
        with_spectator_idles=True,
        name=f"cw_mem{num_rounds}_d{d}_{ax_s.lower()}",
    )
    from ftqc_faults.audit.record_model import RecordModel

    sls = sorted({rec[6] for rec in sp["recs"] if rec[0] == "SE"})
    sec_se: dict[int, dict[int, int]] = {}
    sec_f: dict[int, int] = {}
    for ri, rec in enumerate(sp["recs"]):
        if rec[0] == "SE" and rec[5] == ax_s:
            sec_se.setdefault(sls.index(rec[6]), {})[rec[4]] = ri
        elif rec[0] == "FINAL" and rec[5] == ax_s:
            sec_f[rec[4]] = ri
    sp_plaqs = [(i, cells) for i, (ax, _, cells) in enumerate(sp["plaqs"]) if ax == ax_s]
    dets: list[list[int]] = []
    d_rnd: list[int] = []
    for i, _ in sp_plaqs:
        dets.append([sec_se[0][i]])
        d_rnd.append(0)
    for ri in range(1, num_rounds):
        for i, _ in sp_plaqs:
            dets.append([sec_se[ri - 1][i], sec_se[ri][i]])
            d_rnd.append(ri)
    for i, cells in sp_plaqs:
        dets.append([sec_se[num_rounds - 1][i]] + [sec_f[q] for q in cells.values()])
        d_rnd.append(num_rounds)
    circ = Circuit(sp["layers"], detectors=dets, observables=[list(sp["obs_recs"])], outputs=[], name=sp["name"])
    rm = RecordModel(circ)
    ew: dict[tuple[int, int, int], Fraction] = {}
    ewit: dict[tuple[int, int, int], list[Any]] = {}
    for li, grp in enumerate(rm.groups):
        km = len(grp)
        if km == 0:
            continue
        loc_ec: dict[tuple[int, int, int], int] = {}
        for lbl in sorted(grp):
            sig = int(grp[lbl])
            df = sig & rm.mask
            of = (sig >> int(rm.nd)) & 1
            wd = df.bit_count()
            if wd == 0:
                continue
            if wd == 1:
                ek = (-1, df.bit_length() - 1, of)
            elif wd == 2:
                b0 = (df & -df).bit_length() - 1
                b1 = (df ^ (1 << b0)).bit_length() - 1
                ek = (min(b0, b1), max(b0, b1), of)
            else:
                raise ValueError(f"NON-GRAPHLIKE-MECHANISM: w_det={wd} in surface CW circuit")
            loc_ec[ek] = loc_ec.get(ek, 0) + 1
            ewit.setdefault(ek, [li, lbl])
        for ek, cnt in loc_ec.items():
            w_loc = Fraction(cnt, km) if noise_model == "IID-Dep" else Fraction(1, 1)
            ew[ek] = ew.get(ek, Fraction(0, 1)) + w_loc

    dec_noise = "depolarizing" if noise_model == "IID-Dep" else "local-stochastic"
    edge_probs = {k: min(Fraction(1, 1), v * p_frac) for k, v in sorted(ew.items())}
    mg_full = MatchingGraph(
        sp["name"],
        len(dets),
        edge_probs,
        Fraction(0, 1),
        {k: [ewit[k]] for k in edge_probs},
        [],
        len(rm.locations),
        dec_noise,
        ax_s,
        0,
        circuit_sha256=circ.sha256(),
    )

    cuts = sorted(commit_ends)
    if not cuts or cuts[-1] != num_rounds:
        cuts = [c for c in cuts if c < num_rounds] + [num_rounds]
    ranges: list[tuple[int, int]] = []
    prev_c = -1
    for c_hi in cuts:
        ranges.append((prev_c + 1, c_hi))
        prev_c = c_hi

    wspecs: list[dict[str, Any]] = []
    for idx, (c_lo, c_hi) in enumerate(ranges):
        w_lo = 0 if idx == 0 else max(0, c_lo - buffer_rounds)
        w_hi = num_rounds if idx == len(ranges) - 1 else min(num_rounds, c_hi + buffer_rounds)
        w_ids = [i for i, r_v in enumerate(d_rnd) if w_lo <= r_v <= w_hi]
        w_map = {orig: i for i, orig in enumerate(w_ids)}
        lfs: dict[int, int] = {}
        ew_w: dict[tuple[int, int, int], Fraction] = {}
        c_es: set[tuple[int, int, int]] = set()
        seam_es: set[tuple[int, int, int]] = set()
        for ekg, qg in mg_full.edge_probs.items():
            ug, vg, og = ekg
            rmax = max(d_rnd[x] for x in (ug, vg) if x != -1)
            if c_lo <= rmax <= c_hi:
                c_es.add(ekg)
            ins = [x for x in (ug, vg) if x in w_map]
            outs = [x for x in (ug, vg) if x != -1 and x not in w_map]
            if len(ins) == 2:
                lk = (min(w_map[ins[0]], w_map[ins[1]]), max(w_map[ins[0]], w_map[ins[1]]), og)
                ew_w[lk] = max(ew_w.get(lk, Fraction(0, 1)), qg)
                rmin = min(d_rnd[ins[0]], d_rnd[ins[1]])
                if rmax - rmin >= 1 and (rmin == w_lo or rmax == w_hi):
                    seam_es.add(ekg)
            elif len(ins) == 1:
                vi = w_map[ins[0]]
                if outs and og == 0:
                    lv = lfs.setdefault(vi, len(w_ids) + len(lfs))
                    lk = (vi, lv, 0)
                else:
                    lk = (-1, vi, og)
                ew_w[lk] = min(Fraction(1, 1), ew_w.get(lk, Fraction(0, 1)) + qg)
        wmg = MatchingGraph(
            f"{sp['name']}_W{idx}",
            len(w_ids) + len(lfs),
            ew_w,
            Fraction(0, 1),
            {k: [] for k in ew_w},
            [],
            1,
            dec_noise,
            ax_s,
            0,
        )
        wspecs.append({
            "name": f"W{idx}",
            "commit_edges": c_es,
            "seam_edges": seam_es,
            "local_mg": wmg,
            "leaf_nodes": set(lfs.values()),
            "local_to_global_v": {v: k for k, v in w_map.items()},
            "buffer_rounds": buffer_rounds,
            "distance": d,
            "has_open_seam": bool(lfs),
        })

    if p_frac == 0:
        return {
            "certified": True,
            "d_circ": d,
            "rho_glob": Fraction(0, 1),
            "eps_local_sum": Fraction(0, 1),
            "eps_escape_sum": Fraction(0, 1),
            "bound": Fraction(0, 1),
            "window_ticks": len(circ.ticks),
            "physical_qubits_per_block": int(sp["stride"]),
            "windows": [{"name": ws["name"], "d_circ": d, "eps_local": Fraction(0, 1), "eps_escape_tail": Fraction(0, 1)} for ws in wspecs],
        }

    l_val = l_cap if l_cap is not None else (d + 8)
    if s is not None:
        cw_res = certify_windowed_global_cw(
            mg_full,
            wspecs,
            s=s,
            mgf_mode=eff_mgf,
            l_cap=l_val,
            seam_pinned=seam_pinned,
        )
    else:
        cw_res = None
        s_opt = max(4, math.isqrt(p_frac.denominator // max(1, p_frac.numerator)))
        _s_vals: list[int] = []
        for _sv in (s_opt, max(4, (s_opt * 3) // 4), max(4, s_opt // 2), 30, 15, 8, 4):
            if _sv not in _s_vals:
                _s_vals.append(_sv)
        for s_cand in tuple(Fraction(_sv, 1) for _sv in _s_vals):
            cand_res = certify_windowed_global_cw(
                mg_full,
                wspecs,
                s=s_cand,
                mgf_mode=eff_mgf,
                l_cap=l_val,
                seam_pinned=seam_pinned,
            )
            if cand_res["certified"] and (cw_res is None or not cw_res["certified"] or cand_res["bound"] < cw_res["bound"]):
                cw_res = cand_res
            if cw_res is None:
                cw_res = cand_res
            if cand_res["certified"] and cand_res["bound"] < Fraction(1, 2):
                break
    cw_res["window_ticks"] = len(circ.ticks)
    cw_res["physical_qubits_per_block"] = int(sp["stride"])
    cw_res["sector"] = ax_s
    return cw_res


def certify_surface_cw_partition(
    *,
    d: int,
    num_rounds: int,
    commit_ends: list[int],
    buffer_rounds: int,
    p: str | int | Fraction = "1/10000",
    noise_model: str = "IID-Dep",
    mgf_mode: str | None = None,
    s: Fraction | None = None,
    l_cap: int | None = None,
    seam_pinned: bool = False,
    sector: str = "XZ",
) -> dict[str, Any]:
    """Build and CW-certify a multi-window memory partition (`Z`, `X`, or dual `XZ`) using AFT-3-v6."""
    sec_u = str(sector).upper()
    if sec_u in ("Z", "X"):
        return _certify_surface_cw_single_sector(
            sector_axis=sec_u,
            d=d,
            num_rounds=num_rounds,
            commit_ends=commit_ends,
            buffer_rounds=buffer_rounds,
            p=p,
            noise_model=noise_model,
            mgf_mode=mgf_mode,
            s=s,
            l_cap=l_cap,
            seam_pinned=seam_pinned,
        )
    if sec_u != "XZ":
        raise ValueError(f"CW sector must be 'Z', 'X', or 'XZ', got {sector!r}")
    rz = _certify_surface_cw_single_sector(
        sector_axis="Z",
        d=d,
        num_rounds=num_rounds,
        commit_ends=commit_ends,
        buffer_rounds=buffer_rounds,
        p=p,
        noise_model=noise_model,
        mgf_mode=mgf_mode,
        s=s,
        l_cap=l_cap,
        seam_pinned=seam_pinned,
    )
    rx = _certify_surface_cw_single_sector(
        sector_axis="X",
        d=d,
        num_rounds=num_rounds,
        commit_ends=commit_ends,
        buffer_rounds=buffer_rounds,
        p=p,
        noise_model=noise_model,
        mgf_mode=mgf_mode,
        s=s,
        l_cap=l_cap,
        seam_pinned=seam_pinned,
    )
    return {
        "certified": bool(rz["certified"] and rx["certified"]),
        "d_circ": min(int(rz.get("d_circ", d)), int(rx.get("d_circ", d))),
        "rho_glob": max(Fraction(rz["rho_glob"]), Fraction(rx["rho_glob"])),
        "eps_local_sum": Fraction(rz["eps_local_sum"]) + Fraction(rx["eps_local_sum"]),
        "eps_escape_sum": Fraction(rz["eps_escape_sum"]) + Fraction(rx["eps_escape_sum"]),
        "bound": min(Fraction(1, 1), Fraction(rz["bound"]) + Fraction(rx["bound"])),
        "bound_z": Fraction(rz["bound"]),
        "bound_x": Fraction(rx["bound"]),
        "sector": "XZ",
        "window_ticks": max(int(rz["window_ticks"]), int(rx["window_ticks"])),
        "physical_qubits_per_block": max(int(rz["physical_qubits_per_block"]), int(rx["physical_qubits_per_block"])),
        "windows": list(rz.get("windows", [])) + list(rx.get("windows", [])),
    }


def verify_stored_aft_witness(
    payload: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
) -> dict[str, Any]:
    """Re-verify an `aft_lop_cert` (`ftqc_aft-circuit-1`) stored witness algebraically."""
    check_forbidden_mwd_ceiling(payload, "aft_lop_registry")
    if payload.get("schema") != "ftqc_aft-circuit-1":
        raise ValueError(f"CLUSTER-UNVERIFIED: expected ftqc_aft-circuit-1, got {payload.get('schema')!r}")
    res = payload.get("result")
    wit = payload.get("witness")
    if not isinstance(res, dict) or not isinstance(wit, dict):
        raise ValueError("AFT-RESOLVENT-UNVERIFIED: registry aft_lop_cert requires result and witness")

    want_noise = str(res.get("noise_model", ""))
    if want_noise != noise_model:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: aft_lop noise {want_noise!r} != {noise_model!r}")
    rec_p = parse_exact_probability(res["physical_p"], allow_zero=True, allow_one=False, max_half=True)
    if rec_p < physical_p:
        raise ValueError(f"NOISE-RATE-MISMATCH: aft_lop physical_p={rec_p} < requested {physical_p}")

    wkind = wit.get("kind")
    if wkind == "matching_graph_exact":
        edge_probs: dict[tuple[int, int, int], Fraction] = {}
        for row in wit["edges"]:
            u, v, obs, pr = int(row[0]), int(row[1]), int(row[2]), Fraction(str(row[3]))
            ek = (-1, v, obs) if u == -1 else (min(u, v), max(u, v), obs)
            edge_probs[ek] = pr
        dec_noise = "depolarizing" if noise_model == "IID-Dep" else "local-stochastic"
        mgf = "bernoulli" if noise_model == "IID-Dep" else "legacy"
        mg = MatchingGraph(
            name=str(res["name"]),
            num_detectors=int(wit["num_detectors"]),
            edge_probs=edge_probs,
            undetectable_logical_prob=Fraction(str(wit["undetectable_logical_prob"])),
            edge_witness={k: [] for k in edge_probs},
            undetectable_witness=[],
            num_locations=int(res["num_locations"]),
            noise_model=dec_noise,
            sector="LOP",
            obs_index=0,
        )
        mp = certify_matching_peierls(mg, mgf_mode=mgf)
        d_circ = int(mp["d_circ"] or 0)
        if d_circ < int(res["distance"]):
            raise ValueError(f"AFT-DISTANCE-COLLAPSE: replayed d_circ={d_circ} < {res['distance']}")
        ler_re = Fraction(mp["ler_hi_exact"])
        if ler_re > Fraction(str(res["ler_hi_exact"])):
            raise ValueError(
                f"REGISTRY-PARAM-MISMATCH: replayed ler_hi={ler_re} > claimed {res['ler_hi_exact']}"
            )
        return {
            "d_circ": d_circ,
            "ler_exact": max(ler_re, Fraction(str(res["ler_hi_exact"]))),
            "window_ticks": int(res["window_ticks"]),
            "physical_qubits_per_block": int(res["physical_qubits_per_block"]),
            "r_se": int(res["r_se"]),
            "active_support_size": int(res["active_support_size"]),
        }

    raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: unsupported witness kind {wkind!r}")




_CW_PERIODIC_CACHE: dict[tuple[int, str, str, str], dict[str, Any]] = {}


def certify_surface_cw_periodic_bound(
    *,
    d: int,
    total_rounds: int,
    p: str | int | Fraction = "1/10000",
    noise_model: str = "IID-Dep",
    sector: str = "XZ",
) -> dict[str, Any]:
    """O(1)-in-time dual-sector CW bound via canonical 3*d seam-pinned slab (AFT-3-v6)."""
    if total_rounds < 1:
        raise ValueError(f"total_rounds must be >= 1, got {total_rounds}")
    p_frac = parse_exact_probability(p, allow_zero=True, allow_one=False, max_half=True)
    p_str = f"{p_frac.numerator}/{p_frac.denominator}"
    sec_u = str(sector).upper()
    if total_rounds <= 3 * d:
        num_r = max(2, total_rounds)
        return certify_surface_cw_partition(
            d=d,
            num_rounds=num_r,
            commit_ends=[num_r],
            buffer_rounds=d,
            p=p_str,
            noise_model=noise_model,
            seam_pinned=True,
            sector=sec_u,
        )

    ck = (d, p_str, noise_model, sec_u)
    if ck not in _CW_PERIODIC_CACHE:
        axes = ("Z", "X") if sec_u == "XZ" else (sec_u,)
        per_d_sum = Fraction(0, 1)
        d_circ_min = d
        blk_q = 2 * d * d - 1
        rho_max = Fraction(0, 1)
        for ax in axes:
            slab = certify_surface_cw_partition(
                d=d,
                num_rounds=3 * d,
                commit_ends=[d, 2 * d, 3 * d],
                buffer_rounds=d,
                p=p_str,
                noise_model=noise_model,
                seam_pinned=True,
                sector=ax,
            )
            if not slab["certified"]:
                _CW_PERIODIC_CACHE[ck] = {"certified": False, "bound": Fraction(1, 1), "d_circ": 0, "physical_qubits_per_block": int(slab["physical_qubits_per_block"]), "rho_glob": Fraction(1, 1)}
                break
            per_d = max(Fraction(w["eps_local"]) + Fraction(w["eps_escape_tail"]) for w in slab["windows"])
            per_d_sum += per_d
            d_circ_min = min(d_circ_min, int(slab.get("d_circ", d)))
            blk_q = max(blk_q, int(slab["physical_qubits_per_block"]))
            rho_max = max(rho_max, Fraction(slab["rho_glob"]))
        else:
            _CW_PERIODIC_CACHE[ck] = {
                "certified": True,
                "per_d_slab": per_d_sum,
                "d_circ": d_circ_min,
                "physical_qubits_per_block": blk_q,
                "rho_glob": rho_max,
                "sector": sec_u,
            }
    cached = _CW_PERIODIC_CACHE[ck]
    if not cached["certified"]:
        return {"certified": False, "bound": Fraction(1, 1), "d_circ": 0, "physical_qubits_per_block": cached["physical_qubits_per_block"], "rho_glob": Fraction(1, 1)}
    n_slabs = (total_rounds + d - 1) // d
    return {
        "certified": True,
        "bound": min(Fraction(1, 1), n_slabs * cached["per_d_slab"]),
        "d_circ": cached["d_circ"],
        "physical_qubits_per_block": cached["physical_qubits_per_block"],
        "rho_glob": cached["rho_glob"],
        "sector": sec_u,
    }


def certify_rule_pb_cluster(
    spec: dict[str, Any],
    *,
    physical_p: str | int | Fraction,
    noise_model: str,
    decoder_cfg: dict[str, Any],
    noise_rates: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Certify a `Rule P-B` unsplit hypergraph or qLDPC gadget solely via `cluster_cert`."""
    check_forbidden_mwd_ceiling(spec, "rule_pb")
    check_forbidden_mwd_ceiling(decoder_cfg, "rule_pb.decoder")
    if bool(spec.get("has_open_seam", False)):
        raise ValueError("AFT-UNPAID-WINDOW-CUT: Rule P-B cluster_cert windows must be barrier-closed (no open CW seams)")
    try:
        require_local_decoder(decoder_cfg)
    except ClusterRefusal as exc:
        raise ValueError(f"{exc.code}: {exc}") from exc

    p_frac = parse_exact_probability(physical_p, allow_zero=True, allow_one=False, max_half=True)
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    if noise_rates is not None:
        rates_map = _parse_rates_map(noise_rates)
        eff_p = max(rates_map.values())
    else:
        eff_p = p_frac

    gadget_kind = str(spec.get("gadget", "qldpc_memory"))
    max_w = int(spec.get("max_cluster_size", 2))
    sector = str(spec.get("sector", "Z")).upper()

    if gadget_kind == "surface_cz_mix":
        d = int(spec.get("distance", 3))
        r_se = int(spec.get("r_se", 1))
        cspec = build_aft_surface_circuit(
            d,
            2,
            ["Z", "Z"],
            [("SE", r_se), ("CZ", 0, 1), ("SE", r_se)],
            ["Z", "Z"],
            [(0, "Z"), (1, "Z")],
            with_spectator_idles=True,
            name=f"surface_cz_mix_d{d}_r{r_se}",
        )
        # Joint unsplit CSS detectors (X and Z from both blocks in ALL mode -> preserves w_det=4)
        from .circuits import rot_rc

        dets: list[list[int]] = []
        se_recs = [rec for rec in cspec["recs"] if rec[0] == "SE"]
        fin_recs = [rec for rec in cspec["recs"] if rec[0] == "FINAL"]
        sls = sorted({rec[6] for rec in se_recs})
        # Simple unsplit round-0 & diff detectors on Z checks + terminal Z final
        se_map = {(rec[6], rec[3], rec[4], rec[5]): i for i, rec in enumerate(cspec["recs"]) if rec[0] == "SE"}
        fin_map = {(rec[3], rec[4]): i for i, rec in enumerate(cspec["recs"]) if rec[0] == "FINAL"}
        for b in (0, 1):
            for p_idx, (ax, _, cells) in enumerate(cspec["plaqs"]):
                if ax == "Z":
                    r0 = se_map[(sls[0], b, p_idx, "Z")]
                    dets.append([r0])
                    prev_r = r0
                    for li in sls[1:]:
                        cur_r = se_map[(li, b, p_idx, "Z")]
                        dets.append([prev_r, cur_r])
                        prev_r = cur_r
                    dets.append([prev_r] + [fin_map[(b, q)] for q in cells.values()])
                else:
                    # Keep X difference detectors strictly inside pre-CZ and post-CZ epochs (CZ maps X_0 -> X_0 Z_1)
                    if r_se >= 2:
                        for epoch in (sls[:r_se], sls[r_se:]):
                            prev_x = se_map[(epoch[0], b, p_idx, "X")]
                            for li in epoch[1:]:
                                cur_x = se_map[(li, b, p_idx, "X")]
                                dets.append([prev_x, cur_x])
                                prev_x = cur_x
        circ = Circuit(cspec["layers"], detectors=dets, observables=[list(cspec["obs_recs"])], outputs=[], name=cspec["name"])
        nticks = len(circ.ticks)
        phys_per_blk = int(cspec["stride"])
        code_name = f"rotated_surface:{d}"
        sec_prob = "ALL"
    else:
        code_name = str(spec["code"])
        rounds = int(spec.get("rounds", 2))
        sched = str(spec.get("schedule", "group_lp"))
        q_kind = str(spec.get("circuit_kind", "memory"))
        direction = str(spec.get("direction", "A_to_B"))
        circ, nticks, phys_per_blk = build_aft_qldpc_gadget_circuit(
            code_name,
            kind=q_kind,
            sector=sector,
            rounds=rounds,
            schedule=sched,
            direction=direction,
        )
        sec_prob = sector

    if eff_p == 0:
        return {
            "source": "live_rule_pb_cluster",
            "code": code_name,
            "sector": sec_prob,
            "r_cert": max_w,
            "ler_hi_exact": "0/1",
            "ler_hi_upper": "0",
            "window_ticks": nticks,
            "physical_qubits_per_block": phys_per_blk,
        }

    p_arg = _rat_str(eff_p)
    prob = problem_from_circuit_for_cluster(circ, prior=p_arg, sector=sec_prob)
    res_cc = certify_cluster_peierls(
        prob,
        decoder_cfg,
        p_arg,
        max_cluster_size=max_w,
        noise=dec_noise,
    )
    ler_ex = Fraction(str(res_cc["ler_hi_exact"]))
    return {
        "source": "live_rule_pb_cluster",
        "code": code_name,
        "sector": sec_prob,
        "r_cert": int(res_cc["certified_component_radius"]),
        "ler_hi_exact": _rat_str(ler_ex),
        "ler_hi_upper": _rat_up_str(ler_ex),
        "window_ticks": nticks,
        "physical_qubits_per_block": phys_per_blk,
        "num_mechanisms": prob.num_mechanisms,
    }
