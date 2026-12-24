"""Orthogonal multi-zone FTQC composition engine (`engine == 'composed-zones'`, `composed-zones-1`).

Composes certified BootLoops `Zone`, `Factory`, and mandatory costed `Bridge` objects
under strict `ftqc_algo_cert-4` physical-tick clocks, noise-rate monotonicity,
connectivity parity, per-zone Window Wall bounds, and exact outward-rounded union bounds.

Zero IEEE-754 floats, zero float(), zero ast.Div (`/`).
"""

from __future__ import annotations

from fractions import Fraction
from functools import lru_cache
from typing import Any

from .placed_factory import verify_placed_factory_netlist
from .trust_boundary import audit_composed_zones_ft_bound
from .receipt_contracts import verify_receipt_contract
from .units import ceil_div, exact_fraction, exact_nonneg_int, exact_pos_int, raise_refusal, rat_str

ALL_TO_ALL_ONLY_ZONES = frozenset({
    "cluster_cert",
    "aft_lop_cw",
    "percolation_cert",
    "symplectic_cluster_cert",
})
ALL_TO_ALL_ONLY_BRIDGES = frozenset({"placement_b_knill", "teleport_ancilla", "lg1_fetch_alu"})


def _has_forbidden_key(obj: Any, key_name: str) -> bool:
    if isinstance(obj, dict):
        if key_name in obj:
            return True
        return any(_has_forbidden_key(v, key_name) for v in obj.values())
    if isinstance(obj, list):
        return any(_has_forbidden_key(v, key_name) for v in obj)
    return False


def _validate_pinned_rates(
    scalar_p: Fraction,
    floors: dict[str, Fraction] | None,
    sub_raw: dict[str, Any] | None,
    label: str,
) -> dict[str, Fraction]:
    from ftqc_aft.lop_projector import _parse_rates_map

    base = dict(floors) if floors is not None else {k: scalar_p for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    if sub_raw is None:
        return base
    parsed = _parse_rates_map(sub_raw)
    for k, v in parsed.items():
        if v < base[k]:
            raise ValueError(f"NOISE-RATE-MISMATCH: {label}.{k}={v} < pinned {base[k]}")
    return parsed


def _zone_code_family(z: dict[str, Any]) -> str:
    zkind = str(z["kind"])
    if zkind in ("surface_peierls", "aft_lop_cw"):
        return "surface"
    if zkind == "receipt_contract":
        rec_c = z.get("receipt") if isinstance(z.get("receipt"), dict) else {}
        if z.get("connectivity") == "2D-Grid" or rec_c.get("connectivity") == "2D-Grid":
            return "surface"
        return "receipt_contract"
    if False:
        return "surface"
    if zkind == "concat_2d_grid":
        return str(z.get("cold_family", "concat_2d_grid")).lower()
    if z.get("extras", {}).get("code_family"):
        return str(z["extras"]["code_family"]).lower()
    terms = z.get("terms") or []
    for t in terms:
        if isinstance(t, dict) and t.get("code"):
            return str(t["code"]).lower()
    return zkind


def _factory_code_family(f: dict[str, Any]) -> str:
    if f.get("code_family"):
        return str(f["code_family"]).lower()
    fkind = str(f["kind"])
    if fkind == "receipt_contract":
        rec_c = f.get("receipt") if isinstance(f.get("receipt"), dict) else {}
        rc_obj = rec_c.get("receipt") if isinstance(rec_c.get("receipt"), dict) else {}
        if rec_c.get("connectivity") == "2D-Grid" or "surface" in str(rc_obj.get("kind", "")):
            return "surface"
        return "receipt_contract"
    if fkind in ("surface_factory", "aft_factory", "borrowed_id_factory", "placed_factory"):
        return "surface"
    if f.get("params", {}).get("code"):
        return str(f["params"]["code"]).lower()
    return fkind


def _checked_cert_bounds(
    item: dict[str, Any],
    cert_wt: int,
    cert_pb: int,
    label: str,
) -> tuple[int, int]:
    """Reject caller overrides that overstate window_ticks or understate physical_qubits_per_block."""
    raw_wt = item.get("window_ticks")
    if raw_wt is not None:
        wt = exact_pos_int(raw_wt, f"{label}.window_ticks")
        if wt > cert_wt:
            raise ValueError(
                f"WINDOW-TICKS-OVERSTATED: {label} window_ticks={wt} > certified {cert_wt}"
            )
    else:
        wt = cert_wt
    raw_pb = item.get("physical_qubits_per_block")
    if raw_pb is not None:
        pb = exact_pos_int(raw_pb, f"{label}.physical_qubits_per_block")
        if pb < cert_pb:
            raise ValueError(
                f"QUBITS-PER-BLOCK-UNDERSTATED: {label} physical_qubits_per_block={pb} < certified {cert_pb}"
            )
    else:
        pb = cert_pb
    return wt, pb


def _eval_hot_alu_windows(
    z: dict[str, Any],
    zid: str,
    *,
    p_str: str,
    dec_noise: str,
    nr_k: tuple[tuple[str, str], ...],
    po_k: tuple[Any, ...],
    is_zero: bool,
    min_d: int = 3,
) -> tuple[Fraction, int, int | None, int]:
    """Price and validate physical qubits, distance, and 6x clock divisibility for hot ALU windows."""
    from ftqc_compose.surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
    )

    alu_err = Fraction(0, 1)
    alu_peak_q = 0
    alu_min_ord: int | None = None
    alu_min_ticks: int = 0
    for hw_idx, hw in enumerate(z.get("hot_alu_windows") or []):
        hcnt = exact_pos_int(hw.get("count", 1), f"zone({zid}).hot_alu_windows[{hw_idx}].count")
        hd = exact_pos_int(hw.get("distance", min_d), f"zone({zid}).hot_alu_windows[{hw_idx}].distance")
        if hd < min_d:
            raise ValueError(f"WINDOW-DISTANCE-MISMATCH: zone {zid!r} hot_alu distance={hd} < {min_d}")
        hticks = exact_pos_int(hw.get("ticks", 6 * hd), f"zone({zid}).hot_alu_windows[{hw_idx}].ticks")
        if hticks % 6 != 0:
            raise ValueError(f"C65-CLOCK-DIVISIBILITY: zone {zid!r} hot_alu ticks={hticks} not divisible by 6")
        if hticks < 6 * hd:
            raise ValueError(f"WINDOW-DISTANCE-MISMATCH: zone {zid!r} hot_alu ticks={hticks} < 6*d={6 * hd}")
        hrounds = hticks // 6
        hk = str(hw.get("kind", "memory"))
        if hk == "memory":
            hl = Fraction(0, 1) if is_zero else _cached_surface_memory_ler(hd, hrounds, p_str, dec_noise, nr_k, po_k)
            patch_q = 2 * hd * hd
        elif hk in ("patch_pair", "surgery"):
            hl = Fraction(0, 1) if is_zero else _cached_surface_surgery_ler(hd, hrounds, p_str, dec_noise, nr_k, po_k)
            patch_q = 4 * hd * hd
        else:
            raise ValueError(f"UNKNOWN-WINDOW-KIND: zone {zid!r} hot_alu kind {hk!r}")
        alu_err += hcnt * hl
        alu_peak_q = max(alu_peak_q, patch_q)
        alu_min_ticks = hticks if alu_min_ticks == 0 else min(alu_min_ticks, hticks)
        ord_h = (hd + 1) // 2
        alu_min_ord = ord_h if alu_min_ord is None else min(alu_min_ord, ord_h)
    return alu_err, alu_peak_q, alu_min_ord, alu_min_ticks


def _check_unpaid_window_cut(
    zid: str,
    n_blocks: int,
    mem_summaries: list[dict[str, Any]],
    d_live: int,
    has_knill_barrier: bool,
    *,
    has_netlist_audit: bool = False,
) -> str:
    """Enforce dual-sector CW containment OR netlist-verified per-block Knill endpoint closure (`S3`)."""
    if not mem_summaries:
        return "cw_dual_sector"
    has_short_mem = any(
        m.get("kind") != "surface_cw_partition" and int(m.get("window_ticks", 0)) < d_live
        for m in mem_summaries
    )
    if not has_short_mem:
        return "cw_dual_sector"
    cw_x_cov = sum(
        int(m.get("count", 1)) * min(int(m.get("window_ticks", 0)), d_live)
        for m in mem_summaries
        if str(m.get("sector", "XZ")).upper() in ("X", "XZ")
        and (m.get("kind") == "surface_cw_partition" or int(m.get("window_ticks", 0)) >= d_live)
    )
    cw_z_cov = sum(
        int(m.get("count", 1)) * min(int(m.get("window_ticks", 0)), d_live)
        for m in mem_summaries
        if str(m.get("sector", "XZ")).upper() in ("Z", "XZ")
        and (m.get("kind") == "surface_cw_partition" or int(m.get("window_ticks", 0)) >= d_live)
    )
    if cw_x_cov >= n_blocks * d_live and cw_z_cov >= n_blocks * d_live:
        return "cw_dual_sector"
    if not has_knill_barrier or not has_netlist_audit:
        raise_refusal(
            "AFT-UNPAID-WINDOW-CUT",
            f"AFT-UNPAID-WINDOW-CUT: zone {zid!r} long-lived memory (d_live={d_live}) requires dual-sector CW coverage "
            f"(X_cov={cw_x_cov}, Z_cov={cw_z_cov} vs {n_blocks * d_live}) or netlist-verified Knill endpoint closure",
            explanation={
                "code": "AFT-UNPAID-WINDOW-CUT",
                "entity": zid,
                "d_live": d_live,
                "required": n_blocks * d_live,
                "actual_x_cov": cw_x_cov,
                "actual_z_cov": cw_z_cov,
            },
        )
    return "knill_endpoint_closed"


def _check_zone_window_wall(
    zone_id: str,
    n_blocks: int,
    mem_summaries: list[dict[str, Any]],
    d_live: int,
) -> None:
    """Enforce per-sector X and Z Window Wall count AND block-tick conservation independently for every zone."""
    xw = 0
    zw = 0
    x_cov = 0
    z_cov = 0
    wtx = 0
    wtz = 0
    for blk in mem_summaries:
        cnt = int(blk.get("count", 1))
        sec = str(blk.get("sector", "XZ")).upper()
        wt = int(blk.get("window_ticks", 0))
        if wt <= 0:
            raise ValueError(f"WINDOW-WALL-UNDERCOUNT: zone {zone_id!r} block lacks positive window_ticks")
        cov = cnt * min(wt, d_live)
        if sec in ("X", "XZ"):
            xw += cnt
            x_cov += cov
            wtx = max(wtx, wt)
        if sec in ("Z", "XZ"):
            zw += cnt
            z_cov += cov
            wtz = max(wtz, wt)
    if xw < n_blocks or zw < n_blocks or wtx <= 0 or wtz <= 0:
        raise ValueError(
            f"WINDOW-WALL-UNDERCOUNT: zone {zone_id!r} lacks certified X ({xw}) or Z ({zw}) memory windows for n_blocks={n_blocks}"
        )
    req_x = n_blocks * ceil_div(d_live, wtx)
    req_z = n_blocks * ceil_div(d_live, wtz)
    req_cov = n_blocks * d_live
    if xw < req_x or zw < req_z or x_cov < req_cov or z_cov < req_cov:
        raise ValueError(
            f"WINDOW-WALL-UNDERCOUNT: zone {zone_id!r} (X={xw}/{req_x}, X_cov={x_cov}/{req_cov}, Z={zw}/{req_z}, Z_cov={z_cov}/{req_cov}) "
            f"for n_blocks={n_blocks}, d_live={d_live}"
        )


def _eval_zone(
    z: dict[str, Any],
    *,
    p: Fraction,
    noise_model: str,
    eff_rates: dict[str, Fraction],
    connectivity: str,
    d_live: int,
    d_ticks: int,
    sched_info: dict[str, Any],
    has_knill_barrier: bool = False,
    has_netlist_audit: bool = False,
    exhibition: bool = False,
) -> tuple[Fraction, int, int, list[dict[str, Any]], dict[str, Any]]:
    from ftqc.registry import (
        verify_registry_aft_lop_term,
        verify_registry_cluster_term,
        verify_registry_percolation_term,
        verify_registry_symplectic_cluster_term,
    )
    from ftqc_aft.aft_compose import _rat_up_str
    from ftqc_aft.circuits import build_aft_surface_circuit
    from ftqc_aft.correlated_cert import certify_rule_pb_cluster, certify_surface_cw_partition
    from ftqc_decoders.stored_witness import check_forbidden_mwd_ceiling
    from ftqc_aft.lop_projector import extract_lop_matching_graph
    from ftqc_compose.surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
    )
    from ftqc_decoders.cluster_cert import RefusalError as ClusterRefusal, require_local_decoder

    check_forbidden_mwd_ceiling(z, f"zones.{z['zone_id']}")
    zid = str(z["zone_id"])
    zkind = str(z["kind"])
    z_conn = str(z.get("connectivity", "All-to-All"))
    if connectivity == "2D-Grid" and (z_conn != "2D-Grid" or zkind in ALL_TO_ALL_ONLY_ZONES):
        raise ValueError(
            f"HYBRID-CONNECTIVITY-VIOLATION: zone {zid!r} ({zkind}, {z_conn}) invalid on 2D-Grid"
        )
    if bool(z.get("omit_spectator_idles", False)):
        raise ValueError(f"AFT-SPECTATOR-IDLE-MISSING: zone {zid!r} omits spectator idles")

    n_blocks = exact_pos_int(z.get("n_blocks", 1), f"zone({zid}).n_blocks")
    k_blk = exact_pos_int(z.get("k_block", 1), f"zone({zid}).k_block")
    if zkind in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert") and k_blk > 1:
        addr = z.get("addressability")
        if addr not in ("transversal_block", "addressed_surgery", "hot_alu_fetch"):
            raise ValueError(
                f"MISSING-ZONE-ADDRESSABILITY: {zkind} zone {zid!r} with k_block={k_blk} > 1 must declare addressability"
            )
    z_rates = _validate_pinned_rates(p, eff_rates, z.get("noise_rates"), f"zones.{zid}")
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    p_str = rat_str(p)
    z_rates_str = {k: rat_str(v) for k, v in z_rates.items()}
    z_err = Fraction(0, 1)
    min_order: int | None = None
    claimed_phys_blk = exact_pos_int(z["physical_qubits_per_block"], f"zone({zid}).physical_qubits_per_block") if z.get("physical_qubits_per_block") is not None else 0
    phys_per_blk = claimed_phys_blk
    cert_min_pb = 0
    extra_zone_alu_q = 0
    aft_containment_mode = "cw_dual_sector"
    hot_alu_min_wt = 0
    win_summaries: list[dict[str, Any]] = []
    mem_summaries: list[dict[str, Any]] = []

    if zkind == "cluster_cert":
        dec_cfg = z.get("decoder")
        if dec_cfg is None:
            raise ValueError(f"NON-LOCAL-DECODER-REFUSED: zone {zid!r} requires local decoder")
        try:
            require_local_decoder(dec_cfg)
        except ClusterRefusal as exc:
            raise ValueError(f"{exc.code}: {exc}") from exc
        terms = z.get("terms") or []
        if not terms:
            raise ValueError(f"CLUSTER-UNVERIFIED: zone {zid!r} cluster_cert requires non-empty terms")
        for tidx, tm in enumerate(terms):
            cnt = exact_pos_int(tm.get("count", 1), f"zone({zid}).terms[{tidx}].count")
            t_rates = _validate_pinned_rates(p, z_rates, tm.get("noise_rates"), f"zone({zid}).terms[{tidx}]")
            if "registry_id" in tm:
                vcr = verify_registry_cluster_term(
                    tm,
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=t_rates,
                )
                unit_ler = vcr["ler_exact"]
                t_cl = int(vcr["r_cert"])
                cert_pb_tm = int(vcr["physical_qubits_per_block"])
                wt, pb = _checked_cert_bounds(tm, int(vcr["window_ticks"]), cert_pb_tm, f"zone({zid}).terms[{tidx}]")
                cert_min_pb = max(cert_min_pb, cert_pb_tm)
                blk_item = {
                    "zone_id": zid,
                    "name": tm.get("name", vcr["registry_id"]),
                    "kind": "cluster_cert",
                    "source": "registry_cluster_cert",
                    "registry_id": vcr["registry_id"],
                    "registry_sha256": vcr["sha256"],
                    "sector": str(tm.get("sector", vcr.get("sector", "XZ"))).upper(),
                    "role": str(tm.get("role", "data_window")),
                    "model_scope": str(vcr.get("model_scope", "circuit")),
                    "distance": max(3, int(vcr.get("d_eff") or (2 * t_cl + 1))),
                    "r_cert": t_cl,
                    "window_ticks": wt,
                    "physical_qubits_per_block": pb,
                    "count": cnt,
                    "unit_upper": _rat_up_str(unit_ler),
                }
            else:
                pb_res = certify_rule_pb_cluster(
                    tm,
                    physical_p=p_str,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    noise_rates={k: rat_str(v) for k, v in t_rates.items()},
                )
                unit_ler = exact_fraction(pb_res["ler_hi_exact"], "pb_res.ler_hi_exact")
                t_cl = int(pb_res["r_cert"])
                cert_pb_tm = int(pb_res["physical_qubits_per_block"])
                wt, pb = _checked_cert_bounds(tm, int(pb_res["window_ticks"]), cert_pb_tm, f"zone({zid}).terms[{tidx}]")
                cert_min_pb = max(cert_min_pb, cert_pb_tm)
                blk_item = {
                    "zone_id": zid,
                    "name": tm.get("name", f"{zid}_pb_{tidx}"),
                    "kind": "cluster_cert",
                    "source": "live_rule_pb_cluster",
                    "sector": str(tm.get("sector", pb_res["sector"])).upper(),
                    "role": str(tm.get("role", "data_window")),
                    "model_scope": "circuit",
                    "distance": max(3, int(pb_res.get("d_eff") or (2 * t_cl + 1))),
                    "r_cert": t_cl,
                    "window_ticks": wt,
                    "physical_qubits_per_block": pb,
                    "count": cnt,
                    "unit_upper": _rat_up_str(unit_ler),
                }
            z_err += cnt * unit_ler
            ord_h = t_cl + 1
            min_order = ord_h if min_order is None else min(min_order, ord_h)
            phys_per_blk = max(phys_per_blk, pb)
            win_summaries.append(blk_item)
            if blk_item["role"] in ("", "spectator_idle", "data_window", "memory", "idle"):
                mem_summaries.append(blk_item)
        if z.get("hot_alu_windows"):
            alu_e, alu_q, alu_ord, alu_wt = _eval_hot_alu_windows(
                z, zid,
                p_str=p_str, dec_noise=dec_noise,
                nr_k=_canonical_rates_tuple(z_rates_str),
                po_k=_canonical_peierls_tuple(z.get("peierls_options")),
                is_zero=(p == 0 and all(v == 0 for v in z_rates.values())),
            )
            z_err += alu_e
            extra_zone_alu_q += alu_q
            if alu_wt > 0:
                hot_alu_min_wt = alu_wt if hot_alu_min_wt == 0 else min(hot_alu_min_wt, alu_wt)
            if alu_ord is not None:
                min_order = alu_ord if min_order is None else min(min_order, alu_ord)
        aft_containment_mode = _check_unpaid_window_cut(zid, n_blocks, mem_summaries, d_live, has_knill_barrier, has_netlist_audit=has_netlist_audit)

    elif zkind == "aft_lop_cw":
        wins = z.get("windows") or z.get("terms") or []
        if not wins:
            raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: zone {zid!r} aft_lop_cw requires non-empty windows")
        peierls_opts = z.get("peierls_options")
        for widx, ws in enumerate(wins):
            wcnt = exact_pos_int(ws.get("count", 1), f"zone({zid}).windows[{widx}].count")
            wkind = str(ws.get("kind", "surface_lop"))
            w_rates = _validate_pinned_rates(p, z_rates, ws.get("noise_rates"), f"zone({zid}).windows[{widx}]")
            w_rates_str = {k: rat_str(v) for k, v in w_rates.items()}
            if bool(ws.get("split_hyperedges", False)):
                raise ValueError(f"AFT-UNSOUND-HYPEREDGE-SPLIT: zone {zid!r} sets split_hyperedges=True")
            if bool(ws.get("single_block_override", False)):
                raise ValueError(f"AFT-LOP-WEIGHT-UNDERCOUNT: zone {zid!r} sets single_block_override=True")
            if bool(ws.get("omit_spectator_idles", False)):
                raise ValueError(f"AFT-SPECTATOR-IDLE-MISSING: zone {zid!r} omits spectator idles")
            if wkind == "surface_lop" and "registry_id" in ws:
                vreg = verify_registry_aft_lop_term(
                    ws,
                    physical_p=p,
                    noise_model=noise_model,
                    pinned_noise_rates=w_rates,
                )
                unit_ler = vreg["ler_exact"]
                d_circ = int(vreg["d_circ"])
                cert_pb_w = int(vreg["physical_qubits_per_block"])
                wt, pb = _checked_cert_bounds(ws, int(vreg["window_ticks"]), cert_pb_w, f"zone({zid}).windows[{widx}]")
                cert_min_pb = max(cert_min_pb, cert_pb_w)
                bsup_v = int(vreg.get("active_support_size", ws.get("blocks", 1)))
                ops_v = ws.get("ops") or vreg.get("ops") or ()
                has_cx_v = any(isinstance(op, (list, tuple)) and op and str(op[0]).upper() in ("CX", "CNOT", "CZ", "SWAP") for op in ops_v)
                raw_role_v = ws.get("role")
                eff_role_v = str(raw_role_v) if raw_role_v is not None else ("cnot" if (bsup_v >= 2 or has_cx_v) else "memory")
                blk_item = {
                    "zone_id": zid,
                    "name": ws.get("name", vreg["registry_id"]),
                    "kind": "surface_lop",
                    "source": "registry_aft_lop_cert",
                    "registry_id": vreg["registry_id"],
                    "registry_sha256": vreg["sha256"],
                    "sector": str(ws.get("sector", vreg.get("sector", "XZ"))).upper(),
                    "role": eff_role_v,
                    "distance": d_circ,
                    "d_circ": d_circ,
                    "blocks_support": bsup_v,
                    "window_ticks": wt,
                    "physical_qubits_per_block": pb,
                    "count": wcnt,
                    "unit_upper": _rat_up_str(unit_ler),
                }
            elif wkind == "surface_lop":
                d = exact_pos_int(ws["distance"], f"zone({zid}).windows[{widx}].distance")
                blocks_n = exact_pos_int(ws.get("blocks", 1), "blocks")
                if bool(ws.get("has_open_seam", False)) and int(ws.get("buffer_rounds", 0)) < d:
                    raise ValueError(f"AFT-UNPAID-WINDOW-CUT: buffer_rounds={ws.get('buffer_rounds', 0)} < {d}")
                cspec = build_aft_surface_circuit(
                    d,
                    blocks_n,
                    list(ws.get("prep_bases", ["Z"] * blocks_n)),
                    [tuple(x) for x in ws.get("ops", [("SE", 1)])],
                    list(ws.get("meas_bases", ["Z"] * blocks_n)),
                    [(int(b), str(ax)) for b, ax in ws.get("terminal_obs", [(0, "Z")])],
                    with_spectator_idles=True,
                    name=str(ws.get("name", f"{zid}_lop_{widx}")),
                )
                win_mgf = ws.get("mgf_mode", peierls_opts.get("mgf_mode") if isinstance(peierls_opts, dict) else None)
                res = extract_lop_matching_graph(
                    cspec,
                    p_str,
                    noise_model=noise_model,
                    noise_rates=w_rates_str,
                    mgf_mode=win_mgf,
                    split_hyperedges=False,
                    single_block_override=False,
                    strict_checks=True,
                )
                unit_ler = res["ler_hi"]
                d_circ = int(res["d_circ"])
                cert_pb_w = int(cspec["stride"])
                wt, pb = _checked_cert_bounds(ws, int(res["ticks"]), cert_pb_w, f"zone({zid}).windows[{widx}]")
                cert_min_pb = max(cert_min_pb, cert_pb_w)
                ops_w = ws.get("ops") or ()
                has_cx_w = any(isinstance(op, (list, tuple)) and op and str(op[0]).upper() in ("CX", "CNOT", "CZ", "SWAP") for op in ops_w)
                raw_role_w = ws.get("role")
                eff_role_w = str(raw_role_w) if raw_role_w is not None else ("cnot" if (blocks_n >= 2 or has_cx_w) else "memory")
                blk_item = {
                    "zone_id": zid,
                    "name": res["name"],
                    "kind": "surface_lop",
                    "source": "live_lop_projector",
                    "sector": str(ws.get("sector", "XZ")).upper(),
                    "role": eff_role_w,
                    "distance": d,
                    "d_circ": d_circ,
                    "blocks_support": blocks_n,
                    "window_ticks": wt,
                    "physical_qubits_per_block": pb,
                    "count": wcnt,
                    "unit_upper": _rat_up_str(unit_ler),
                }
            elif wkind == "surface_cw_partition":
                d = exact_pos_int(ws["distance"], f"zone({zid}).windows[{widx}].distance")
                num_r = exact_pos_int(ws["num_rounds"], f"zone({zid}).windows[{widx}].num_rounds")
                b_r = exact_nonneg_int(ws.get("buffer_rounds", d), "buffer_rounds")
                cw_p = rat_str(max(w_rates.values()))
                cw_sec = str(ws.get("sector", "Z")).upper()
                if cw_sec not in ("Z", "X", "XZ"):
                    raise ValueError(f"INVALID-SECTOR: zone {zid!r} CW sector {cw_sec!r}")
                cw_res = certify_surface_cw_partition(
                    d=d,
                    num_rounds=num_r,
                    commit_ends=[int(x) for x in ws.get("commit_ends", [num_r])],
                    buffer_rounds=b_r,
                    p=cw_p,
                    noise_model=noise_model,
                    mgf_mode=ws.get("mgf_mode"),
                    s=Fraction(str(ws.get("s_chernoff", "30"))),
                    l_cap=int(ws.get("l_cap", d + 8)),
                    seam_pinned=bool(ws.get("seam_pinned", False)),
                )
                if not cw_res["certified"]:
                    raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: zone {zid!r} CW partition did not certify")
                unit_ler = (2 if cw_sec == "XZ" else 1) * exact_fraction(cw_res["bound"], "cw_res.bound")
                d_circ = d
                cert_pb_w = int(cw_res["physical_qubits_per_block"])
                wt, pb = _checked_cert_bounds(ws, int(cw_res["window_ticks"]), cert_pb_w, f"zone({zid}).windows[{widx}]")
                cert_min_pb = max(cert_min_pb, cert_pb_w)
                blk_item = {
                    "zone_id": zid,
                    "name": ws.get("name", f"{zid}_cw_{widx}"),
                    "kind": "surface_cw_partition",
                    "source": "live_resolvent_cw",
                    "sector": cw_sec,
                    "role": str(ws.get("role", "memory")),
                    "distance": d,
                    "window_ticks": wt,
                    "physical_qubits_per_block": pb,
                    "count": wcnt,
                    "unit_upper": _rat_up_str(unit_ler),
                }
            else:
                raise ValueError(f"UNKNOWN-WINDOW-KIND: zone {zid!r} unsupported aft_lop_cw window {wkind!r}")
            z_err += wcnt * unit_ler
            ord_h = (d_circ + 1) // 2
            min_order = ord_h if min_order is None else min(min_order, ord_h)
            phys_per_blk = max(phys_per_blk, pb)
            win_summaries.append(blk_item)
            if (
                blk_item["role"] in ("", "spectator_idle", "data_window", "memory", "idle")
                and int(blk_item.get("blocks_support", 1)) < 2
            ):
                mem_summaries.append(blk_item)
        aft_containment_mode = _check_unpaid_window_cut(zid, n_blocks, mem_summaries, d_live, has_knill_barrier, has_netlist_audit=has_netlist_audit)

    elif zkind == "surface_peierls":
        d = exact_pos_int(z.get("distance") or 3, f"zone({zid}).distance")
        buf_r = exact_nonneg_int(z.get("buffer_rounds") if z.get("buffer_rounds") is not None else d, f"zone({zid}).buffer_rounds")
        if buf_r < d:
            raise ValueError(f"INSUFFICIENT-BUFFER: zone {zid!r} buffer_rounds={buf_r} < distance={d}")
        wins = z.get("windows") or z.get("terms") or []
        if not wins:
            raise ValueError(f"LOWERING-MISSING: zone {zid!r} surface_peierls requires windows")
        nr_k = _canonical_rates_tuple(z_rates_str)
        po_dict = z.get("peierls_options")
        po_k = _canonical_peierls_tuple(po_dict)
        if po_dict and str(po_dict.get("mgf_mode", "legacy")).lower() == "bernoulli" and dec_noise != "depolarizing":
            raise ValueError(f"BERNOULLI-LS-FORBIDDEN: zone {zid!r}")
        max_surg_d = 0
        for widx, ws in enumerate(wins):
            wk = str(ws.get("kind", "surface_memory"))
            wd = exact_pos_int(ws.get("distance", d), f"zone({zid}).windows[{widx}].distance")
            wr = exact_pos_int(ws.get("rounds", wd), f"zone({zid}).windows[{widx}].rounds")
            wcnt = exact_pos_int(ws.get("count", 1), f"zone({zid}).windows[{widx}].count")
            if wd > d or wr < wd:
                raise ValueError(f"WINDOW-DISTANCE-MISMATCH: zone {zid!r} wd={wd}, wr={wr}, d={d}")
            if wk in ("surface_memory", "memory", "spectator_memory"):
                unit_ler = Fraction(0, 1) if p == 0 else _cached_surface_memory_ler(wd, wr, p_str, dec_noise, nr_k, po_k)
                role = "memory"
                pb_default = 2 * wd * wd
            elif wk in ("patch_pair", "surgery"):
                unit_ler = Fraction(0, 1) if p == 0 else _cached_surface_surgery_ler(wd, wr, p_str, dec_noise, nr_k, po_k)
                role = "surgery"
                pb_default = 2 * wd * wd
                max_surg_d = max(max_surg_d, wd)
            else:
                raise ValueError(f"UNKNOWN-WINDOW-KIND: zone {zid!r} surface_peierls kind {wk!r}")
            z_err += wcnt * unit_ler
            ord_h = (wd + 1) // 2
            min_order = ord_h if min_order is None else min(min_order, ord_h)
            wt, pb = _checked_cert_bounds(ws, 6 * wr, pb_default, f"zone({zid}).windows[{widx}]")
            cert_min_pb = max(cert_min_pb, pb_default)
            phys_per_blk = max(phys_per_blk, pb)
            blk_item = {
                "zone_id": zid,
                "name": ws.get("name", f"{zid}_{wk}_{widx}"),
                "kind": wk,
                "source": "live_matching_peierls",
                "sector": str(ws.get("sector", "XZ")).upper(),
                "role": role,
                "distance": wd,
                "rounds": wr,
                "window_ticks": wt,
                "physical_qubits_per_block": pb,
                "count": wcnt,
                "unit_upper": _rat_up_str(unit_ler),
            }
            win_summaries.append(blk_item)
            if role == "memory":
                mem_summaries.append(blk_item)
        if not mem_summaries and win_summaries:
            # Explicit surface_memory windows must still cover live spectator duration
            raise ValueError(f"WINDOW-WALL-UNDERCOUNT: zone {zid!r} surface_peierls lacks surface_memory windows")
        if max_surg_d > 0 and n_blocks * phys_per_blk < 4 * max_surg_d * max_surg_d:
            raise ValueError(
                f"QUBITS-PER-BLOCK-UNDERSTATED: zone {zid!r} surgery total qubits {n_blocks * phys_per_blk} < 4*d^2={4 * max_surg_d * max_surg_d}"
            )

    elif zkind == "percolation_cert":
        terms = z.get("terms") or []
        if not terms:
            raise ValueError(f"CLUSTER-UNVERIFIED: zone {zid!r} percolation_cert requires non-empty terms")
        for tidx, pt in enumerate(terms):
            cnt = exact_pos_int(pt.get("count", 1), f"zone({zid}).terms[{tidx}].count")
            t_rates = _validate_pinned_rates(p, z_rates, pt.get("noise_rates"), f"zone({zid}).terms[{tidx}]")
            vpr = verify_registry_percolation_term(
                pt,
                physical_p=p,
                noise_model=noise_model,
                require_stage1_lrat=True,
                pinned_noise_rates=t_rates,
                require_ancilla_factory=False,
            )
            c_ler = vpr["ler_exact"]
            t_cl = int(vpr["t_core"])
            cert_pb_p = int(vpr["physical_qubits_per_block"])
            wt, pb = _checked_cert_bounds(pt, int(vpr["circuit_ticks"]), cert_pb_p, f"zone({zid}).terms[{tidx}]")
            cert_min_pb = max(cert_min_pb, cert_pb_p)
            z_err += cnt * c_ler
            ord_h = t_cl + 1
            min_order = ord_h if min_order is None else min(min_order, ord_h)
            phys_per_blk = max(phys_per_blk, pb)
            blk_item = {
                "zone_id": zid,
                "name": pt.get("label", vpr["registry_id"]),
                "kind": "percolation_cert",
                "source": "registry_percolation_cert",
                "registry_id": vpr["registry_id"],
                "registry_sha256": vpr["sha256"],
                "sector": str(pt.get("sector", "XZ")).upper(),
                "role": "memory",
                "model_scope": str(vpr["model_scope"]),
                "distance": max(3, int(vpr.get("d_eff") or (2 * t_cl + 1))),
                "r_cert": t_cl,
                "window_ticks": wt,
                "physical_qubits_per_block": pb,
                "count": cnt,
                "unit_upper": _rat_up_str(c_ler),
            }
            win_summaries.append(blk_item)
            mem_summaries.append(blk_item)
        if z.get("hot_alu_windows"):
            alu_e, alu_q, alu_ord, alu_wt = _eval_hot_alu_windows(
                z, zid,
                p_str=p_str, dec_noise=dec_noise,
                nr_k=_canonical_rates_tuple(z_rates_str),
                po_k=_canonical_peierls_tuple(z.get("peierls_options")),
                is_zero=(p == 0 and all(v == 0 for v in z_rates.values())),
            )
            z_err += alu_e
            extra_zone_alu_q += alu_q
            if alu_wt > 0:
                hot_alu_min_wt = alu_wt if hot_alu_min_wt == 0 else min(hot_alu_min_wt, alu_wt)
            if alu_ord is not None:
                min_order = alu_ord if min_order is None else min(min_order, alu_ord)
        aft_containment_mode = _check_unpaid_window_cut(zid, n_blocks, mem_summaries, d_live, has_knill_barrier, has_netlist_audit=has_netlist_audit)

    elif zkind == "symplectic_cluster_cert":
        dec_cfg = z.get("decoder")
        if dec_cfg is None:
            raise ValueError(f"NON-LOCAL-DECODER-REFUSED: zone {zid!r} requires local decoder")
        terms = z.get("terms") or []
        if not terms:
            raise ValueError(f"CLUSTER-UNVERIFIED: zone {zid!r} symplectic_cluster_cert requires terms")
        for tidx, st in enumerate(terms):
            cnt = exact_pos_int(st.get("count", 1), f"zone({zid}).terms[{tidx}].count")
            t_rates = _validate_pinned_rates(p, z_rates, st.get("noise_rates"), f"zone({zid}).terms[{tidx}]")
            vsr = verify_registry_symplectic_cluster_term(
                st,
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=t_rates,
            )
            c_ler = vsr["ler_exact"]
            w_max = int(vsr["w_max"])
            cert_pb_s = int(vsr["physical_qubits_per_block"])
            wt, pb = _checked_cert_bounds(st, int(vsr["circuit_ticks"]), cert_pb_s, f"zone({zid}).terms[{tidx}]")
            cert_min_pb = max(cert_min_pb, cert_pb_s)
            z_err += cnt * c_ler
            ord_h = w_max + 1
            min_order = ord_h if min_order is None else min(min_order, ord_h)
            phys_per_blk = max(phys_per_blk, pb)
            blk_item = {
                "zone_id": zid,
                "name": st.get("label", vsr["registry_id"]),
                "kind": "symplectic_cluster_cert",
                "source": "registry_symplectic_cluster_cert",
                "registry_id": vsr["registry_id"],
                "registry_sha256": vsr["sha256"],
                "sector": str(st.get("sector", "XZ")).upper(),
                "role": "memory",
                "model_scope": str(vsr["model_scope"]),
                "distance": max(3, int(vsr.get("d_eff") or (2 * w_max + 1))),
                "w_max": w_max,
                "window_ticks": wt,
                "physical_qubits_per_block": pb,
                "count": cnt,
                "unit_upper": _rat_up_str(c_ler),
            }
            win_summaries.append(blk_item)
            mem_summaries.append(blk_item)
        if z.get("hot_alu_windows"):
            alu_e, alu_q, alu_ord, alu_wt = _eval_hot_alu_windows(
                z, zid,
                p_str=p_str, dec_noise=dec_noise,
                nr_k=_canonical_rates_tuple(z_rates_str),
                po_k=_canonical_peierls_tuple(z.get("peierls_options")),
                is_zero=(p == 0 and all(v == 0 for v in z_rates.values())),
            )
            z_err += alu_e
            extra_zone_alu_q += alu_q
            if alu_wt > 0:
                hot_alu_min_wt = alu_wt if hot_alu_min_wt == 0 else min(hot_alu_min_wt, alu_wt)
            if alu_ord is not None:
                min_order = alu_ord if min_order is None else min(min_order, alu_ord)
        aft_containment_mode = _check_unpaid_window_cut(zid, n_blocks, mem_summaries, d_live, has_knill_barrier, has_netlist_audit=has_netlist_audit)

    elif zkind == "concat_2d_grid":
        from ftqc_compose.concat_2d_grid import _check_unpack_conflicts_and_price
        from ftqc_compose.stitched_surface import certify_stitched_surface_block
        from ftqc_compose.surface_hamming import certify_surface_hamming_block
        from ftqc_compose.yoked_surface import certify_yoked_2d_block

        cfam = str(z.get("cold_family", "")).lower()
        if cfam in ("yoked1d", "1d_yoked"):
            raise ValueError("C66-RETIRED-YOKED1D: 1D-Yoked cold family is retired")
        if cfam not in ("surfham", "yoked2d", "stitched"):
            raise ValueError(f"unsupported cold_family {cfam!r} in zone {zid!r}")
        cblocks = z.get("cold_blocks") or []
        if not cblocks:
            raise ValueError(f"concat_2d_grid zone {zid!r} requires non-empty cold_blocks")
        if d_ticks % 6 != 0:
            raise ValueError(f"C65-CLOCK-DIVISIBILITY: schedule D_ticks={d_ticks} must be divisible by 6")
        po_dict = dict(z.get("peierls_options") or {"mgf_mode": "bernoulli", "optimize_chernoff_t": True})
        nr_k = _canonical_rates_tuple(z_rates_str)
        po_k = _canonical_peierls_tuple(po_dict)
        is_zero = (p == 0) and all(v == 0 for v in z_rates.values())
        cold_by_id: dict[str, Any] = {}
        cold_phys_q = 0
        for bidx, cb in enumerate(cblocks):
            fam = str(cb.get("family", cfam)).lower()
            if fam in ("yoked1d", "1d_yoked"):
                raise ValueError("C66-RETIRED-YOKED1D")
            bid = str(cb.get("block_id", f"{zid}_cold_{bidx}"))
            cspec = dict(cb)
            cspec["physical_p"] = p_str
            cspec["noise"] = dec_noise
            cspec["noise_rates"] = z_rates_str
            cspec.setdefault("peierls_options", po_dict)
            if fam == "surfham":
                rb = certify_surface_hamming_block(cspec)
                ep_ticks = int(rb["epoch_physical_ticks"])
                ord_h = max(2, min(int(rb["d_in"]), 2))
            elif fam == "yoked2d":
                rb = certify_yoked_2d_block(cspec)
                ep_ticks = int(rb["epoch_physical_ticks"])
                ord_h = max(2, min(int(rb["d_in"]), 2))
            elif fam == "stitched":
                rb = certify_stitched_surface_block(cspec)
                ep_ticks = int(rb["cycle_physical_ticks"])
                if not bool(rb.get("subthreshold_condition_met", False)):
                    raise ValueError(f"stitched block {bid!r} failed subthreshold Peierls condition")
                ord_h = max(2, int(rb["t"]))
            else:
                raise ValueError(f"unsupported cold block family {fam!r}")
            m_ep = exact_pos_int(cspec["M_ep"], f"{bid}.M_ep")
            if m_ep * ep_ticks < d_ticks:
                raise ValueError(f"C68-SINGLE-EPOCH-BLOWUP: {bid!r} covers {m_ep * ep_ticks} < D_ticks={d_ticks}")
            blk_q = int(rb["block_physical_qubits"])
            cold_phys_q += blk_q
            blk_err = exact_fraction(rb["ler_hi_exact"], "rb.ler_hi_exact")
            z_err += blk_err
            min_order = ord_h if min_order is None else min(min_order, ord_h)
            rb_copy = dict(rb)
            rb_copy["block_id"] = bid
            rb_copy["model_scope"] = "circuit_concat_2d_grid"
            cold_by_id[bid] = rb_copy
            blk_item = {
                "zone_id": zid,
                "name": bid,
                "source": f"concat_2d_grid_{fam}",
                "sector": "XZ",
                "role": "memory",
                "model_scope": "circuit_concat_2d_grid",
                "window_ticks": ep_ticks,
                "physical_qubits_per_block": blk_q,
                "count": m_ep,
                "unit_upper": _rat_up_str(blk_err),
            }
            win_summaries.append(blk_item)
            mem_summaries.append(blk_item)
        d_alu = exact_pos_int(z.get("d_alu") or 3, f"zone({zid}).d_alu")
        unpack_evs = list(z.get("unpack_events") or [])
        unpack_err, hallway_q, _ = _check_unpack_conflicts_and_price(
            unpack_evs, cold_by_id, d_alu, p_str, dec_noise, nr_k, po_k, is_zero
        )
        z_err += unpack_err
        alu_e, alu_peak_q, alu_ord, _alu_wt = _eval_hot_alu_windows(
            z, zid,
            p_str=p_str, dec_noise=dec_noise,
            nr_k=nr_k, po_k=po_k, is_zero=is_zero,
            min_d=d_alu,
        )
        z_err += alu_e
        if alu_ord is not None:
            min_order = alu_ord if min_order is None else min(min_order, alu_ord)
        req_cold_pb = ceil_div(cold_phys_q + hallway_q + alu_peak_q, n_blocks)
        cert_min_pb = max(cert_min_pb, req_cold_pb)
        phys_per_blk = max(phys_per_blk, req_cold_pb)

    elif zkind == "receipt_contract":
        rc_ref = z.get("receipt")
        if not isinstance(rc_ref, dict):
            raise ValueError(f"RECEIPT-UNVERIFIED: zone {zid!r} (receipt_contract) requires receipt=receipt_ref(...)")
        rc_info = verify_receipt_contract(
            rc_ref,
            expected_role="memory",
            problem_p=p,
            problem_noise_model=noise_model,
            problem_noise_rates=z_rates,
            problem_connectivity=connectivity,
            exhibition=exhibition,
        )
        req_pb = int(rc_info["qubits"])
        wt_rc = int(rc_info["ticks"])
        cert_min_pb = max(cert_min_pb, req_pb)
        phys_per_blk = max(phys_per_blk, req_pb)
        cnt_wall = n_blocks * ceil_div(d_live, wt_rc)
        unit_ler = rc_info["error_upper"]
        z_err += cnt_wall * unit_ler
        ord_h = max(2, (int(rc_info["d_eff"]) + 1) // 2)
        min_order = ord_h if min_order is None else min(min_order, ord_h)
        blk_item = {
            "zone_id": zid,
            "name": f"{zid}_receipt_{rc_info['schema']}",
            "kind": "receipt_contract",
            "source": "receipt_contract",
            "receipt_sha256": rc_info["sha256"],
            "receipt_canonical_sha256": rc_info["canonical_sha256"],
            "receipt_schema": rc_info["schema"],
            "sector": "XZ",
            "role": "memory",
            "model_scope": rc_info["model_scope"],
            "distance": int(rc_info["d_eff"]),
            "window_ticks": wt_rc,
            "physical_qubits_per_block": phys_per_blk,
            "count": cnt_wall,
            "unit_upper": _rat_up_str(unit_ler),
        }
        win_summaries.append(blk_item)
        mem_summaries.append(blk_item)

    else:
        raise ValueError(f"UNKNOWN-ZONE-KIND: {zkind!r}")

    if claimed_phys_blk > 0 and claimed_phys_blk < cert_min_pb:
        raise ValueError(
            f"QUBITS-PER-BLOCK-UNDERSTATED: zone {zid!r} physical_qubits_per_block={claimed_phys_blk} < certified {cert_min_pb}"
        )
    _check_zone_window_wall(zid, n_blocks, mem_summaries, d_live)
    total_zone_phys = n_blocks * phys_per_blk + extra_zone_alu_q
    cert_d_list = [int(w.get("distance", 0)) for w in win_summaries if int(w.get("distance", 0)) > 0]
    if z.get("distance") is not None:
        decl_zd = exact_pos_int(z["distance"], f"zone({zid}).distance")
        if cert_d_list and decl_zd < max(cert_d_list):
            raise ValueError(
                f"ZONE-DISTANCE-UNDERSTATED: zone {zid!r} declared distance={decl_zd} < certified {max(cert_d_list)}"
            )
        zone_d_list = cert_d_list + [decl_zd]
    else:
        zone_d_list = cert_d_list
    zone_dist = max(zone_d_list) if zone_d_list else 3
    oracle_cnot_wt = max(
        (
            int(w["window_ticks"])
            for w in win_summaries
            if w.get("kind") == "surface_lop"
            and (str(w.get("role", "")) in ("cnot", "cx", "active") or int(w.get("blocks_support", 1)) >= 2)
        ),
        default=0,
    )
    oracle_cluster_wt = max(
        (int(w["window_ticks"]) for w in win_summaries if w.get("kind") in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert")),
        default=0,
    )
    sp_wts = [int(w["window_ticks"]) for w in win_summaries if w.get("kind") in ("surface_memory", "memory", "spectator_memory", "patch_pair", "surgery")]
    oracle_sp_wt = min(sp_wts) if sp_wts else (6 * zone_dist if zkind == "surface_peierls" else 0)
    mem_wts = [int(w["window_ticks"]) for w in mem_summaries if w.get("kind") != "surface_cw_partition" and int(w.get("window_ticks", 0)) > 0]
    if hot_alu_min_wt > 0:
        mem_wts.append(hot_alu_min_wt)
    w_cert_mem = min(mem_wts) if mem_wts else 0
    zone_summary = {
        "zone_id": zid,
        "kind": zkind,
        "n_blocks": n_blocks,
        "k_block": k_blk,
        "addressability": str(z.get("addressability") or ""),
        "distance": zone_dist,
        "physical_qubits_per_block": phys_per_blk,
        "hot_alu_qubits": extra_zone_alu_q,
        "total_physical_qubits": total_zone_phys,
        "oracle_cnot_ticks": oracle_cnot_wt,
        "oracle_cluster_ticks": oracle_cluster_wt,
        "oracle_surface_peierls_ticks": oracle_sp_wt,
        "w_cert_mem": w_cert_mem,
        "memory_containment_mode": aft_containment_mode if zkind in ("aft_lop_cw", "cluster_cert", "percolation_cert", "symplectic_cluster_cert") else "zone_window_wall",
        "error_upper": _rat_up_str(z_err),
        "effective_fault_order": min_order if min_order is not None else 2,
    }
    return z_err, total_zone_phys, (min_order or 2), win_summaries, zone_summary


@lru_cache(maxsize=64)
def _cached_placement_b_knill_ler(
    d: int,
    b_r: int,
    sec_mode: str,
    p_str: str,
    dec_noise: str,
    rates_items: tuple[tuple[str, str], ...],
) -> tuple[Fraction, int]:
    from ftqc_aft.circuits import build_placement_b_knill_circuit
    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

    b_rates_str = dict(rates_items)
    mgf = "bernoulli" if dec_noise == "depolarizing" else "legacy"
    secs = ("Z", "X") if sec_mode == "XZ" else (sec_mode,)
    unit_ler = Fraction(0, 1)
    min_req_q = 0
    for sk in secs:
        kcirc, kmeta = build_placement_b_knill_circuit(d, sector=sk, b_rounds=b_r, split_detectors=True, with_spectator_idles=True)
        min_req_q = max(min_req_q, 2 * int(kmeta["physical_qubits_per_block"]))
        mg = extract_matching_graph_from_circuit(kcirc, p_str, sector=sk, noise=dec_noise, noise_rates=b_rates_str)
        mp = certify_matching_peierls(mg, mgf_mode=mgf)
        if int(mp["d_circ"] or 0) < d:
            raise ValueError(f"AFT-DISTANCE-COLLAPSE: placement_b_knill {sk} d_circ={mp['d_circ']} < {d}")
        unit_ler += exact_fraction(mp["ler_hi_exact"], "mp.ler_hi_exact")
    return unit_ler, min_req_q


def _eval_bridge(
    br: dict[str, Any],
    *,
    p: Fraction,
    noise_model: str,
    eff_rates: dict[str, Fraction],
    connectivity: str,
    exhibition: bool = False,
) -> tuple[Fraction, int, int, dict[str, Any]]:
    from ftqc.registry import verify_registry_aft_lop_term, verify_registry_cluster_term
    from ftqc_aft.aft_compose import _rat_up_str
    from ftqc_aft.circuits import build_placement_b_knill_circuit
    from ftqc_compose.surface_magic_factory import (
        _cached_surface_memory_ler,
        _cached_surface_surgery_ler,
        _canonical_peierls_tuple,
        _canonical_rates_tuple,
    )
    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

    bid = str(br["bridge_id"])
    bkind = str(br["kind"])
    bq = exact_pos_int(br.get("bridge_qubits", 0), f"bridge({bid}).bridge_qubits")
    cnt = exact_pos_int(br.get("count", 1), f"bridge({bid}).count")
    b_conn = br.get("connectivity")
    if connectivity == "2D-Grid" and (bkind in ALL_TO_ALL_ONLY_BRIDGES or b_conn == "All-to-All"):
        raise ValueError(f"HYBRID-CONNECTIVITY-VIOLATION: bridge {bid!r} ({bkind}) invalid on 2D-Grid")

    b_rates = _validate_pinned_rates(p, eff_rates, br.get("noise_rates"), f"bridges.{bid}")
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    p_str = rat_str(p)
    b_rates_str = {k: rat_str(v) for k, v in b_rates.items()}

    cert_min_lat = 1
    if bkind == "placement_b_knill":
        d = exact_pos_int(br["distance"], f"bridge({bid}).distance")
        b_r = exact_nonneg_int(br.get("b_rounds", d), f"bridge({bid}).b_rounds")
        if b_r < d:
            raise_refusal(
                "AFT-UNPAID-WINDOW-CUT",
                f"AFT-UNPAID-WINDOW-CUT: bridge {bid!r} b_rounds={b_r} < distance={d}",
                explanation={"code": "AFT-UNPAID-WINDOW-CUT", "entity": bid, "actual": b_r, "required": d, "deficit": d - b_r},
            )
        sec_mode = str(br.get("sector", "XZ")).upper()
        unit_ler, min_req_q = _cached_placement_b_knill_ler(
            d,
            b_r,
            sec_mode,
            p_str,
            dec_noise,
            tuple(sorted(b_rates_str.items())),
        )
        if bq < min_req_q:
            raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {bid!r} bridge_qubits={bq} < required {min_req_q}")
        b_err = cnt * unit_ler
        ord_h = (d + 1) // 2
        cert_min_lat = 6 * max(d, b_r)
    elif bkind in ("lattice_surgery_bus", "unpack_hallway"):
        d = exact_pos_int(br["distance"], f"bridge({bid}).distance")
        rounds = exact_pos_int(br.get("b_rounds") or d, f"bridge({bid}).b_rounds")
        if rounds < d:
            raise ValueError(f"INSUFFICIENT-BUFFER: bridge {bid!r} rounds={rounds} < distance={d}")
        if bq < 2 * d * d:
            raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {bid!r} bridge_qubits={bq} < surface patch {2 * d * d}")
        nr_k = _canonical_rates_tuple(b_rates_str)
        po_k = _canonical_peierls_tuple(br.get("params", {}).get("peierls_options"))
        unit_ler = Fraction(0, 1) if p == 0 else (
            _cached_surface_surgery_ler(d, rounds, p_str, dec_noise, nr_k, po_k)
            + _cached_surface_memory_ler(d, rounds, p_str, dec_noise, nr_k, po_k)
        )
        b_err = cnt * unit_ler
        ord_h = (d + 1) // 2
        cert_min_lat = 6 * rounds
    elif bkind in ("teleport_ancilla", "lg1_fetch_alu"):
        rid = br.get("registry_id")
        if not isinstance(rid, str) or not rid:
            raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {bid!r} ({bkind}) requires certified registry_id")
        reg_kind = str(br.get("params", {}).get("registry_kind", "cluster_cert"))
        if reg_kind == "aft_lop_cert":
            ver = verify_registry_aft_lop_term(
                {"registry_id": rid, "registry_sha256": br.get("registry_sha256")},
                physical_p=p,
                noise_model=noise_model,
                pinned_noise_rates=b_rates,
            )
            unit_ler = ver["ler_exact"]
            ord_h = (int(ver["d_circ"]) + 1) // 2
        else:
            dec_cfg = br.get("params", {}).get("decoder", {"algorithm": "equivariant_localized", "detector_range": 2})
            ver = verify_registry_cluster_term(
                {"registry_id": rid, "registry_sha256": br.get("registry_sha256")},
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=b_rates,
            )
            unit_ler = ver["ler_exact"]
            ord_h = int(ver["r_cert"]) + 1
        req_bq = int(ver["physical_qubits_per_block"])
        if bq < req_bq:
            raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {bid!r} bridge_qubits={bq} < certified {req_bq}")
        b_err = cnt * unit_ler
        cert_min_lat = int(ver.get("window_ticks") or ver.get("circuit_ticks") or (6 * int(ver.get("d_circ") or ver.get("r_cert") or 2)))
    elif bkind == "receipt_contract":
        rc_ref = br.get("receipt")
        if not isinstance(rc_ref, dict):
            raise ValueError(f"RECEIPT-UNVERIFIED: bridge {bid!r} (receipt_contract) requires receipt=receipt_ref(...)")
        role_br = str(rc_ref.get("role") or "surgery")
        if role_br not in ("surgery", "extractor"):
            raise_refusal(
                "RECEIPT-ROLE-MISMATCH",
                f"RECEIPT-ROLE-MISMATCH: bridge {bid!r} role {role_br!r} must be 'surgery' or 'extractor'",
            )
        rc_info = verify_receipt_contract(
            rc_ref,
            expected_role=role_br,
            problem_p=p,
            problem_noise_model=noise_model,
            problem_noise_rates=b_rates,
            problem_connectivity=connectivity,
            exhibition=exhibition,
        )
        req_bq = int(rc_info["qubits"])
        if bq < req_bq:
            raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {bid!r} bridge_qubits={bq} < certified {req_bq}")
        b_err = cnt * rc_info["error_upper"]
        ord_h = max(2, (int(rc_info["d_eff"]) + 1) // 2)
        extra_br_meta = {
            "model_scope": rc_info["model_scope"],
            "receipt_sha256": rc_info["sha256"],
            "receipt_schema": rc_info["schema"],
            "receipt_role": role_br,
            "distance": int(rc_info["d_eff"]),
        }
        cert_min_lat = int(rc_info["ticks"])
    else:
        raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: unknown bridge kind {bkind!r}")

    raw_lat = br.get("latency_ticks")
    if raw_lat is None or type(raw_lat) is not int or raw_lat < cert_min_lat:
        raise_refusal(
            "BRIDGE-LATENCY-BELOW-CERT",
            f"BRIDGE-LATENCY-BELOW-CERT: bridge {bid!r} ({bkind}) latency_ticks={raw_lat!r} < certified {cert_min_lat}",
            explanation={
                "code": "BRIDGE-LATENCY-BELOW-CERT",
                "entity": bid,
                "actual": int(raw_lat or 0),
                "required": cert_min_lat,
                "deficit": max(1, cert_min_lat - int(raw_lat or 0)),
            },
        )
    out_br_sum = {
        "bridge_id": bid,
        "kind": bkind,
        "source": br["source"],
        "target": br["target"],
        "bridge_qubits": bq,
        "latency_ticks": int(raw_lat),
        "count": cnt,
        "error_upper": _rat_up_str(b_err),
        "effective_fault_order": ord_h,
    }
    if bkind == "receipt_contract":
        out_br_sum.update(extra_br_meta)
    return b_err, bq, ord_h, out_br_sum


def validate_netlist_against_composed_zones(
    netlist_audit: dict[str, Any],
    ft_spec: dict[str, Any],
    ft_info: dict[str, Any],
    sched_info: dict[str, Any],
) -> None:
    """Cross-validate R1-R7 netlist audit counts/support/barriers against priced composed_zones terms."""
    _s3_zone_kinds = ("aft_lop_cw", "cluster_cert", "percolation_cert", "symplectic_cluster_cert")
    zones_sum = ft_info.get("zones") or []
    total_logical_cap = sum(int(z["n_blocks"]) * int(z["k_block"]) for z in zones_sum)
    q_width = int(netlist_audit.get("qasm_width", 0))
    if total_logical_cap < q_width:
        raise ValueError(
            f"WINDOW-COVERAGE-GAP: composed-zones capacity {total_logical_cap} < qasm_width {q_width}"
        )

    crit_ticks = int(netlist_audit.get("critical_path_ticks", 0))
    d_ticks = int(sched_info.get("D_ticks", 0))
    d_live = exact_pos_int(ft_spec.get("live_duration_ticks", d_ticks), "ft_bound.live_duration_ticks")
    if d_ticks < crit_ticks or d_live < crit_ticks:
        raise ValueError(
            f"DEPTH-BELOW-WINDOW-PATH: D_ticks={d_ticks}, live_duration={d_live} < critical_path={crit_ticks}"
        )

    n_bar = int(netlist_audit.get("barrier_count", 0))
    bridges = list(ft_spec.get("bridges") or [])
    knill_bars = [br for br in bridges if br.get("kind") == "placement_b_knill"]
    zsum_by_id = {str(zs["zone_id"]): zs for zs in zones_sum}

    # S1: Cross-check placed active window durations against certified zone oracle window durations
    min_act_kind = netlist_audit.get("min_active_window_ticks_by_kind") or {}
    min_act_role = netlist_audit.get("min_active_window_ticks_by_role") or {}
    has_aft_zone = any(zs.get("kind") == "aft_lop_cw" for zs in zones_sum)
    has_clus_zone = any(zs.get("kind") in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert") for zs in zones_sum)
    for zs in zones_sum:
        zk = zs.get("kind")
        zid_v = zs.get("zone_id")
        if zk == "aft_lop_cw":
            req_cx = int(zs.get("oracle_cnot_ticks", 0))
            if req_cx > 0:
                if "cnot" in min_act_role and int(min_act_role["cnot"]) < req_cx:
                    raise_refusal(
                        "WINDOW-DURATION-BELOW-CERT",
                        f"WINDOW-DURATION-BELOW-CERT: zone {zid_v!r} active cnot window_ticks={min_act_role['cnot']} < certified {req_cx}",
                        explanation={"code": "WINDOW-DURATION-BELOW-CERT", "entity": str(zid_v), "actual": int(min_act_role["cnot"]), "required": req_cx, "deficit": req_cx - int(min_act_role["cnot"])},
                    )
                if "surface_lop" in min_act_kind and int(min_act_kind["surface_lop"]) < req_cx:
                    raise_refusal(
                        "WINDOW-DURATION-BELOW-CERT",
                        f"WINDOW-DURATION-BELOW-CERT: zone {zid_v!r} active surface_lop window_ticks={min_act_kind['surface_lop']} < certified {req_cx}",
                        explanation={"code": "WINDOW-DURATION-BELOW-CERT", "entity": str(zid_v), "actual": int(min_act_kind["surface_lop"]), "required": req_cx, "deficit": req_cx - int(min_act_kind["surface_lop"])},
                    )
        if zk in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert"):
            req_cl = int(zs.get("oracle_cluster_ticks", 0))
            if req_cl > 0:
                for ck_cand in ("cluster_cert", "symplectic_cluster_cert", "percolation_cert"):
                    if ck_cand in min_act_kind and int(min_act_kind[ck_cand]) < req_cl:
                        raise ValueError(
                            f"WINDOW-DURATION-BELOW-CERT: zone {zid_v!r} {ck_cand} window_ticks={min_act_kind[ck_cand]} < certified {req_cl}"
                        )
        if zk == "surface_peierls":
            req_sp = int(zs.get("oracle_surface_peierls_ticks", 6 * int(zs.get("distance", 3))))
            if "surface_peierls" in min_act_kind and int(min_act_kind["surface_peierls"]) < req_sp:
                raise ValueError(
                    f"WINDOW-DURATION-BELOW-CERT: zone {zid_v!r} surface_peierls window_ticks={min_act_kind['surface_peierls']} < certified {req_sp}"
                )
            if (not has_aft_zone) and (not has_clus_zone) and "surface_lop" in min_act_kind and int(min_act_kind["surface_lop"]) < req_sp:
                raise ValueError(
                    f"WINDOW-DURATION-BELOW-CERT: zone {zid_v!r} surface_peierls cannot use surface_lop window_ticks={min_act_kind['surface_lop']} < {req_sp}"
                )

    total_bar_cuts = int(netlist_audit.get("total_barrier_cuts", n_bar))
    req_knill_cuts = max(n_bar, total_bar_cuts)
    if n_bar > 0:
        total_knill_cnt = sum(int(br.get("count", 1)) for br in knill_bars)
        if total_knill_cnt < req_knill_cuts:
            raise_refusal(
                "BARRIER-CONCURRENCY-UNPAID",
                f"BARRIER-CONCURRENCY-UNPAID: placement_b_knill count {total_knill_cnt} < required placed barrier cuts {req_knill_cuts}",
                explanation={"code": "BARRIER-CONCURRENCY-UNPAID", "entity": "placement_b_knill", "actual": total_knill_cnt, "required": req_knill_cuts, "deficit": req_knill_cuts - total_knill_cnt},
            )
        min_b_r = int(netlist_audit.get("min_barrier_rounds", 1))
        for br in knill_bars:
            b_r = int(br.get("b_rounds", br["distance"]))
            b_dist = int(br["distance"])
            if b_r < min_b_r:
                raise ValueError(
                    f"BARRIER-CONCURRENCY-UNPAID: placement_b_knill b_rounds={b_r} < placed barrier min_rounds={min_b_r}"
                )
            for node_id in (str(br.get("source", "")), str(br.get("target", ""))):
                nz = zsum_by_id.get(node_id)
                if nz is not None and nz.get("kind") in _s3_zone_kinds:
                    zd_req = int(nz.get("distance", 3))
                    if b_dist < zd_req or b_r < zd_req:
                        raise ValueError(
                            f"AFT-UNPAID-WINDOW-CUT: bridge {br.get('bridge_id')!r} (d={b_dist}, b_rounds={b_r}) < zone {node_id!r} distance {zd_req}"
                        )
        knill_q = sum(int(br.get("bridge_qubits", 0)) for br in knill_bars)
        res_bar_q = exact_nonneg_int(ft_spec.get("reserved_barrier_qubits", 0), "ft_bound.reserved_barrier_qubits")
        peak_bar_q = int(netlist_audit.get("peak_concurrent_barrier_qubits", 0))
        if max(knill_q, res_bar_q) < peak_bar_q:
            raise_refusal(
                "BARRIER-CONCURRENCY-UNPAID",
                f"BARRIER-CONCURRENCY-UNPAID: Knill/reserved budget {max(knill_q, res_bar_q)} < peak barrier {peak_bar_q}",
                explanation={"code": "BARRIER-CONCURRENCY-UNPAID", "entity": "barrier_budget", "actual": max(knill_q, res_bar_q), "required": peak_bar_q, "deficit": peak_bar_q - max(knill_q, res_bar_q)},
            )

    # Build deterministic physical & logical zone block index ranges for bridges, transversal_block, and S3
    non_knill_bridges = [br for br in bridges if br.get("kind") != "placement_b_knill"]
    der_facs = ft_info.get("factories") or {}
    fac_delivs: dict[str, int] = {}
    for fb in sched_info.get("factories", []) or []:
        rk_fb = str(fb.get("resource", ""))
        d_fb = int(fb.get("deliveries", 0))
        df_m = der_facs.get(rk_fb)
        if isinstance(df_m, dict) and df_m.get("kind") == "placed_factory":
            d_fb *= max(1, int(df_m.get("deliveries_per_run", 1)))
        fac_delivs[rk_fb] = fac_delivs.get(rk_fb, 0) + d_fb
    cons_res = ft_spec.get("consumed_resources") or {}
    for rk_c, cnt_c in cons_res.items():
        if str(rk_c) not in fac_delivs and str(rk_c) in der_facs:
            df_meta = der_facs[str(rk_c)]
            opd = max(1, int(df_meta.get("outputs_per_delivery", df_meta.get("outputs_per_batch", 1))))
            fac_delivs[str(rk_c)] = ceil_div(int(cnt_c), opd)

    zone_blk_ranges: list[tuple[str, int, int]] = []
    zone_logical_ranges: list[tuple[dict[str, Any], int, int]] = []
    blk_cursor = 0
    log_cursor = 0
    for zs_r in zones_sum:
        nb_r = max(1, int(zs_r.get("n_blocks", 1)))
        kb_r = max(1, int(zs_r.get("k_block", 1)))
        zone_blk_ranges.append((str(zs_r["zone_id"]), blk_cursor, blk_cursor + nb_r))
        blk_cursor += nb_r
        zone_logical_ranges.append((zs_r, log_cursor, log_cursor + nb_r * kb_r))
        log_cursor += nb_r * kb_r

    # RT-7: Validate transversal_block zones against non-Pauli QASM3 ops
    nonpauli_ops = netlist_audit.get("nonpauli_op_wires") or []
    for zs_tb, zlo, zhi in zone_logical_ranges:
        kb_tb = max(1, int(zs_tb.get("k_block", 1)))
        if kb_tb <= 1 or zs_tb.get("addressability") != "transversal_block":
            continue
        zid_tb = str(zs_tb["zone_id"])
        touched_lanes_by_blk: dict[int, set[int]] = {}
        for op_k, qs_op in nonpauli_ops:
            if op_k in ("x", "y", "z", "id", "reset", "measure"):
                continue
            hits = [((int(q) - zlo) // kb_tb, (int(q) - zlo) % kb_tb) for q in qs_op if zlo <= int(q) < zhi]
            if not hits:
                continue
            if len(hits) != len({b for b, _ in hits}):
                raise ValueError(
                    f"NON-TRANSVERSAL-BLOCK-OP: zone {zid_tb!r} (k_block={kb_tb}, transversal_block) forbids intra-block gate {op_k}{qs_op}"
                )
            if len({ln for _, ln in hits}) > 1:
                raise ValueError(
                    f"NON-TRANSVERSAL-BLOCK-OP: zone {zid_tb!r} (k_block={kb_tb}, transversal_block) forbids cross-lane gate {op_k}{qs_op}"
                )
            for b_h, ln_h in hits:
                touched_lanes_by_blk.setdefault(b_h, set()).add(ln_h)
        for b_h, lanes_h in sorted(touched_lanes_by_blk.items()):
            if 0 < len(lanes_h) < kb_tb:
                raise ValueError(
                    f"NON-TRANSVERSAL-BLOCK-OP: zone {zid_tb!r} (k_block={kb_tb}, transversal_block) block {b_h} acts on partial lanes {sorted(lanes_h)}"
                )

    def _zones_for_blocks(blk_ids: list[int]) -> set[str]:
        out_z: set[str] = set()
        for bi in blk_ids:
            for zn, lo, hi in zone_blk_ranges:
                if lo <= bi < hi:
                    out_z.add(zn)
        return out_z

    cross_pair_req: dict[tuple[str, str], int] = {}
    zone_active_wins: dict[str, int] = {}
    for wsp in netlist_audit.get("window_block_spans") or []:
        touched = _zones_for_blocks(wsp.get("blocks") or [])
        w_cnt_sp = max(1, int(wsp.get("count", 1)))
        for zn in touched:
            zone_active_wins[zn] = zone_active_wins.get(zn, 0) + w_cnt_sp
        if len(touched) >= 2:
            ts_z = sorted(touched)
            for ia in range(len(ts_z)):
                for ib in range(ia + 1, len(ts_z)):
                    pair = (ts_z[ia], ts_z[ib])
                    cross_pair_req[pair] = cross_pair_req.get(pair, 0) + w_cnt_sp

    # P5 / RT-7: Unconditional BRIDGE-COUNT-UNDERCOUNT enforcement (including 0-bridge gaps)
    pair_cap: dict[tuple[str, str], int] = {}
    node_cap: dict[str, int] = {}
    for br in non_knill_bridges:
        sn = str(br.get("source", ""))
        tn = str(br.get("target", ""))
        bc = int(br.get("count", 1))
        pair_cap[tuple(sorted((sn, tn)))] = pair_cap.get(tuple(sorted((sn, tn))), 0) + bc
        node_cap[sn] = node_cap.get(sn, 0) + bc
        node_cap[tn] = node_cap.get(tn, 0) + bc

    zraw_by_id = {str(zr["zone_id"]): zr for zr in (ft_spec.get("zones") or [])}
    fac_decl_by_res = {str(fx.get("resource", "")): fx for fx in (ft_spec.get("factories") or [])}

    # (a) Factory delivery bridges
    for fac_res, req_d in fac_delivs.items():
        if req_d <= 0:
            continue
        fx_d = fac_decl_by_res.get(fac_res)
        need_br = False
        if fx_d is not None:
            tz_f = fx_d.get("target_zone") or (str(zones_sum[0]["zone_id"]) if zones_sum else "")
            zr_f = zraw_by_id.get(str(tz_f))
            if zr_f is not None and _zone_code_family(zr_f) != _factory_code_family(fx_d):
                need_br = True
        paid_fn = None
        for fn in (f"factory:{fac_res}", fac_res):
            if fn in node_cap:
                paid_fn = (fn, node_cap[fn])
                if node_cap[fn] < req_d:
                    raise_refusal(
                        "BRIDGE-COUNT-UNDERCOUNT",
                        f"BRIDGE-COUNT-UNDERCOUNT: factory bridge from {fn!r} count={node_cap[fn]} < deliveries={req_d}",
                        explanation={"code": "BRIDGE-COUNT-UNDERCOUNT", "entity": fn, "actual": node_cap[fn], "required": req_d},
                    )
        if need_br and paid_fn is None:
            raise_refusal(
                "BRIDGE-COUNT-UNDERCOUNT",
                f"BRIDGE-COUNT-UNDERCOUNT: missing factory bridge for {fac_res!r} (deliveries={req_d})",
                explanation={"code": "BRIDGE-COUNT-UNDERCOUNT", "entity": f"factory:{fac_res}", "actual": 0, "required": req_d},
            )

    # (b) Unpack hallway events
    for z_raw in ft_spec.get("zones") or []:
        if z_raw.get("kind") == "concat_2d_grid" and z_raw.get("unpack_events"):
            zid_u = str(z_raw["zone_id"])
            req_u = sum(int(ev.get("count", 1)) for ev in z_raw.get("unpack_events") or [])
            paid_u = sum(
                int(br.get("count", 1))
                for br in non_knill_bridges
                if br.get("kind") == "unpack_hallway" and (str(br.get("source")) == zid_u or str(br.get("target")) == zid_u)
            )
            if paid_u < req_u and (paid_u > 0 or (len(zones_sum) >= 2 and not z_raw.get("hot_alu_windows"))):
                raise_refusal(
                    "BRIDGE-COUNT-UNDERCOUNT",
                    f"BRIDGE-COUNT-UNDERCOUNT: unpack_hallway count={paid_u} < unpack_events={req_u} for zone {zid_u!r}",
                    explanation={"code": "BRIDGE-COUNT-UNDERCOUNT", "entity": zid_u, "actual": paid_u, "required": req_u},
                )

    # (c) Addressed zones relying on bridges
    for z_raw in ft_spec.get("zones") or []:
        zid_a = str(z_raw["zone_id"])
        if z_raw.get("addressability") in ("addressed_surgery", "hot_alu_fetch") and not z_raw.get("hot_alu_windows"):
            req_addr = max(1, zone_active_wins.get(zid_a, 0))
            paid_addr = node_cap.get(zid_a, 0)
            if paid_addr < req_addr:
                raise_refusal(
                    "BRIDGE-COUNT-UNDERCOUNT",
                    f"BRIDGE-COUNT-UNDERCOUNT: addressing bridge for zone {zid_a!r} count={paid_addr} < addressed_ops={req_addr}",
                    explanation={"code": "BRIDGE-COUNT-UNDERCOUNT", "entity": zid_a, "actual": paid_addr, "required": req_addr},
                )

    # (d) Cross-zone multi-block windows
    for (za, zb), req_cx_w in cross_pair_req.items():
        paid_cx = pair_cap.get((za, zb), 0)
        if paid_cx < req_cx_w:
            raise_refusal(
                "BRIDGE-COUNT-UNDERCOUNT",
                f"BRIDGE-COUNT-UNDERCOUNT: cross-zone bridge ({za}, {zb}) count={paid_cx} < cross-zone windows={req_cx_w}",
                explanation={"code": "BRIDGE-COUNT-UNDERCOUNT", "entity": f"{za}<->{zb}", "actual": paid_cx, "required": req_cx_w},
            )

    # S3 / Q5 / RT-3: Deterministic block ownership (NO contestant cert.kind spoofing, NO hot_alu_fetch stripping)
    non_cw_aft_zones = [
        zs for zs in zones_sum
        if zs.get("kind") in _s3_zone_kinds and zs.get("memory_containment_mode") != "cw_dual_sector"
    ]
    if non_cw_aft_zones:
        block_zone_map: dict[int, dict[str, Any]] = {}
        if len(zones_sum) == 1:
            z0_m = zones_sum[0]
            for b_i in range(max(int(z0_m["n_blocks"]) * max(1, int(z0_m.get("k_block", 1))), q_width)):
                block_zone_map[b_i] = z0_m
        else:
            # Map declared non-CW logical wires deterministically before CW ALU scratchpads
            ordered_z = [z for z in zones_sum if z.get("memory_containment_mode") != "cw_dual_sector"] + [
                z for z in zones_sum if z.get("memory_containment_mode") == "cw_dual_sector"
            ]
            off_b = 0
            for zs_m in ordered_z:
                cap_m = max(1, int(zs_m["n_blocks"])) * max(1, int(zs_m.get("k_block", 1)))
                for b_i in range(off_b, off_b + cap_m):
                    block_zone_map.setdefault(b_i, zs_m)
                off_b += cap_m
        for wb_s in netlist_audit.get("window_block_spans") or []:
            if wb_s.get("is_pauli") or wb_s.get("is_meas"):
                continue
            ck_w = str(wb_s.get("kind") or "")
            if ck_w != "surface_lop":
                continue
            for bi_w in wb_s.get("blocks") or []:
                bz_w = block_zone_map.get(int(bi_w))
                if (
                    bz_w is not None
                    and bz_w.get("kind") in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert")
                    and bz_w.get("addressability") != "hot_alu_fetch"
                ):
                    raise ValueError(
                        f"AFT-LOP-SUPPORT-UNDERCOUNT: window {wb_s.get('id')!r} on non-ALU zone {bz_w['zone_id']!r} ({bz_w.get('kind')}) cannot use cert.kind='surface_lop'"
                    )

        # Per-zone placed barrier checks (width, b_rounds, stride ancillas, and per-zone cuts)
        cuts_per_zone: dict[str, int] = {}
        for bi_d in netlist_audit.get("barrier_intervals_detail", []) or []:
            b_list = [int(x) for x in bi_d.get("blocks", [])]
            b_req_d = int(bi_d.get("d", 3))
            b_req_anc = 0
            touched_z_ids: list[str] = []
            for b_x in b_list:
                bz = block_zone_map.get(b_x)
                if bz is not None:
                    bz_id = str(bz["zone_id"])
                    touched_z_ids.append(bz_id)
                    cuts_per_zone[bz_id] = cuts_per_zone.get(bz_id, 0) + 1
                    b_req_d = max(b_req_d, int(bz.get("distance", 3)))
                    b_req_anc += 2 * int(bz.get("physical_qubits_per_block", 0))
            if int(bi_d.get("b_rounds", 0)) < b_req_d:
                raise_refusal(
                    "BARRIER-CONCURRENCY-UNPAID",
                    f"BARRIER-CONCURRENCY-UNPAID: KNILL-WIDTH-DEFICIT: barrier {bi_d.get('id')!r} b_rounds={bi_d.get('b_rounds')} < zone distance {b_req_d}",
                    explanation={"code": "BARRIER-CONCURRENCY-UNPAID", "subcode": "KNILL-WIDTH-DEFICIT", "entity": str(bi_d.get("id")), "actual": int(bi_d.get("b_rounds", 0)), "required": b_req_d, "deficit": b_req_d - int(bi_d.get("b_rounds", 0))},
                )
            if int(bi_d.get("t_end", 0)) - int(bi_d.get("t_start", 0)) < 6 * int(bi_d.get("b_rounds", 0)) + 6:
                act_w = int(bi_d.get("t_end", 0)) - int(bi_d.get("t_start", 0))
                req_w = 6 * int(bi_d.get("b_rounds", 0)) + 6
                raise_refusal(
                    "BARRIER-CONCURRENCY-UNPAID",
                    f"BARRIER-CONCURRENCY-UNPAID: barrier {bi_d.get('id')!r} physical width < 6*b_rounds+6",
                    explanation={"code": "BARRIER-CONCURRENCY-UNPAID", "entity": str(bi_d.get("id")), "actual": act_w, "required": req_w, "deficit": req_w - act_w},
                )
            if b_req_anc > 0 and int(bi_d.get("ancilla_qubits", 0)) < b_req_anc:
                raise_refusal(
                    "BARRIER-CONCURRENCY-UNPAID",
                    f"BARRIER-CONCURRENCY-UNPAID: barrier {bi_d.get('id')!r} ancilla_qubits={bi_d.get('ancilla_qubits')} < 2*sum(stride)={b_req_anc}",
                    explanation={"code": "BARRIER-CONCURRENCY-UNPAID", "entity": str(bi_d.get("id")), "actual": int(bi_d.get("ancilla_qubits", 0)), "required": b_req_anc, "deficit": b_req_anc - int(bi_d.get("ancilla_qubits", 0))},
                )

        for ncz in non_cw_aft_zones:
            nz_id = str(ncz["zone_id"])
            nz_d = int(ncz.get("distance", 3))
            nz_cuts_needed = cuts_per_zone.get(nz_id, 0)
            nz_knill_paid = sum(
                int(br.get("count", 1))
                for br in knill_bars
                if (str(br.get("source")) == nz_id or str(br.get("target")) == nz_id)
                and int(br.get("distance", 0)) >= nz_d
                and int(br.get("b_rounds", br.get("distance", 0))) >= nz_d
            )
            if nz_cuts_needed > nz_knill_paid:
                raise_refusal(
                    "AFT-UNPAID-WINDOW-CUT",
                    f"AFT-UNPAID-WINDOW-CUT: zone {nz_id!r} placed Knill cuts {nz_cuts_needed} > paid cuts {nz_knill_paid} at d>={nz_d}",
                    explanation={"code": "AFT-UNPAID-WINDOW-CUT", "entity": nz_id, "required": nz_cuts_needed, "actual": nz_knill_paid, "deficit": nz_cuts_needed - nz_knill_paid},
                )

        per_blk = netlist_audit.get("per_block_audit") or {}
        for b_key, b_res in per_blk.items():
            bi = int(b_key)
            bz = block_zone_map.get(bi)
            if bz is None or bz.get("memory_containment_mode") == "cw_dual_sector":
                continue
            w_mem_lim = int(bz.get("w_cert_mem", 0))
            if b_res.get("multi_block_desync"):
                raise_refusal(
                    "MEMORY-CONTAINMENT-GAP",
                    f"MEMORY-CONTAINMENT-GAP: block {bi} multi-block window {b_res['multi_block_desync']!r} violates barrier lockstep",
                    explanation={"code": "MEMORY-CONTAINMENT-GAP", "entity": str(bz["zone_id"]), "block": bi, "window": str(b_res["multi_block_desync"])},
                )
            if b_res.get("has_multi_window_straddle") or b_res.get("has_active_mem_gap"):
                raise_refusal(
                    "MEMORY-CONTAINMENT-GAP",
                    f"MEMORY-CONTAINMENT-GAP: AFT-UNPAID-WINDOW-CUT: block {bi} in non-CW zone {bz['zone_id']!r} straddles active/memory windows without intervening Knill barrier",
                    explanation={"code": "MEMORY-CONTAINMENT-GAP", "entity": str(bz["zone_id"]), "block": bi},
                )
            if w_mem_lim > 0 and int(b_res.get("max_mem_seg_ticks", 0)) > w_mem_lim:
                raise_refusal(
                    "MEMORY-CONTAINMENT-GAP",
                    f"MEMORY-CONTAINMENT-GAP: AFT-UNPAID-WINDOW-CUT: block {bi} in non-CW zone {bz['zone_id']!r} unbarriered span {b_res['max_mem_seg_ticks']} > w_cert_mem={w_mem_lim}",
                    explanation={"code": "MEMORY-CONTAINMENT-GAP", "entity": str(bz["zone_id"]), "block": bi, "actual": int(b_res.get("max_mem_seg_ticks", 0)), "required": w_mem_lim},
                )
        all_ft_blks = list(ft_info.get("blocks") or [])
        win_spans_all = list(netlist_audit.get("window_block_spans") or [])
        for bz_c in non_cw_aft_zones:
            zid_c = str(bz_c["zone_id"])
            zk_c = str(bz_c.get("kind") or "")
            ell_cert = int(bz_c.get("oracle_cnot_ticks", 0) or bz_c.get("oracle_cluster_ticks", 0) or bz_c.get("w_cert_mem", 0))
            if ell_cert <= 0:
                continue
            bz_blocks_set = {bi_m for bi_m, z_m in block_zone_map.items() if str(z_m.get("zone_id")) == zid_c}
            if not bz_blocks_set:
                continue
            seen_wids_c: set[str] = set()
            req_act_units = 0
            for wb_c in win_spans_all:
                wid_wb = str(wb_c.get("id", ""))
                if wid_wb in seen_wids_c:
                    continue
                if wb_c.get("is_pauli") or wb_c.get("is_meas"):
                    continue
                wt_wb = max(int(wb_c.get("window_ticks", 0)), int(wb_c.get("span_ticks", 0)))
                if wt_wb <= 0:
                    continue
                w_blks = {int(bx) for bx in (wb_c.get("blocks") or [])}
                if not (w_blks & bz_blocks_set):
                    continue
                ck_wb = str(wb_c.get("kind") or "")
                if zk_c == "aft_lop_cw" and ck_wb != "surface_lop":
                    continue
                seen_wids_c.add(wid_wb)
                req_act_units += ceil_div(wt_wb, ell_cert)
            if req_act_units <= 0:
                continue
            z_blks_priced = [blk_p for blk_p in all_ft_blks if str(blk_p.get("zone_id")) == zid_c]
            if zk_c == "aft_lop_cw":
                act_blks = [
                    blk_p for blk_p in z_blks_priced
                    if blk_p.get("kind") == "surface_lop"
                    and (str(blk_p.get("role", "")) in ("cnot", "cx", "active") or int(blk_p.get("blocks_support", 1)) >= 2)
                ]
                if not act_blks:
                    act_blks = [blk_p for blk_p in z_blks_priced if blk_p.get("kind") == "surface_lop"]
            else:
                act_blks = z_blks_priced
            has_split_sec = any(str(blk_p.get("sector", "")).upper() in ("X", "Z") for blk_p in act_blks)
            if has_split_sec:
                x_cnt = sum(int(blk_p.get("count", 1)) for blk_p in act_blks if str(blk_p.get("sector", "XZ")).upper() in ("X", "XZ"))
                z_cnt = sum(int(blk_p.get("count", 1)) for blk_p in act_blks if str(blk_p.get("sector", "XZ")).upper() in ("Z", "XZ"))
                priced_act_units = min(x_cnt, z_cnt)
            else:
                priced_act_units = sum(int(blk_p.get("count", 1)) for blk_p in act_blks)
            if priced_act_units < req_act_units:
                raise_refusal(
                    "MEMORY-CONTAINMENT-GAP",
                    f"MEMORY-CONTAINMENT-GAP: zone {zid_c!r} priced active units={priced_act_units} < required {req_act_units}",
                    explanation={
                        "code": "MEMORY-CONTAINMENT-GAP",
                        "entity": zid_c,
                        "actual": priced_act_units,
                        "required": req_act_units,
                    },
                )

    ft_zones = list(ft_spec.get("zones") or [])
    if any(z.get("kind") == "aft_lop_cw" for z in ft_zones):
        all_blocks = list(ft_info.get("blocks") or [])
        need_lop = int(netlist_audit.get("nontrivial_lop_window_count", 0))
        lop_blocks = [b for b in all_blocks if b.get("kind") == "surface_lop"]
        priced_lop_cnt = sum(int(b.get("count", 1)) for b in lop_blocks)
        if priced_lop_cnt < need_lop:
            raise ValueError(
                f"AFT-LOP-SUPPORT-UNDERCOUNT: priced surface_lop count {priced_lop_cnt} < netlist LOP windows {need_lop}"
            )
        if need_lop > 0:
            need_sup = int((netlist_audit.get("max_support_by_kind") or {}).get("surface_lop", 1))
            max_priced_sup = max((int(b.get("blocks_support", 1)) for b in lop_blocks), default=0)
            if max_priced_sup < need_sup:
                raise ValueError(
                    f"AFT-LOP-SUPPORT-UNDERCOUNT: max priced LOP support {max_priced_sup} < pullback |S|={need_sup}"
                )
        wbs_lop = list(netlist_audit.get("window_block_spans") or [])
        need_lop_2q = sum(
            max(1, int(wb.get("count", 1)))
            for wb in wbs_lop
            if wb.get("kind") == "surface_lop"
            and not wb.get("is_pauli")
            and not wb.get("is_meas")
            and len(wb.get("blocks") or []) >= 2
        )
        if need_lop_2q > 0:
            lop_2q_blocks = [
                b for b in lop_blocks
                if str(b.get("role", "")) in ("cnot", "cx", "active") or int(b.get("blocks_support", 1)) >= 2
            ]
            if any(str(b.get("sector", "")).upper() in ("X", "Z") for b in lop_2q_blocks):
                x2 = sum(int(b.get("count", 1)) for b in lop_2q_blocks if str(b.get("sector", "XZ")).upper() in ("X", "XZ"))
                z2 = sum(int(b.get("count", 1)) for b in lop_2q_blocks if str(b.get("sector", "XZ")).upper() in ("Z", "XZ"))
                priced_lop_2q = min(x2, z2)
            else:
                priced_lop_2q = sum(int(b.get("count", 1)) for b in lop_2q_blocks)
            if priced_lop_2q < need_lop_2q:
                raise ValueError(
                    f"AFT-LOP-SUPPORT-UNDERCOUNT: priced 2-block surface_lop windows {priced_lop_2q} < netlist 2-block LOP windows {need_lop_2q}"
                )
        need_clus = int(netlist_audit.get("nontrivial_cluster_window_count", 0))
        if need_clus > 0:
            clus_kinds = ("cluster_cert", "surface_peierls", "surface_memory", "patch_pair", "surgery", "symplectic_cluster_cert")
            priced_clus_cnt = sum(int(b.get("count", 1)) for b in all_blocks if b.get("kind") in clus_kinds)
            if priced_clus_cnt < need_clus:
                raise ValueError(
                    f"AFT-LOP-SUPPORT-UNDERCOUNT: priced Rule P-B cluster/peierls windows {priced_clus_cnt} < {need_clus}"
                )


def eval_composed_zones_ft_bound(
    ft_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    sched_info: dict[str, Any],
    closed_box: bool,
    *,
    strict: bool = False,
    strict_v4: bool = False,
    noise_rates: dict[str, Fraction] | None = None,
    raw_schedule: dict[str, Any] | None = None,
    connectivity: str | None = None,
    netlist_audit: dict[str, Any] | None = None,
    deferred_netlist_audit: bool = False,
) -> tuple[Fraction, dict[str, Any]]:
    """Evaluate `ft_bound.engine == 'composed-zones'` inside `algorithm_cert`."""
    from ftqc_aft.aft_compose import _rat_up_str
    from ftqc_aft.aft_factories import certify_aft_factory
    from ftqc_decoders.stored_witness import check_forbidden_mwd_ceiling
    from ftqc_compose.slot_checks import _certify_surface_in_qldpc_slot, _certify_v4_qldpc_factory_slot
    from ftqc_compose.qldpc_magic_factories import SURFACE_ROUND_FACTORY_SCHEMES

    if not strict_v4:
        raise ValueError("COMPOSED-ZONES-REQUIRES-V4: composed-zones engine requires ftqc_algo_cert-4")
    if _has_forbidden_key(ft_spec, "verified_component_radius"):
        raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: bare verified_component_radius is prohibited")
    if ft_spec.get("heuristic_formula") or "0.1" in str(ft_spec.get("magic_formula", "")):
        raise ValueError("HEURISTIC-SURFACE-FORBIDDEN: unverified 0.1(100p)^((d+1)/2) formulas are prohibited")
    check_forbidden_mwd_ceiling(ft_spec, "ft_bound")
    if bool(ft_spec.get("split_hyperedges", False)):
        raise ValueError("AFT-UNSOUND-HYPEREDGE-SPLIT: hyperedge splitting prohibited in composed-zones")
    if bool(ft_spec.get("single_block_weight_override", False)):
        raise ValueError("AFT-LOP-WEIGHT-UNDERCOUNT: overriding multi-block |S(t)|=1 prohibited")
    if bool(ft_spec.get("omit_spectator_idles", False)):
        raise ValueError("AFT-SPECTATOR-IDLE-MISSING: spectator idles cannot be omitted")
    audit_composed_zones_ft_bound(ft_spec, strict=True)

    conn = str(connectivity or ft_spec.get("connectivity") or "All-to-All")
    div_lbl = str(ft_spec.get("division_name") or ft_spec.get("division_id") or "")
    if div_lbl:
        low_div = div_lbl.lower()
        if conn == "All-to-All" and ("2d-grid" in low_div or "2d_grid" in low_div or "grid surface" in low_div):
            raise ValueError(f"DIVISION-LABEL-MISMATCH: All-to-All composed-zones incompatible with division {div_lbl!r}")
        if conn == "2D-Grid" and "all-to-all" in low_div:
            raise ValueError(f"DIVISION-LABEL-MISMATCH: 2D-Grid composed-zones incompatible with division {div_lbl!r}")
    if isinstance(raw_schedule, dict) and raw_schedule.get("clock_unit") != "physical_ticks":
        raise ValueError(
            f"CLOCK-UNIT-MISSING: composed-zones requires clock_unit='physical_ticks', got {raw_schedule.get('clock_unit')!r}"
        )

    exhibition = bool(ft_spec.get("exhibition", False))
    eff_rates = _validate_pinned_rates(p, noise_rates, ft_spec.get("noise_rates"), "ft_bound")
    retry_tail = exact_fraction(sched_info.get("retry_exhaustion_upper", 0), "sched.retry_exhaustion_upper")
    d_ticks = int(sched_info.get("D_ticks", 1))
    d_live = exact_pos_int(ft_spec.get("live_duration_ticks", d_ticks), "ft_bound.live_duration_ticks")
    if d_live < d_ticks:
        raise ValueError(f"WINDOW-WALL-UNDERCOUNT: live_duration_ticks={d_live} < D_ticks={d_ticks}")

    zones = list(ft_spec.get("zones") or [])
    if not zones:
        raise ValueError("COMPOSED-ZONES-MISSING: ft_bound.zones must be non-empty")
    bridges = list(ft_spec.get("bridges") or [])
    factories_in = list(ft_spec.get("factories") or [])
    consumed_res = ft_spec.get("consumed_resources", {})

    zone_map = {str(z["zone_id"]): z for z in zones}
    if len(zone_map) != len(zones):
        raise ValueError("COMPOSED-ZONES-DUPLICATE: duplicate zone_id in ft_bound.zones")

    # Enforce mandatory bridge connectivity across zones and mismatched zone/factory code families
    bridge_edges: set[tuple[str, str]] = set()
    addr_bridged_zones: set[str] = set()
    _addr_kinds = frozenset({"teleport_ancilla", "lg1_fetch_alu", "lattice_surgery_bus", "unpack_hallway"})
    for br in bridges:
        s_node = str(br["source"])
        t_node = str(br["target"])
        bridge_edges.add((s_node, t_node))
        bridge_edges.add((t_node, s_node))
        br_rc_role = (br.get("receipt") or {}).get("role") if isinstance(br.get("receipt"), dict) else None
        if str(br.get("kind", "")) in _addr_kinds or (br.get("kind") == "receipt_contract" and br_rc_role in ("surgery", "extractor")):
            addr_bridged_zones.add(t_node)
            addr_bridged_zones.add(s_node)

    if len(zones) > 1:
        root_z = str(zones[0]["zone_id"])
        seen = {root_z}
        queue = [root_z]
        while queue:
            cur = queue.pop(0)
            for u, v in bridge_edges:
                if u == cur and v in zone_map and v not in seen:
                    seen.add(v)
                    queue.append(v)
        if seen != set(zone_map.keys()):
            raise ValueError(
                f"HYBRID-UNCOSTED-BRIDGE: multi-zone layout lacks connecting bridge(s); reached {sorted(seen)} vs {sorted(zone_map.keys())}"
            )

    for f in factories_in:
        tz = f.get("target_zone")
        if tz is None:
            if len(zones) == 1:
                tz = zones[0]["zone_id"]
            else:
                raise ValueError(
                    f"HYBRID-UNCOSTED-BRIDGE: factory {f['resource']!r} omits target_zone in multi-zone layout"
                )
        if tz not in zone_map:
            raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: factory {f['resource']!r} targets unknown zone {tz!r}")
        zfam = _zone_code_family(zone_map[tz])
        ffam = _factory_code_family(f)
        if zfam != ffam:
            f_node = f"factory:{f['resource']}"
            has_bridge = (f_node, tz) in bridge_edges or (str(f["resource"]), tz) in bridge_edges
            if not has_bridge:
                raise ValueError(
                    f"HYBRID-UNCOSTED-BRIDGE: factory {f['resource']!r} ({ffam}) injects into zone {tz!r} ({zfam}) without costed bridge"
                )

    # Evaluate Zones
    zone_err = Fraction(0, 1)
    total_zone_q = 0
    min_order: int | None = None
    all_blocks: list[dict[str, Any]] = []
    zone_summaries: list[dict[str, Any]] = []
    for z in zones:
        zid_cur = str(z["zone_id"])
        k_blk_cur = exact_pos_int(z.get("k_block", 1), f"zone({zid_cur}).k_block")
        if z.get("kind") in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert") and k_blk_cur > 1:
            addr_cur = z.get("addressability")
            if addr_cur in ("addressed_surgery", "hot_alu_fetch"):
                has_br_or_alu = (zid_cur in addr_bridged_zones) or bool(z.get("hot_alu_windows"))
                if not has_br_or_alu:
                    raise ValueError(
                        f"HYBRID-UNCOSTED-BRIDGE: zone {zid_cur!r} addressability={addr_cur!r} requires costed addressing bridge or hot_alu_windows"
                    )
        zone_has_knill = any(
            br.get("kind") == "placement_b_knill" and (str(br.get("source")) == zid_cur or str(br.get("target")) == zid_cur)
            for br in bridges
        )
        ze, zq, zord, zblks, zsum = _eval_zone(
            z,
            p=p,
            noise_model=noise_model,
            eff_rates=eff_rates,
            connectivity=conn,
            d_live=d_live,
            d_ticks=d_ticks,
            sched_info=sched_info,
            has_knill_barrier=zone_has_knill,
            has_netlist_audit=(netlist_audit is not None or deferred_netlist_audit),
            exhibition=exhibition,
        )
        zone_err += ze
        total_zone_q += zq
        min_order = zord if min_order is None else min(min_order, zord)
        all_blocks.extend(zblks)
        zone_summaries.append(zsum)

    # Evaluate Bridges
    bridge_err = Fraction(0, 1)
    total_bridge_q = 0
    bridge_summaries: list[dict[str, Any]] = []
    for br in bridges:
        be, bq, bord, bsum = _eval_bridge(
            br,
            p=p,
            noise_model=noise_model,
            eff_rates=eff_rates,
            connectivity=conn,
            exhibition=exhibition,
        )
        bridge_err += be
        total_bridge_q += bq
        min_order = bord if min_order is None else min(min_order, bord)
        bridge_summaries.append(bsum)

    # Evaluate Factories
    fac_by_res = {str(f["resource"]): f for f in factories_in}
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    p_str = rat_str(p)
    magic_err = Fraction(0, 1)
    derived_factories: dict[str, Any] = {}

    for rkind, need_raw in consumed_res.items():
        ncnt = exact_nonneg_int(need_raw, f"consumed_resources.{rkind}")
        if ncnt == 0:
            continue
        fdecl = fac_by_res.get(rkind)
        if fdecl is None:
            raise ValueError(f"closed-box violation: consumed resource {rkind!r} lacks certified factory declaration")
        f_conn = fdecl.get("connectivity")
        if conn == "2D-Grid" and (f_conn == "All-to-All" or str(fdecl["kind"]) in ("aft_factory", "qldpc_factory")):
            raise ValueError(f"HYBRID-CONNECTIVITY-VIOLATION: factory {rkind!r} ({fdecl['kind']}) invalid on 2D-Grid")

        matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
        if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
            raise ValueError(f"closed-box violation: {rkind!r} needs {ncnt}, schedule provides fewer")

        fac_rates = _validate_pinned_rates(p, eff_rates, fdecl.get("noise_rates"), f"factories.{rkind}")
        fac_rates_str = {k: rat_str(v) for k, v in fac_rates.items()}
        fkind = str(fdecl["kind"])
        fscheme = str(fdecl["scheme"])

        if fkind == "aft_factory":
            fspec = dict(fdecl.get("params", {}))
            fspec["scheme"] = fscheme
            fspec["physical_p"] = p_str
            fspec["noise_model"] = noise_model
            fspec["noise_rates"] = fac_rates_str
            fac_rec = certify_aft_factory(fspec)
            der = fac_rec["result"]
            out_per = int(der["outputs_per_batch"])
            m_unit = exact_fraction(der["output_error_exact"], "der.output_error_exact")
            req_ticks = int(der["unit_ticks"])
            req_qubits = int(der["unit_qubits"])
            p_acc_min = exact_fraction(der["accept_prob_lower_exact"], "der.accept_prob_lower_exact")
            n_batches = 0
            for fb in matching_boxes:
                if exact_fraction(fb["accept_prob_lower"], "fb.accept_prob_lower") > p_acc_min:
                    raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {p_acc_min}")
                if int(fb["unit_qubits"]) < req_qubits or int(fb["unit_ticks"]) < req_ticks:
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) < ({req_qubits}x{req_ticks})"
                    )
                if int(fb.get("outputs_per_delivery", 1)) != out_per:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {out_per}")
                if not bool(fb.get("batch_correlated", False)):
                    raise ValueError(f"FACTORY-BATCH-CORRELATION-MISMATCH: {fb['name']!r} must preserve batch_correlated=True")
                n_batches += int(fb["deliveries"])
            if n_batches == 0:
                n_batches = ceil_div(ncnt, out_per)
            magic_err += n_batches * m_unit
            derived_factories[rkind] = {
                "kind": fkind,
                "scheme": der.get("scheme", fscheme),
                "unit_qubits": req_qubits,
                "unit_ticks": req_ticks,
                "outputs_per_batch": out_per,
                "output_error_upper": _rat_up_str(m_unit),
                "accept_prob_lower_exact": der["accept_prob_lower_exact"],
            }
        elif fkind == "surface_factory":
            if fscheme not in SURFACE_ROUND_FACTORY_SCHEMES:
                raise ValueError(f"Unknown surface factory scheme {fscheme!r}")
            qf = dict(fdecl.get("params", {}))
            qf["scheme"] = fscheme
            if fdecl.get("peierls_options") is not None:
                qf["peierls_options"] = fdecl["peierls_options"]
            add_e, sinfo = _certify_surface_in_qldpc_slot(
                fscheme,
                qf,
                rkind,
                p,
                dec_noise,
                sched_info,
                ncnt,
                closed_box,
                strict_v4=True,
                eff_rates=fac_rates,
            )
            magic_err += add_e
            derived_factories[rkind] = {"kind": fkind, **sinfo}
        elif fkind == "borrowed_id_factory":
            from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory

            bf_spec = dict(fdecl.get("params", {}))
            bf_spec["physical_p"] = rat_str(max([p] + list(fac_rates.values()))) if fac_rates else p_str
            bf_spec["noise"] = dec_noise
            bf_spec["noise_rates"] = fac_rates_str
            if fdecl.get("peierls_options") is not None:
                bf_spec["peierls_options"] = fdecl["peierls_options"]
            if fscheme:
                bf_spec.setdefault("scheme", fscheme)
            if fdecl.get("outputs_per_delivery") is not None:
                bf_spec["outputs_per_delivery"] = int(fdecl["outputs_per_delivery"])
            der = certify_surface_borrowed_id_factory(bf_spec)
            out_per = int(der["outputs_per_delivery"])
            out_patches = int(der["output_patches_per_delivery"])
            req_qubits = int(der["unit_qubits"])
            req_rounds = int(der["unit_rounds"])
            req_ticks = int(der["unit_ticks"])
            p_acc_min = exact_fraction(der["accept_prob_lower_exact"], "der.accept_prob_lower_exact")
            m_unit = exact_fraction(der["output_error_exact"], "der.output_error_exact")
            if fdecl.get("unit_ticks") is not None and fdecl.get("unit_rounds") is not None:
                if int(fdecl["unit_ticks"]) < 6 * int(fdecl["unit_rounds"]):
                    raise_refusal(
                        "MIXED-CLOCK-FACTORY-UNIT",
                        f"MIXED-CLOCK-FACTORY-UNIT: factory {rkind!r} unit_ticks < 6 * unit_rounds",
                        explanation={"code": "MIXED-CLOCK-FACTORY-UNIT", "entity": rkind, "actual": int(fdecl["unit_ticks"]), "required": 6 * int(fdecl["unit_rounds"])},
                    )
            n_batches = 0
            for fb in matching_boxes:
                if exact_fraction(fb["accept_prob_lower"], "fb.accept_prob_lower") > p_acc_min:
                    raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {p_acc_min}")
                if int(fb["unit_qubits"]) < req_qubits or int(fb["unit_ticks"]) < req_ticks or int(fb["unit_ticks"]) < 6 * req_rounds:
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) < ({req_qubits}x{req_ticks})"
                    )
                if fb.get("unit_rounds") is not None and int(fb["unit_rounds"]) < req_rounds:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} unit_rounds < {req_rounds}")
                if int(fb.get("outputs_per_delivery", 1)) != out_per:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {out_per}")
                if fb.get("output_patches_per_delivery") is not None and int(fb["output_patches_per_delivery"]) < out_patches:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} output_patches_per_delivery < {out_patches}")
                if out_per > 1 and not bool(fb.get("batch_correlated", False)):
                    raise_refusal(
                        "BATCH-CORRELATED-REQUIRED",
                        f"BATCH-CORRELATED-REQUIRED: {fb['name']!r} multi-output batch requires batch_correlated=True",
                        explanation={"code": "BATCH-CORRELATED-REQUIRED", "entity": fb["name"], "outputs_per_delivery": out_per},
                    )
                n_batches += int(fb["deliveries"])
            if n_batches == 0:
                n_batches = ceil_div(ncnt, out_per)
            magic_err += n_batches * m_unit
            derived_factories[rkind] = {
                "kind": fkind,
                "magic_kind": str(der["magic_kind"]),
                "scheme": der.get("scheme", fscheme),
                "distance": int(der["distance"]),
                "lrat_verified": bool(der.get("lrat_verified", False)),
                "lrat_info": der.get("lrat_info"),
                "unit_qubits": req_qubits,
                "unit_rounds": req_rounds,
                "unit_ticks": req_ticks,
                "outputs_per_delivery": out_per,
                "output_patches_per_delivery": out_patches,
                "batch_correlated": bool(der.get("batch_correlated", out_per > 1)),
                "output_error_upper": _rat_up_str(m_unit),
                "accept_prob_lower_exact": der["accept_prob_lower_exact"],
            }
        elif fkind == "qldpc_factory":
            qf = dict(fdecl.get("params", {}))
            qf["scheme"] = fscheme
            dec_cfg = fdecl.get("params", {}).get("decoder") or zones[0].get("decoder") or {
                "algorithm": "equivariant_localized",
                "detector_range": 2,
            }
            add_e, qinfo = _certify_v4_qldpc_factory_slot(
                fscheme,
                qf,
                rkind,
                p,
                noise_model,
                dec_noise,
                dec_cfg,
                sched_info,
                ncnt,
                closed_box,
                fac_rates,
            )
            magic_err += add_e
            derived_factories[rkind] = {"kind": fkind, **qinfo}
        elif fkind == "receipt_contract":
            rc_ref = fdecl.get("receipt")
            if not isinstance(rc_ref, dict):
                raise ValueError(f"RECEIPT-UNVERIFIED: factory {rkind!r} (receipt_contract) requires receipt=receipt_ref(...)")
            rc_info = verify_receipt_contract(
                rc_ref,
                expected_role="factory",
                problem_p=p,
                problem_noise_model=noise_model,
                problem_noise_rates=fac_rates,
                problem_connectivity=conn,
                exhibition=exhibition,
            )
            out_per = int(rc_info["outputs_per_delivery"])
            out_patches = int(rc_info["output_patches_per_delivery"])
            req_qubits = int(rc_info["qubits"])
            req_ticks = int(rc_info["ticks"])
            p_acc_min = rc_info["accept_prob_lower"]
            m_unit = rc_info["error_upper"]
            n_batches = 0
            for fb in matching_boxes:
                if exact_fraction(fb["accept_prob_lower"], "fb.accept_prob_lower") > p_acc_min:
                    raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {p_acc_min}")
                if int(fb["unit_qubits"]) < req_qubits or int(fb["unit_ticks"]) < req_ticks:
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) < ({req_qubits}x{req_ticks})"
                    )
                if int(fb.get("outputs_per_delivery", 1)) != out_per:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {out_per}")
                if fb.get("output_patches_per_delivery") is not None and int(fb["output_patches_per_delivery"]) < out_patches:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} output_patches_per_delivery < {out_patches}")
                if out_per > 1 and not bool(fb.get("batch_correlated", False)):
                    raise_refusal(
                        "BATCH-CORRELATED-REQUIRED",
                        f"BATCH-CORRELATED-REQUIRED: {fb['name']!r} multi-output batch requires batch_correlated=True",
                        explanation={"code": "BATCH-CORRELATED-REQUIRED", "entity": fb["name"], "outputs_per_delivery": out_per},
                    )
                n_batches += int(fb["deliveries"])
            if n_batches == 0:
                n_batches = ceil_div(ncnt, out_per)
            magic_err += n_batches * m_unit
            derived_factories[rkind] = {
                "kind": fkind,
                "magic_kind": str(rc_info["magic_kind"]),
                "schema": rc_info["schema"],
                "receipt_sha256": rc_info["sha256"],
                "model_scope": rc_info["model_scope"],
                "distance": int(rc_info["d_eff"]),
                "unit_qubits": req_qubits,
                "unit_ticks": req_ticks,
                "outputs_per_delivery": out_per,
                "output_patches_per_delivery": out_patches,
                "batch_correlated": bool(rc_info["batch_correlated"]),
                "output_error_upper": _rat_up_str(m_unit),
                "accept_prob_lower_exact": rc_info["accept_prob_lower_exact"],
            }
        elif fkind == "placed_factory":
            raw_nl = fdecl.get("params", {}).get("netlist")
            if not isinstance(raw_nl, dict):
                raise ValueError(f"PLACED-FACTORY-INVALID: factory {rkind!r} lacks params.netlist")
            pf_eff_p = max([p] + list(fac_rates.values())) if fac_rates else p
            pf_res = verify_placed_factory_netlist(
                raw_nl,
                physical_p=pf_eff_p,
                noise_model=noise_model,
                noise_rates=fac_rates,
                connectivity=conn,
                require_certified_oracles=True,
                strict=strict,
                exhibition=exhibition,
            )
            req_q = int(pf_res["Q_fac"])
            req_t = int(pf_res["D_fac"])
            deliv_per_run = int(pf_res["deliveries"])
            k_out_per = int(pf_res["outputs_per_delivery"])
            out_per_run = deliv_per_run * k_out_per
            m_unit = exact_fraction(pf_res["output_error_exact"], "pf_res.output_error_exact")
            exh_unit = exact_fraction(pf_res["retry_exhaustion_exact"], "pf_res.retry_exhaustion_exact")
            for fb in matching_boxes:
                if int(fb["q_span"]) < req_q or int(fb["t_span"]) < req_t:
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: placed factory {fb['name']!r} ({fb['q_span']}x{fb['t_span']}) < ({req_q}x{req_t})"
                    )
                if int(fb.get("total_outputs", 0)) > out_per_run * int(fb.get("deliveries", 1)):
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: placed factory {fb['name']!r} total_outputs > {out_per_run}"
                    )
            n_runs = sum(int(fb["deliveries"]) for fb in matching_boxes)
            if n_runs == 0:
                n_runs = ceil_div(ncnt, out_per_run)
            magic_err += n_runs * deliv_per_run * m_unit
            retry_tail += n_runs * exh_unit
            derived_factories[rkind] = {
                "kind": fkind,
                "magic_kind": str(pf_res.get("magic_kind") or ""),
                "receipt_contracts": list(pf_res.get("receipt_contracts") or []),
                "scheme": fscheme,
                "Q_fac": req_q,
                "D_fac": req_t,
                "deliveries_per_run": deliv_per_run,
                "outputs_per_delivery": k_out_per,
                "output_error_exact": pf_res["output_error_exact"],
                "output_error_upper": _rat_up_str(m_unit),
                "retry_exhaustion_exact": pf_res["retry_exhaustion_exact"],
                "per_stage": pf_res["per_stage"],
                "per_edge": pf_res["per_edge"],
            }
        else:
            raise ValueError(f"UNKNOWN-FACTORY-KIND: {fkind!r}")

    # Qubit budget conservation
    q_peak = int(sched_info.get("Q_peak", 0))
    fac_q = int(sched_info.get("peak_factory_qubits", 0))
    if not fac_q:
        fac_q = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
    pipe_buf_q = exact_nonneg_int(ft_spec.get("pipeline_buffer_qubits", 0), "ft_bound.pipeline_buffer_qubits")
    res_bar_q = exact_nonneg_int(ft_spec.get("reserved_barrier_qubits", 0), "ft_bound.reserved_barrier_qubits")
    knill_bridge_q = sum(int(bs["bridge_qubits"]) for bs in bridge_summaries if bs.get("kind") == "placement_b_knill")
    non_knill_bridge_q = sum(int(bs["bridge_qubits"]) for bs in bridge_summaries if bs.get("kind") != "placement_b_knill")
    non_fac_q = q_peak - fac_q
    req_aux_q = non_knill_bridge_q + max(knill_bridge_q, res_bar_q)
    req_non_fac = total_zone_q + req_aux_q + pipe_buf_q
    if non_fac_q < req_non_fac:
        raise_refusal(
            "UNCOSTED-ANCILLA-RETRY",
            f"UNCOSTED-ANCILLA-RETRY: non-factory qubits {non_fac_q} < zones({total_zone_q}) + non_knill({non_knill_bridge_q}) + max(knill={knill_bridge_q}, res_bar={res_bar_q}) + pipe({pipe_buf_q})",
            explanation={"code": "UNCOSTED-ANCILLA-RETRY", "entity": "Q_peak", "actual": non_fac_q, "required": req_non_fac, "deficit": req_non_fac - non_fac_q},
        )

    total_ft = min(Fraction(1, 1), zone_err + bridge_err + magic_err + retry_tail)
    eff_order = min_order if min_order is not None else 2
    if eff_order < 2:
        raise ValueError(f"composed-zones effective_fault_order={eff_order} < 2")

    aft_modes = {zs.get("memory_containment_mode") for zs in zone_summaries if zs.get("kind") in ("aft_lop_cw", "cluster_cert", "percolation_cert", "symplectic_cluster_cert")}
    if not aft_modes:
        overall_mem_mode = "zone_window_wall"
    elif aft_modes == {"cw_dual_sector"}:
        overall_mem_mode = "cw_dual_sector"
    elif aft_modes == {"knill_endpoint_closed"}:
        overall_mem_mode = "knill_endpoint_closed"
    else:
        overall_mem_mode = "mixed"
    ft_info = {
        "engine": "composed-zones",
        "ft_engine_version": "composed-zones-1",
        "memory_containment_mode": overall_mem_mode,
        "connectivity": conn,
        "blocks": all_blocks,
        "zones": zone_summaries,
        "bridges": bridge_summaries,
        "factories": derived_factories,
        "resource_breakdown": {
            "Q_peak": q_peak,
            "zone_qubits": total_zone_q,
            "bridge_qubits": total_bridge_q,
            "knill_bridge_qubits": knill_bridge_q,
            "non_knill_bridge_qubits": non_knill_bridge_q,
            "pipeline_buffer_qubits": pipe_buf_q,
            "factory_qubits": fac_q,
        },
        "zone_error_upper": _rat_up_str(zone_err),
        "bridge_error_upper": _rat_up_str(bridge_err),
        "magic_error_upper": _rat_up_str(magic_err),
        "retry_exhaustion_upper": _rat_up_str(retry_tail),
        "receipt_contracts": [
            *[
                {"entity": f"block:{b['name']}", "role": b.get("role"), "schema": b.get("receipt_schema"), "sha256": b.get("receipt_sha256"), "model_scope": b.get("model_scope")}
                for b in all_blocks if b.get("kind") == "receipt_contract"
            ],
            *[
                {"entity": f"bridge:{b['bridge_id']}", "role": b.get("receipt_role"), "schema": b.get("receipt_schema"), "sha256": b.get("receipt_sha256"), "model_scope": b.get("model_scope")}
                for b in bridge_summaries if b.get("kind") == "receipt_contract"
            ],
            *[
                {"entity": f"factory:{rk}", "role": "factory", "schema": fv.get("schema"), "sha256": fv.get("receipt_sha256"), "model_scope": fv.get("model_scope")}
                for rk, fv in sorted(derived_factories.items()) if fv.get("kind") == "receipt_contract"
            ],
            *[
                rc_it
                for _rk, fv in sorted(derived_factories.items())
                for rc_it in (fv.get("receipt_contracts") or [])
            ],
        ],
        "effective_fault_order": eff_order,
    }
    if netlist_audit is not None:
        validate_netlist_against_composed_zones(netlist_audit, ft_spec, ft_info, sched_info)
    return total_ft, ft_info
