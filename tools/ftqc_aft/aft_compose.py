"""AFT-correlated composition engine (`aft-correlated-cert-1`) for `ftqc_algo_cert-4`.

Integrates:
  - Theorem AFT-1-v7 / AFT-2-v2 `surface_lop` correlated LOP extraction
  - Theorem AFT-3-v6 Dominated CW Window Partition + split Placement-B Knill barriers
  - `Rule P-B` unsplit `cluster_cert` qLDPC / sector-mixing blocks
  - Theorem AFT-5-v2 transversal AFT factories & Amdahl surface-factory mix
  - Adversarial controls `C95`-`C104`.

Zero IEEE-754 floats, zero ast.Div operators, and zero decimal strings inside receipts.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from ftqc.provenance import bootloops_provenance, digest
from ftqc.registry import verify_registry_aft_lop_term, verify_registry_cluster_term
from ftqc.exact import SIG, up
from ftqc_decoders.cluster_cert import RefusalError as ClusterRefusal, require_local_decoder

from . import SCHEMA_COMPOSE
from .aft_factories import certify_aft_factory
from .circuits import build_aft_surface_circuit, build_placement_b_knill_circuit
from .correlated_cert import (
    certify_rule_pb_cluster,
    certify_surface_cw_partition,
    certify_surface_cw_periodic_bound,
)
from ftqc_decoders.stored_witness import check_forbidden_mwd_ceiling
from .lop_projector import _parse_rates_map, extract_lop_matching_graph


def _pos_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{where}: expected int >= 1, got {val!r}")
    return val


def _nonneg_int(val: Any, where: str) -> int:
    if type(val) is not int or val < 0:
        raise ValueError(f"{where}: expected int >= 0, got {val!r}")
    return val


def _rat_up_str(val: Fraction) -> str:
    return "0" if val == 0 else str(up(val, SIG))


def _validate_pinned_rates(
    scalar_p: Fraction,
    floors: dict[str, Fraction] | None,
    sub_raw: dict[str, Any] | None,
    label: str,
) -> dict[str, Fraction] | None:
    if floors is None and sub_raw is None:
        return None
    base = dict(floors) if floors is not None else {k: scalar_p for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    if sub_raw is None:
        return base
    parsed = _parse_rates_map(sub_raw)
    for k, v in parsed.items():
        if v < base[k]:
            raise ValueError(f"NOISE-RATE-MISMATCH: {label}.{k}={v} < pinned {base[k]}")
    return parsed


def eval_aft_ft_bound(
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
) -> tuple[Fraction, dict[str, Any]]:
    """Evaluate `ft_bound.engine == 'aft-correlated-cert'` inside `algorithm_cert`."""
    check_forbidden_mwd_ceiling(ft_spec, "ft_bound")

    def _has_forbidden_key(obj: Any, key_name: str) -> bool:
        if isinstance(obj, dict):
            if key_name in obj:
                return True
            return any(_has_forbidden_key(v, key_name) for v in obj.values())
        if isinstance(obj, list):
            return any(_has_forbidden_key(v, key_name) for v in obj)
        return False

    if _has_forbidden_key(ft_spec, "verified_component_radius"):
        raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: bare verified_component_radius is prohibited")
    if ft_spec.get("heuristic_formula") or "0.1" in str(ft_spec.get("magic_formula", "")):
        raise ValueError("HEURISTIC-SURFACE-FORBIDDEN: unverified 0.1(100p)^((d+1)/2) formulas are prohibited")
    if connectivity is not None and connectivity != "All-to-All":
        raise ValueError(
            f"AFT-CONNECTIVITY-VIOLATION: aft-correlated-cert requires connectivity='All-to-All', got {connectivity!r}"
        )
    if bool(ft_spec.get("split_hyperedges", False)):
        raise ValueError("AFT-UNSOUND-HYPEREDGE-SPLIT: hyperedge splitting prohibited in aft-correlated-cert")
    if bool(ft_spec.get("single_block_weight_override", False)):
        raise ValueError("AFT-LOP-WEIGHT-UNDERCOUNT: overriding multi-block |S(t)|=1 prohibited")
    if bool(ft_spec.get("omit_spectator_idles", False)):
        raise ValueError("AFT-SPECTATOR-IDLE-MISSING: spectator idles cannot be omitted")

    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    peierls_opts = ft_spec.get("peierls_options")
    if peierls_opts is not None:
        if not isinstance(peierls_opts, dict):
            raise ValueError("ft_bound.peierls_options must be a dict")
        if str(peierls_opts.get("mgf_mode", "legacy")).lower() == "bernoulli" and noise_model != "IID-Dep":
            raise ValueError(
                f"BERNOULLI-LS-FORBIDDEN: Bernoulli Peierls mode requires IID-Dep, got {noise_model!r}"
            )

    if isinstance(raw_schedule, dict) and strict_v4:
        if raw_schedule.get("clock_unit") != "physical_ticks":
            raise ValueError(
                f"CLOCK-UNIT-MISSING: aft-correlated-cert requires schedule.clock_unit='physical_ticks', got {raw_schedule.get('clock_unit')!r}"
            )

    retry_tail = Fraction(sched_info.get("retry_exhaustion_upper", 0))
    eff_rates = _validate_pinned_rates(p, noise_rates, ft_spec.get("noise_rates"), "ft_bound")
    rate_str_map = (
        None
        if (eff_rates is None or all(v == p for v in eff_rates.values()))
        else {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()}
    )

    wins_in = ft_spec.get("aft_windows")
    if not isinstance(wins_in, list) or not wins_in:
        raise ValueError("ft_bound.aft_windows must be a non-empty list of certified AFT windows")

    cliff_err = Fraction(0, 1)
    min_order: int | None = None
    win_summaries: list[dict[str, Any]] = []
    p_str = f"{p.numerator}/{p.denominator}"

    for idx, ws in enumerate(wins_in):
        if not isinstance(ws, dict) or "kind" not in ws:
            raise ValueError(f"aft_windows[{idx}] must be a dict with 'kind'")
        wkind = str(ws["kind"])
        wcnt = _pos_int(ws.get("count", 1), f"aft_windows[{idx}].count")
        win_rates = _validate_pinned_rates(p, eff_rates, ws.get("noise_rates"), f"aft_windows[{idx}]")
        win_rates_str = (
            None
            if (win_rates is None or all(v == p for v in win_rates.values()))
            else {k: f"{v.numerator}/{v.denominator}" for k, v in win_rates.items()}
        )
        if bool(ws.get("split_hyperedges", False)):
            raise ValueError(f"AFT-UNSOUND-HYPEREDGE-SPLIT: aft_windows[{idx}] sets split_hyperedges=True")
        if bool(ws.get("single_block_override", False)):
            raise ValueError(f"AFT-LOP-WEIGHT-UNDERCOUNT: aft_windows[{idx}] sets single_block_override=True")
        if bool(ws.get("omit_spectator_idles", False)):
            raise ValueError(f"AFT-SPECTATOR-IDLE-MISSING: aft_windows[{idx}] omits spectator idles")

        if wkind == "surface_lop":
            if "registry_id" in ws:
                vreg = verify_registry_aft_lop_term(
                    ws,
                    physical_p=p,
                    noise_model=noise_model,
                    pinned_noise_rates=win_rates,
                )
                unit_ler = vreg["ler_exact"]
                d_circ = int(vreg["d_circ"])
                ord_here = (d_circ + 1) // 2
                min_order = ord_here if min_order is None else min(min_order, ord_here)
                cliff_err += wcnt * unit_ler
                win_summaries.append({
                    "name": ws.get("name", vreg["registry_id"]),
                    "kind": "surface_lop",
                    "source": "registry_aft_lop_cert",
                    "registry_id": vreg["registry_id"],
                    "registry_sha256": vreg["sha256"],
                    "sector": str(ws.get("sector", vreg.get("sector", "XZ"))).upper(),
                    "distance": d_circ,
                    "d_circ": d_circ,
                    "window_ticks": int(ws.get("window_ticks", vreg["window_ticks"])),
                    "physical_qubits_per_block": int(ws.get("physical_qubits_per_block", vreg["physical_qubits_per_block"])),
                    "count": wcnt,
                    "unit_upper": _rat_up_str(unit_ler),
                })
                continue

            d = _pos_int(ws["distance"], f"aft_windows[{idx}].distance")
            blocks = _pos_int(ws.get("blocks", 1), f"aft_windows[{idx}].blocks")
            prep_bases = list(ws.get("prep_bases", ["Z"] * blocks))
            ops = [tuple(x) for x in ws.get("ops", [("SE", 1)])]
            meas_bases = list(ws.get("meas_bases", ["Z"] * blocks))
            terminal_obs = [(int(b), str(ax)) for b, ax in ws.get("terminal_obs", [(0, "Z")])]
            if bool(ws.get("has_open_seam", False)) and int(ws.get("buffer_rounds", 0)) < d:
                raise ValueError(
                    f"AFT-UNPAID-WINDOW-CUT: aft_windows[{idx}] buffer_rounds={ws.get('buffer_rounds', 0)} < {d}"
                )
            cspec = build_aft_surface_circuit(
                d,
                blocks,
                prep_bases,
                ops,
                meas_bases,
                terminal_obs,
                bad_hooks=bool(ws.get("bad_hooks", False)),
                tracked_coords=bool(ws.get("tracked_coords", True)),
                se_follows_rot=bool(ws.get("se_follows_rot", True)),
                raw_h_no_perm=bool(ws.get("raw_h_no_perm", False)),
                transpose_cx=bool(ws.get("transpose_cx", False)),
                phys_cx180=bool(ws.get("phys_cx180", False)),
                with_spectator_idles=True,
                name=str(ws.get("name", f"lop_{idx}")),
            )
            win_mgf = ws.get("mgf_mode", peierls_opts.get("mgf_mode") if isinstance(peierls_opts, dict) else None)
            res = extract_lop_matching_graph(
                cspec,
                p_str,
                noise_model=noise_model,
                noise_rates=win_rates_str,
                mgf_mode=win_mgf,
                split_hyperedges=False,
                single_block_override=False,
                strict_checks=True,
            )
            unit_ler = res["ler_hi"]
            d_circ = int(res["d_circ"])
            ord_here = (d_circ + 1) // 2
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            cliff_err += wcnt * unit_ler
            win_summaries.append({
                "name": res["name"],
                "kind": "surface_lop",
                "source": "live_lop_projector",
                "sector": str(ws.get("sector", "XZ")).upper(),
                "distance": d,
                "d_circ": d_circ,
                "active_support_size": int(res["max_active_support"]),
                "window_ticks": int(ws.get("window_ticks", res["ticks"])),
                "physical_qubits_per_block": int(cspec["stride"]),
                "count": wcnt,
                "unit_upper": _rat_up_str(unit_ler),
            })

        elif wkind == "surface_knill_barrier":
            d = _pos_int(ws["distance"], f"aft_windows[{idx}].distance")
            b_rounds = _nonneg_int(ws.get("b_rounds", d), f"aft_windows[{idx}].b_rounds")
            if b_rounds < d:
                raise ValueError(f"AFT-UNPAID-WINDOW-CUT: Knill barrier b_rounds={b_rounds} < d={d}")
            split_d = bool(ws.get("split_detectors", True))
            if not split_d:
                raise ValueError("AFT-UNSOUND-HYPEREDGE-SPLIT: Placement-B Knill requires split_detectors=True")
            sec_mode = str(ws.get("sector", "XZ")).upper()
            secs = ("Z", "X") if sec_mode == "XZ" else (sec_mode,)
            mgf = ("bernoulli" if noise_model == "IID-Dep" else "legacy")
            if isinstance(peierls_opts, dict) and "mgf_mode" in peierls_opts:
                mgf = str(peierls_opts["mgf_mode"]).lower()
            unit_ler = Fraction(0, 1)
            ticks_val = 0
            phys_blk = 0
            for sk in secs:
                kcirc, kmeta = build_placement_b_knill_circuit(
                    d,
                    sector=sk,
                    b_rounds=b_rounds,
                    bad_hooks=bool(ws.get("bad_hooks", False)),
                    split_detectors=True,
                    with_spectator_idles=True,
                )
                ticks_val = max(ticks_val, int(kmeta["ticks"]))
                phys_blk = max(phys_blk, int(kmeta["physical_qubits_per_block"]))
                from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit

                mg_k = extract_matching_graph_from_circuit(
                    kcirc,
                    p_str,
                    sector=sk,
                    noise=dec_noise,
                    noise_rates=win_rates_str,
                )
                mp_k = certify_matching_peierls(mg_k, mgf_mode=mgf)
                kd_circ = int(mp_k["d_circ"] or 0)
                if kd_circ < d:
                    raise ValueError(f"AFT-DISTANCE-COLLAPSE: Knill {sk} d_circ={kd_circ} < d={d}")
                unit_ler += Fraction(mp_k["ler_hi_exact"])
            ord_here = (d + 1) // 2
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            cliff_err += wcnt * unit_ler
            win_summaries.append({
                "name": ws.get("name", f"knill_{idx}"),
                "kind": "surface_knill_barrier",
                "source": "live_placement_b_knill",
                "sector": sec_mode,
                "distance": d,
                "b_rounds": b_rounds,
                "window_ticks": int(ws.get("window_ticks", ticks_val)),
                "physical_qubits_per_block": phys_blk,
                "count": wcnt,
                "unit_upper": _rat_up_str(unit_ler),
            })

        elif wkind == "surface_cw_partition":
            d = _pos_int(ws["distance"], f"aft_windows[{idx}].distance")
            num_r = _pos_int(ws["num_rounds"], f"aft_windows[{idx}].num_rounds")
            b_r = _nonneg_int(ws.get("buffer_rounds", d), f"aft_windows[{idx}].buffer_rounds")
            commit_ends = [int(x) for x in ws.get("commit_ends", [num_r])]
            s_val = Fraction(str(ws.get("s_chernoff", "30")))
            cw_res = certify_surface_cw_partition(
                d=d,
                num_rounds=num_r,
                commit_ends=commit_ends,
                buffer_rounds=b_r,
                p=p_str,
                noise_model=noise_model,
                mgf_mode=ws.get("mgf_mode"),
                s=s_val,
                l_cap=int(ws.get("l_cap", d + 8)),
                seam_pinned=bool(ws.get("seam_pinned", False)),
            )
            if not cw_res["certified"]:
                raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: CW partition did not certify at aft_windows[{idx}]")
            unit_ler = Fraction(cw_res["bound"])
            ord_here = (d + 1) // 2
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            cliff_err += wcnt * unit_ler
            win_summaries.append({
                "name": ws.get("name", f"cw_{idx}"),
                "kind": "surface_cw_partition",
                "source": "live_resolvent_cw",
                "sector": str(ws.get("sector", "XZ")).upper(),
                "distance": d,
                "window_ticks": int(ws.get("window_ticks", cw_res["window_ticks"])),
                "physical_qubits_per_block": int(cw_res["physical_qubits_per_block"]),
                "count": wcnt,
                "unit_upper": _rat_up_str(unit_ler),
            })

        elif wkind == "qldpc_cluster":
            dec_cfg = ws.get("decoder", ft_spec.get("decoder"))
            if dec_cfg is None:
                raise ValueError(f"NON-LOCAL-DECODER-REFUSED: aft_windows[{idx}] qldpc_cluster requires local decoder")
            try:
                require_local_decoder(dec_cfg)
            except ClusterRefusal as exc:
                raise ValueError(f"{exc.code}: {exc}") from exc

            if "registry_id" in ws:
                vcr = verify_registry_cluster_term(
                    ws,
                    physical_p=p,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    pinned_noise_rates=win_rates,
                )
                unit_ler = vcr["ler_exact"]
                t_cl = int(vcr["r_cert"])
                ord_here = t_cl + 1
                min_order = ord_here if min_order is None else min(min_order, ord_here)
                cliff_err += wcnt * unit_ler
                win_summaries.append({
                    "name": ws.get("name", vcr["registry_id"]),
                    "kind": "qldpc_cluster",
                    "source": "registry_cluster_cert",
                    "registry_id": vcr["registry_id"],
                    "registry_sha256": vcr["sha256"],
                    "sector": str(ws.get("sector", vcr.get("sector", "XZ"))).upper(),
                    "r_cert": t_cl,
                    "window_ticks": int(ws.get("window_ticks", vcr["window_ticks"])),
                    "physical_qubits_per_block": int(ws.get("physical_qubits_per_block", vcr["physical_qubits_per_block"])),
                    "count": wcnt,
                    "unit_upper": _rat_up_str(unit_ler),
                })
            else:
                pb_res = certify_rule_pb_cluster(
                    ws,
                    physical_p=p_str,
                    noise_model=noise_model,
                    decoder_cfg=dec_cfg,
                    noise_rates=win_rates_str,
                )
                unit_ler = Fraction(pb_res["ler_hi_exact"])
                t_cl = int(pb_res["r_cert"])
                ord_here = t_cl + 1
                min_order = ord_here if min_order is None else min(min_order, ord_here)
                cliff_err += wcnt * unit_ler
                win_summaries.append({
                    "name": ws.get("name", f"qldpc_{idx}"),
                    "kind": "qldpc_cluster",
                    "source": "live_rule_pb_cluster",
                    "sector": str(ws.get("sector", pb_res["sector"])).upper(),
                    "r_cert": t_cl,
                    "window_ticks": int(ws.get("window_ticks", pb_res["window_ticks"])),
                    "physical_qubits_per_block": int(ws.get("physical_qubits_per_block", pb_res["physical_qubits_per_block"])),
                    "count": wcnt,
                    "unit_upper": _rat_up_str(unit_ler),
                })
        else:
            raise ValueError(f"Unknown aft_windows[{idx}].kind {wkind!r}")

    # Magic factory verification: native AFT factories (physical ticks) and/or standard surface factories (6x)
    consumed_res = ft_spec.get("consumed_resources", {})
    aft_facs = ft_spec.get("aft_factories", {})
    surf_facs = ft_spec.get("surface_factories", {})
    derived_factories: dict[str, Any] = {}
    magic_err = Fraction(0, 1)

    for rkind, need_raw in consumed_res.items():
        ncnt = _nonneg_int(need_raw, f"consumed_resources.{rkind}")
        if ncnt == 0:
            continue
        matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
        if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
            raise ValueError(f"closed-box violation: {rkind!r} needs {ncnt}, schedule provides fewer")

        if rkind in aft_facs:
            fspec = dict(aft_facs[rkind])
            fac_rates = _validate_pinned_rates(p, eff_rates, fspec.get("noise_rates"), f"aft_factories.{rkind}")
            fspec["physical_p"] = p_str
            fspec["noise_model"] = noise_model
            if fac_rates is not None:
                fspec["noise_rates"] = {k: f"{v.numerator}/{v.denominator}" for k, v in fac_rates.items()}
            fac_rec = certify_aft_factory(fspec)
            der = fac_rec["result"]
            out_per = int(der["outputs_per_batch"])
            m_unit = Fraction(der["output_error_exact"])
            req_ticks = int(der["unit_ticks"])
            req_qubits = int(der["unit_qubits"])
            p_acc_min = Fraction(der["accept_prob_lower_exact"])
            n_batches = 0
            for fb in matching_boxes:
                if fb.get("factory_clock_unit") == "surface_rounds_unconverted":
                    raise ValueError(f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} marks unconverted rounds")
                if Fraction(fb["accept_prob_lower"]) > p_acc_min:
                    raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {p_acc_min}")
                if int(fb["unit_qubits"]) < req_qubits or int(fb["unit_ticks"]) < req_ticks:
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} ({fb['unit_qubits']}x{fb['unit_ticks']}) "
                        f"< derived ({req_qubits}x{req_ticks})"
                    )
                if int(fb.get("outputs_per_delivery", 1)) != out_per:
                    raise ValueError(
                        f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {out_per}"
                    )
                if not bool(fb.get("batch_correlated", False)):
                    raise ValueError(
                        f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must set batch_correlated=True"
                    )
                n_batches += int(fb["deliveries"])
            if n_batches == 0:
                n_batches = (ncnt + out_per - 1) // out_per
            magic_err += n_batches * m_unit
            derived_factories[rkind] = {
                "scheme": der.get("scheme", fspec.get("scheme")),
                "unit_qubits": req_qubits,
                "unit_ticks": req_ticks,
                "outputs_per_batch": out_per,
                "output_error_upper": _rat_up_str(m_unit),
                "accept_prob_lower_exact": der["accept_prob_lower_exact"],
            }
        elif rkind in surf_facs:
            from ftqc_compose.slot_checks import _certify_surface_in_qldpc_slot

            fspec = dict(surf_facs[rkind])
            qscheme = str(fspec["scheme"])
            _add_e, _sinfo = _certify_surface_in_qldpc_slot(
                qscheme,
                fspec,
                rkind,
                p,
                dec_noise,
                sched_info,
                ncnt,
                closed_box,
                strict_v4=True,
            )
            magic_err += _add_e
            derived_factories[rkind] = {
                "scheme": _sinfo["scheme"],
                "unit_qubits": _sinfo["unit_qubits"],
                "unit_ticks": _sinfo["unit_ticks"],
                "unit_rounds": _sinfo["unit_rounds"],
                "output_error_upper": _rat_up_str(Fraction(str(_sinfo["output_error_upper"]))),
                "accept_prob_lower_exact": str(_sinfo["accept_prob_lower"]),
            }
        else:
            raise ValueError(
                f"closed-box violation: consumed resource {rkind!r} lacks certified aft_factories or surface_factories entry"
            )

    q_peak = int(sched_info.get("Q_peak", 0))
    fac_q = int(sched_info.get("peak_factory_qubits", 0))
    if not fac_q:
        fac_q = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
    knill_q = _nonneg_int(ft_spec.get("knill_ancilla_qubits", 0), "ft_bound.knill_ancilla_qubits")
    pipe_buf_q = _nonneg_int(ft_spec.get("pipeline_buffer_qubits", 0), "ft_bound.pipeline_buffer_qubits")
    data_q = max(0, q_peak - fac_q - knill_q - pipe_buf_q)
    fac_share = Fraction(fac_q, max(1, q_peak))
    total_ft = min(Fraction(1, 1), cliff_err + magic_err + retry_tail)

    return total_ft, {
        "engine": "aft-correlated-cert",
        "ft_engine_version": "aft-correlated-cert-1",
        "window_binding": "unbound-legacy",
        "blocks": win_summaries,
        "aft_factories": derived_factories,
        "resource_breakdown": {
            "Q_peak": q_peak,
            "data_qubits": data_q,
            "knill_ancilla_qubits": knill_q,
            "pipeline_buffer_qubits": pipe_buf_q,
            "factory_qubits": fac_q,
            "factory_share_exact": f"{fac_share.numerator}/{fac_share.denominator}",
        },
        "clifford_error_upper": _rat_up_str(cliff_err),
        "magic_error_upper": _rat_up_str(magic_err),
        "retry_exhaustion_upper": _rat_up_str(retry_tail),
        "effective_fault_order": min_order if min_order is not None else 2,
    }


def certify_aft_compose(spec: dict[str, Any]) -> dict[str, Any]:
    """Certify a full `algorithm-cert` spec via `algorithm_cert` and wrap in `ftqc_aft-compose-1`."""
    from ftqc.hooks import service

    algorithm_cert_result = service("algorithm_cert_result")

    check_forbidden_mwd_ceiling(spec, "compose")
    res = algorithm_cert_result(spec)
    return {
        "schema": SCHEMA_COMPOSE,
        "input_sha256": digest(spec),
        "bootloops": bootloops_provenance("ftqc_aft", dependencies=("ftqc_codes", "ftqc_decoders", "ftqc_compose", "ftqc_uncompute")),
        "result": res,
    }


def eval_aft_placed_ft_bound(
    ft_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    sched_info: dict[str, Any],
    closed_box: bool,
    *,
    strict: bool = True,
    strict_v4: bool = True,
    noise_rates: dict[str, Fraction] | None = None,
    raw_schedule: dict[str, Any] | None = None,
    connectivity: str | None = None,
    raw_spec: dict[str, Any] | None = None,
) -> tuple[Fraction, dict[str, Any]]:
    """Evaluate strictly placed-window engine `aft-correlated-cert-2`."""
    from .placed_verify import verify_placed_spec

    check_forbidden_mwd_ceiling(ft_spec, "ft_bound")
    if connectivity is not None and connectivity != "All-to-All":
        raise ValueError(
            f"AFT-CONNECTIVITY-VIOLATION: aft-correlated-cert-2 requires connectivity='All-to-All', got {connectivity!r}"
        )
    if isinstance(raw_schedule, dict) and strict_v4:
        if raw_schedule.get("clock_unit") != "physical_ticks":
            raise ValueError(
                f"CLOCK-UNIT-MISSING: aft-correlated-cert-2 requires physical_ticks, got {raw_schedule.get('clock_unit')!r}"
            )
    if raw_spec is None:
        raise ValueError("WINDOW-COVERAGE-GAP: aft-correlated-cert-2 requires raw_spec for independent netlist verification")

    # 1. Run independent pure-stdlib structural/pullback/concurrency/critical-path verifier
    pv_res = verify_placed_spec(raw_spec, strict=strict)

    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    retry_tail = Fraction(sched_info.get("retry_exhaustion_upper", 0))
    eff_rates = _validate_pinned_rates(p, noise_rates, ft_spec.get("noise_rates"), "ft_bound")
    rate_str_map = (
        None
        if (eff_rates is None or all(v == p for v in eff_rates.values()))
        else {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()}
    )
    p_str = f"{p.numerator}/{p.denominator}"

    # 2. Re-verify EVERY placed window's error certificate from registry or live Peierls/CW/Knill/Rule P-B
    placed = ft_spec.get("placed_windows", [])
    cliff_err = Fraction(0, 1)
    min_order: int | None = None
    win_summaries: list[dict[str, Any]] = []
    live_cache: dict[tuple[Any, ...], tuple[Fraction, int, int]] = {}
    blk_phys_ref = int(ft_spec.get("physical_qubits_per_block", 0))

    from .placed_compiler import (
        _certify_lop_window_cached,
        stage4a_lookup_cw,
        stage4a_lookup_factory,
        stage4a_lookup_knill,
        stage4a_lookup_rule_pb,
    )
    lop_cache: dict[tuple[Any, ...], dict[str, Any]] = {}

    for idx, w in enumerate(placed):
        wkind = str(w["kind"])
        wid = str(w["id"])
        d = _pos_int(w["distance"], f"placed_windows[{idx}].distance")
        if wkind == "surface_lop":
            req_sup = int(pv_res["win_required_support"].get(wid, w.get("max_support_certified", 1)))
            if "registry_id" in w:
                vreg = verify_registry_aft_lop_term(
                    {**w, "required_support": req_sup, "required_r_se": int(w.get("r_se", 1))},
                    physical_p=p,
                    noise_model=noise_model,
                    pinned_noise_rates=eff_rates,
                )
                unit_ler = vreg["ler_exact"]
                d_circ = int(vreg["d_circ"])
                blk_p = int(vreg["physical_qubits_per_block"])
            else:
                r_se = int(w.get("r_se", 1))
                has_h = bool(w.get("has_h", False))
                ck = ("lop", d, req_sup, r_se, has_h)
                if ck not in live_cache:
                    cz = _certify_lop_window_cached(lop_cache, d=d, support=req_sup, r_se=r_se, p_str=p_str, noise_model=noise_model, sector="Z", has_h=has_h)
                    cx = _certify_lop_window_cached(lop_cache, d=d, support=req_sup, r_se=r_se, p_str=p_str, noise_model=noise_model, sector="X", has_h=has_h)
                    live_cache[ck] = (cz["ler_exact"] + cx["ler_exact"], min(cz["d_circ"], cx["d_circ"]), cz["physical_qubits_per_block"])
                unit_ler, d_circ, blk_p = live_cache[ck]
            if d_circ < d:
                raise ValueError(f"AFT-DISTANCE-COLLAPSE: {wid!r} d_circ={d_circ} < d={d}")
            ord_here = (d_circ + 1) // 2
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            cliff_err += unit_ler
            blk_phys_ref = max(blk_phys_ref, blk_p)
            win_summaries.append({
                "id": wid,
                "kind": wkind,
                "d_circ": d_circ,
                "max_support_certified": int(w.get("max_support_certified", req_sup)),
                "physical_qubits_per_block": blk_p,
                "unit_upper": _rat_up_str(unit_ler),
            })
        elif wkind == "surface_knill_barrier":
            b_rounds = _nonneg_int(w.get("b_rounds", d), f"placed_windows[{idx}].b_rounds")
            if b_rounds < d:
                raise ValueError(f"AFT-UNPAID-WINDOW-CUT: {wid!r} b_rounds={b_rounds} < d={d}")
            ck = ("knill", d, b_rounds)
            if ck not in live_cache:
                s4a_kn = (
                    stage4a_lookup_knill(d=d, b_rounds=b_rounds, p_str=p_str, noise_model=noise_model)
                    if rate_str_map is None
                    else None
                )
                if s4a_kn is not None:
                    live_cache[ck] = (
                        Fraction(s4a_kn["knill_err"]),
                        int(s4a_kn["d_circ"]),
                        max(blk_phys_ref, int(s4a_kn["physical_qubits_per_block"])),
                    )
                else:
                    from ftqc_decoders.matching_peierls import certify_matching_peierls, extract_matching_graph_from_circuit
                    k_ler = Fraction(0, 1)
                    k_d = d
                    k_p = blk_phys_ref
                    for sk in ("Z", "X"):
                        kc, km = build_placement_b_knill_circuit(d, sector=sk, b_rounds=b_rounds, split_detectors=True, with_spectator_idles=True)
                        k_p = max(k_p, int(km["physical_qubits_per_block"]))
                        mg_k = extract_matching_graph_from_circuit(kc, p_str, sector=sk, noise=dec_noise, noise_rates=rate_str_map)
                        mp_k = certify_matching_peierls(mg_k, mgf_mode="bernoulli" if noise_model == "IID-Dep" else "legacy")
                        k_d = min(k_d, int(mp_k["d_circ"] or 0))
                        k_ler += Fraction(mp_k["ler_hi_exact"])
                    live_cache[ck] = (k_ler, k_d, k_p)
            unit_ler, d_circ, blk_p = live_cache[ck]
            if d_circ < d:
                raise ValueError(f"AFT-DISTANCE-COLLAPSE: Knill {wid!r} d_circ={d_circ} < d={d}")
            ord_here = (d_circ + 1) // 2
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            cliff_err += unit_ler
            blk_phys_ref = max(blk_phys_ref, blk_p)
        elif wkind == "surface_cw_partition":
            t_span = int(w["t_end"]) - int(w["t_start"])
            num_r = max(2, (t_span + 5) // 6)
            sec_w = str(w.get("sector", "XZ")).upper()
            ck = ("cw", d, num_r, sec_w)
            if ck not in live_cache:
                s4a_cw = (
                    stage4a_lookup_cw(d=d, total_rounds=num_r, p_str=p_str, noise_model=noise_model, sector=sec_w)
                    if rate_str_map is None
                    else None
                )
                cw_res = (
                    s4a_cw
                    if s4a_cw is not None
                    else certify_surface_cw_periodic_bound(
                        d=d,
                        total_rounds=num_r,
                        p=p_str,
                        noise_model=noise_model,
                        sector=sec_w,
                    )
                )
                if not cw_res["certified"]:
                    raise ValueError(f"AFT-RESOLVENT-UNVERIFIED: CW {wid!r} failed certification")
                live_cache[ck] = (Fraction(cw_res["bound"]), int(cw_res.get("d_circ", d)), int(cw_res["physical_qubits_per_block"]))
            unit_ler, d_circ, blk_p = live_cache[ck]
            ord_here = (d_circ + 1) // 2
            min_order = ord_here if min_order is None else min(min_order, ord_here)
            cliff_err += unit_ler
            blk_phys_ref = max(blk_phys_ref, blk_p)
        elif wkind == "qldpc_cluster":
            r_se_pb = int(w.get("r_se", 1))
            ck = ("pb", d, r_se_pb)
            if ck not in live_cache:
                s4a_pb = (
                    stage4a_lookup_rule_pb(d=d, r_se=r_se_pb, p_str=p_str, noise_model=noise_model)
                    if rate_str_map is None
                    else None
                )
                pb_res = (
                    s4a_pb
                    if s4a_pb is not None
                    else certify_rule_pb_cluster(
                        {"gadget": "surface_cz_mix", "distance": d, "r_se": r_se_pb, "max_cluster_size": 2},
                        physical_p=p_str,
                        noise_model=noise_model,
                        decoder_cfg={"algorithm": "cluster_grow", "detector_range": max(1, (d - 1) // 2)},
                    )
                )
                live_cache[ck] = (Fraction(pb_res["ler_hi_exact"]), d, int(pb_res["physical_qubits_per_block"]))
            unit_ler, d_circ, blk_p = live_cache[ck]
            min_order = 2 if min_order is None else min(min_order, 2)
            cliff_err += unit_ler
        else:
            raise ValueError(f"Unknown placed window kind {wkind!r}")

    # 3. Magic factories: strictly enforce placed_internal_support=True on aft_factories
    consumed_res = ft_spec.get("consumed_resources", {})
    aft_facs = ft_spec.get("aft_factories", {})
    surf_facs = ft_spec.get("surface_factories", {})
    derived_factories: dict[str, Any] = {}
    magic_err = Fraction(0, 1)

    for rkind, need_raw in consumed_res.items():
        ncnt = _nonneg_int(need_raw, f"consumed_resources.{rkind}")
        if ncnt == 0:
            continue
        matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
        if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
            raise ValueError(f"closed-box violation: {rkind!r} needs {ncnt}, schedule provides fewer")
        if rkind in aft_facs:
            fspec = dict(aft_facs[rkind])
            if fspec.get("placed_internal_support") is False:
                raise ValueError("AFT-LOP-WEIGHT-UNDERCOUNT: aft-correlated-cert-2 requires placed_internal_support=True")
            fspec["placed_internal_support"] = True
            fspec["physical_p"] = p_str
            fspec["noise_model"] = noise_model
            s4a_fac = stage4a_lookup_factory(fspec) if rate_str_map is None else None
            fac_rec = s4a_fac if s4a_fac is not None else certify_aft_factory(fspec)
            der = fac_rec["result"]
            out_per = int(der["outputs_per_batch"])
            m_unit = Fraction(der["output_error_exact"])
            req_ticks = int(der["unit_ticks"])
            req_qubits = int(der["unit_qubits"])
            p_acc_min = Fraction(der["accept_prob_lower_exact"])
            n_batches = 0
            for fb in matching_boxes:
                if Fraction(fb["accept_prob_lower"]) > p_acc_min:
                    raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {p_acc_min}")
                if int(fb["unit_qubits"]) < req_qubits or int(fb["unit_ticks"]) < req_ticks:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} < derived")
                if int(fb.get("outputs_per_delivery", 1)) != out_per:
                    raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: outputs_per_delivery != {out_per}")
                n_batches += int(fb["deliveries"])
            if n_batches == 0:
                n_batches = (ncnt + out_per - 1) // out_per
            magic_err += n_batches * m_unit
            derived_factories[rkind] = {
                "scheme": der.get("scheme", fspec.get("scheme")),
                "unit_qubits": req_qubits,
                "unit_ticks": req_ticks,
                "outputs_per_batch": out_per,
                "output_error_upper": _rat_up_str(m_unit),
                "accept_prob_lower_exact": der["accept_prob_lower_exact"],
            }
        elif rkind in surf_facs:
            from ftqc_compose.slot_checks import _certify_surface_in_qldpc_slot
            from ftqc_compose.surface_magic_factory import verify_and_price_pooled_surface_boxes

            fspec = dict(surf_facs[rkind])
            qscheme = str(fspec["scheme"])
            s4a_sfac = (
                stage4a_lookup_factory({**fspec, "physical_p": p_str, "noise_model": noise_model})
                if (
                    rate_str_map is None
                    and qscheme == "surface-ccz"
                    and not isinstance(fspec.get("registry_id"), str)
                    and fspec.get("peierls_options") is None
                    and int(fspec.get("d0", 3)) in (3, 5, 7)
                )
                else None
            )
            if s4a_sfac is not None:
                der_sf = dict(s4a_sfac["result"])
                m_unit_sf = Fraction(der_sf["output_error_exact"])
                der_rounds_sf = int(der_sf["unit_ticks"])
                req_phys_ticks_sf = 6 * der_rounds_sf
                der_out_sf = int(der_sf.get("outputs_per_delivery", 1))
                der_corr_sf = bool(der_sf.get("batch_correlated", False))
                for fb in matching_boxes:
                    if Fraction(fb["accept_prob_lower"]) > Fraction(der_sf["accept_prob_lower_exact"]):
                        raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower > {der_sf['accept_prob_lower']}")
                    if int(fb["unit_qubits"]) < int(der_sf["unit_qubits"]):
                        raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} unit_qubits < {der_sf['unit_qubits']}")
                    if int(fb["unit_ticks"]) < req_phys_ticks_sf:
                        raise ValueError(f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks < {req_phys_ticks_sf}")
                    if int(fb.get("outputs_per_delivery", 1)) != der_out_sf:
                        raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} outputs_per_delivery != {der_out_sf}")
                    if der_corr_sf and not bool(fb.get("batch_correlated", False)):
                        raise ValueError(f"FACTORY-BATCH-CORRELATION-MISMATCH: factory {fb['name']!r} must set batch_correlated=True")
                pool_corr_err = verify_and_price_pooled_surface_boxes(
                    matching_boxes,
                    fspec,
                    der_sf,
                    rkind,
                    p,
                    dec_noise,
                    strict_v4=True,
                    default_d=int(fspec.get("d2", fspec.get("d_fac", 15))),
                    eff_rates=None,
                    peierls_options=None,
                )
                _add_e = ncnt * m_unit_sf + pool_corr_err
                _sinfo = {
                    "scheme": qscheme,
                    "output_error_upper": _rat_up_str(der_sf.get("output_error_exact", der_sf["output_error_upper"])),
                    "accept_prob_lower": der_sf.get("accept_prob_lower_exact", der_sf["accept_prob_lower"]),
                    "unit_qubits": der_sf["unit_qubits"],
                    "unit_ticks": req_phys_ticks_sf,
                    "unit_rounds": der_rounds_sf,
                }
            else:
                _add_e, _sinfo = _certify_surface_in_qldpc_slot(
                    qscheme, fspec, rkind, p, dec_noise, sched_info, ncnt, closed_box, strict_v4=True
                )
            magic_err += _add_e
            derived_factories[rkind] = {
                "scheme": _sinfo["scheme"],
                "unit_qubits": _sinfo["unit_qubits"],
                "unit_ticks": _sinfo["unit_ticks"],
                "unit_rounds": _sinfo["unit_rounds"],
                "output_error_upper": _rat_up_str(Fraction(str(_sinfo["output_error_upper"]))),
                "accept_prob_lower_exact": str(_sinfo["accept_prob_lower"]),
            }
        else:
            raise ValueError(f"closed-box violation: consumed resource {rkind!r} lacks factory entry")

    q_peak = int(sched_info.get("Q_peak", 0))
    fac_q = int(sched_info.get("peak_factory_qubits", 0))
    knill_q = _nonneg_int(ft_spec.get("knill_ancilla_qubits", 0), "ft_bound.knill_ancilla_qubits")
    pipe_buf_q = _nonneg_int(ft_spec.get("pipeline_buffer_qubits", 0), "ft_bound.pipeline_buffer_qubits")
    data_q = max(0, q_peak - fac_q - knill_q - pipe_buf_q)
    fac_share = Fraction(fac_q, max(1, q_peak))
    total_ft = min(Fraction(1, 1), cliff_err + magic_err + retry_tail)

    return total_ft, {
        "engine": "aft-correlated-cert-2",
        "ft_engine_version": "aft-correlated-cert-2",
        "window_binding": "placed-netlist",
        "placed_verification": pv_res,
        "blocks": win_summaries[:64],
        "aft_factories": derived_factories,
        "resource_breakdown": {
            "Q_peak": q_peak,
            "data_qubits": data_q,
            "knill_ancilla_qubits": knill_q,
            "pipeline_buffer_qubits": pipe_buf_q,
            "factory_qubits": fac_q,
            "factory_share_exact": f"{fac_share.numerator}/{fac_share.denominator}",
        },
        "clifford_error_upper": _rat_up_str(cliff_err),
        "magic_error_upper": _rat_up_str(magic_err),
        "retry_exhaustion_upper": _rat_up_str(retry_tail),
        "effective_fault_order": min_order if min_order is not None else 2,
    }
