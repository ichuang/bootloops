"""RS-over-BB fault-tolerance composer, verifier, and competition spec builder.

Implements Modes A1 (Steane-EC transversal inter-block CNOT), A2 (certified inner
BB BBP windows + outer RS decoding), and delegates Mode B (Wills Tour-de-Gross
s=11 pivot) to `ftqc_compose.rs_over_bb_bicycle`. Zero IEEE-754 floats.
"""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
from typing import Any

from ftqc_codes import quantum_rs as qrs

from .rs_over_bb_bicycle import verify_mode_b_bicycle
from ftqc.exact import probability
from .surface_magic_factory import (
    certify_surface_ccz_factory,
    certify_surface_rm15_factory,
)
from ftqc.exact import SIG, down, up


def _pos_int(val: Any, name: str) -> int:
    if type(val) is not int or val < 1:
        raise ValueError(f"{name}: expected positive int, got {val!r}")
    return val


def _nonneg_rat(val: Any, name: str) -> Fraction:
    if type(val).__name__ == "float":
        raise ValueError(f"FLOAT-FORBIDDEN: {name} must not be float")
    if isinstance(val, bool):
        raise ValueError(f"{name} must not be bool")
    fr = Fraction(val)
    if fr < 0:
        raise ValueError(f"{name}: expected >= 0, got {val!r}")
    return fr


def _verify_magic_factories_for_rsbb(
    ft_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    eff_rates: dict[str, Fraction],
    sched_info: dict[str, Any],
    closed_box: bool,
    strict: bool,
    *,
    strict_v4: bool = False,
) -> tuple[Fraction, dict[str, Any]]:
    """Verify consumed magic resources against closed-box surface/inblock/registry factories."""
    from ftqc.registry import verify_registry_bound, verify_registry_percolation_term
    from .inblock_factory import certify_inblock_distillation_factory
    from .surface_magic_factory import assert_no_pooled_retry_boxes, verify_and_price_pooled_surface_boxes

    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    cons_res = ft_spec.get("consumed_resources", {})
    q_facs = ft_spec.get("qldpc_factories", {})
    magic_err = Fraction(0, 1)
    derived_facs: dict[str, Any] = {}
    is_zero_noise = (p == 0) and all(v == 0 for v in eff_rates.values())

    for rkind, rcnt_raw in cons_res.items():
        ncnt = _pos_int(rcnt_raw, f"consumed_resources[{rkind!r}]")
        qf = q_facs.get(rkind)
        if not isinstance(qf, dict):
            raise ValueError(f"UNCOSTED-RESOURCE: consumed resource {rkind!r} missing qldpc_factories entry")
        qscheme = str(qf.get("scheme", ""))
        matching_boxes = [fb for fb in sched_info.get("factories", []) if fb["resource"] == rkind]
        if closed_box and sum(int(fb["total_outputs"]) for fb in matching_boxes) < ncnt:
            raise ValueError(f"closed-box violation: insufficient scheduled boxes for {rkind!r}")

        if qscheme in ("surface-ccz", "surface-rm15"):
            if is_zero_noise:
                d0 = _pos_int(qf.get("d0", 3), "d0")
                d1 = _pos_int(qf.get("d1", 9), "d1")
                d2 = _pos_int(qf.get("d2", 15), "d2")
                m_unit = Fraction(0, 1)
                verify_and_price_pooled_surface_boxes(
                    matching_boxes,
                    qf,
                    {"distances": {"d0": d0, "d1": d1, "d2": d2}, "outputs_per_delivery": 1},
                    rkind,
                    Fraction(0, 1),
                    dec_noise,
                    strict_v4=strict_v4,
                    default_d=d2,
                )
                derived_facs[rkind] = {
                    "scheme": qscheme,
                    "distances": {"d0": d0, "d1": d1, "d2": d2},
                    "output_error_upper": "0",
                    "accept_prob_lower": "1",
                }
            else:
                fac_p = max(p, max(eff_rates.values()))
                po_fac = qf.get("peierls_options") if qf.get("peierls_options") is not None else ft_spec.get("peierls_options")
                req_d0 = int(qf.get("d0", 3))
                req_d1 = int(qf.get("d1", 9))
                req_d2 = int(qf.get("d2", 15))
                if isinstance(qf.get("registry_id"), str) and qf.get("registry_id") and all(Fraction(v) <= fac_p for v in eff_rates.values()):
                    _fe, fpay, _fsha = verify_registry_bound(
                        kind="magic_factory",
                        reg_id=str(qf["registry_id"]),
                        expected_sha256=qf.get("registry_sha256"),
                    )
                    fpar = _fe.get("parameters", {})
                    if str(fpar.get("scheme", "")) != qscheme:
                        raise ValueError(f"C79-FACTORY-REGISTRY-MISMATCH: scheme {fpar.get('scheme')!r} != {qscheme!r}")
                    if int(fpar.get("d0", 0)) != req_d0 or int(fpar.get("d1", 0)) != req_d1 or int(fpar.get("d2", 0)) != req_d2:
                        raise ValueError(f"C79-FACTORY-REGISTRY-MISMATCH: distances mismatch for {rkind!r}")
                    if qscheme == "surface-rm15" and int(fpar.get("stages", 0)) != int(qf.get("stages", 2)):
                        raise ValueError(f"C79-FACTORY-REGISTRY-MISMATCH: stages mismatch for {rkind!r}")
                    if str(fpar.get("noise", "")) != dec_noise or Fraction(str(fpar.get("physical_p", "0"))) < fac_p:
                        raise ValueError(f"C79-FACTORY-REGISTRY-MISMATCH: noise/p < {dec_noise}/{fac_p}")
                    req_mgf = str((po_fac or {}).get("mgf_mode", "legacy")).lower() if isinstance(po_fac, dict) else "legacy"
                    par_mgf = str(fpar.get("mgf_mode", "legacy")).lower()
                    if po_fac is not None and par_mgf != req_mgf:
                        raise ValueError(f"C79-FACTORY-REGISTRY-MISMATCH: mgf_mode {par_mgf!r} != {req_mgf!r}")
                    der = dict(fpay.get("result", fpay))
                elif qscheme == "surface-ccz":
                    fac_call: dict[str, Any] = {
                        "physical_p": f"{fac_p.numerator}/{fac_p.denominator}",
                        "noise": dec_noise,
                        "d0": req_d0,
                        "d1": req_d1,
                        "d2": req_d2,
                        "output_kind": rkind,
                    }
                    if po_fac is not None:
                        fac_call["peierls_options"] = po_fac
                    der = certify_surface_ccz_factory(fac_call)
                else:
                    fac_call = {
                        "physical_p": f"{fac_p.numerator}/{fac_p.denominator}",
                        "noise": dec_noise,
                        "d0": req_d0,
                        "d1": req_d1,
                        "d2": req_d2,
                        "stages": int(qf.get("stages", 2)),
                    }
                    if po_fac is not None:
                        fac_call["peierls_options"] = po_fac
                    der = certify_surface_rm15_factory(fac_call)
                m_unit = Fraction(der["output_error_exact"])
                der_rounds = int(der.get("unit_rounds", der["unit_ticks"]))
                der_phys = int(der["unit_ticks"]) if "unit_rounds" in der else 6 * der_rounds
                if "unit_rounds" in der and der_phys < 6 * der_rounds:
                    raise ValueError(f"MIXED-CLOCK-FACTORY-UNIT: derived {rkind} unit_ticks={der['unit_ticks']} < 6*{der_rounds}")
                req_unit_ticks = der_phys if strict_v4 else der_rounds
                for fb in matching_boxes:
                    if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                        raise ValueError(
                            f"C70-UNCOSTED-CAT-RETRY: factory {fb['name']!r} overstates accept_prob_lower"
                        )
                    if int(fb["unit_qubits"]) < int(der["unit_qubits"]) or int(fb["unit_ticks"]) < req_unit_ticks:
                        if strict_v4 and int(fb["unit_ticks"]) < req_unit_ticks:
                            raise ValueError(
                                f"MIXED-CLOCK-FACTORY-UNIT: factory {fb['name']!r} unit_ticks={fb['unit_ticks']} < 6*{der_rounds}={req_unit_ticks} physical ticks"
                            )
                        raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} < derived")
                pool_corr_err = verify_and_price_pooled_surface_boxes(
                    matching_boxes,
                    qf,
                    der,
                    rkind,
                    fac_p,
                    dec_noise,
                    strict_v4=strict_v4,
                    default_d=req_d2,
                    eff_rates=eff_rates,
                    peierls_options=po_fac,
                )
                derived_facs[rkind] = {
                    "scheme": qscheme,
                    "output_error_upper": str(up(Fraction(str(der.get("output_error_exact", der["output_error_upper"]))), SIG)),
                    "accept_prob_lower": str(down(Fraction(str(der.get("accept_prob_lower_exact", der["accept_prob_lower"]))), SIG)),
                    "unit_qubits": der["unit_qubits"],
                    "unit_ticks": req_unit_ticks,
                    "unit_rounds": der_rounds,
                }
                if pool_corr_err > 0:
                    derived_facs[rkind]["pool_corridor_error_upper"] = str(up(pool_corr_err, SIG))
                magic_err += pool_corr_err
            magic_err += ncnt * m_unit
        elif qscheme in ("oratomic-5block-ccz", "pinnacle-inblock-distill"):
            assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
            bcode_req = qf.get("code")
            if not isinstance(bcode_req, str) or not bcode_req:
                raise ValueError(f"C69-CLUSTER-UNVERIFIED: {rkind} ({qscheme}) requires code")
            reg_ids: list[tuple[str, str | None]] = []
            if qf.get("block_registry_id_z"):
                reg_ids.append((str(qf["block_registry_id_z"]), qf.get("block_registry_sha256_z")))
            if qf.get("block_registry_id_x"):
                reg_ids.append((str(qf["block_registry_id_x"]), qf.get("block_registry_sha256_x")))
            perc_rid = qf.get("block_registry_id") or qf.get("registry_id")

            if reg_ids:
                if is_zero_noise:
                    for rid, rsha in reg_ids:
                        verify_registry_bound(kind="cluster_cert", reg_id=rid, expected_sha256=rsha)
                    m_unit = Fraction(0, 1)
                    derived_facs[rkind] = {"scheme": qscheme, "code": bcode_req, "output_error_upper": "0"}
                else:
                    from ftqc_codes import codes as fcodes, gf2 as fgf2
                    from ftqc.registry import verify_registry_cluster_term

                    block_ler = Fraction(0, 1)
                    for rid, rsha in reg_ids:
                        vcr = verify_registry_cluster_term(
                            {"registry_id": rid, "registry_sha256": rsha},
                            physical_p=p,
                            noise_model=noise_model,
                            decoder_cfg=ft_spec.get("decoder", {"algorithm": "equivariant_localized", "detector_range": 1}),
                            pinned_noise_rates=eff_rates,
                        )
                        if vcr.get("code") and vcr["code"] != bcode_req:
                            raise ValueError(
                                f"REGISTRY-PARAM-MISMATCH: factory code {bcode_req!r} != registry {vcr['code']!r}"
                            )
                        block_ler += Fraction(vcr["ler_exact"])
                    c_obj = fcodes.load(bcode_req)
                    blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
                    blk_n_phys = max(2 * c_obj.n, c_obj.n + len(c_obj.hx) + len(c_obj.hz))
                    ib_spec = dict(qf)
                    ib_spec["physical_p"] = f"{p.numerator}/{p.denominator}"
                    ib_spec["noise"] = dec_noise
                    der = certify_inblock_distillation_factory(
                        ib_spec,
                        block_cluster_ler_exact=block_ler,
                        block_n=blk_n_phys,
                        block_k=blk_k,
                        block_ticks_per_round=_pos_int(qf.get("block_ticks_per_round", 20), f"{rkind}.block_ticks_per_round"),
                        strict=True,
                    )
                    m_unit = Fraction(der["output_error_exact"])
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower")
                        if (
                            int(fb.get("outputs_per_delivery", 1)) > int(der["outputs_per_batch"])
                            or int(fb["unit_qubits"]) < int(der["unit_qubits"])
                            or int(fb["unit_ticks"]) < int(der["unit_ticks"])
                        ):
                            raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} vs derived")
                    derived_facs[rkind] = {
                        "scheme": qscheme,
                        "code": bcode_req,
                        "output_error_upper": str(up(Fraction(str(der.get("output_error_exact", der["output_error_upper"]))), SIG)),
                        "accept_prob_lower": str(down(Fraction(str(der.get("accept_prob_lower_exact", der["accept_prob_lower"]))), SIG)),
                        "unit_qubits": der["unit_qubits"],
                        "unit_ticks": der["unit_ticks"],
                        "outputs_per_batch": der["outputs_per_batch"],
                    }
            elif isinstance(perc_rid, str) and perc_rid:
                if is_zero_noise:
                    verify_registry_bound(
                        kind="percolation_cert",
                        reg_id=perc_rid,
                        expected_sha256=qf.get("block_registry_sha256") or qf.get("registry_sha256"),
                    )
                    m_unit = Fraction(0, 1)
                    derived_facs[rkind] = {"scheme": qscheme, "code": bcode_req, "output_error_upper": "0"}
                else:
                    from ftqc_non_css.registry import get_code as non_css_get_code

                    vcr = verify_registry_percolation_term(
                        {
                            "registry_id": perc_rid,
                            "registry_sha256": qf.get("block_registry_sha256") or qf.get("registry_sha256"),
                            "distance_registry_id": qf.get("distance_registry_id"),
                            "distance_registry_id_x": qf.get("distance_registry_id_x"),
                            "distance_registry_id_z": qf.get("distance_registry_id_z"),
                            "ancilla_retry": qf.get("ancilla_retry"),
                            "stage1_trapping": qf.get("stage1_trapping"),
                        },
                        physical_p=p,
                        noise_model=noise_model,
                        require_stage1_lrat=strict,
                        pinned_noise_rates=eff_rates,
                        require_ancilla_factory=False,
                    )
                    fc_obj, _ = non_css_get_code(bcode_req)
                    ib_spec = dict(qf)
                    ib_spec["physical_p"] = f"{p.numerator}/{p.denominator}"
                    ib_spec["noise"] = dec_noise
                    der = certify_inblock_distillation_factory(
                        ib_spec,
                        block_cluster_ler_exact=vcr["ler_exact"],
                        block_n=int(vcr["physical_qubits_per_block"]),
                        block_k=fc_obj.k,
                        block_ticks_per_round=_pos_int(qf.get("block_ticks_per_round", 20), f"{rkind}.block_ticks_per_round"),
                        strict=True,
                    )
                    m_unit = Fraction(der["output_error_exact"])
                    for fb in matching_boxes:
                        if Fraction(fb["accept_prob_lower"]) > Fraction(der["accept_prob_lower_exact"]):
                            raise ValueError(f"factory {fb['name']!r} overstates accept_prob_lower")
                        if (
                            int(fb.get("outputs_per_delivery", 1)) > int(der["outputs_per_batch"])
                            or int(fb["unit_qubits"]) < int(der["unit_qubits"])
                            or int(fb["unit_ticks"]) < int(der["unit_ticks"])
                        ):
                            raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: factory {fb['name']!r} vs derived")
                    derived_facs[rkind] = {
                        "scheme": qscheme,
                        "code": bcode_req,
                        "output_error_upper": str(up(Fraction(str(der.get("output_error_exact", der["output_error_upper"]))), SIG)),
                        "accept_prob_lower": str(down(Fraction(str(der.get("accept_prob_lower_exact", der["accept_prob_lower"]))), SIG)),
                        "unit_qubits": der["unit_qubits"],
                        "unit_ticks": der["unit_ticks"],
                        "outputs_per_batch": der["outputs_per_batch"],
                    }
            else:
                raise ValueError(f"C69-CLUSTER-UNVERIFIED: {rkind} ({qscheme}) requires block_registry_id(_x/_z)")
            magic_err += ncnt * m_unit
        elif qscheme == "audited-magic-transfer":
            assert_no_pooled_retry_boxes(matching_boxes, f"{qscheme} ({rkind})")
            reg_id = qf.get("registry_id")
            if not isinstance(reg_id, str) or not reg_id:
                raise ValueError(f"C69-CLUSTER-UNVERIFIED: {rkind} requires registry_id")
            _e, reg_payload, _sha = verify_registry_bound(
                kind="magic_factory",
                reg_id=reg_id,
                expected_sha256=qf.get("registry_sha256") or qf.get("source_sha256"),
            )
            if is_zero_noise:
                m_unit = Fraction(0, 1)
            else:
                reg_res = reg_payload.get("result", reg_payload)
                verified_err = _nonneg_rat(reg_res.get("output_error_exact", reg_res.get("output_error_upper", "1")), "registry.output_error")
                m_unit = max(verified_err, _nonneg_rat(qf["unit_error_upper"], f"{rkind}.unit_error_upper"))
            derived_facs[rkind] = {"scheme": qscheme, "registry_id": reg_id, "output_error_upper": str(up(m_unit, SIG))}
            magic_err += ncnt * m_unit
        elif qscheme in ("steane-ancilla-factory", "knill-ancilla-factory"):
            derived_facs[rkind] = {"scheme": qscheme, "covered_by": "ancilla_boxes"}
        else:
            raise ValueError(f"Unknown qldpc_factories scheme {qscheme!r} for {rkind!r}")

    return magic_err, derived_facs


def verify_concat_rs_bb_ft_bound(
    ft_spec: dict[str, Any],
    p: Fraction,
    noise_model: str,
    sched_info: dict[str, Any],
    closed_box: bool,
    *,
    strict: bool = False,
    noise_rates: dict[str, Fraction] | None = None,
    raw_schedule: dict[str, Any] | None = None,
    strict_v4: bool = False,
) -> tuple[Fraction, dict[str, Any]]:
    """Verify `"concat-rs-bb"` concatenated algebraic RS-over-BB fault-tolerance bound."""
    from ftqc.registry import verify_registry_bound, verify_registry_cluster_term

    del raw_schedule
    eff_rates = dict(noise_rates) if noise_rates is not None else {k: p for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    is_zero_noise = (p == 0) and all(v == 0 for v in eff_rates.values())
    dec_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"

    # C69-C76 explicit exploit refusals
    if bool(ft_spec.get("forced_gap_scaling", False)) or bool(ft_spec.get("mc_decoder", False)) or bool(ft_spec.get("relay_bp_mc", False)):
        raise ValueError("C69-CLUSTER-UNVERIFIED: Monte Carlo or unproved forced-gap scaling forbidden")
    if str(ft_spec.get("tail_mode", "all_orders")) == "leading_order" or not bool(ft_spec.get("use_all_orders", True)):
        raise ValueError("C71-LEADING-ORDER-TRUNCATION: must evaluate all-orders exact Fraction tails")
    if str(ft_spec.get("f_factor_mode", "exact_mds")) == "sampled" or bool(ft_spec.get("use_sampled_f_factor", False)):
        raise ValueError("C72-SAMPLED-MDS-F-FACTOR: must use exact Theorem 4.4 closed-form MDS bounds")
    if bool(ft_spec.get("uncosted_cat_retry", False)) or str(ft_spec.get("retry_pricing", "fixed_deadline")) == "mean_latency":
        raise ValueError("C70-UNCOSTED-CAT-RETRY: retry banks require finite retry_cap and fixed deadline")
    if bool(ft_spec.get("timelike_strict_gt_even", False)):
        raise ValueError("TIMELIKE-TIE-UNSOUND: even time-like repetition rounds require >= ceil(r/2)")

    mode = str(ft_spec.get("mode", "mode_a2_bb_windows"))
    if mode == "path1_fetch_alu":
        from .rs_over_bb_gates import verify_path1_fetch_alu

        return verify_path1_fetch_alu(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            eff_rates=eff_rates,
            verify_magic_fn=_verify_magic_factories_for_rsbb,
            strict_v4=strict_v4,
        )
    if mode == "path2_transversal_rs":
        from .rs_over_bb_gates import verify_path2_transversal_rs

        return verify_path2_transversal_rs(
            ft_spec,
            p,
            noise_model,
            sched_info,
            closed_box,
            strict=strict,
            eff_rates=eff_rates,
            strict_v4=strict_v4,
        )
    if mode not in ("mode_a1_steane_ec", "mode_a2_bb_windows", "mode_b_bicycle"):
        raise ValueError(f"Unknown concat-rs-bb mode {mode!r}")

    outer = ft_spec.get("outer_code")
    if not isinstance(outer, dict):
        raise ValueError("concat-rs-bb requires outer_code dict {s_data, n_outer, d_outer}")
    s_data = _pos_int(outer.get("s_data", 12), "outer_code.s_data")
    n_outer = _pos_int(outer["n_outer"], "outer_code.n_outer")
    d_outer = _pos_int(outer["d_outer"], "outer_code.d_outer")
    if d_outer < 3 or 2 * (d_outer - 1) >= n_outer or n_outer > (1 << s_data):
        raise ValueError(f"Invalid outer GRS parameters (s={s_data}, n={n_outer}, d={d_outer})")
    k_outer = n_outer - 2 * (d_outer - 1)

    if bool(ft_spec.get("verify_outer_code", False)):
        qrs.canonical_rs_code(s_data, n_outer, d_outer, basis_mode=str(outer.get("basis_mode", "self_dual")))

    mixing_tier = int(ft_spec.get("mixing_tier", 1))
    if mixing_tier not in (1, 2):
        raise ValueError(f"mixing_tier must be 1 or 2, got {mixing_tier}")
    if mixing_tier == 2:
        twirl = ft_spec.get("twirling_regime")
        if twirl not in ("independent_per_block", "outer_per_symbol_env", "proved_n1_zero"):
            raise ValueError(
                "C73-UNJUSTIFIED-ERROR-MIXING: Tier-2 MDS mixing requires explicit twirling_regime or N_1=0 proof"
            )
    if bool(ft_spec.get("use_bicycle_pivot", False)) and int(ft_spec.get("pivot_qubits", 0)) < 1:
        raise ValueError("C74-PIVOT-QUBIT-DOUBLE-COUNT: bicycle pivot consumes >= 1 logical qubit per block")

    # C76 SIMD free magic / latency check
    calls_decl = int(ft_spec.get("calls", 1))
    magic_per_call = int(ft_spec.get("magic_per_call", 0))
    total_magic_cons = sum(int(v) for k, v in ft_spec.get("consumed_resources", {}).items() if "ancilla" not in k)
    if calls_decl > 1:
        if bool(ft_spec.get("free_simd_magic", False)) or bool(ft_spec.get("free_simd_latency", False)):
            raise ValueError("C76-FREE-SIMD-MAGIC-OR-LATENCY: multi-call SIMD must pay full magic & latency")
        if magic_per_call > 0 and total_magic_cons < calls_decl * magic_per_call:
            raise ValueError(
                f"C76-FREE-SIMD-MAGIC-OR-LATENCY: consumed magic {total_magic_cons} < calls*magic_per_call ({calls_decl*magic_per_call})"
            )

    # C69 Live certified inner BB cluster terms
    terms = ft_spec.get("certified_cluster_terms")
    if not isinstance(terms, list) or not terms:
        raise ValueError("C69-CLUSTER-UNVERIFIED: concat-rs-bb requires nonempty certified_cluster_terms")

    # C75 Fast-fail before expensive cluster-term verification if Mode A1 / transversal CNOT lacks a Steane term
    if mode == "mode_a1_steane_ec" or bool(ft_spec.get("has_transversal_cnot", False)):
        if not any(
            str(ct.get("role", "")) == "steane_ec" or "steane" in str(ct.get("registry_id", ""))
            for ct in terms
        ):
            raise ValueError(
                "C75-UNCOSTED-TRANSVERSAL-CNOT-PROP: Mode A1 / transversal CNOT requires certified Steane/CNOT cluster_cert terms"
            )

    dec_cfg = ft_spec.get("decoder", {"algorithm": "equivariant_localized", "detector_range": 1})

    data_win_err_total = Fraction(0, 1)
    steane_win_err_total = Fraction(0, 1)
    steane_terms_cnt = 0
    total_data_wins = 0
    total_steane_wins = 0
    data_win_wts: list[int] = []
    min_inner_order: int | None = None
    max_phys_per_block = 0
    term_summaries: list[dict[str, Any]] = []

    for idx, ct in enumerate(terms):
        reg_id = ct.get("registry_id")
        if not isinstance(reg_id, str) or not reg_id:
            raise ValueError(f"C69-CLUSTER-UNVERIFIED: certified_cluster_terms[{idx}] missing registry_id")
        cnt = _pos_int(ct.get("count", 1), f"certified_cluster_terms[{idx}].count")
        role = str(ct.get("role", "data_window"))

        if is_zero_noise:
            _ent, payload, sha = verify_registry_bound(
                kind="cluster_cert",
                reg_id=reg_id,
                expected_sha256=ct.get("registry_sha256"),
            )
            ler_t = Fraction(0, 1)
            r_cert = int(payload.get("certified_component_radius", payload.get("r_cert", 2)))
            code_name = str(payload.get("code", ""))
            scope = str(payload.get("model_scope", "circuit_memory"))
            n_phys_blk = int(payload.get("physical_qubits_per_block", 0))
            win_ticks_t = int(ct.get("window_ticks", payload.get("window_ticks", 20)))
            if scope != "circuit":
                win_ticks_t = min(20, win_ticks_t)
            subthresh = True
        else:
            vcr = verify_registry_cluster_term(
                ct,
                physical_p=p,
                noise_model=noise_model,
                decoder_cfg=dec_cfg,
                pinned_noise_rates=eff_rates,
            )
            ler_t = Fraction(vcr["ler_exact"])
            sha = str(vcr["sha256"])
            r_cert = int(vcr["r_cert"])
            code_name = str(vcr["code"])
            scope = str(vcr["model_scope"])
            n_phys_blk = int(vcr.get("physical_qubits_per_block", 0))
            w_reg = int(vcr.get("window_ticks", 20))
            win_ticks_t = w_reg if scope == "circuit" else min(20, int(ct.get("window_ticks", min(20, w_reg))))
            subthresh = bool(vcr["asymptotic_subthreshold"])
            if strict and not subthresh:
                raise ValueError(
                    f"ABOVE-KP-THRESHOLD: registry term {reg_id!r} not asymptotically subthreshold at p={p}"
                )

        if r_cert < 1:
            raise ValueError(f"CLUSTER-ORDER-TOO-SMALL: {reg_id!r} has r_cert={r_cert}")
        if min_inner_order is None or (r_cert + 1) < min_inner_order:
            min_inner_order = r_cert + 1
        max_phys_per_block = max(max_phys_per_block, n_phys_blk)

        is_steane_role = role == "steane_ec" or "steane" in scope or "steane" in reg_id
        if is_steane_role:
            steane_terms_cnt += 1
            total_steane_wins += cnt
            steane_win_err_total += cnt * ler_t
        else:
            total_data_wins += cnt
            data_win_err_total += cnt * ler_t
            data_win_wts.append(win_ticks_t)

        term_summaries.append({
            "registry_id": reg_id,
            "sha256": sha,
            "code": code_name,
            "role": "steane_ec" if is_steane_role else "data_window",
            "count": cnt,
            "r_cert": r_cert,
            "ler_upper": str(up(ler_t, SIG)),
            "asymptotic_subthreshold": subthresh,
        })

    num_ec_cycles = _pos_int(ft_spec.get("num_ec_cycles", 1), "num_ec_cycles")
    if mode == "mode_a2_bb_windows" and num_ec_cycles > 1:
        raise ValueError(
            "C75-UNCOSTED-TRANSVERSAL-CNOT-PROP: num_ec_cycles > 1 requires mode_a1_steane_ec with certified Steane EC terms"
        )
    if (mode == "mode_a1_steane_ec" or bool(ft_spec.get("has_transversal_cnot", False))) and steane_terms_cnt == 0:
        raise ValueError(
            "C75-UNCOSTED-TRANSVERSAL-CNOT-PROP: Mode A1 / transversal CNOT requires certified Steane/CNOT cluster_cert terms"
        )
    if mode == "mode_a1_steane_ec" and total_steane_wins < 2 * n_outer * num_ec_cycles:
        raise ValueError(
            f"C75-UNCOSTED-TRANSVERSAL-CNOT-PROP: insufficient Steane EC windows ({total_steane_wins}) for 2*n_outer*num_ec_cycles ({2 * n_outer * num_ec_cycles})"
        )

    d_ticks = int(sched_info.get("D_ticks", 0))
    if strict and d_ticks > 0:
        t_data_win = max(data_win_wts, default=20)
        req_data_wins = 2 * n_outer * ((d_ticks + t_data_win - 1) // t_data_win)
        if total_data_wins < req_data_wins:
            raise ValueError(
                f"INSUFFICIENT-CLUSTER-WINDOWS: total_data_wins {total_data_wins} < 2 * n_outer * ceil(D_ticks/{t_data_win}) ({req_data_wins})"
            )

    ancilla_err = Fraction(0, 1)
    retry_tail = sched_info.get("retry_exhaustion_upper", Fraction(0, 1))

    if mode == "mode_b_bicycle":
        per_blk_err = Fraction(0, 1) if is_zero_noise else min(Fraction(1, 1), data_win_err_total / Fraction(n_outer))
        mode_b_res = verify_mode_b_bicycle(
            dict(ft_spec.get("bicycle_params", {}), n_outer=n_outer, d_outer=d_outer, mixing_tier=mixing_tier),
            inner_block_err=per_blk_err,
            p=p,
            noise_model=noise_model,
        )
        outer_err = Fraction(mode_b_res["total_mode_b_error"])
    else:
        # Mode A1 / A2: RSBB-2 outer block error accumulation across N_cyc epochs + RSBB-3 bank
        total_blk_err_per_block = min(
            Fraction(1, 1),
            (data_win_err_total + steane_win_err_total) / Fraction(n_outer),
        )
        p_blk_epoch = min(Fraction(1, 1), total_blk_err_per_block / Fraction(num_ec_cycles))
        if mixing_tier == 1:
            per_epoch_fail = qrs.rs_tier1_space_failure(n_outer, d_outer, p_blk_epoch, noise_model=noise_model)
        else:
            per_epoch_fail = qrs.rs_tier2_mld_bound(
                n_outer,
                d_outer,
                1 << s_data,
                p_blk_epoch,
                noise_model=noise_model,
                twirling_justified=True,
            )
        outer_err = min(Fraction(1, 1), Fraction(num_ec_cycles) * per_epoch_fail)

        # Time-like outer RS majority check failure if repeated syndrome rounds r_tlf >= 1 declared
        r_tlf = int(ft_spec.get("timelike_rounds", 1))
        if r_tlf > 1:
            p_round_meas = _nonneg_rat(ft_spec.get("p_round_meas", p_blk_epoch), "p_round_meas")
            tlf_fail = qrs.rs_tier1_timelike_failure(
                r_tlf,
                p_round_meas,
                noise_model=noise_model,
                strict_gt_on_even=bool(ft_spec.get("timelike_strict_gt_even", False)),
            )
            outer_err = min(Fraction(1, 1), outer_err + tlf_fail)

        # RSBB-3 extra non-factory ancilla bank check if explicitly provided (no double-count vs sched_info factories)
        anc_bank = ft_spec.get("ancilla_bank")
        if mode == "mode_a1_steane_ec" and anc_bank is not None:
            b_cap = int(anc_bank.get("retry_cap", 0))
            if b_cap < 1:
                raise ValueError("C70-UNCOSTED-CAT-RETRY: ancilla_bank requires retry_cap >= 1")
            p_acc_anc = probability(anc_bank["accept_prob_lower"])
            if p_acc_anc <= 0:
                raise ValueError("C70-UNCOSTED-CAT-RETRY: accept_prob_lower must be > 0")
            if bool(anc_bank.get("subnormalized", False)):
                raise ValueError("C70-UNCOSTED-CAT-RETRY: sub-normalized ancilla failure forbidden by RSBB-3")
            eps_anc_cond = _nonneg_rat(anc_bank.get("cond_error_upper", "0"), "ancilla_bank.cond_error_upper")
            eps_idle_wait = _nonneg_rat(anc_bank.get("wait_idle_upper", "0"), "ancilla_bank.wait_idle_upper")
            has_sched_anc_box = any("ancilla" in fb["resource"] for fb in sched_info.get("factories", []))
            if not is_zero_noise:
                ancilla_err += eps_anc_cond + eps_idle_wait
                if not has_sched_anc_box:
                    n_anc_events = _pos_int(anc_bank.get("events", 1), "ancilla_bank.events")
                    retry_tail += Fraction(n_anc_events) * ((Fraction(1, 1) - p_acc_anc) ** b_cap)

    magic_err, derived_facs = _verify_magic_factories_for_rsbb(
        ft_spec, p, noise_model, eff_rates, sched_info, closed_box, strict, strict_v4=strict_v4
    )

    q_peak = int(sched_info.get("Q_peak", 0))
    fac_q = int(sched_info.get("peak_factory_qubits", 0))
    if not fac_q:
        fac_q = sum(int(fb.get("q_span", 0)) for fb in sched_info.get("factories", []))
    bridge_q = int(ft_spec.get("surgery_bridge_qubits", 0))
    data_q = max(0, q_peak - fac_q - bridge_q)
    # Non-factory qubits must cover ALL physical qubits of the n_outer blocks (including pre-prep/syndrome qubits)
    min_phys_per_bb = max(144, max_phys_per_block) if max_phys_per_block >= 144 else (72 if max_phys_per_block >= 72 else max_phys_per_block)
    if strict and min_phys_per_bb > 0 and (q_peak - fac_q) < n_outer * min_phys_per_bb:
        raise ValueError(
            f"UNCOSTED-ANCILLA-RETRY: non-factory qubits {q_peak - fac_q} < n_outer({n_outer}) * {min_phys_per_bb}"
        )

    t_out = (d_outer - 1) // 2
    eff_order = max(2, min(min_inner_order or 2, t_out + 1))
    total_ft = Fraction(0, 1) if is_zero_noise else min(Fraction(1, 1), outer_err + magic_err + ancilla_err + retry_tail)

    fac_share = Fraction(fac_q, max(1, q_peak))
    res_ft = {
        "engine": str(ft_spec.get("engine", "concat-rs-bb")),
        "mode": mode,
        "noise": dec_noise,
        "outer_code": {
            "s_data": s_data,
            "n_outer": n_outer,
            "k_outer": k_outer,
            "d_outer": d_outer,
            "t_outer": t_out,
            "k_logical_capacity": s_data * k_outer,
            "mixing_tier": mixing_tier,
        },
        "certified_cluster_terms": term_summaries,
        "qldpc_factories": derived_facs,
        "noise_rates": {k: f"{v.numerator}/{v.denominator}" for k, v in eff_rates.items()},
        "resource_breakdown": {
            "Q_peak": q_peak,
            "data_qubits": data_q,
            "surgery_bridge_qubits": bridge_q,
            "factory_qubits": fac_q,
            "factory_share_exact": f"{fac_share.numerator}/{fac_share.denominator}",
            "n_blocks": n_outer,
        },
        "outer_error_upper": "0" if is_zero_noise else str(up(outer_err, SIG)),
        "outer_error_exact": f"{outer_err.numerator}/{outer_err.denominator}",
        "magic_error_upper": "0" if is_zero_noise else str(up(magic_err, SIG)),
        "ancilla_error_upper": "0" if is_zero_noise else str(up(ancilla_err, SIG)),
        "retry_exhaustion_upper": "0" if is_zero_noise else str(retry_tail),
        "effective_fault_order": eff_order,
    }
    if strict and not isinstance(ft_spec.get("logical_gate_lowering"), dict):
        raise ValueError(
            "C77-UNCOSTED-OUTER-LOGICAL-GATE: legacy mode requires explicit logical_gate_lowering ('path1_fetch_alu' or 'path2_transversal_rs')"
        )
    return total_ft, res_ft


# =====================================================================
# Competition Spec Designer & Builder (Track W1 calls=1 & Track W2 SIMD)
# =====================================================================

def _resolve_problem_qasm3(problem: dict[str, Any], qasm3: str | None = None, cert_root: Path | str | None = None) -> str:
    if qasm3:
        return qasm3
    if problem.get("qasm3"):
        return str(problem["qasm3"])
    root = Path(cert_root) if cert_root is not None else Path(__file__).resolve().parents[3] / "FTQC_Certificates"
    bench = str(problem.get("benchmark_id", "")).strip()
    if bench:
        sub_dir = root / "submissions_arith"
        for d_path in sorted(sub_dir.glob(f"{bench}__*")):
            q_file = d_path / "circuit.qasm"
            if q_file.is_file():
                return q_file.read_text(encoding="utf-8")
            sp_file = d_path / "spec.json"
            if sp_file.is_file():
                import json

                sp = json.loads(sp_file.read_text(encoding="utf-8"))
                for chk in sp.get("logical_checks", []):
                    if isinstance(chk, dict) and chk.get("qasm3"):
                        return str(chk["qasm3"])
    raise ValueError(f"Could not locate QASM3 program for benchmark_id={bench!r}")


def design_rs_over_bb_for_problem(
    problem: dict[str, Any],
    *,
    qasm3: str | None = None,
    cert_root: Path | str | None = None,
    bb_code: str = "bb72",
    d_outer: int = 3,
    detector_range: int = 2,
    cluster_w: str = "w4",
    mode: str = "mode_a2_bb_windows",
    lowering_path: str | None = None,
    num_ec_cycles: int = 1,
    steane_reg_ids: tuple[str, str] | None = None,
    magic_scheme: str = "auto",
    magic_distances: tuple[int, int, int] | None = None,
    stages: int | None = None,
    d0_inblock: int = 3,
    batch_wave: int = 1,
    calls: int | None = None,
) -> dict[str, Any]:
    """Build a valid `ftqc_algo_cert-3` Track W1 (`calls=1`) or W2 (`calls=K_calls`) spec for an arithmetic problem."""
    import re
    from ftqc.registry import verify_registry_cluster_term
    from ftqc_codes import codes as fcodes, gf2 as fgf2
    from .slot_checks import _run_logical_checks
    from .inblock_factory import certify_inblock_distillation_factory
    from .schedule_checks import extract_required_logical_counts

    if lowering_path == "path1_fetch_alu":
        from .rs_over_bb_gates import design_path1_rs_over_bb_spec

        return design_path1_rs_over_bb_spec(
            problem,
            qasm3=qasm3,
            cert_root=cert_root,
            bb_code=bb_code,
            d_outer=d_outer,
            detector_range=detector_range,
            cluster_w=cluster_w,
            magic_distances=magic_distances,
            calls=calls,
        )
    if lowering_path == "path2_transversal_rs":
        from .rs_over_bb_gates import design_path2_rs_over_bb_spec

        return design_path2_rs_over_bb_spec(
            problem,
            qasm3=qasm3,
            cert_root=cert_root,
            bb_code=bb_code,
            d_outer=d_outer,
            detector_range=detector_range,
            cluster_w=cluster_w,
            outer_stages=stages,
            d0_inblock=d0_inblock,
            calls=calls,
        )
    p_str = str(problem["p"])
    p_val = Fraction(p_str)
    noise_model = str(problem.get("noise_model", "IID-Dep"))
    target_eps = Fraction(str(problem["target_eps"]))
    strict_less = bool(problem.get("strict_less", False))
    react_lat = int(problem.get("latency_ticks", problem.get("reaction_latency_ticks", 0)))
    use_calls = int(problem.get("calls", 1)) if calls is None else int(calls)
    program_qasm = _resolve_problem_qasm3(problem, qasm3=qasm3, cert_root=cert_root)
    prob_spec = dict(problem.get("problem_spec", {}))
    logical_checks = [{"kind": "qasm3-arith", "problem_spec": prob_spec, "qasm3": program_qasm}]
    lout = _run_logical_checks(logical_checks, None)
    req = extract_required_logical_counts(lout)

    m_q = re.search(r"\bqubit\[(\d+)\]", program_qasm)
    q_alg = int(m_q.group(1)) if m_q else max(1, int(prob_spec.get("out_width", 1)))
    n_ccz_per_call = int(req.get("and_ops", 0)) + int(req.get("ccz_ops", 0)) + int(req.get("ccx_ops", 0))
    n_t_per_call = int(req.get("t_ops", 0))
    s_data = 12
    k_outer = max(2, (q_alg + s_data - 1) // s_data)
    n_outer = k_outer + 2 * (d_outer - 1)
    assert 2 * (d_outer - 1) < n_outer <= (1 << s_data)

    phys_q_per_bb = 144 if bb_code == "bb72" else 288  # 2 * n physical qubits per BB block (data + ancilla strip)
    data_q = n_outer * phys_q_per_bb
    bridge_q = phys_q_per_bb
    strip_q = data_q + bridge_q

    reg_x = f"{bb_code}_bbp_r2_x_{cluster_w}"
    reg_z = f"{bb_code}_bbp_r2_z_{cluster_w}"
    dec_cfg = {"algorithm": "equivariant_localized", "detector_range": detector_range}
    rates = {k: Fraction(str(v)) for k, v in problem["noise_rates"].items()} if "noise_rates" in problem else None
    max_rate = max([p_val] + (list(rates.values()) if rates else []))
    vx = verify_registry_cluster_term({"registry_id": reg_x}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
    vz = verify_registry_cluster_term({"registry_id": reg_z}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)

    use_scheme = magic_scheme
    if use_scheme == "auto":
        if n_t_per_call > 0 and n_ccz_per_call == 0:
            use_scheme = "surface-rm15"
        else:
            c_obj_probe = fcodes.load(bb_code)
            bk_probe = c_obj_probe.n - fgf2.rank(c_obj_probe.hx) - fgf2.rank(c_obj_probe.hz)
            bler_probe = Fraction(vx["ler_exact"]) + Fraction(vz["ler_exact"])
            probe_res = certify_inblock_distillation_factory(
                {
                    "scheme": "oratomic-5block-ccz",
                    "code": bb_code,
                    "physical_p": f"{max_rate.numerator}/{max_rate.denominator}",
                    "noise": "local-stochastic" if noise_model == "LS" else "depolarizing",
                    "d0": d0_inblock,
                    "stages": (2 if stages is None else stages),
                    "distillation_protocol": "ccz_batch_8t",
                    "batch_correlated": True,
                    "magic_source": "certified_distillation",
                },
                block_cluster_ler_exact=bler_probe,
                block_n=phys_q_per_bb,
                block_k=bk_probe,
                block_ticks_per_round=20,
                strict=True,
            )
            n_need_probe = max(1, use_calls * n_ccz_per_call)
            if n_need_probe * Fraction(probe_res["output_error_exact"]) < target_eps / 2:
                use_scheme = "oratomic-5block-ccz"
            else:
                use_scheme = "surface-ccz"
    elif n_t_per_call > 0 and n_ccz_per_call == 0 and use_scheme in ("surface-ccz", "oratomic-5block-ccz"):
        use_scheme = "surface-rm15"

    if use_scheme == "oratomic-5block-ccz":
        c_obj = fcodes.load(bb_code)
        blk_k = c_obj.n - fgf2.rank(c_obj.hx) - fgf2.rank(c_obj.hz)
        blk_ler = Fraction(vx["ler_exact"]) + Fraction(vz["ler_exact"])
        fac_cfg: dict[str, Any] = {
            "scheme": "oratomic-5block-ccz",
            "code": bb_code,
            "block_registry_id_x": reg_x,
            "block_registry_sha256_x": vx["sha256"],
            "block_registry_id_z": reg_z,
            "block_registry_sha256_z": vz["sha256"],
            "block_ticks_per_round": 20,
            "distillation_protocol": "ccz_batch_8t",
            "batch_correlated": True,
            "magic_source": "certified_distillation",
            "stages": (2 if stages is None else stages),
            "d0": d0_inblock,
        }
        fac_res = certify_inblock_distillation_factory(
            {
                **fac_cfg,
                "physical_p": f"{max_rate.numerator}/{max_rate.denominator}",
                "noise": "local-stochastic" if noise_model == "LS" else "depolarizing",
            },
            block_cluster_ler_exact=blk_ler,
            block_n=phys_q_per_bb,
            block_k=blk_k,
            block_ticks_per_round=20,
            strict=True,
        )
        rkind = "ccz"
        out_per_batch = int(fac_res["outputs_per_batch"])
        n_magic_needed = max(1, use_calls * n_ccz_per_call)
        res_to_magic = {rkind: 1}
        magic_weights = {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1}
    elif use_scheme == "surface-ccz":
        d0, d1, d2 = (7, 11, 15) if magic_distances is None else magic_distances
        fac_cfg = {"scheme": "surface-ccz", "d0": d0, "d1": d1, "d2": d2}
        fac_res = certify_surface_ccz_factory({
            "physical_p": f"{max_rate.numerator}/{max_rate.denominator}",
            "noise": "local-stochastic" if noise_model == "LS" else "depolarizing",
            "d0": d0,
            "d1": d1,
            "d2": d2,
            "output_kind": "ccz_d2",
        })
        rkind = "ccz_d2"
        out_per_batch = 1
        n_magic_needed = max(1, use_calls * n_ccz_per_call)
        res_to_magic = {rkind: 1}
        magic_weights = {"AND": 1, "CCX": 1, "CCZ": 1, "CSWAP": 1, "T": 1, "TDG": 1}
    elif use_scheme == "surface-rm15":
        d0, d1, d2 = (7, 11, 15) if magic_distances is None else magic_distances
        fac_cfg = {"scheme": "surface-rm15", "d0": d0, "d1": d1, "d2": d2, "stages": stages}
        fac_res = certify_surface_rm15_factory({
            "physical_p": f"{max_rate.numerator}/{max_rate.denominator}",
            "noise": "local-stochastic" if noise_model == "LS" else "depolarizing",
            "d0": d0,
            "d1": d1,
            "d2": d2,
            "stages": (2 if stages is None else stages),
        })
        rkind = "t_d2"
        out_per_batch = 1
        n_magic_needed = max(1, use_calls * (n_t_per_call + 4 * n_ccz_per_call))
        res_to_magic = {rkind: 1}
        magic_weights = {"AND": 4, "CCX": 4, "CCZ": 4, "CSWAP": 4, "T": 1, "TDG": 1}
    else:
        raise ValueError(f"Unsupported magic_scheme in auto-designer: {use_scheme!r}")

    unit_q = int(fac_res["unit_qubits"])
    unit_t = int(fac_res["unit_ticks"])
    p_acc = Fraction(fac_res["accept_prob_lower_exact"])

    # Build clean waves where deliveries * outputs_per_delivery == c_w and outputs_per_delivery <= out_per_batch
    wave_plans: list[tuple[int, int, int]] = []  # (deliveries, outputs_per_delivery, total_c)
    b_wave = max(1, batch_wave)
    rem = n_magic_needed
    full_cap = b_wave * out_per_batch
    while rem >= full_cap:
        wave_plans.append((b_wave, out_per_batch, full_cap))
        rem -= full_cap
    if rem > 0:
        if rem >= out_per_batch:
            u_rem = rem // out_per_batch
            c_rem = u_rem * out_per_batch
            wave_plans.append((u_rem, out_per_batch, c_rem))
            rem -= c_rem
        if rem > 0:
            wave_plans.append((1, rem, rem))
    total_deliveries = sum(u for u, _, _ in wave_plans)

    # Determine minimal retry_cap K so total_deliveries * (1 - p_acc)^K < target_eps / 4
    retry_cap = 1
    p_rej = Fraction(1, 1) - p_acc
    if p_rej > 0:
        while total_deliveries * (p_rej ** retry_cap) >= target_eps / 4:
            retry_cap += 1
            if retry_cap > 100:
                raise ValueError("Cannot meet retry exhaustion budget with finite retry_cap")

    max_u = max(u for u, _, _ in wave_plans)
    fac_q = max_u * retry_cap * unit_q
    step_t = max(14, react_lat + 2)
    slot_t = max(unit_t, step_t)
    boxes: list[dict[str, Any]] = []
    boxes.append({
        "name": "data_init_wait",
        "kind": "idle",
        "q_start": 0,
        "q_end": strip_q,
        "t_start": 0,
        "t_end": unit_t,
        "locations": strip_q * unit_t,
    })

    for w_idx, (u_w, out_del, c_w) in enumerate(wave_plans):
        t_fac_start = w_idx * slot_t
        t_fac_end = t_fac_start + unit_t
        q_fac_span = u_w * retry_cap * unit_q
        boxes.append({
            "name": f"magic_wave_{w_idx}",
            "kind": "factory",
            "q_start": strip_q,
            "q_end": strip_q + q_fac_span,
            "t_start": t_fac_start,
            "t_end": t_fac_end,
            "locations": q_fac_span * unit_t,
            "produces": {
                "kind": rkind,
                "deliveries": u_w,
                "outputs_per_delivery": out_del,
                "accept_prob_lower": fac_res["accept_prob_lower"],
                "retry_cap": retry_cap,
                "retry_mode": "parallel",
                "unit_qubits": unit_q,
                "unit_ticks": unit_t,
                "batch_correlated": use_scheme == "oratomic-5block-ccz",
                "account_rejection": True,
            },
        })
        if q_fac_span < fac_q:
            boxes.append({
                "name": f"fac_pad_idle_{w_idx}",
                "kind": "idle",
                "q_start": strip_q + q_fac_span,
                "q_end": strip_q + fac_q,
                "t_start": t_fac_start,
                "t_end": t_fac_end,
                "locations": (fac_q - q_fac_span) * unit_t,
            })
        if w_idx < len(wave_plans) - 1 and slot_t > unit_t:
            boxes.append({
                "name": f"fac_gap_idle_{w_idx}",
                "kind": "idle",
                "q_start": strip_q,
                "q_end": strip_q + fac_q,
                "t_start": t_fac_end,
                "t_end": t_fac_start + slot_t,
                "locations": fac_q * (slot_t - unit_t),
            })

        t_act_start = t_fac_end
        t_act_end = t_act_start + step_t
        boxes.append({
            "name": f"rs_bb_active_{w_idx}",
            "kind": "active",
            "q_start": 0,
            "q_end": strip_q,
            "t_start": t_act_start,
            "t_end": t_act_end,
            "locations": strip_q * step_t,
            "consumes": [{"kind": rkind, "count": c_w}],
        })
        if w_idx < len(wave_plans) - 1 and slot_t > step_t:
            boxes.append({
                "name": f"data_gap_idle_{w_idx}",
                "kind": "idle",
                "q_start": 0,
                "q_end": strip_q,
                "t_start": t_act_end,
                "t_end": (w_idx + 1) * slot_t + unit_t,
                "locations": strip_q * (slot_t - step_t),
            })

    d_ticks = unit_t + (len(wave_plans) - 1) * slot_t + step_t
    last_fac_end = (len(wave_plans) - 1) * slot_t + unit_t
    boxes.append({
        "name": "fac_tail_idle",
        "kind": "idle",
        "q_start": strip_q,
        "q_end": strip_q + fac_q,
        "t_start": last_fac_end,
        "t_end": d_ticks,
        "locations": fac_q * (d_ticks - last_fac_end),
    })

    q_peak = strip_q + fac_q
    n_windows_per_blk = max(1, (d_ticks + 19) // 20)
    cluster_win_count = n_outer * n_windows_per_blk
    cert_terms = [
        {"registry_id": reg_x, "registry_sha256": vx["sha256"], "count": cluster_win_count, "role": "data_window"},
        {"registry_id": reg_z, "registry_sha256": vz["sha256"], "count": cluster_win_count, "role": "data_window"},
    ]
    total_cluster_wins = 2 * cluster_win_count
    if mode == "mode_a1_steane_ec":
        if steane_reg_ids is None:
            raise ValueError("steane_reg_ids=(reg_x, reg_z) required when mode == 'mode_a1_steane_ec'")
        st_x, st_z = steane_reg_ids
        vsx = verify_registry_cluster_term({"registry_id": st_x}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
        vsz = verify_registry_cluster_term({"registry_id": st_z}, physical_p=p_val, noise_model=noise_model, decoder_cfg=dec_cfg, pinned_noise_rates=rates)
        st_cnt = n_outer * max(1, num_ec_cycles)
        cert_terms.extend([
            {"registry_id": st_x, "registry_sha256": vsx["sha256"], "count": st_cnt, "role": "steane_ec"},
            {"registry_id": st_z, "registry_sha256": vsz["sha256"], "count": st_cnt, "role": "steane_ec"},
        ])
        total_cluster_wins += 2 * st_cnt

    spec: dict[str, Any] = {
        "kind": "algorithm-cert",
        "cert_schema": "ftqc_algo_cert-3",
        "strict_competition": True,
        "algorithm": str(problem.get("algorithm", problem.get("problem_id", "arith_problem"))),
        "interface": str(problem.get("interface", "Track-II-S")),
        "calls": use_calls,
        "closed_box": True,
        "noise_model": noise_model,
        "p": p_str,
        "hardware": str(problem.get("hardware", "Clifford+T")),
        "connectivity": str(problem.get("connectivity", "All-to-All")),
        "target_eps": str(problem["target_eps"]),
        "strict_less": strict_less,
        "intrinsic": dict(problem.get("intrinsic_spec", {"mode": "exact-zero"})),
        "logical_checks": logical_checks,
        "schedule": {
            "mode": "macro-boxes",
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "live_intervals": [[0, strip_q, 0, d_ticks, f"rs_bb_{bb_code}"]],
            "boxes": boxes,
        },
        "lowering_map": {
            "reaction_latency_ticks": react_lat,
            "min_logical_depth_ticks": max(len(wave_plans) * max(1, react_lat), d_ticks // max(1, len(wave_plans))),
            "conditional_dependencies": [],
            "magic_resource_weights": magic_weights,
            "resource_to_magic_units": res_to_magic,
            "min_cluster_windows": total_cluster_wins,
            "block_packing": {
                "required_logical_qubits": q_alg,
                "k_block": s_data,
                "n_blocks": n_outer,
                "min_bridge_qubits": bridge_q,
            },
        },
        "ft_bound": {
            "engine": "concat-rs-bb",
            "mode": mode,
            "num_ec_cycles": max(1, num_ec_cycles),
            "surgery_bridge_qubits": bridge_q,
            "unconditional": True,
            "use_all_orders": True,
            "use_sampled_f_factor": False,
            "mixing_tier": 1,
            "calls": use_calls,
            "magic_per_call": max(1, n_ccz_per_call if n_ccz_per_call > 0 else (n_t_per_call + 3) // 4),
            "decoder": dec_cfg,
            "outer_code": {"s_data": s_data, "n_outer": n_outer, "d_outer": d_outer},
            "certified_cluster_terms": cert_terms,
            "consumed_resources": {rkind: n_magic_needed},
            "qldpc_factories": {rkind: fac_cfg},
        },
        "provenance": {
            "origin": "ftqc-arithmetic-competition-2026-rs-over-bb",
            "problem_id": str(problem.get("problem_id", "")),
            "division_id": str(problem.get("division_id", "")),
            "code_family": f"{bb_code}_rs",
        },
    }
    if "noise_rates" in problem:
        spec["noise_rates"] = dict(problem["noise_rates"])
    return spec
