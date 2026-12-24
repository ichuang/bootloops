"""Multi-stage placed-box factory netlists (`E3` / `P-FTQL-4`) — Layer 3.

Zero IEEE-754 floats, zero `ast.Div` (`/`), pure stdlib + Layer 0 units.
All bootloops certifier imports are strictly function-local.
"""

from __future__ import annotations

from decimal import Decimal, InvalidOperation
from fractions import Fraction
import math
from typing import Any

from .units import (
    NOISE_RATE_KEYS,
    ceil_div,
    exact_fraction,
    exact_nonneg_int,
    exact_pos_int,
    qubits_to_int,
    raise_refusal,
    rat_str,
    reject_floats,
    ticks_to_int,
)


def _oracle_prob(val: Any, label: str) -> Fraction:
    """Parse internal BootLoops certifier probability string (exact ratio or rounded decimal) without float."""
    if type(val) is float:
        raise ValueError(f"FLOAT-FORBIDDEN: {label} cannot be IEEE-754 float")
    if isinstance(val, str):
        s = val.strip()
        if "/" in s:
            return exact_fraction(s, label)
        try:
            return Fraction(Decimal(s))
        except (InvalidOperation, ValueError) as exc:
            raise ValueError(f"INVALID-RATIONAL: {label}: {val!r}") from exc
    return exact_fraction(val, label)


def _frac_div(num: Fraction, den: Fraction) -> Fraction:
    return Fraction(num.numerator * den.denominator, num.denominator * den.numerator)


def exact_binomial_tail_lt(n_trials: int, k_need: int, p_acc: Fraction) -> Fraction:
    """Exact Pr[Bin(n_trials, p_acc) < k_need] using integer arithmetic (zero floats, zero ast.Div).

    For large n_trials with high-precision oracle decimals (n_trials * den.bit_length() > 4096),
    conservatively floors p_acc to 64 binary fractional bits below (monotonic: smaller p_acc yields
    strictly larger failure-tail upper bound) and ceil-quantizes outputs whose denominator exceeds
    256 bits so serialization never trips Python's 4300-digit int-to-str limit.
    """
    if k_need <= 0:
        return Fraction(0, 1)
    if k_need > n_trials:
        return Fraction(1, 1)
    if p_acc <= 0:
        return Fraction(1, 1)
    if p_acc >= 1:
        return Fraction(0, 1)

    p_use = p_acc
    quantized = False
    if n_trials * p_use.denominator.bit_length() > 4096:
        scale_bits = 64
        num_lo = (p_use.numerator << scale_bits) // p_use.denominator
        if num_lo <= 0:
            return Fraction(1, 1)
        p_use = Fraction(num_lo, 1 << scale_bits)
        quantized = True

    a = p_use.numerator
    d = p_use.denominator
    b = d - a
    d_pow = d ** n_trials
    if k_need <= n_trials // 2:
        num_sum = 0
        for j in range(k_need):
            num_sum += math.comb(n_trials, j) * (a ** j) * (b ** (n_trials - j))
    else:
        comp_sum = 0
        for j in range(k_need, n_trials + 1):
            comp_sum += math.comb(n_trials, j) * (a ** j) * (b ** (n_trials - j))
        num_sum = d_pow - comp_sum

    if num_sum <= 0:
        return Fraction(0, 1)
    if num_sum >= d_pow:
        return Fraction(1, 1)

    if quantized and d_pow.bit_length() > 256:
        # Conservatively ceil-quantize upward to >= 128 significant bits (res >= num_sum / d_pow)
        shift = max(128, (d_pow.bit_length() - num_sum.bit_length()) + 128)
        scaled_up = ((num_sum << shift) + d_pow - 1) // d_pow
        return min(Fraction(1, 1), Fraction(scaled_up, 1 << shift))

    return min(Fraction(1, 1), max(Fraction(0, 1), Fraction(num_sum, d_pow)))


def _boxes_overlap(a: dict[str, Any], b: dict[str, Any]) -> bool:
    return not (
        a["q_end"] <= b["q_start"]
        or b["q_end"] <= a["q_start"]
        or a["t_end"] <= b["t_start"]
        or b["t_end"] <= a["t_start"]
    )


def _check_min_width_coverage(
    boxes: list[dict[str, Any]],
    t_lo: int,
    t_hi: int,
    req_q: int,
    err_code: str,
    label: str,
) -> None:
    """Exact event-point sweep checking total concurrent qubit width >= req_q across [t_lo, t_hi)."""
    if t_lo >= t_hi or req_q <= 0:
        return
    clipped: list[tuple[int, int, int]] = []
    pts: set[int] = {t_lo, t_hi}
    for b in boxes:
        ts = max(t_lo, int(b["t_start"]))
        te = min(t_hi, int(b["t_end"]))
        if ts < te:
            qs = int(b["q_end"]) - int(b["q_start"])
            clipped.append((ts, te, qs))
            pts.add(ts)
            pts.add(te)
    if not clipped:
        raise_refusal(
            err_code,
            f"{err_code}: {label} has 0 qubits covering [{t_lo}, {t_hi}) < required {req_q}",
            explanation={
                "code": err_code,
                "entity": label,
                "t_interval": [t_lo, t_hi],
                "actual": 0,
                "required": req_q,
                "deficit": req_q,
            },
        )
    edges = sorted(pts)
    for idx in range(len(edges) - 1):
        a = edges[idx]
        b = edges[idx + 1]
        if a >= b:
            continue
        width = sum(qs for ts, te, qs in clipped if ts <= a and b <= te)
        if width < req_q:
            raise_refusal(
                err_code,
                f"{err_code}: {label} on [{a}, {b}) has width={width} < required {req_q}",
                explanation={
                    "code": err_code,
                    "entity": label,
                    "t_interval": [a, b],
                    "actual": width,
                    "required": req_q,
                    "deficit": req_q - width,
                },
            )


def _derive_certified_stage_oracle(
    fspec: dict[str, Any],
    *,
    p: Fraction,
    noise_model: str,
    noise_rates: dict[str, Fraction],
    connectivity: str = "2D-Grid",
    exhibition: bool = False,
) -> dict[str, Any]:
    """Re-derive certified factory stage metrics from BootLoops certifiers (function-local imports)."""
    from .receipt_contracts import verify_receipt_contract

    fkind = str(fspec.get("kind") or "surface_factory")
    dec_noise = "local-stochastic" if noise_model in ("LS", "local-stochastic") else "depolarizing"
    p_eff = max([p] + list(noise_rates.values())) if noise_rates else p
    p_str = rat_str(p_eff)
    nr_strs = {k: rat_str(v) for k, v in noise_rates.items()} if noise_rates else {k: p_str for k in NOISE_RATE_KEYS}

    if fkind == "surface_factory":
        from ftqc_borrowed_id.borrowed_id import get_sgj_catalog_factory
        from ftqc_magic.sgj_schemes import _SGJ_SINGLE_SCHEMES
        from ftqc_borrowed_id.surface_compile import certify_surface_sgj_factory
        from ftqc_compose.surface_magic_factory import (
            _PPR_CATALOG_SCHEMES,
            certify_surface_ppr_factory,
        )
        from ftqc_magic.catalog import get_catalog_factory

        scheme = str(fspec.get("scheme") or "")
        base = {"physical_p": p_str, "noise": dec_noise, "noise_rates": nr_strs}
        if fspec.get("peierls_options") is not None:
            base["peierls_options"] = fspec["peierls_options"]
        n_in_c: int | None = None
        if scheme in _SGJ_SINGLE_SCHEMES:
            der = certify_surface_sgj_factory({
                **base,
                "scheme": scheme,
                "d0": exact_pos_int(fspec.get("d0", 3), "stage.d0"),
                "d_fac": exact_pos_int(fspec.get("d_fac", 9), "stage.d_fac"),
                "r_inj": exact_pos_int(fspec.get("r_inj", 6), "stage.r_inj"),
            })
            cat_key = _SGJ_SINGLE_SCHEMES[scheme][0]
            if cat_key == "catalytic_10_2_2":
                n_in_c = 10
            elif cat_key == "catalytic_11_1_2":
                n_in_c = 11
            else:
                n_in_c = int(get_sgj_catalog_factory(cat_key).n_inputs)
        elif scheme in _PPR_CATALOG_SCHEMES:
            der = certify_surface_ppr_factory({
                **base,
                "scheme": scheme,
                "d0": exact_pos_int(fspec.get("d0", 3), "stage.d0"),
                "d_fac": exact_pos_int(fspec.get("d_fac", 9), "stage.d_fac"),
                "r_inj": exact_pos_int(fspec.get("r_inj", 6), "stage.r_inj"),
            })
            cat_key = _PPR_CATALOG_SCHEMES[scheme][0]
            n_in_c = int(get_catalog_factory(cat_key).n)
        else:
            raise ValueError(f"UNKNOWN-FACTORY-SCHEME: unsupported stage surface_factory scheme {scheme!r}")
        dist_v = exact_pos_int(der.get("distances", {}).get("d_fac", fspec.get("d_fac", 9)), "der.d_fac")
        eps_dist = _oracle_prob(der.get("distill_error_exact", der.get("distill_error_upper", der["output_error_exact"])), "der.eps_dist")
        eps_cliff = _oracle_prob(der.get("clifford_error_exact", der.get("clifford_error_upper", "0")), "der.eps_cliff")
        p_acc = _oracle_prob(der["accept_prob_lower_exact"], "der.accept_prob_lower_exact")
        eps_out = _oracle_prob(der["output_error_exact"], "der.output_error_exact")
        if der.get("n_inputs") is not None:
            n_in_c = int(der["n_inputs"])
        mk_sf = "ccz" if any(tok in scheme.lower() for tok in ("ccz", "ccx", "and2", "8-to-ccz")) else "t"
        return {
            "magic_kind": mk_sf,
            "distance": dist_v,
            "unit_qubits": int(der["unit_qubits"]),
            "unit_ticks": int(der["unit_ticks"]),
            "outputs_per_delivery": int(der.get("outputs_per_delivery", 1)),
            "n_inputs": n_in_c,
            "clean_input_exact": (n_in_c is not None and int(n_in_c) >= 1),
            "eps_dist": eps_dist,
            "eps_cliff": eps_cliff,
            "eps_cond": eps_out,
            "p_acc": p_acc,
            "p_acc_dist": Fraction(1, 1),
        }

    if fkind == "borrowed_id_factory":
        from ftqc_borrowed_id.surface_compile import certify_surface_borrowed_id_factory

        bf_spec = dict(fspec)
        bf_spec["physical_p"] = p_str
        bf_spec["noise"] = dec_noise
        bf_spec["noise_rates"] = nr_strs
        der = certify_surface_borrowed_id_factory(bf_spec)
        return {
            "magic_kind": str(der["magic_kind"]),
            "distance": exact_pos_int(der["distances"]["d_fac"], "der.d_fac"),
            "unit_qubits": int(der["unit_qubits"]),
            "unit_ticks": int(der["unit_ticks"]),
            "outputs_per_delivery": int(der["outputs_per_delivery"]),
            "n_inputs": int(der["n_inputs"]),
            "clean_input_exact": True,
            "eps_dist": exact_fraction(der["distill_error_exact"], "der.eps_dist"),
            "eps_cliff": exact_fraction(der["clifford_error_exact"], "der.eps_cliff"),
            "eps_cond": exact_fraction(der["output_error_exact"], "der.output_error_exact"),
            "p_acc": exact_fraction(der["accept_prob_lower_exact"], "der.accept_prob_lower_exact"),
            "p_acc_dist": Fraction(1, 1),
        }

    if fkind == "receipt_contract":
        rc_ref = fspec.get("receipt")
        if not isinstance(rc_ref, dict):
            raise ValueError("RECEIPT-UNVERIFIED: stage receipt_contract requires receipt=receipt_ref(...)")
        rc_info = verify_receipt_contract(
            rc_ref,
            expected_role="factory",
            problem_p=p,
            problem_noise_model=noise_model,
            problem_noise_rates=noise_rates,
            problem_connectivity=connectivity,
            exhibition=exhibition,
        )
        return {
            "magic_kind": str(rc_info["magic_kind"]),
            "receipt_contract": {
                "schema": rc_info["schema"],
                "sha256": rc_info["sha256"],
                "model_scope": rc_info["model_scope"],
                "role": "factory",
            },
            "distance": int(rc_info["d_eff"]),
            "unit_qubits": int(rc_info["qubits"]),
            "unit_ticks": int(rc_info["ticks"]),
            "outputs_per_delivery": int(rc_info["outputs_per_delivery"]),
            "n_inputs": None,
            "clean_input_exact": False,
            "eps_dist": Fraction(0, 1),
            "eps_cliff": rc_info["error_upper"],
            "eps_cond": rc_info["error_upper"],
            "p_acc": rc_info["accept_prob_lower"],
            "p_acc_dist": rc_info["accept_prob_lower"],
        }

    raise ValueError(f"UNKNOWN-FACTORY-KIND: unsupported placed stage factory_spec kind {fkind!r}")


def verify_placed_factory_netlist(
    netlist: dict[str, Any],
    *,
    physical_p: Fraction | None = None,
    noise_model: str | None = None,
    noise_rates: dict[str, Fraction] | None = None,
    connectivity: str = "2D-Grid",
    require_certified_oracles: bool = False,
    strict: bool = False,
    exhibition: bool = False,
) -> dict[str, Any]:
    """Verify a multi-stage placed-box factory netlist (`E3` / `P-FTQL-4`, zero floats, zero ast.Div)."""
    reject_floats(netlist, "placed_factory")
    if not isinstance(netlist, dict):
        raise ValueError("PLACED-FACTORY-INVALID: placed factory netlist must be a dict")

    raw_stages = list(netlist.get("stages") or [])
    if not raw_stages:
        raise ValueError("PLACED-FACTORY-INVALID: netlist.stages must be non-empty")
    raw_edges = list(netlist.get("edges") or [])
    raw_idles = list(netlist.get("idle_boxes") or [])
    raw_expands = list(netlist.get("expand_boxes") or [])

    stages_by_id: dict[str, dict[str, Any]] = {}
    stage_certs: dict[str, dict[str, Any]] = {}
    all_boxes: list[dict[str, Any]] = []

    for idx, st in enumerate(raw_stages):
        if not isinstance(st, dict):
            raise ValueError(f"PLACED-FACTORY-INVALID: stages[{idx}] must be a dict")
        sid = str(st.get("stage_id") or "")
        if not sid or sid in stages_by_id:
            raise ValueError(f"PLACED-FACTORY-INVALID: stage_id {sid!r} invalid or duplicate")
        qs = exact_nonneg_int(st["q_start"], f"stage({sid}).q_start")
        qe = exact_pos_int(st["q_end"], f"stage({sid}).q_end")
        ts = exact_nonneg_int(st["t_start"], f"stage({sid}).t_start")
        te = exact_pos_int(st["t_end"], f"stage({sid}).t_end")
        if qs >= qe or ts >= te:
            raise_refusal("BOX-OUT-OF-BOUNDS", f"BOX-OUT-OF-BOUNDS: stage {sid!r} [{qs},{qe})x[{ts},{te}) empty/inverted")

        d_st = exact_pos_int(st["distance"], f"stage({sid}).distance")
        mode = str(st.get("mode", "parallel")).lower()
        if mode not in ("parallel", "sequential", "pooled"):
            raise ValueError(f"PLACED-FACTORY-INVALID: stage {sid!r} mode must be parallel, sequential, or pooled")
        uq = qubits_to_int(st["unit_qubits"])
        ut = ticks_to_int(st["unit_ticks"])
        n_del_raw = st.get("n_del", st.get("deliveries"))
        if n_del_raw is None:
            raise ValueError(f"PLACED-FACTORY-INVALID: stage {sid!r} missing n_del / deliveries")
        n_del = exact_pos_int(n_del_raw, f"stage({sid}).n_del")
        k_out = exact_pos_int(st.get("outputs_per_delivery", 1), f"stage({sid}).outputs_per_delivery")

        q_span = qe - qs
        t_span = te - ts
        if mode in ("parallel", "sequential"):
            rcap = exact_pos_int(st.get("retry_cap", 1), f"stage({sid}).retry_cap")
            m_att = n_del * rcap
            psize = m_att
            tb = 1
            mux_q = 0
            drain_t = 0
            if mode == "parallel":
                req_q = m_att * uq
                req_t = ut
            else:
                req_q = uq
                req_t = m_att * ut
        else:
            psize = exact_pos_int(st["pool_size"], f"stage({sid}).pool_size")
            tb = exact_pos_int(st.get("t_batches", 1), f"stage({sid}).t_batches")
            mux_q = exact_nonneg_int(st.get("mux_qubits", 0), f"stage({sid}).mux_qubits")
            drain_t = exact_nonneg_int(st.get("drain_ticks", 0), f"stage({sid}).drain_ticks")
            rcap = 1
            m_att = psize * tb
            if m_att < n_del:
                raise_refusal(
                    "STAGE-FOOTPRINT-DEFICIT",
                    f"STAGE-FOOTPRINT-DEFICIT: pooled stage {sid!r} pool_size*t_batches={m_att} < n_del={n_del}",
                    explanation={"code": "STAGE-FOOTPRINT-DEFICIT", "entity": sid, "actual": m_att, "required": n_del},
                )
            req_q = psize * uq + mux_q
            req_t = tb * (ut + drain_t)

        if q_span < req_q or t_span < req_t:
            raise_refusal(
                "STAGE-FOOTPRINT-DEFICIT",
                f"STAGE-FOOTPRINT-DEFICIT: stage {sid!r} ({q_span}x{t_span}) < ({req_q}x{req_t}) for {mode}",
                explanation={
                    "code": "STAGE-FOOTPRINT-DEFICIT",
                    "entity": sid,
                    "actual_qubits": q_span,
                    "required_qubits": req_q,
                    "actual_ticks": t_span,
                    "required_ticks": req_t,
                },
            )

        st_norm: dict[str, Any] = {
            **st,
            "stage_id": sid,
            "q_start": qs,
            "q_end": qe,
            "t_start": ts,
            "t_end": te,
            "distance": d_st,
            "mode": mode,
            "unit_qubits": uq,
            "unit_ticks": ut,
            "n_del": n_del,
            "outputs_per_delivery": k_out,
            "retry_cap": rcap,
            "pool_size": psize,
            "t_batches": tb,
            "mux_qubits": mux_q,
            "drain_ticks": drain_t,
            "M_attempts": m_att,
            "box_kind": "stage",
        }

        if require_certified_oracles or st.get("factory_spec") is not None:
            fspec = st.get("factory_spec")
            if not isinstance(fspec, dict):
                raise ValueError(f"PLACED-STAGE-UNCERTIFIED: stage {sid!r} requires certified factory_spec")
            if physical_p is None or noise_model is None:
                raise ValueError("PLACED-STAGE-UNCERTIFIED: oracle verification requires physical_p and noise_model")

        stages_by_id[sid] = st_norm
        all_boxes.append({"box_kind": "stage", "name": f"stage:{sid}", "q_start": qs, "q_end": qe, "t_start": ts, "t_end": te})

    def _parse_aux_boxes(raw_list: list[Any], kind_lbl: str) -> list[dict[str, Any]]:
        out_list: list[dict[str, Any]] = []
        for idx, b in enumerate(raw_list):
            if not isinstance(b, dict):
                raise ValueError(f"PLACED-FACTORY-INVALID: {kind_lbl}[{idx}] must be dict")
            qs = exact_nonneg_int(b["q_start"], f"{kind_lbl}[{idx}].q_start")
            qe = exact_pos_int(b["q_end"], f"{kind_lbl}[{idx}].q_end")
            ts = exact_nonneg_int(b["t_start"], f"{kind_lbl}[{idx}].t_start")
            te = exact_pos_int(b["t_end"], f"{kind_lbl}[{idx}].t_end")
            if qs >= qe or ts >= te:
                raise_refusal("BOX-OUT-OF-BOUNDS", f"BOX-OUT-OF-BOUNDS: {kind_lbl}[{idx}] invalid bounds")
            src_e = str(b.get("src") or b.get("source") or "")
            dst_e = str(b.get("dst") or b.get("target") or "")
            if not src_e or not dst_e:
                raise ValueError(f"PLACED-FACTORY-INVALID: {kind_lbl}[{idx}] requires src and dst edge endpoints")
            norm_b = {
                "box_kind": kind_lbl,
                "name": str(b.get("name") or f"{kind_lbl}_{idx}"),
                "src": src_e,
                "dst": dst_e,
                "q_start": qs,
                "q_end": qe,
                "t_start": ts,
                "t_end": te,
            }
            out_list.append(norm_b)
            all_boxes.append(norm_b)
        return out_list

    idle_boxes = _parse_aux_boxes(raw_idles, "idle")
    expand_boxes = _parse_aux_boxes(raw_expands, "expand")

    # 1. Pairwise 2D spacetime disjointness across ALL sub-boxes (stages, idles, expands)
    for idx in range(len(all_boxes)):
        bi = all_boxes[idx]
        for jdx in range(idx):
            bj = all_boxes[jdx]
            if _boxes_overlap(bi, bj):
                raise_refusal(
                    "BOX-OVERLAP",
                    f"BOX-OVERLAP: placed factory {bi['name']!r} overlaps {bj['name']!r}",
                    explanation={"code": "BOX-OVERLAP", "box_a": bi["name"], "box_b": bj["name"]},
                )

    q_fac = max(int(b["q_end"]) for b in all_boxes)
    d_fac = max(int(b["t_end"]) for b in all_boxes)
    if netlist.get("Q_fac") is not None and int(netlist["Q_fac"]) < q_fac:
        raise_refusal("BOX-OUT-OF-BOUNDS", f"BOX-OUT-OF-BOUNDS: max q_end={q_fac} > declared Q_fac={netlist['Q_fac']}")
    if netlist.get("D_fac") is not None and int(netlist["D_fac"]) < d_fac:
        raise_refusal("BOX-OUT-OF-BOUNDS", f"BOX-OUT-OF-BOUNDS: max t_end={d_fac} > declared D_fac={netlist['D_fac']}")
    if netlist.get("Q_fac") is not None:
        q_fac = max(q_fac, int(netlist["Q_fac"]))
    if netlist.get("D_fac") is not None:
        d_fac = max(d_fac, int(netlist["D_fac"]))

    # 2. Validate DAG edges & topological ordering
    in_edges: dict[str, list[dict[str, Any]]] = {sid: [] for sid in stages_by_id}
    out_edges: dict[str, list[dict[str, Any]]] = {sid: [] for sid in stages_by_id}
    indeg: dict[str, int] = {sid: 0 for sid in stages_by_id}

    for idx, ed in enumerate(raw_edges):
        if not isinstance(ed, dict):
            raise ValueError(f"PLACED-FACTORY-INVALID: edges[{idx}] must be dict")
        u_id = str(ed.get("src") or ed.get("source") or "")
        v_id = str(ed.get("dst") or ed.get("target") or "")
        if u_id not in stages_by_id or v_id not in stages_by_id or u_id == v_id:
            raise ValueError(f"PLACED-FACTORY-INVALID: invalid edge ({u_id!r} -> {v_id!r})")
        k_in = exact_pos_int(ed.get("k_in", 1), f"edge({u_id}->{v_id}).k_in")
        patches_per = exact_pos_int(ed.get("patches_per_input", 1), f"edge({u_id}->{v_id}).patches_per_input")
        su = stages_by_id[u_id]
        sv = stages_by_id[v_id]
        du = su["distance"]
        dv = sv["distance"]
        if dv < du:
            raise_refusal(
                "STAGE-DISTANCE-DECREASE",
                f"STAGE-DISTANCE-DECREASE: {u_id} (d={du}) -> {v_id} (d={dv})",
                explanation={"code": "STAGE-DISTANCE-DECREASE", "edge": [u_id, v_id], "actual": dv, "required": du},
            )
        d_buf = exact_pos_int(ed.get("d_buf", du), f"edge({u_id}->{v_id}).d_buf")
        if d_buf < du:
            raise_refusal(
                "BUFFER-DISTANCE-DEFICIT",
                f"BUFFER-DISTANCE-DEFICIT: edge ({u_id}->{v_id}) d_buf={d_buf} < d_u={du}",
                explanation={"code": "BUFFER-DISTANCE-DEFICIT", "edge": [u_id, v_id], "actual": d_buf, "required": du},
            )
        delta_exp = 6 * du if dv > du else 0
        req_start_v = su["t_end"] + delta_exp
        if sv["t_start"] < req_start_v:
            raise_refusal(
                "CAUSAL-HANDOFF-VIOLATION",
                f"CAUSAL-HANDOFF-VIOLATION: stage {v_id} starts at {sv['t_start']} < {su['t_end']} + {delta_exp} = {req_start_v}",
                explanation={
                    "code": "CAUSAL-HANDOFF-VIOLATION",
                    "edge": [u_id, v_id],
                    "actual": sv["t_start"],
                    "required": req_start_v,
                    "deficit": req_start_v - sv["t_start"],
                },
            )

        retry_disjoint = bool(ed.get("retry_disjoint", True))
        if strict and not retry_disjoint:
            raise_refusal(
                "SHARED-BATCH-RETRY-FORBIDDEN",
                f"SHARED-BATCH-RETRY-FORBIDDEN: edge ({u_id}->{v_id}) forbids retry_disjoint=False in strict mode",
                explanation={
                    "code": "SHARED-BATCH-RETRY-FORBIDDEN",
                    "entity": f"{u_id}->{v_id}",
                },
            )
        eps_shared = exact_fraction(ed.get("eps_shared", 0), f"edge({u_id}->{v_id}).eps_shared")
        if not retry_disjoint and ed.get("eps_shared") is None:
            raise_refusal(
                "SHARED-BATCH-ERROR-UNCOSTED",
                f"SHARED-BATCH-ERROR-UNCOSTED: edge ({u_id}->{v_id}) retry_disjoint=False requires explicit eps_shared",
            )
        eps_grow = exact_fraction(ed.get("eps_grow", 0), f"edge({u_id}->{v_id}).eps_grow")
        eps_buf = exact_fraction(ed.get("eps_buf", 0), f"edge({u_id}->{v_id}).eps_buf")
        if eps_grow < 0 or eps_grow > 1 or eps_buf < 0 or eps_buf > 1 or eps_shared < 0 or eps_shared > 1:
            raise ValueError(f"INVALID-PROB: edge ({u_id}->{v_id}) errors must lie in [0, 1]")

        ed_norm = {
            "src": u_id,
            "dst": v_id,
            "k_in": k_in,
            "patches_per_input": patches_per,
            "d_buf": d_buf,
            "delta_exp": delta_exp,
            "retry_disjoint": retry_disjoint,
            "eps_shared": eps_shared,
            "eps_grow": eps_grow,
            "eps_buf": eps_buf,
        }
        in_edges[v_id].append(ed_norm)
        out_edges[u_id].append(ed_norm)
        indeg[v_id] += 1

    queue = [sid for sid, d_in in indeg.items() if d_in == 0]
    topo: list[str] = []
    while queue:
        cur = queue.pop(0)
        topo.append(cur)
        for ed in out_edges[cur]:
            nxt = ed["dst"]
            indeg[nxt] -= 1
            if indeg[nxt] == 0:
                queue.append(nxt)
    if len(topo) != len(stages_by_id):
        raise_refusal("PLACED-FACTORY-CYCLE", "PLACED-FACTORY-CYCLE: stage dependency graph contains a cycle")

    sinks = [sid for sid in topo if not out_edges[sid]]
    out_stage_id = str(netlist.get("output_stage") or (sinks[0] if len(sinks) == 1 else ""))
    if out_stage_id not in stages_by_id:
        raise ValueError(f"PLACED-FACTORY-INVALID: ambiguous or missing output_stage (sinks={sinks})")

    # 3. Cross-stage summed delivery conservation + per-edge patch-lifetime buffer & expansion checks
    eps_shared_total = Fraction(0, 1)
    edge_summaries: list[dict[str, Any]] = []

    for u_id in topo:
        su = stages_by_id[u_id]
        outs = out_edges[u_id]
        if not outs:
            continue
        k_out_u = su["outputs_per_delivery"]
        req_deliv_sum = 0
        for ed in outs:
            sv = stages_by_id[ed["dst"]]
            if ed["retry_disjoint"]:
                req_deliv_sum += sv["M_attempts"] * ceil_div(ed["k_in"], k_out_u)
            else:
                req_deliv_sum += ceil_div(ed["k_in"], k_out_u)
                eps_shared_total += ed["eps_shared"]
        if su["n_del"] < req_deliv_sum:
            raise_refusal(
                "DELIVERY-CONSERVATION-VIOLATION",
                f"DELIVERY-CONSERVATION-VIOLATION: stage {u_id!r} produces n_del={su['n_del']} < summed downstream requirement {req_deliv_sum}",
                explanation={
                    "code": "DELIVERY-CONSERVATION-VIOLATION",
                    "entity": u_id,
                    "actual": su["n_del"],
                    "required": req_deliv_sum,
                    "deficit": req_deliv_sum - su["n_del"],
                },
            )

    for u_id in topo:
        su = stages_by_id[u_id]
        for ed in out_edges[u_id]:
            v_id = ed["dst"]
            sv = stages_by_id[v_id]
            du = su["distance"]
            dv = sv["distance"]
            d_buf = ed["d_buf"]
            n_patches_e = sv["M_attempts"] * ed["k_in"] * ed["patches_per_input"]

            if su["mode"] == "sequential" or (su["mode"] == "pooled" and su["t_batches"] > 1):
                t_ready_min = su["t_start"] + su["unit_ticks"]
            else:
                t_ready_min = su["t_end"]
            t_use_min = sv["t_start"]
            if sv["mode"] == "parallel":
                t_use_max = sv["t_start"]
            elif sv["mode"] == "sequential":
                t_use_max = max(sv["t_start"] + (sv["retry_cap"] - 1) * sv["unit_ticks"], sv["t_end"] - sv["unit_ticks"])
            else:
                t_use_max = sv["t_start"] + (sv["t_batches"] - 1) * (sv["unit_ticks"] + sv["drain_ticks"])

            edge_idles = [b for b in idle_boxes if b["src"] == u_id and b["dst"] == v_id]
            edge_exps = [b for b in expand_boxes if b["src"] == u_id and b["dst"] == v_id]

            pre_ticks = 0
            post_ticks = 0
            if dv == du:
                req_q_idle = n_patches_e * (2 * d_buf * d_buf)
                _check_min_width_coverage(
                    edge_idles,
                    t_ready_min,
                    t_use_max,
                    req_q_idle,
                    "MISSING-LIVE-IDLE",
                    f"edge({u_id}->{v_id}) idle",
                )
                pre_ticks = max(0, t_use_max - t_ready_min)
            else:
                exp_in_window = [
                    b for b in edge_exps
                    if b["t_end"] > t_ready_min and b["t_start"] < t_use_min
                ]
                if not exp_in_window:
                    raise_refusal(
                        "EXPAND-FOOTPRINT-DEFICIT",
                        f"EXPAND-FOOTPRINT-DEFICIT: edge ({u_id}->{v_id}) d_u={du} -> d_v={dv} lacks expand boxes in [{t_ready_min}, {t_use_min})",
                        explanation={
                            "code": "EXPAND-FOOTPRINT-DEFICIT",
                            "edge": [u_id, v_id],
                            "required_duration": 6 * du,
                            "required_qubits": n_patches_e * (2 * dv * dv),
                        },
                    )
                exp_t0 = min(max(t_ready_min, int(b["t_start"])) for b in exp_in_window)
                exp_t1 = max(min(t_use_min, int(b["t_end"])) for b in exp_in_window)
                exp_dur = exp_t1 - exp_t0
                if exp_dur < 6 * du:
                    raise_refusal(
                        "EXPAND-FOOTPRINT-DEFICIT",
                        f"EXPAND-FOOTPRINT-DEFICIT: edge ({u_id}->{v_id}) expansion duration {exp_dur} < 6*{du}={6*du}",
                        explanation={
                            "code": "EXPAND-FOOTPRINT-DEFICIT",
                            "edge": [u_id, v_id],
                            "actual": exp_dur,
                            "required": 6 * du,
                            "deficit": 6 * du - exp_dur,
                        },
                    )
                req_q_exp = n_patches_e * (2 * dv * dv)
                _check_min_width_coverage(
                    exp_in_window,
                    exp_t0,
                    exp_t1,
                    req_q_exp,
                    "EXPAND-FOOTPRINT-DEFICIT",
                    f"edge({u_id}->{v_id}) expand",
                )
                pre_q = n_patches_e * (2 * d_buf * d_buf)
                _check_min_width_coverage(
                    edge_idles,
                    t_ready_min,
                    exp_t0,
                    pre_q,
                    "MISSING-LIVE-IDLE",
                    f"edge({u_id}->{v_id}) pre_expand_idle",
                )
                _check_min_width_coverage(
                    edge_idles,
                    exp_t1,
                    t_use_max,
                    req_q_exp,
                    "MISSING-LIVE-IDLE",
                    f"edge({u_id}->{v_id}) post_expand_idle",
                )
                pre_ticks = max(0, exp_t0 - t_ready_min)
                post_ticks = max(0, t_use_max - exp_t1)

            if require_certified_oracles and physical_p is not None and noise_model is not None:
                from ftqc_borrowed_id.surface_compile import _cached_patch_expansion_ler
                from ftqc_compose.surface_magic_factory import (
                    _cached_surface_memory_ler,
                    _canonical_peierls_tuple,
                    _canonical_rates_tuple,
                )

                dec_noise = "local-stochastic" if noise_model in ("LS", "local-stochastic") else "depolarizing"
                nr_strs = {k: rat_str(v) for k, v in noise_rates.items()} if noise_rates else None
                nr_k = _canonical_rates_tuple(nr_strs)
                po_k = _canonical_peierls_tuple(netlist.get("peierls_options"))
                p_str = rat_str(physical_p)
                if dv > du:
                    req_grow = min(
                        Fraction(1, 1),
                        ed["patches_per_input"] * _cached_patch_expansion_ler(du, dv, p_str, dec_noise, nr_k, po_k),
                    )
                    if ed["eps_grow"] < req_grow:
                        raise ValueError(
                            f"STAGE-ERROR-UNDERSTATED: edge ({u_id}->{v_id}) eps_grow={ed['eps_grow']} < oracle {req_grow}"
                        )
                req_buf_w = Fraction(0, 1)
                if pre_ticks > 0:
                    req_buf_w += ceil_div(pre_ticks, 6 * d_buf) * _cached_surface_memory_ler(d_buf, d_buf, p_str, dec_noise, nr_k, po_k)
                if post_ticks > 0:
                    req_buf_w += ceil_div(post_ticks, 6 * dv) * _cached_surface_memory_ler(dv, dv, p_str, dec_noise, nr_k, po_k)
                req_buf = min(Fraction(1, 1), ed["patches_per_input"] * req_buf_w)
                if ed["eps_buf"] < req_buf:
                    raise ValueError(
                        f"STAGE-ERROR-UNDERSTATED: edge ({u_id}->{v_id}) eps_buf={ed['eps_buf']} < oracle {req_buf}"
                    )

            edge_summaries.append({
                "src": u_id,
                "dst": v_id,
                "k_in": ed["k_in"],
                "patches": n_patches_e,
                "t_ready_min": t_ready_min,
                "t_use_max": t_use_max,
                "eps_grow_exact": rat_str(ed["eps_grow"]),
                "eps_buf_exact": rat_str(ed["eps_buf"]),
            })

    # 3b. Derive certified stage oracles ONLY after all fast structural/geometry/edge/delivery checks pass
    eff_rates = noise_rates if noise_rates is not None else (
        {k: physical_p for k in NOISE_RATE_KEYS} if physical_p is not None else {}
    )
    for sid in topo:
        st_norm = stages_by_id[sid]
        if require_certified_oracles or st_norm.get("factory_spec") is not None:
            fspec = st_norm["factory_spec"]
            cert = _derive_certified_stage_oracle(
                fspec,
                p=physical_p,
                noise_model=noise_model,
                noise_rates=eff_rates,
                connectivity=connectivity,
                exhibition=exhibition,
            )
            if st_norm["distance"] < cert["distance"]:
                raise ValueError(f"STAGE-DISTANCE-MISMATCH: stage {sid!r} distance {st_norm['distance']} < oracle {cert['distance']}")
            if st_norm["unit_qubits"] < cert["unit_qubits"] or st_norm["unit_ticks"] < cert["unit_ticks"]:
                raise_refusal(
                    "STAGE-FOOTPRINT-DEFICIT",
                    f"STAGE-FOOTPRINT-DEFICIT: stage {sid!r} unit ({st_norm['unit_qubits']}x{st_norm['unit_ticks']}) < certified ({cert['unit_qubits']}x{cert['unit_ticks']})",
                )
            if st_norm["outputs_per_delivery"] != cert["outputs_per_delivery"]:
                raise ValueError(f"FACTORY-FOOTPRINT-MISMATCH: stage {sid!r} outputs_per_delivery {st_norm['outputs_per_delivery']} != {cert['outputs_per_delivery']}")
            if st_norm.get("eps_cliff") is None:
                st_norm["eps_cliff"] = rat_str(cert["eps_cliff"])
            elif exact_fraction(st_norm["eps_cliff"], f"stage({sid}).eps_cliff") < cert["eps_cliff"]:
                raise ValueError(f"STAGE-ERROR-UNDERSTATED: stage {sid!r} eps_cliff < oracle")
            stage_certs[sid] = cert
        elif st_norm.get("eps_cliff") is None:
            st_norm["eps_cliff"] = "0"

    # 4. Topological Bayes / unconditional error propagation + fault-aware retry exhaustion
    one = Fraction(1, 1)
    stage_eps_cond: dict[str, Fraction] = {}
    stage_p_acc_eff: dict[str, Fraction] = {}
    stage_summaries: dict[str, dict[str, Any]] = {}
    nested_receipt_contracts: list[dict[str, Any]] = []
    retry_total = Fraction(0, 1)

    for sid in topo:
        st = stages_by_id[sid]
        inc = in_edges[sid]
        eps_pre = min(
            one,
            sum(
                (ed["k_in"] * (stage_eps_cond[ed["src"]] + ed["eps_grow"] + ed["eps_buf"]) for ed in inc),
                Fraction(0, 1),
            ),
        )
        cert = stage_certs.get(sid)
        if cert is not None:
            sum_kin = sum(ed["k_in"] for ed in inc)
            n_in_req = cert.get("n_inputs")
            is_full_downstream = (
                bool(inc)
                and bool(cert.get("clean_input_exact"))
                and (n_in_req is not None)
                and (sum_kin >= int(n_in_req))
            )
            if st.get("eps_cond") is None and st.get("eps_dist") is None:
                if is_full_downstream:
                    st["eps_dist"] = "0"
                    st.setdefault("p_acc", rat_str(cert.get("p_acc_dist", Fraction(1, 1))))
                else:
                    st["eps_dist"] = rat_str(cert["eps_dist"])
                    st.setdefault("p_acc", rat_str(cert["p_acc"]))
            if not is_full_downstream:
                if st.get("eps_cond") is not None and exact_fraction(st["eps_cond"], f"stage({sid}).eps_cond") < cert["eps_cond"]:
                    raise ValueError(f"STAGE-ERROR-UNDERSTATED: stage {sid!r} eps_cond < oracle")
                if st.get("eps_dist") is not None and exact_fraction(st["eps_dist"], f"stage({sid}).eps_dist") < cert["eps_dist"]:
                    raise ValueError(f"STAGE-ERROR-UNDERSTATED: stage {sid!r} eps_dist < oracle")
                if st.get("p_acc") is not None and exact_fraction(st["p_acc"], f"stage({sid}).p_acc") > cert["p_acc"]:
                    raise ValueError(f"STAGE-ACCEPTANCE-OVERSTATED: stage {sid!r} p_acc > oracle")
                if st.get("p_acc_eff") is not None and exact_fraction(st["p_acc_eff"], f"stage({sid}).p_acc_eff") > cert["p_acc"]:
                    raise ValueError(f"STAGE-ACCEPTANCE-OVERSTATED: stage {sid!r} p_acc_eff > oracle")
            else:
                if st.get("p_acc") is not None and exact_fraction(st["p_acc"], f"stage({sid}).p_acc") > cert.get("p_acc_dist", Fraction(1, 1)):
                    raise ValueError(f"STAGE-ACCEPTANCE-OVERSTATED: stage {sid!r} p_acc > oracle p_acc_dist")

        err_mode = str(st.get("error_mode", "conditional")).lower()
        if cert is not None and err_mode == "unconditional":
            p_stage = exact_fraction(
                st.get("p_acc", cert.get("p_acc_dist", cert["p_acc"]) if is_full_downstream else cert["p_acc"]),
                f"stage({sid}).p_acc",
            )
            req_uncond = Fraction(0, 1) if is_full_downstream else (cert["eps_dist"] * p_stage)
            if st.get("eps_uncond") is None:
                raise ValueError(f"PLACED-STAGE-SPEC-INVALID: stage {sid!r} error_mode='unconditional' requires eps_uncond")
            if exact_fraction(st["eps_uncond"], f"stage({sid}).eps_uncond") < req_uncond:
                raise ValueError(
                    f"STAGE-ERROR-UNDERSTATED: stage {sid!r} eps_uncond < oracle eps_dist * p_acc"
                )
            if require_certified_oracles or strict:
                raise ValueError(
                    f"PLACED-STAGE-SPEC-INVALID: stage {sid!r} cannot use error_mode='unconditional' with certified oracle"
                )
        if st.get("eps_cond") is not None:
            if inc:
                raise ValueError(
                    f"PLACED-STAGE-SPEC-INVALID: downstream stage {sid!r} cannot bypass Bayes composition via direct eps_cond"
                )
            eps_c = exact_fraction(st["eps_cond"], f"stage({sid}).eps_cond")
            p_eff_raw = st.get("p_acc_eff", st.get("accept_prob_eff", st.get("p_acc")))
            if p_eff_raw is None:
                raise ValueError(f"PLACED-STAGE-SPEC-INVALID: stage {sid!r} with eps_cond requires p_acc_eff")
            p_acc_eff = exact_fraction(p_eff_raw, f"stage({sid}).p_acc_eff")
            if eps_c < 0 or eps_c > 1 or p_acc_eff <= 0 or p_acc_eff > 1:
                raise ValueError(f"PLACED-STAGE-SPEC-INVALID: stage {sid!r} invalid eps_cond / p_acc_eff")
        elif err_mode == "conditional":
            eps_dist = exact_fraction(st["eps_dist"], f"stage({sid}).eps_dist")
            eps_cliff = exact_fraction(st.get("eps_cliff", 0), f"stage({sid}).eps_cliff")
            p_acc = exact_fraction(st["p_acc"], f"stage({sid}).p_acc")
            if p_acc <= 0 or p_acc > 1 or eps_dist < 0 or eps_dist > 1 or eps_cliff < 0 or eps_cliff > 1:
                raise ValueError(f"PLACED-STAGE-SPEC-INVALID: stage {sid!r} conditional probabilities out of range")
            if str(noise_model or "").strip() in ("LS", "local-stochastic"):
                # P-FTQL-4' general-LS additive union bound e = min(1, eps_pre + eps_cliff)
                e_tot = min(one, eps_pre + eps_cliff)
                one_minus_e = one - e_tot
                p_acc_eff = one_minus_e * p_acc
                if p_acc_eff <= 0:
                    raise_refusal("PLACED-ACCEPTANCE-COLLAPSED", f"PLACED-ACCEPTANCE-COLLAPSED: stage {sid!r} p_acc_eff <= 0 under LS")
                num = e_tot + one_minus_e * p_acc * eps_dist
                den = e_tot + one_minus_e * p_acc
                eps_c = one if den <= 0 else min(one, _frac_div(num, den))
            else:
                p_acc_eff = (one - eps_pre) * (one - eps_cliff) * p_acc
                if p_acc_eff <= 0:
                    raise_refusal("PLACED-ACCEPTANCE-COLLAPSED", f"PLACED-ACCEPTANCE-COLLAPSED: stage {sid!r} p_acc_eff <= 0")
                num = eps_pre + (one - eps_pre) * ((one - eps_cliff) * p_acc * eps_dist + eps_cliff)
                den = eps_pre + (one - eps_pre) * ((one - eps_cliff) * p_acc + eps_cliff)
                eps_c = one if den <= 0 else min(one, _frac_div(num, den))
        elif err_mode == "unconditional":
            eps_uncond = exact_fraction(st["eps_uncond"], f"stage({sid}).eps_uncond")
            eps_cliff = exact_fraction(st.get("eps_cliff", 0), f"stage({sid}).eps_cliff")
            p_acc = exact_fraction(st["p_acc"], f"stage({sid}).p_acc")
            if p_acc <= 0 or p_acc > 1 or eps_uncond < 0 or eps_uncond > 1 or eps_cliff < 0 or eps_cliff > 1:
                raise ValueError(f"PLACED-STAGE-SPEC-INVALID: stage {sid!r} unconditional probabilities out of range")
            if str(noise_model or "").strip() in ("LS", "local-stochastic"):
                e_tot = min(one, eps_pre + eps_cliff)
                one_minus_e = one - e_tot
                p_acc_eff = max(Fraction(0, 1), one_minus_e * max(Fraction(0, 1), p_acc - eps_uncond))
                if p_acc_eff <= 0:
                    raise_refusal("PLACED-ACCEPTANCE-COLLAPSED", f"PLACED-ACCEPTANCE-COLLAPSED: stage {sid!r} p_acc_eff <= 0 under LS")
                num = min(one, e_tot + one_minus_e * eps_uncond)
                eps_c = min(one, _frac_div(num, p_acc_eff))
            else:
                inner_acc = max(Fraction(0, 1), (one - eps_cliff) * p_acc - eps_uncond)
                p_acc_eff = (one - eps_pre) * inner_acc
                if p_acc_eff <= 0:
                    raise_refusal("PLACED-ACCEPTANCE-COLLAPSED", f"PLACED-ACCEPTANCE-COLLAPSED: stage {sid!r} p_acc_eff <= 0")
                num = eps_pre + (one - eps_pre) * (eps_uncond + eps_cliff)
                eps_c = min(one, _frac_div(num, p_acc_eff))
        else:
            raise ValueError(f"PLACED-FACTORY-INVALID: stage {sid!r} error_mode={err_mode!r}")

        if st["mode"] == "pooled":
            exh_s = exact_binomial_tail_lt(st["M_attempts"], st["n_del"], p_acc_eff)
        else:
            exh_s = st["n_del"] * ((one - p_acc_eff) ** st["retry_cap"])

        stage_eps_cond[sid] = eps_c
        stage_p_acc_eff[sid] = p_acc_eff
        retry_total += exh_s
        st_sum: dict[str, Any] = {
            "stage_id": sid,
            "mode": st["mode"],
            "distance": st["distance"],
            "n_del": st["n_del"],
            "outputs_per_delivery": st["outputs_per_delivery"],
            "M_attempts": st["M_attempts"],
            "eps_pre_exact": rat_str(eps_pre),
            "eps_cond_exact": rat_str(eps_c),
            "p_acc_eff_exact": rat_str(p_acc_eff),
            "retry_exhaustion_exact": rat_str(exh_s),
        }
        if cert is not None:
            st_sum["magic_kind"] = cert.get("magic_kind", "")
            rc_meta = cert.get("receipt_contract")
            if isinstance(rc_meta, dict):
                st_sum["model_scope"] = rc_meta["model_scope"]
                nested_receipt_contracts.append({
                    "entity": f"placed_stage:{sid}:{rc_meta['schema']}",
                    "role": rc_meta["role"],
                    "schema": rc_meta["schema"],
                    "sha256": rc_meta["sha256"],
                    "model_scope": rc_meta["model_scope"],
                })
        stage_summaries[sid] = st_sum

    retry_total = min(one, retry_total + eps_shared_total)
    out_st = stages_by_id[out_stage_id]
    eps_out = stage_eps_cond[out_stage_id]
    out_cert = stage_certs.get(out_stage_id)

    return {
        "mode": "placed-factory-netlist",
        "Q_fac": q_fac,
        "D_fac": d_fac,
        "output_stage": out_stage_id,
        "magic_kind": str(out_cert.get("magic_kind", "")) if out_cert else "",
        "receipt_contracts": nested_receipt_contracts,
        "deliveries": out_st["n_del"],
        "outputs_per_delivery": out_st["outputs_per_delivery"],
        "output_error_exact": rat_str(eps_out),
        "retry_exhaustion_exact": rat_str(retry_total),
        "eps_shared_exact": rat_str(eps_shared_total),
        "per_stage": stage_summaries,
        "per_edge": edge_summaries,
    }
