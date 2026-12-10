"""Normalized inspection view-model for all BootLoops FTQC receipt schemas.

Zero IEEE-754 float literals or float() conversions; uses exact `Fraction` and
high-precision `Decimal` arithmetic exclusively.
"""

from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, localcontext
from fractions import Fraction
from typing import Any

from .compat import detect_schema, extract_claim


def _frac_from(val: Any) -> Fraction | None:
    if val is None or isinstance(val, bool):
        return None
    try:
        return Fraction(str(val))
    except (ValueError, ZeroDivisionError):
        return None


def _sci_up(val: Fraction | None, sig: int = 4) -> str:
    if val is None:
        return "n/a"
    if val <= 0:
        return "0"
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.rounding = ROUND_CEILING
        d = Decimal(val.numerator) / Decimal(val.denominator)
        adj = d.adjusted()
        q = Decimal(1).scaleb(adj - sig + 1)
        rounded = d.quantize(q, rounding=ROUND_CEILING)
        if -3 <= adj <= 4:
            return format(rounded.normalize(ctx), "f")
        return f"{rounded / Decimal(1).scaleb(adj):.3f}e{adj:+d}".replace("+", "")


def _dec_log10(val: Fraction | None) -> Decimal | None:
    if val is None or val <= 0:
        return None
    with localcontext() as ctx:
        ctx.prec = 40
        d = Decimal(val.numerator) / Decimal(val.denominator)
        return d.log10()


def _pct_str(num: int, den: int) -> str:
    if den <= 0:
        return "0.0%"
    with localcontext() as ctx:
        ctx.prec = 20
        pct = (Decimal(num) * Decimal(100)) / Decimal(den)
        return f"{pct.quantize(Decimal('0.1'))}%"


def _extract_layout(res: dict[str, Any], spec: dict[str, Any] | None) -> dict[str, Any]:
    q_peak = int(res.get("Q_peak") or 1)
    d_ticks = int(res.get("D_ticks") or 1)
    ss = res.get("schedule_summary", {}) if isinstance(res.get("schedule_summary"), dict) else {}

    raw_boxes: list[dict[str, Any]] = []
    consumes: list[dict[str, Any]] = []
    mode = str(ss.get("mode", "unknown"))
    aggregated = False
    total_boxes = int(ss.get("box_count", 0) or 0)

    if isinstance(spec, dict) and isinstance(spec.get("schedule"), dict):
        sched = spec["schedule"]
        mode = str(sched.get("mode", mode))
        if mode == "macro-boxes" and isinstance(sched.get("boxes"), list):
            total_boxes = len(sched["boxes"])
            for idx, b in enumerate(sched["boxes"]):
                raw_boxes.append({
                    "name": str(b.get("name", f"box_{idx}")),
                    "kind": str(b.get("kind", "active")),
                    "q_start": int(b.get("q_start", 0)),
                    "q_end": int(b.get("q_end", q_peak)),
                    "t_start": int(b.get("t_start", 0)),
                    "t_end": int(b.get("t_end", d_ticks)),
                    "retry_cap": b.get("produces", {}).get("retry_cap") if isinstance(b.get("produces"), dict) else None,
                    "accept_prob": b.get("produces", {}).get("accept_prob_lower") if isinstance(b.get("produces"), dict) else None,
                    "resource": b.get("produces", {}).get("kind") if isinstance(b.get("produces"), dict) else None,
                })
                for c in b.get("consumes", []):
                    consumes.append({
                        "t_use": int(b.get("t_start", 0)),
                        "q_mid": (int(b.get("q_start", 0)) + int(b.get("q_end", q_peak))) // 2,
                        "kind": str(c.get("kind", "")),
                        "count": int(c.get("count", 1)),
                    })

    if not raw_boxes and isinstance(ss.get("schedule_layout"), dict):
        sl = ss["schedule_layout"]
        mode = str(sl.get("mode", mode))
        aggregated = bool(sl.get("aggregated", False))
        total_boxes = int(sl.get("total_boxes", len(sl.get("boxes", []))))
        for b in sl.get("boxes", []):
            raw_boxes.append({
                "name": str(b.get("name", "box")),
                "kind": str(b.get("kind", "active")),
                "q_start": int(b.get("q_start", 0)),
                "q_end": int(b.get("q_end", q_peak)),
                "t_start": int(b.get("t_start", 0)),
                "t_end": int(b.get("t_end", d_ticks)),
                "count": b.get("count"),
            })
        for c in sl.get("consumed", []):
            consumes.append({
                "t_use": int(c.get("t_use", 0)),
                "q_mid": q_peak // 2,
                "kind": str(c.get("kind", "")),
                "count": int(c.get("count", 1)),
            })

    if not raw_boxes:
        # Synthesize clean structural bands from schedule_summary (legacy v1 without spec)
        facs = ss.get("factories", []) if isinstance(ss.get("factories"), list) else []
        fac_q = int(ss.get("peak_factory_qubits") or 0)
        if not fac_q:
            rb = res.get("ft_bound_summary", {}).get("resource_breakdown", {})
            if isinstance(rb, dict):
                fac_q = int(rb.get("factory_qubits") or 0)
        fac_q = min(q_peak, fac_q)
        data_q = max(0, q_peak - fac_q)
        if fac_q > 0:
            raw_boxes.append({
                "name": f"factories ({len(facs)} box(es))",
                "kind": "factory",
                "q_start": data_q,
                "q_end": q_peak,
                "t_start": 0,
                "t_end": d_ticks,
            })
        if data_q > 0 or not raw_boxes:
            raw_boxes.append({
                "name": f"{mode} active/data region",
                "kind": "active",
                "q_start": 0,
                "q_end": data_q if data_q > 0 else q_peak,
                "t_start": 0,
                "t_end": d_ticks,
            })
        aggregated = True

    if len(raw_boxes) > 120:
        # Phase-band aggregation for readable rendering
        step = max(1, (len(raw_boxes) + 119) // 120)
        agg: list[dict[str, Any]] = []
        for i in range(0, len(raw_boxes), step):
            chunk = raw_boxes[i : i + step]
            agg.append({
                "name": f"{chunk[0]['kind']} band ({len(chunk)} boxes)",
                "kind": chunk[0]["kind"],
                "q_start": min(c["q_start"] for c in chunk),
                "q_end": max(c["q_end"] for c in chunk),
                "t_start": min(c["t_start"] for c in chunk),
                "t_end": max(c["t_end"] for c in chunk),
                "count": len(chunk),
            })
        raw_boxes = agg
        aggregated = True

    return {
        "mode": mode,
        "Q_peak": q_peak,
        "D_ticks": d_ticks,
        "total_boxes": total_boxes or len(raw_boxes),
        "aggregated": aggregated,
        "boxes": raw_boxes,
        "consumes": consumes[:40],
    }


def _build_trust_dag(res: dict[str, Any], schema: str) -> dict[str, Any]:
    ft_sum = res.get("ft_bound_summary", {}) if isinstance(res.get("ft_bound_summary"), dict) else {}
    eng = str(ft_sum.get("engine", ""))
    ext = res.get("external_bound_receipts")
    has_ext_cache = isinstance(ext, dict) and bool(ext.get("receipts"))
    closed_box = bool(res.get("closed_box", True))
    has_uncosted = bool(res.get("uncosted") or res.get("assumed_contracts"))
    logical_checks = res.get("logical_checks", [])

    nodes: list[dict[str, str]] = []
    edges: list[tuple[str, str]] = []

    nodes.append({"id": "codes", "label": "ftqc_codes", "sub": "CSS / automorphisms", "trust": "replayed-live"})
    if eng in ("cone-tail", "composed-cone-stages", "direct-clifford-audit", "exrec-renorm"):
        nodes.append({"id": "gadgets", "label": "ftqc_gadgets", "sub": "fault cones / exRec", "trust": "replayed-live"})
        edges.append(("codes", "gadgets"))
        edges.append(("gadgets", "compose"))
    if eng in ("windowed-matching-peierls", "windowed-cluster-cert"):
        dec_trust = "sha256-bound" if has_ext_cache else "replayed-live"
        dec_sub = "cached Peierls (SHA-256)" if has_ext_cache else "Peierls / cluster_cert"
        nodes.append({"id": "decoders", "label": "ftqc_decoders", "sub": dec_sub, "trust": dec_trust})
        edges.append(("codes", "decoders"))
        edges.append(("decoders", "compose"))
    if eng == "windowed-percolation-cert":
        nodes.append({"id": "non_css", "label": "ftqc_non_css", "sub": "symplectic / percolation KP", "trust": "replayed-live"})
        edges.append(("codes", "non_css"))
        edges.append(("non_css", "compose"))
    if eng == "composed-zones":
        nodes.append({"id": "ftqc_lang", "label": "ftqc_lang", "sub": "multi-zone & bridges", "trust": "replayed-live"})
        edges.append(("codes", "ftqc_lang"))
        edges.append(("ftqc_lang", "compose"))
    if eng in ("windowed-matching-peierls", "windowed-cluster-cert", "windowed-percolation-cert", "exrec-renorm", "composed-zones") or res.get("schedule_summary", {}).get("factories"):
        fac_trust = "premise-assumed" if has_uncosted else "replayed-live"
        nodes.append({"id": "magic", "label": "Magic / Ancillas", "sub": "closed-box factory" if closed_box else "conditional", "trust": fac_trust})
        edges.append(("magic", "compose"))
    if logical_checks:
        nodes.append({"id": "uncompute", "label": "ftqc_uncompute", "sub": f"{len(logical_checks)} logical check(s)", "trust": "replayed-live"})
        edges.append(("uncompute", "compose"))
    nodes.append({
        "id": "compose",
        "label": "ftqc_compose",
        "sub": f"{eng or schema}",
        "trust": "replayed-live" if (closed_box and not has_ext_cache and not has_uncosted) else "sha256-bound",
    })
    return {"nodes": nodes, "edges": edges}


def extract_view_model(
    receipt: dict[str, Any],
    *,
    spec: dict[str, Any] | None = None,
    verify_report: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Convert any FTQC receipt into a uniform, exact-arithmetic view-model."""
    schema = detect_schema(receipt)
    bl = receipt.get("bootloops") if isinstance(receipt.get("bootloops"), dict) else None

    # Handle bare or wrapped algorithm-cert
    res: dict[str, Any] | None = None
    if schema in ("ftqc_algo_cert-1", "ftqc_algo_cert-2", "ftqc_algo_cert-3", "ftqc_algo_cert-4"):
        res = receipt
    elif schema in ("ftqc_compose-1", "ftqc_compose-2"):
        inner = receipt.get("result", {})
        if isinstance(inner, dict) and str(inner.get("cert_schema", "")).startswith("ftqc_algo_cert-"):
            res = inner

    if res is not None:
        claim = extract_claim(receipt, verify_claim_sha=False)
        ft_sum = res.get("ft_bound_summary", {}) if isinstance(res.get("ft_bound_summary"), dict) else {}
        ss = res.get("schedule_summary", {}) if isinstance(res.get("schedule_summary"), dict) else {}
        rb = ft_sum.get("resource_breakdown", {}) if isinstance(ft_sum.get("resource_breakdown"), dict) else {}

        q_peak = int(res.get("Q_peak") or 0)
        d_ticks = int(res.get("D_ticks") or 0)
        v_qxd = int(res.get("V_QxD") or (q_peak * d_ticks))
        v_active = int(res.get("V_active") or v_qxd)

        fac_q = int(rb.get("factory_qubits") or ss.get("peak_factory_qubits") or 0)
        bridge_q = int(rb.get("surgery_bridge_qubits") or 0)
        data_q = int(rb.get("data_qubits") or max(0, q_peak - fac_q - bridge_q))

        eps_alg_f = _frac_from(res.get("eps_alg"))
        eps_ft_f = _frac_from(res.get("eps_ft_upper"))
        eps_tot_f = _frac_from(res.get("eps_total_upper"))
        target_f = _frac_from(res.get("target_eps"))

        budget_rows: list[dict[str, Any]] = []
        for label, key, role in (
            ("eps_alg (intrinsic)", "eps_alg", "alg"),
            ("eps_ft (fault-tolerance total)", "eps_ft_upper", "ft"),
            ("eps_total = eps_alg + eps_ft", "eps_total_upper", "total"),
            ("target_eps (budget)", "target_eps", "target"),
        ):
            fval = _frac_from(res.get(key))
            budget_rows.append({
                "label": label,
                "exact": str(res.get(key, "0")),
                "sci": _sci_up(fval),
                "log10": str(_dec_log10(fval)) if _dec_log10(fval) is not None else None,
                "role": role,
            })

        # Sub-components of eps_ft from ft_bound_summary
        sub_budget: list[dict[str, Any]] = []
        for sub_key, sub_lbl in (
            ("cone_total_upper", "fault cones"),
            ("clifford_error_upper", "Clifford windows"),
            ("distill_error_upper", "magic distillation"),
            ("cluster_error_upper", "qLDPC clusters"),
            ("magic_error_upper", "magic factories"),
            ("renorm_tv_upper", "renormalization TV"),
            ("retry_exhaustion_upper", "retry exhaustion"),
            ("extra_factory_junk_upper", "factory junk"),
            ("prep_filter_junk_upper", "prep filter junk"),
        ):
            if sub_key in ft_sum and _frac_from(ft_sum[sub_key]) is not None:
                fv = _frac_from(ft_sum[sub_key])
                sub_budget.append({
                    "label": sub_lbl,
                    "exact": str(ft_sum[sub_key]),
                    "sci": _sci_up(fv),
                    "log10": str(_dec_log10(fv)) if _dec_log10(fv) is not None else None,
                })

        margin_dec: str | None = None
        if eps_tot_f is not None and target_f is not None and eps_tot_f > 0 and target_f > 0:
            with localcontext() as ctx:
                ctx.prec = 20
                ratio = (Decimal(target_f.numerator) * Decimal(eps_tot_f.denominator)) / (
                    Decimal(target_f.denominator) * Decimal(eps_tot_f.numerator)
                )
                margin_dec = f"{ratio.log10().quantize(Decimal('0.01'))}"
        elif eps_tot_f == 0:
            margin_dec = "+inf"

        closed_box = bool(res.get("closed_box", True))
        uncosted = list(res.get("uncosted", []))
        assumed = list(res.get("assumed_contracts", []))
        eff_ord = int(ft_sum.get("effective_fault_order") or 0)
        ext_cache = res.get("external_bound_receipts")

        invariants = [
            {
                "id": "closed_box",
                "label": "Closed-Box Supply",
                "passed": bool(closed_box and not uncosted and not assumed),
                "detail": "closed_box=True, uncosted=[], assumed=[]" if (closed_box and not uncosted and not assumed) else f"uncosted={len(uncosted)}, assumed={len(assumed)}",
            },
            {
                "id": "live_idles",
                "label": "Live-Wire Idles",
                "passed": ss.get("mode") in ("macro-boxes", "explicit-ticks", "native-study"),
                "detail": f"mode={ss.get('mode', '?')}, V_active/V={_pct_str(v_active, v_qxd)}",
            },
            {
                "id": "unconditional",
                "label": "Unconditional Error & Retries",
                "passed": res.get("status") in ("certified", "conditional-certified") and bool(res.get("target_met", False)),
                "detail": f"status={res.get('status')}, target_met={res.get('target_met')}",
            },
            {
                "id": "interface",
                "label": "Interface & Calls",
                "passed": res.get("interface") in ("Type-I", "Track-II-S", "Track-II-C"),
                "detail": f"{res.get('interface')} (calls={res.get('calls')})",
            },
            {
                "id": "verified_radii",
                "label": "Verified Fault Order",
                "passed": eff_ord >= 2,
                "detail": f"engine={ft_sum.get('engine', '?')} order={eff_ord}",
            },
            {
                "id": "provenance",
                "label": "Input-Bound & Zero-Float",
                "passed": bool(receipt.get("input_sha256") or schema.startswith("ftqc_algo_cert")),
                "detail": f"sha={str(receipt.get('input_sha256', ''))[:10] or 'direct'} bl={bl.get('git_commit', '')[:8] if bl and bl.get('git_commit') else 'unpinned'}",
            },
        ]

        return {
            "view_kind": "algorithm-cert",
            "schema": schema,
            "cert_schema": res.get("cert_schema"),
            "title": str(res.get("algorithm", "Algorithm Certificate")),
            "status": str(res.get("status", "unknown")),
            "competition_eligible": bool(res.get("competition_eligible", False)),
            "interface": str(res.get("interface", "?")),
            "calls": int(res.get("calls", 1)),
            "noise_model": str(res.get("noise_model", "?")),
            "p": str(res.get("p", "?")),
            "hardware": str(res.get("hardware", "?")),
            "connectivity": str(res.get("connectivity", "?")),
            "Q_peak": q_peak,
            "D_ticks": d_ticks,
            "D_per_call": res.get("D_per_call"),
            "V_QxD": v_qxd,
            "V_QxD_per_call": res.get("V_QxD_per_call"),
            "V_active": v_active,
            "utilization_pct": _pct_str(v_active, v_qxd),
            "resource_breakdown": {
                "data_qubits": data_q,
                "surgery_bridge_qubits": bridge_q,
                "factory_qubits": fac_q,
                "data_pct": _pct_str(data_q, q_peak),
                "bridge_pct": _pct_str(bridge_q, q_peak),
                "factory_pct": _pct_str(fac_q, q_peak),
            },
            "eps_alg_exact": str(res.get("eps_alg", "0")),
            "eps_alg_sci": _sci_up(eps_alg_f),
            "eps_ft_exact": str(res.get("eps_ft_upper", "0")),
            "eps_ft_sci": _sci_up(eps_ft_f),
            "eps_total_exact": str(res.get("eps_total_upper", "0")),
            "eps_total_sci": _sci_up(eps_tot_f),
            "target_eps_exact": str(res.get("target_eps", "0")),
            "target_eps_sci": _sci_up(target_f),
            "strict_less": bool(res.get("strict_less", False)),
            "safety_margin_decades": margin_dec,
            "budget_rows": budget_rows,
            "sub_budget": sub_budget,
            "invariants": invariants,
            "layout": _extract_layout(res, spec),
            "trust_dag": _build_trust_dag(res, schema),
            "premises": list(res.get("premises", [])),
            "uncosted": uncosted,
            "assumed_contracts": assumed,
            "external_bound_receipts": ext_cache,
            "logical_checks": list(res.get("logical_checks", [])),
            "input_sha256": receipt.get("input_sha256"),
            "claim_sha256": receipt.get("claim_sha256"),
            "bootloops": bl,
            "verify_report": verify_report,
            "claim": claim,
        }

    # --- Generic / tool-specific view-models for all other 7 ftqc_* tools & compose studies ---
    summary_rows: list[tuple[str, str]] = []
    status = "proved"
    title = schema

    if schema == "ftqc_codes-receipt-1":
        code = receipt.get("code", {})
        facts = receipt.get("facts", {})
        title = f"Code: {code.get('name', 'CSS')} [[{facts.get('n', '?')}, {facts.get('k', '?')}]]"
        status = "exact" if facts.get("d_x", {}).get("exact") and facts.get("d_z", {}).get("exact") else "bounded"
        for qn in ("d_x", "d_z", "wmin_x", "wmin_z"):
            if qn in facts and isinstance(facts[qn], dict):
                e = facts[qn]
                summary_rows.append((qn, f"[{e.get('lower')}, {e.get('upper')}] exact={e.get('exact')}"))
        summary_rows.append(("legs", ", ".join(str(ev.get("leg", "?")) for ev in receipt.get("evidence", []))))

    elif schema in ("ftqc_decoders-receipt-1", "ftqc_decoders-cluster-cert-1"):
        r = receipt.get("result", receipt)
        title = f"Decoder: {receipt.get('problem_name', r.get('code', schema))}"
        status = str(r.get("status", "proved"))
        for k in ("study", "certified_radius", "certified_component_radius", "kp_threshold_p", "ler_hi", "ler_hi_exact"):
            if k in r:
                summary_rows.append((k, str(r[k])))

    elif schema == "ftqc_faults-audit-receipt-1":
        title = f"Circuit Fault Audit ({receipt.get('noise_model', 'circuit')})"
        r = receipt.get("results", {})
        for k in ("circuit_distance", "fault_distance"):
            if k in r:
                summary_rows.append((k, f"[{r[k].get('lower')}, {r[k].get('upper')}] exact={r[k].get('exact')}"))
        status = "proved"

    elif schema == "ftqc_magic-receipt-1":
        c = receipt.get("contract", {})
        title = f"Magic Factory: {c.get('name', receipt.get('kind', 'magic'))}"
        status = "certified"
        for k in ("target", "distance", "output_error_upper", "accept_prob_lower", "correlation_mode", "active_qubits"):
            if k in c:
                summary_rows.append((k, str(c[k])))

    elif schema == "ftqc_uncompute-receipt-1":
        title = f"Uncomputation: {receipt.get('target_kind', 'circuit')}"
        status = str(receipt.get("verdict", "CERTIFIED"))
        for k, v in receipt.get("summary", {}).items():
            summary_rows.append((str(k), str(v)))

    elif schema in ("ftqc_compose-1", "ftqc_compose-2"):
        r = receipt.get("result", {})
        title = f"Composition Study ({receipt.get('claim', {}).get('study_kind') or 'ftqc_compose'})"
        status = str(r.get("status", "proved"))
        for k in sorted(r):
            if isinstance(r[k], (str, int, bool)):
                summary_rows.append((k, str(r[k])))

    else:
        r = receipt.get("result", receipt)
        if isinstance(r, dict):
            status = str(r.get("status", "proved"))
            for k in sorted(r)[:12]:
                if isinstance(r[k], (str, int, bool)):
                    summary_rows.append((k, str(r[k])))

    return {
        "view_kind": "tool-receipt",
        "schema": schema,
        "title": title,
        "status": status,
        "summary_rows": summary_rows[:16],
        "input_sha256": receipt.get("input_sha256") or receipt.get("target_sha256") or receipt.get("spec_sha256"),
        "bootloops": bl,
        "verify_report": verify_report,
    }
