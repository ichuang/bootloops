"""Deterministic, publication-grade 4-panel SVG renderer for BootLoops FTQC receipts.

Zero external fonts/network dependencies; all certified values are embedded as
`data-cert-*` attributes for independent round-trip verification.
"""

from __future__ import annotations

import html
from decimal import Decimal
from typing import Any


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def _status_palette(status: str, competition_eligible: bool = True) -> tuple[str, str, str]:
    s = status.lower()
    if s in ("certified", "proved", "exact") and competition_eligible:
        return ("#065f46", "#d1fae5", "#10b981")
    if "conditional" in s or not competition_eligible or s == "bounded":
        return ("#92400e", "#fef3c7", "#f59e0b")
    return ("#991b1b", "#fee2e2", "#ef4444")


def _render_tool_svg(vm: dict[str, Any]) -> str:
    fg, bg, border = _status_palette(vm["status"], True)
    bl = vm.get("bootloops")
    bl_txt = f"BootLoops v{bl.get('version')} ({str(bl.get('git_commit') or '')[:10]})" if bl else "BootLoops unpinned (v1)"
    rows = vm.get("summary_rows", [])
    height = max(300, 170 + len(rows) * 28)

    row_svg = []
    for idx, (k, v) in enumerate(rows):
        y = 148 + idx * 28
        row_svg.append(
            f'<rect x="28" y="{y - 18}" width="904" height="24" rx="4" fill="{"#f8fafc" if idx % 2 == 0 else "#ffffff"}"/>'
            f'<text x="40" y="{y}" font-family="monospace" font-size="12" fill="#334155" font-weight="600">{_esc(k)}</text>'
            f'<text x="310" y="{y}" font-family="monospace" font-size="12" fill="#0f172a">{_esc(v[:78])}</text>'
        )

    vr = vm.get("verify_report")
    ver_pill = f"VERIFY: {vr['verdict']}" if vr else "INSPECT ONLY"
    return "\n".join([
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 960 {height}" width="960" height="{height}" '
        f'data-cert-schema="{_esc(vm["schema"])}" data-cert-status="{_esc(vm["status"])}" '
        f'data-cert-input-sha256="{_esc(vm.get("input_sha256") or "")}">',
        '<rect width="960" height="100%" fill="#f1f5f9"/>',
        f'<rect x="16" y="16" width="928" height="{height - 32}" rx="12" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.5"/>',
        f'<rect x="16" y="16" width="928" height="74" rx="12" fill="#0f172a"/>',
        f'<text x="34" y="48" font-family="system-ui, -apple-system, sans-serif" font-size="20" font-weight="700" fill="#ffffff">{_esc(vm["title"])}</text>',
        f'<text x="34" y="72" font-family="monospace" font-size="12" fill="#94a3b8">schema={_esc(vm["schema"])} · {_esc(bl_txt)} · {_esc(ver_pill)}</text>',
        f'<rect x="750" y="30" width="176" height="34" rx="17" fill="{bg}" stroke="{border}" stroke-width="1.5"/>',
        f'<text x="838" y="52" text-anchor="middle" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="{fg}">{_esc(vm["status"].upper())}</text>',
        '<text x="34" y="118" font-family="system-ui, sans-serif" font-size="13" font-weight="700" fill="#0f172a">Certified Facts &amp; Receipt Summary</text>',
        *row_svg,
        "</svg>",
    ])


def render_svg(vm: dict[str, Any]) -> str:
    """Render any normalized FTQC view-model to a deterministic SVG Certificate Sheet."""
    if vm.get("view_kind") != "algorithm-cert":
        return _render_tool_svg(vm)

    fg, bg, border = _status_palette(vm["status"], vm["competition_eligible"])
    bl = vm.get("bootloops")
    if bl:
        commit_short = str(bl.get("git_commit") or "unknown")[:10]
        dirty_tag = " [DIRTY]" if bl.get("git_dirty") else ""
        bl_label = f"BootLoops v{bl.get('version')} · {commit_short}{dirty_tag}"
    else:
        commit_short = ""
        bl_label = "BootLoops unpinned (legacy v1)"

    vr = vm.get("verify_report")
    replay_label = f"REPLAY: {vr['verdict']}" if vr else "STATIC INSPECTION"

    # Root SVG carries exact machine-parseable attributes for round-trip audit
    attrs = (
        f'data-cert-schema="{_esc(vm["schema"])}" '
        f'data-cert-status="{_esc(vm["status"])}" '
        f'data-cert-q-peak="{vm["Q_peak"]}" '
        f'data-cert-d-ticks="{vm["D_ticks"]}" '
        f'data-cert-v-qxd="{vm["V_QxD"]}" '
        f'data-cert-eps-total-sci="{_esc(vm["eps_total_sci"])}" '
        f'data-cert-eps-total-exact="{_esc(vm["eps_total_exact"])}" '
        f'data-cert-input-sha256="{_esc(vm.get("input_sha256") or "")}" '
        f'data-cert-bootloops-commit="{_esc(commit_short)}"'
    )

    parts: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 880" width="1200" height="880" {attrs}>',
        "<defs>",
        '  <pattern id="idleHatch" width="8" height="8" patternTransform="rotate(45 0 0)" patternUnits="userSpaceOnUse">',
        '    <rect width="8" height="8" fill="#e2e8f0"/>',
        '    <line x1="0" y1="0" x2="0" y2="8" stroke="#94a3b8" stroke-width="2"/>',
        "  </pattern>",
        '  <marker id="arrow" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">',
        '    <path d="M 0 1 L 10 5 L 0 9 z" fill="#475569"/>',
        "  </marker>",
        "</defs>",
        '<rect width="1200" height="880" fill="#f1f5f9"/>',
        # --- Panel 1: Passport Banner ---
        '<rect x="20" y="18" width="1160" height="148" rx="12" fill="#0f172a"/>',
        f'<text x="42" y="54" font-family="system-ui, -apple-system, sans-serif" font-size="24" font-weight="700" fill="#ffffff">{_esc(vm["title"])}</text>',
        f'<text x="42" y="80" font-family="monospace" font-size="13" fill="#cbd5e1">'
        f'{_esc(vm["interface"])} (calls={vm["calls"]}) · {_esc(vm["noise_model"])} p={_esc(vm["p"])} · '
        f'{_esc(vm["hardware"])} · {_esc(vm["connectivity"])}</text>',
        f'<text x="42" y="102" font-family="monospace" font-size="12" fill="#94a3b8">'
        f'{_esc(bl_label)} · schema={_esc(vm["schema"])}/{_esc(vm.get("cert_schema"))} · {_esc(replay_label)}</text>',
        # Verdict pill
        f'<rect x="936" y="34" width="222" height="38" rx="19" fill="{bg}" stroke="{border}" stroke-width="2"/>',
        f'<text x="1047" y="58" text-anchor="middle" font-family="system-ui, sans-serif" font-size="14" font-weight="700" fill="{fg}">{_esc(vm["status"].upper())}</text>',
        f'<text x="1047" y="92" text-anchor="middle" font-family="monospace" font-size="11" fill="{"#86efac" if vm["competition_eligible"] else "#fde68a"}">'
        f'{"COMPETITION ELIGIBLE" if vm["competition_eligible"] else "NOT COMPETITION ELIGIBLE"}</text>',
    ]

    # Headline metric tiles inside banner
    metrics = [
        ("Q_peak (qubits)", f"{vm['Q_peak']:,}"),
        ("D_ticks (ticks)", f"{vm['D_ticks']:,}"),
        ("Volume Q×D", f"{vm['V_QxD']:,}"),
        ("eps_total <= target", f"{vm['eps_total_sci']} <= {vm['target_eps_sci']}"),
    ]
    for i, (mlbl, mval) in enumerate(metrics):
        mx = 42 + i * 282
        parts.append(f'<rect x="{mx}" y="114" width="268" height="40" rx="6" fill="#1e293b" stroke="#334155"/>')
        parts.append(f'<text x="{mx + 10}" y="130" font-family="system-ui, sans-serif" font-size="10" fill="#94a3b8">{_esc(mlbl)}</text>')
        parts.append(f'<text x="{mx + 10}" y="147" font-family="monospace" font-size="13" font-weight="700" fill="#f8fafc">{_esc(mval)}</text>')

    # 6 Anti-Loophole invariant strip
    for i, inv in enumerate(vm["invariants"]):
        ix = 20 + i * 194
        ok = inv["passed"]
        p_bg = "#ecfdf5" if ok else "#fef2f2"
        p_bd = "#10b981" if ok else "#ef4444"
        p_fg = "#065f46" if ok else "#991b1b"
        mark = "PASS" if ok else "FAIL"
        parts.append(f'<rect x="{ix}" y="178" width="186" height="44" rx="8" fill="{p_bg}" stroke="{p_bd}" stroke-width="1.2"/>')
        parts.append(f'<text x="{ix + 10}" y="197" font-family="system-ui, sans-serif" font-size="11" font-weight="700" fill="{p_fg}">[{mark}] {_esc(inv["label"])}</text>')
        parts.append(f'<text x="{ix + 10}" y="213" font-family="monospace" font-size="10" fill="#334155">{_esc(inv["detail"][:26])}</text>')

    # --- Panel 2 (Left): 2D Space-Time Box Diagram (Q x D) ---
    parts.append('<rect x="20" y="234" width="600" height="390" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>')
    layout = vm["layout"]
    agg_note = f" (aggregated from {layout['total_boxes']} boxes)" if layout["aggregated"] else f" ({layout['total_boxes']} boxes)"
    parts.append(f'<text x="38" y="260" font-family="system-ui, sans-serif" font-size="15" font-weight="700" fill="#0f172a">Space-Time Realization (Q × D){_esc(agg_note)}</text>')
    parts.append(f'<text x="38" y="278" font-family="monospace" font-size="11" fill="#475569">mode={_esc(layout["mode"])} · V_active={vm["V_active"]:,} ({_esc(vm["utilization_pct"])} live)</text>')

    px0, py0, pw, ph = 86, 294, 510, 240
    parts.append(f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#94a3b8"/>')
    q_max = max(1, layout["Q_peak"])
    t_max = max(1, layout["D_ticks"])

    kind_style = {
        "active": ("#3b82f6", "#1d4ed8", "0.82"),
        "factory": ("#f59e0b", "#b45309", "0.85"),
        "idle": ("url(#idleHatch)", "#64748b", "0.9"),
    }
    for box in layout["boxes"]:
        x1 = Decimal(px0) + (Decimal(box["t_start"]) * Decimal(pw)) / Decimal(t_max)
        x2 = Decimal(px0) + (Decimal(box["t_end"]) * Decimal(pw)) / Decimal(t_max)
        # Q=0 at bottom, Q=Q_peak at top
        y_bot = Decimal(py0 + ph) - (Decimal(box["q_start"]) * Decimal(ph)) / Decimal(q_max)
        y_top = Decimal(py0 + ph) - (Decimal(box["q_end"]) * Decimal(ph)) / Decimal(q_max)
        bw = max(Decimal(2), x2 - x1)
        bh = max(Decimal(2), y_bot - y_top)
        fill, stroke, op = kind_style.get(box["kind"], ("#64748b", "#334155", "0.75"))
        tip = f"{box['name']} [{box['kind']}] q:[{box['q_start']},{box['q_end']}) t:[{box['t_start']},{box['t_end']})"
        parts.append(
            f'<rect class="st-box" x="{x1:.2f}" y="{y_top:.2f}" width="{bw:.2f}" height="{bh:.2f}" '
            f'fill="{fill}" fill-opacity="{op}" stroke="{stroke}" stroke-width="0.9" data-tip="{_esc(tip)}"/>'
        )
        if bw > 70 and bh > 22:
            parts.append(
                f'<text x="{x1 + 4:.2f}" y="{y_top + 14:.2f}" font-family="monospace" font-size="10" fill="#ffffff" font-weight="600">{_esc(box["name"][:18])}</text>'
            )

    # Axes labels
    parts.append(f'<text x="{px0 - 8}" y="{py0 + 10}" text-anchor="end" font-family="monospace" font-size="10" fill="#334155">{q_max:,}</text>')
    parts.append(f'<text x="{px0 - 8}" y="{py0 + ph}" text-anchor="end" font-family="monospace" font-size="10" fill="#334155">0</text>')
    parts.append(f'<text x="{px0}" y="{py0 + ph + 15}" font-family="monospace" font-size="10" fill="#334155">t = 0</text>')
    parts.append(f'<text x="{px0 + pw}" y="{py0 + ph + 15}" text-anchor="end" font-family="monospace" font-size="10" fill="#334155">D = {t_max:,} ticks</text>')
    parts.append(f'<text x="42" y="{py0 + ph // 2}" text-anchor="middle" transform="rotate(-90 42 {py0 + ph // 2})" font-family="system-ui, sans-serif" font-size="11" fill="#475569">Physical Qubits</text>')

    # Legend + stacked resource breakdown bar
    leg_y = 562
    for lx, lfill, lstr in ((86, "#3b82f6", "Active"), (166, "#f59e0b", "Factory"), (254, "url(#idleHatch)", "Idle")):
        parts.append(f'<rect x="{lx}" y="{leg_y}" width="14" height="12" rx="2" fill="{lfill}" stroke="#475569" stroke-width="0.8"/>')
        parts.append(f'<text x="{lx + 20}" y="{leg_y + 10}" font-family="system-ui, sans-serif" font-size="11" fill="#334155">{lstr}</text>')

    rb = vm["resource_breakdown"]
    parts.append(f'<text x="86" y="596" font-family="monospace" font-size="11" fill="#334155">Peak Qubits: data={rb["data_qubits"]:,} ({_esc(rb["data_pct"])}) · bridge={rb["surgery_bridge_qubits"]:,} ({_esc(rb["bridge_pct"])}) · factory={rb["factory_qubits"]:,} ({_esc(rb["factory_pct"])})</text>')
    bar_w = Decimal(510)
    dw = (Decimal(rb["data_qubits"]) * bar_w) / Decimal(q_max)
    bw_r = (Decimal(rb["surgery_bridge_qubits"]) * bar_w) / Decimal(q_max)
    fw = max(Decimal(0), bar_w - dw - bw_r)
    parts.append(f'<rect x="86" y="604" width="{dw:.1f}" height="10" fill="#3b82f6"/>')
    parts.append(f'<rect x="{Decimal(86) + dw:.1f}" y="604" width="{bw_r:.1f}" height="10" fill="#14b8a6"/>')
    parts.append(f'<rect x="{Decimal(86) + dw + bw_r:.1f}" y="604" width="{fw:.1f}" height="10" fill="#f59e0b"/>')

    # --- Panel 3 (Right): Error Budget Waterfall (Log Scale) ---
    parts.append('<rect x="636" y="234" width="544" height="390" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>')
    parts.append('<text x="654" y="260" font-family="system-ui, sans-serif" font-size="15" font-weight="700" fill="#0f172a">Error Budget Waterfall (Outward-Rounded)</text>')
    margin_txt = f"Safety margin: {vm['safety_margin_decades']} decades" if vm["safety_margin_decades"] else "Safety margin: exact"
    parts.append(f'<text x="654" y="278" font-family="monospace" font-size="11" fill="#065f46">{_esc(margin_txt)}</text>')

    all_rows = list(vm["budget_rows"]) + [
        {"label": f"  └ {s['label']}", "exact": s["exact"], "sci": s["sci"], "log10": s["log10"], "role": "sub"}
        for s in vm["sub_budget"]
    ]
    # Log-scale mapping from [-20, 0]
    bx0, bmax_w = 845, 220
    min_exp, max_exp = Decimal("-20"), Decimal("0")

    def _log_x(log10_str: str | None) -> Decimal:
        if log10_str is None:
            return Decimal(bx0)
        v = Decimal(log10_str)
        clamped = max(min_exp, min(max_exp, v))
        frac = (clamped - min_exp) / (max_exp - min_exp)
        return Decimal(bx0) + frac * Decimal(bmax_w)

    # Target reference vertical line
    tgt_row = next((r for r in vm["budget_rows"] if r["role"] == "target"), None)
    if tgt_row and tgt_row.get("log10") is not None:
        tx = _log_x(tgt_row["log10"])
        y_end = min(606, 300 + len(all_rows) * 32)
        parts.append(f'<line x1="{tx:.1f}" y1="292" x2="{tx:.1f}" y2="{y_end}.0" stroke="#dc2626" stroke-width="1.5" stroke-dasharray="4 3"/>')

    role_colors = {"alg": "#6366f1", "ft": "#2563eb", "total": "#0f766e", "target": "#dc2626", "sub": "#64748b"}
    for idx, row in enumerate(all_rows[:9]):
        ry = 304 + idx * 32
        bar_end = _log_x(row.get("log10"))
        rw = max(Decimal("4.0"), bar_end - Decimal(bx0)) if row.get("log10") is not None else Decimal("2.0")
        col = role_colors.get(row["role"], "#475569")
        parts.append(f'<text x="654" y="{ry + 12}" font-family="system-ui, sans-serif" font-size="11" fill="#1e293b">{_esc(row["label"][:28])}</text>')
        parts.append(f'<rect x="{bx0}" y="{ry}" width="{bmax_w}" height="16" rx="3" fill="#f1f5f9"/>')
        parts.append(f'<rect x="{bx0}" y="{ry}" width="{rw:.1f}" height="16" rx="3" fill="{col}" fill-opacity="0.85"/>')
        parts.append(f'<text x="{bx0 + bmax_w + 8}" y="{ry + 12}" font-family="monospace" font-size="11" fill="#0f172a">{_esc(row["sci"])}</text>')

    parts.append(f'<text x="{bx0}" y="608" font-family="monospace" font-size="10" fill="#64748b">10^-20</text>')
    parts.append(f'<text x="{bx0 + bmax_w}" y="608" text-anchor="end" font-family="monospace" font-size="10" fill="#64748b">10^0</text>')

    # --- Panel 4 (Bottom): Trust & Dependency DAG + Premises ---
    parts.append('<rect x="20" y="638" width="1160" height="224" rx="10" fill="#ffffff" stroke="#cbd5e1" stroke-width="1.2"/>')
    parts.append('<text x="38" y="662" font-family="system-ui, sans-serif" font-size="15" font-weight="700" fill="#0f172a">Trust Chain &amp; Declared Premises</text>')

    dag = vm["trust_dag"]
    nodes = dag["nodes"]
    trust_style = {
        "replayed-live": ("#ecfdf5", "#10b981", ""),
        "sha256-bound": ("#fffbeb", "#f59e0b", 'stroke-dasharray="5 3"'),
        "premise-assumed": ("#f8fafc", "#64748b", 'stroke-dasharray="2 3"'),
        "refused": ("#fef2f2", "#ef4444", ""),
    }
    node_pos: dict[str, tuple[int, int]] = {}
    n_cnt = max(1, len(nodes))
    step_x = min(220, 1100 // n_cnt)
    for idx, nd in enumerate(nodes):
        nx = 40 + idx * step_x
        ny = 678
        node_pos[nd["id"]] = (nx, ny)
        nfill, nstroke, ndash = trust_style.get(nd["trust"], ("#f8fafc", "#64748b", ""))
        parts.append(f'<rect x="{nx}" y="{ny}" width="186" height="46" rx="8" fill="{nfill}" stroke="{nstroke}" stroke-width="1.5" {ndash}/>')
        parts.append(f'<text x="{nx + 10}" y="{ny + 19}" font-family="monospace" font-size="12" font-weight="700" fill="#0f172a">{_esc(nd["label"])}</text>')
        parts.append(f'<text x="{nx + 10}" y="{ny + 35}" font-family="system-ui, sans-serif" font-size="10" fill="#475569">{_esc(nd["sub"][:26])}</text>')

    for src, dst in dag["edges"]:
        if src in node_pos and dst in node_pos and src != dst:
            sx, sy = node_pos[src]
            dx, dy = node_pos[dst]
            if dx > sx + 186:
                parts.append(
                    f'<line x1="{sx + 186}" y1="{sy + 23}" x2="{dx - 2}" y2="{dy + 23}" '
                    f'stroke="#475569" stroke-width="1.4" marker-end="url(#arrow)"/>'
                )

    # Legend for trust chain
    parts.append('<text x="38" y="746" font-family="monospace" font-size="10" fill="#475569">Trust key: solid green = replayed live · dashed amber = SHA-256 external receipt · dotted slate = declared premise</text>')

    # Premises & warnings
    py = 766
    if vm["uncosted"] or vm["assumed_contracts"]:
        warn_str = f"WARNING: uncosted={vm['uncosted']} assumed_contracts={vm['assumed_contracts']}"
        parts.append(f'<text x="38" y="{py}" font-family="monospace" font-size="11" font-weight="700" fill="#b91c1c">{_esc(warn_str[:125])}</text>')
        py += 18
    for p_idx, prem in enumerate(vm["premises"][:4]):
        parts.append(f'<text x="38" y="{py + p_idx * 18}" font-family="system-ui, sans-serif" font-size="11" fill="#334155">• {_esc(prem[:130])}</text>')

    parts.append("</svg>")
    return "\n".join(parts)
