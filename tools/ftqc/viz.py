"""Standardized rendering, terminal inspection, comparison, and round-trip audit."""

from __future__ import annotations

import html
import re
from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR, localcontext
from fractions import Fraction
from typing import Any

from .viz_html import render_html
from .viz_model import extract_view_model
from .viz_svg import render_svg


def render_text(vm: dict[str, Any]) -> str:
    """Render an ASCII-safe terminal inspection card."""
    bl = vm.get("bootloops")
    bl_str = (
        f"v{bl.get('version')} ({str(bl.get('git_commit') or '')[:10]}"
        + (" DIRTY" if bl.get("git_dirty") else "")
        + ")"
        if bl
        else "unpinned (legacy v1)"
    )
    vr = vm.get("verify_report")
    vr_str = f"{vr['verdict']} (verified={vr['verified']})" if vr else "not verified (run with --verify)"

    if vm.get("view_kind") != "algorithm-cert":
        lines = [
            "=" * 78,
            f"FTQC RECEIPT: {vm['title']}",
            f"Schema: {vm['schema']} | Status: {vm['status'].upper()} | BootLoops: {bl_str}",
            f"Verification: {vr_str}",
            "-" * 78,
        ]
        for k, v in vm.get("summary_rows", []):
            lines.append(f"  {k:<26}: {v}")
        lines.append("=" * 78)
        return "\n".join(lines)

    rb = vm["resource_breakdown"]
    lines = [
        "=" * 82,
        f"FTQC CERTIFICATE: {vm['title']}  [{vm['status'].upper()}]",
        f"Interface: {vm['interface']} (calls={vm['calls']}) | Noise: {vm['noise_model']} p={vm['p']} | "
        f"{vm['hardware']} / {vm['connectivity']}",
        f"Competition Eligible: {vm['competition_eligible']} | BootLoops: {bl_str}",
        f"Verification: {vr_str}",
        "-" * 82,
        f"Space-Time: Q_peak={vm['Q_peak']:,}  D_ticks={vm['D_ticks']:,}  V_QxD={vm['V_QxD']:,}  "
        f"V_active={vm['V_active']:,} ({vm['utilization_pct']} live)",
        f"  Qubits  : data={rb['data_qubits']:,} ({rb['data_pct']}) | "
        f"bridge={rb['surgery_bridge_qubits']:,} ({rb['bridge_pct']}) | "
        f"factory={rb['factory_qubits']:,} ({rb['factory_pct']})",
        f"Error Budget: eps_alg={vm['eps_alg_sci']} + eps_ft={vm['eps_ft_sci']} = "
        f"eps_total={vm['eps_total_sci']}  (target={vm['target_eps_sci']}, "
        f"margin={vm['safety_margin_decades']} decades)",
        "-" * 82,
        "Anti-Loophole Invariants:",
    ]
    for inv in vm["invariants"]:
        tag = "[PASS]" if inv["passed"] else "[FAIL]"
        lines.append(f"  {tag} {inv['label']:<28} {inv['detail']}")
    if vm["uncosted"] or vm["assumed_contracts"]:
        lines.append(f"  [WARN] uncosted={vm['uncosted']} assumed_contracts={vm['assumed_contracts']}")
    lines.append("-" * 82)
    lines.append("Premises:")
    for prem in vm["premises"]:
        lines.append(f"  * {prem}")
    lines.append("=" * 82)
    return "\n".join(lines)


def render_md(vm: dict[str, Any], *, svg_rel_path: str = "receipt.svg") -> str:
    """Render a standardized Markdown certificate card suitable for repositories."""
    bl = vm.get("bootloops")
    bl_str = f"`v{bl.get('version')}` (`{str(bl.get('git_commit') or '')[:12]}`)" if bl else "`unpinned (v1)`"
    if vm.get("view_kind") != "algorithm-cert":
        rows = "\n".join(f"| `{k}` | `{v}` |" for k, v in vm.get("summary_rows", []))
        return (
            f"# {vm['title']}\n\n"
            f"- **Schema:** `{vm['schema']}` · **Status:** `{vm['status']}` · **BootLoops:** {bl_str}\n\n"
            f"![Receipt summary]({svg_rel_path})\n\n"
            f"| Field | Value |\n|---|---|\n{rows}\n"
        )

    inv_lines = "\n".join(
        f"- [{'x' if i['passed'] else ' '}] **{i['label']}** — `{i['detail']}`"
        for i in vm["invariants"]
    )
    prem_lines = "\n".join(f"- {p}" for p in vm["premises"]) or "- (none)"
    commit_line = f"git -C bootloops checkout {bl['git_commit']}\n" if (bl and bl.get("git_commit")) else ""
    return (
        f"# {vm['title']}\n\n"
        f"- **Status:** `{vm['status']}` · **Competition eligible:** `{vm['competition_eligible']}`\n"
        f"- **Track:** `{vm['interface']}` (`calls={vm['calls']}`), `{vm['noise_model']}` (`p={vm['p']}`), "
        f"`{vm['hardware']}`, `{vm['connectivity']}`\n"
        f"- **BootLoops:** {bl_str} · **Input SHA-256:** `{vm.get('input_sha256') or 'n/a'}`\n\n"
        f"![Certificate Sheet]({svg_rel_path})\n\n"
        f"| Metric | Value | Exact |\n|---|---|---|\n"
        f"| `Q_peak` | `{vm['Q_peak']:,}` | `{vm['Q_peak']}` |\n"
        f"| `D_ticks` | `{vm['D_ticks']:,}` | `{vm['D_ticks']}` |\n"
        f"| `V_QxD` | `{vm['V_QxD']:,}` | `{vm['V_QxD']}` |\n"
        f"| `eps_alg` | `{vm['eps_alg_sci']}` | `{vm['eps_alg_exact']}` |\n"
        f"| `eps_ft_upper` | `{vm['eps_ft_sci']}` | `{vm['eps_ft_exact']}` |\n"
        f"| `eps_total_upper` | `{vm['eps_total_sci']}` | `{vm['eps_total_exact']}` |\n"
        f"| `target_eps` | `{vm['target_eps_sci']}` | `{vm['target_eps_exact']}` |\n\n"
        f"## Invariants\n\n{inv_lines}\n\n"
        f"## Premises\n\n{prem_lines}\n\n"
        f"## Re-verify\n\n```sh\n{commit_line}PYTHONPATH=bootloops/tools python3 -m ftqc verify receipt.json --spec spec.json\n```\n"
    )


def render_receipt(
    receipt: dict[str, Any],
    *,
    spec: dict[str, Any] | None = None,
    fmt: str = "svg",
    verify_report: dict[str, Any] | None = None,
    svg_rel_path: str = "receipt.svg",
) -> str:
    """Render any BootLoops FTQC receipt as `svg`, `html`, `md`, or `text`."""
    vm = extract_view_model(receipt, spec=spec, verify_report=verify_report)
    if fmt == "svg":
        return render_svg(vm)
    if fmt == "html":
        return render_html(vm, receipt, raw_spec=spec, verify_report=verify_report)
    if fmt == "md":
        return render_md(vm, svg_rel_path=svg_rel_path)
    if fmt == "text":
        return render_text(vm)
    raise ValueError(f"unsupported render format {fmt!r}")


def _compare_svg(vms: list[tuple[str, dict[str, Any]]]) -> str:
    # Build Q vs D log-log scatter plot with iso-volume diagonals
    algo_items = [(lbl, vm) for lbl, vm in vms if vm.get("view_kind") == "algorithm-cert" and vm["Q_peak"] > 0 and vm["D_ticks"] > 0]
    w, h = 920, 460
    px0, py0, pw, ph = 90, 56, 780, 340
    if not algo_items:
        return f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="120"><text x="20" y="50" font-family="system-ui">No algorithm-cert items to plot.</text></svg>'

    with localcontext() as ctx:
        ctx.prec = 20
        d_logs = [Decimal(vm["D_ticks"]).log10() for _, vm in algo_items]
        q_logs = [Decimal(vm["Q_peak"]).log10() for _, vm in algo_items]
        d_min = min(d_logs).to_integral_value(rounding=ROUND_FLOOR) - Decimal("0.3")
        d_max = max(d_logs).to_integral_value(rounding=ROUND_CEILING) + Decimal("0.3")
        q_min = min(q_logs).to_integral_value(rounding=ROUND_FLOOR) - Decimal("0.3")
        q_max = max(q_logs).to_integral_value(rounding=ROUND_CEILING) + Decimal("0.3")

    d_span = max(Decimal("0.5"), d_max - d_min)
    q_span = max(Decimal("0.5"), q_max - q_min)

    def _x(d_val: int) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = 20
            lx = Decimal(d_val).log10()
        return Decimal(px0) + ((lx - d_min) / d_span) * Decimal(pw)

    def _y(q_val: int) -> Decimal:
        with localcontext() as ctx:
            ctx.prec = 20
            ly = Decimal(q_val).log10()
        return Decimal(py0) + Decimal(ph) - ((ly - q_min) / q_span) * Decimal(ph)

    palette = ("#2563eb", "#059669", "#d97706", "#7c3aed", "#dc2626", "#0891b2")
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" width="{w}" height="{h}">',
        f'<rect width="{w}" height="{h}" fill="#ffffff" stroke="#cbd5e1"/>',
        '<text x="24" y="32" font-family="system-ui, sans-serif" font-size="16" font-weight="700" fill="#0f172a">Space-Time Tradeoff Comparison (Q_peak vs D_ticks, log-log)</text>',
        f'<rect x="{px0}" y="{py0}" width="{pw}" height="{ph}" fill="#f8fafc" stroke="#94a3b8"/>',
    ]
    # Iso-volume diagonals V = 10^k
    for k in range(3, 15):
        pts = []
        for lx in (d_min, d_max):
            ly = Decimal(k) - lx
            if q_min <= ly <= q_max:
                pts.append((Decimal(px0) + ((lx - d_min) / d_span) * Decimal(pw), Decimal(py0) + Decimal(ph) - ((ly - q_min) / q_span) * Decimal(ph)))
        for ly in (q_min, q_max):
            lx = Decimal(k) - ly
            if d_min < lx < d_max:
                pts.append((Decimal(px0) + ((lx - d_min) / d_span) * Decimal(pw), Decimal(py0) + Decimal(ph) - ((ly - q_min) / q_span) * Decimal(ph)))
        if len(pts) >= 2:
            parts.append(f'<line x1="{pts[0][0]:.1f}" y1="{pts[0][1]:.1f}" x2="{pts[1][0]:.1f}" y2="{pts[1][1]:.1f}" stroke="#e2e8f0" stroke-dasharray="4 3"/>')

    for idx, (lbl, vm) in enumerate(algo_items):
        cx, cy = _x(vm["D_ticks"]), _y(vm["Q_peak"])
        col = palette[idx % len(palette)]
        parts.append(f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="7" fill="{col}" stroke="#ffffff" stroke-width="1.5"/>')
        parts.append(f'<text x="{cx + 10:.1f}" y="{cy + 4:.1f}" font-family="monospace" font-size="11" fill="#0f172a">{html.escape(lbl)} (V={vm["V_QxD"]:,})</text>')

    parts.append(f'<text x="{px0 + pw // 2}" y="{py0 + ph + 34}" text-anchor="middle" font-family="system-ui" font-size="12" fill="#334155">D_ticks (log10 scale)</text>')
    parts.append(f'<text x="26" y="{py0 + ph // 2}" text-anchor="middle" transform="rotate(-90 26 {py0 + ph // 2})" font-family="system-ui" font-size="12" fill="#334155">Q_peak (log10 scale)</text>')
    parts.append("</svg>")
    return "\n".join(parts)


def render_compare(items: list[tuple[str, dict[str, Any]]], *, fmt: str = "text") -> str:
    """Compare multiple receipts side-by-side (`text`, `md`, `svg`, or `html`)."""
    vms = [(lbl, extract_view_model(rec)) for lbl, rec in items]
    if fmt == "svg":
        return _compare_svg(vms)

    headers = ["Label", "Algorithm", "Status", "Q_peak", "D_ticks", "V_QxD", "Factory%", "eps_total"]
    rows = []
    for lbl, vm in vms:
        if vm.get("view_kind") == "algorithm-cert":
            rows.append([
                lbl,
                vm["title"],
                vm["status"],
                f"{vm['Q_peak']:,}",
                f"{vm['D_ticks']:,}",
                f"{vm['V_QxD']:,}",
                vm["resource_breakdown"]["factory_pct"],
                vm["eps_total_sci"],
            ])
        else:
            rows.append([lbl, vm["title"], vm["status"], "-", "-", "-", "-", "-"])

    if fmt == "text":
        widths = [max(len(h), *(len(r[i]) for r in rows)) for i, h in enumerate(headers)]
        sep = " | "
        out = [sep.join(h.ljust(widths[i]) for i, h in enumerate(headers)), "-+-".join("-" * w for w in widths)]
        for r in rows:
            out.append(sep.join(r[i].ljust(widths[i]) for i in range(len(headers))))
        return "\n".join(out)

    if fmt == "md":
        out = ["| " + " | ".join(headers) + " |", "| " + " | ".join("---" for _ in headers) + " |"]
        for r in rows:
            out.append("| " + " | ".join(r) + " |")
        return "\n".join(out)

    if fmt == "html":
        svg = _compare_svg(vms)
        trs = "\n".join(
            "<tr>" + "".join(f"<td>{html.escape(c)}</td>" for c in r) + "</tr>"
            for r in rows
        )
        ths = "".join(f"<th>{html.escape(h)}</th>" for h in headers)
        return (
            "<!DOCTYPE html><html><head><meta charset='utf-8'><title>FTQC Comparison</title>"
            "<style>body{font-family:system-ui,sans-serif;margin:24px;background:#f8fafc}"
            "table{border-collapse:collapse;width:100%;background:#fff;margin-top:16px}"
            "th,td{border:1px solid #cbd5e1;padding:8px 10px;text-align:left;font-size:13px}"
            "th{background:#0f172a;color:#fff}</style></head><body>"
            f"<h1>FTQC Certificate Comparison</h1>{svg}<table><thead><tr>{ths}</tr></thead><tbody>{trs}</tbody></table>"
            "</body></html>"
        )
    raise ValueError(f"unsupported compare format {fmt!r}")


def audit_rendered_output(rendered: str, receipt: dict[str, Any]) -> dict[str, Any]:
    """Independent round-trip audit confirming rendered SVG/HTML matches the receipt."""
    vm = extract_view_model(receipt)
    attrs: dict[str, str] = {}
    for m in re.finditer(r'data-cert-([a-z0-9-]+)="([^"]*)"', rendered):
        attrs[m.group(1)] = html.unescape(m.group(2))

    if not attrs:
        raise ValueError("RENDER-AUDIT-MISSING: no data-cert-* attributes found in rendered output")

    checked: list[str] = []
    expected: dict[str, str] = {
        "schema": str(vm["schema"]),
        "status": str(vm["status"]),
        "input-sha256": str(vm.get("input_sha256") or ""),
    }
    if vm.get("view_kind") == "algorithm-cert":
        expected.update({
            "q-peak": str(vm["Q_peak"]),
            "d-ticks": str(vm["D_ticks"]),
            "v-qxd": str(vm["V_QxD"]),
            "eps-total-sci": str(vm["eps_total_sci"]),
        })

    for k, want in expected.items():
        got = attrs.get(k)
        if got != want:
            raise ValueError(f"RENDER-AUDIT-MISMATCH: data-cert-{k}={got!r} != expected {want!r}")
        checked.append(k)

    return {"ok": True, "checked_attributes": checked}
