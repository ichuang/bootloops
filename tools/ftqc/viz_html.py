"""Self-contained offline interactive HTML inspector for BootLoops FTQC receipts."""

from __future__ import annotations

import html
import json
from typing import Any

from .viz_svg import render_svg


def _esc(val: Any) -> str:
    return html.escape(str(val), quote=True)


def render_html(
    vm: dict[str, Any],
    raw_receipt: dict[str, Any],
    *,
    raw_spec: dict[str, Any] | None = None,
    verify_report: dict[str, Any] | None = None,
) -> str:
    """Render an offline, single-file interactive HTML receipt inspector."""
    svg_markup = render_svg(vm)
    title = vm.get("title", "FTQC Receipt")
    bl = vm.get("bootloops")
    commit_cmd = ""
    if isinstance(bl, dict) and bl.get("git_commit"):
        commit_cmd = f"git -C bootloops checkout {bl['git_commit']}\n"
    replay_cmd = (
        f"{commit_cmd}"
        "PYTHONPATH=bootloops/tools python3 -m ftqc verify receipt.json --spec spec.json"
    )

    rec_txt = json.dumps(raw_receipt, indent=2, sort_keys=True)
    rec_truncated = len(rec_txt) > 150_000
    rec_display = rec_txt[:150_000] + "\n... [truncated for display; download/read receipt.json for full tree]" if rec_truncated else rec_txt

    spec_display = "(spec.json not provided)"
    if raw_spec is not None:
        stxt = json.dumps(raw_spec, indent=2, sort_keys=True)
        spec_display = stxt[:100_000] + "\n... [truncated]" if len(stxt) > 100_000 else stxt

    exact_rows = ""
    if vm.get("view_kind") == "algorithm-cert":
        rows = [
            ("Status", vm["status"]),
            ("Competition Eligible", str(vm["competition_eligible"])),
            ("Q_peak", str(vm["Q_peak"])),
            ("D_ticks", str(vm["D_ticks"])),
            ("V_QxD", str(vm["V_QxD"])),
            ("V_active", str(vm["V_active"])),
            ("eps_alg (exact)", vm["eps_alg_exact"]),
            ("eps_ft_upper (exact)", vm["eps_ft_exact"]),
            ("eps_total_upper (exact)", vm["eps_total_exact"]),
            ("target_eps (exact)", vm["target_eps_exact"]),
            ("input_sha256", str(vm.get("input_sha256") or "")),
            ("claim_sha256", str(vm.get("claim_sha256") or "")),
        ]
        exact_rows = "\n".join(
            f"<tr><th>{_esc(k)}</th><td><code>{_esc(v)}</code></td></tr>"
            for k, v in rows
        )
    else:
        exact_rows = "\n".join(
            f"<tr><th>{_esc(k)}</th><td><code>{_esc(v)}</code></td></tr>"
            for k, v in vm.get("summary_rows", [])
        )

    premises_html = "".join(f"<li>{_esc(p)}</li>" for p in vm.get("premises", [])) or "<li>(none listed)</li>"
    vr_json = json.dumps(verify_report, indent=2, sort_keys=True) if verify_report else "Run with `--verify` to embed live verification report."

    attrs = (
        f'data-cert-schema="{_esc(vm["schema"])}" '
        f'data-cert-status="{_esc(vm["status"])}" '
        f'data-cert-q-peak="{_esc(vm.get("Q_peak", ""))}" '
        f'data-cert-d-ticks="{_esc(vm.get("D_ticks", ""))}" '
        f'data-cert-v-qxd="{_esc(vm.get("V_QxD", ""))}" '
        f'data-cert-eps-total-sci="{_esc(vm.get("eps_total_sci", ""))}" '
        f'data-cert-input-sha256="{_esc(vm.get("input_sha256") or "")}"'
    )

    return f"""<!DOCTYPE html>
<html lang="en" {attrs}>
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{_esc(title)} — BootLoops FTQC Receipt Inspector</title>
<style>
  :root {{ --bg:#f8fafc; --card:#ffffff; --ink:#0f172a; --muted:#475569; --bd:#cbd5e1; --acc:#2563eb; }}
  body {{ margin:0; font-family: system-ui, -apple-system, sans-serif; background:var(--bg); color:var(--ink); }}
  header {{ background:#0f172a; color:#f8fafc; padding:16px 24px; display:flex; justify-content:space-between; align-items:center; }}
  header h1 {{ margin:0; font-size:18px; }}
  .tabs {{ display:flex; gap:8px; padding:12px 24px; background:#e2e8f0; border-bottom:1px solid var(--bd); flex-wrap:wrap; }}
  .tab {{ padding:8px 14px; border-radius:6px; border:1px solid var(--bd); background:#fff; cursor:pointer; font-weight:600; font-size:13px; }}
  .tab.active {{ background:var(--acc); color:#fff; border-color:var(--acc); }}
  .panel {{ display:none; padding:20px 24px; max-width:1280px; margin:0 auto; }}
  .panel.active {{ display:block; }}
  .svg-wrap {{ background:#fff; border:1px solid var(--bd); border-radius:10px; padding:10px; overflow:auto; position:relative; }}
  .svg-wrap svg {{ max-width:100%; height:auto; transform-origin:top left; transition:transform 0.12s ease; }}
  .toolbar {{ display:flex; gap:8px; margin-bottom:10px; align-items:center; }}
  .btn {{ padding:6px 12px; border:1px solid var(--bd); border-radius:6px; background:#fff; cursor:pointer; font-size:12px; }}
  #tooltip {{ position:fixed; display:none; background:#0f172a; color:#f8fafc; padding:6px 10px; border-radius:6px; font-family:monospace; font-size:12px; pointer-events:none; z-index:999; }}
  table {{ width:100%; border-collapse:collapse; background:#fff; border:1px solid var(--bd); border-radius:8px; overflow:hidden; }}
  th, td {{ text-align:left; padding:10px 12px; border-bottom:1px solid #e2e8f0; font-size:13px; vertical-align:top; word-break:break-all; }}
  th {{ width:240px; background:#f1f5f9; color:#334155; }}
  pre {{ background:#0f172a; color:#e2e8f0; padding:14px; border-radius:8px; overflow:auto; font-size:12px; line-height:1.45; }}
  .warn {{ background:#fef2f2; border:1px solid #ef4444; color:#991b1b; padding:12px; border-radius:8px; margin-bottom:14px; }}
</style>
</head>
<body>
<header>
  <h1>{_esc(title)}</h1>
  <div style="font-family:monospace;font-size:12px;color:#94a3b8;">schema={_esc(vm['schema'])} · status={_esc(vm['status'])}</div>
</header>
<div class="tabs">
  <button class="tab active" onclick="showTab(0)">Overview Sheet</button>
  <button class="tab" onclick="showTab(1)">Exact Rationals &amp; Provenance</button>
  <button class="tab" onclick="showTab(2)">Premises &amp; Replay Command</button>
  <button class="tab" onclick="showTab(3)">Raw Receipt &amp; Spec JSON</button>
</div>

<div class="panel active" id="p0">
  <div class="toolbar">
    <button class="btn" onclick="zoom(1.25)">Zoom +</button>
    <button class="btn" onclick="zoom(0.8)">Zoom -</button>
    <button class="btn" onclick="resetZoom()">Reset</button>
    <span style="font-size:12px;color:#475569;">Hover space-time boxes for exact qubit &amp; tick ranges.</span>
  </div>
  <div class="svg-wrap" id="svgWrap">{svg_markup}</div>
</div>

<div class="panel" id="p1">
  <table>{exact_rows}</table>
</div>

<div class="panel" id="p2">
  {"<div class='warn'>Non-empty uncosted or assumed_contracts: " + _esc(vm.get('uncosted')) + " / " + _esc(vm.get('assumed_contracts')) + "</div>" if (vm.get('uncosted') or vm.get('assumed_contracts')) else ""}
  <h3>Declared Premises</h3>
  <ul>{premises_html}</ul>
  <h3>Reproducible Verification Command</h3>
  <pre id="replayCmd">{_esc(replay_cmd)}</pre>
  <button class="btn" onclick="navigator.clipboard && navigator.clipboard.writeText(document.getElementById('replayCmd').textContent)">Copy Command</button>
  <h3>Verification Report</h3>
  <pre>{_esc(vr_json)}</pre>
</div>

<div class="panel" id="p3">
  <h3>Receipt JSON</h3>
  <pre>{_esc(rec_display)}</pre>
  <h3>Spec JSON</h3>
  <pre>{_esc(spec_display)}</pre>
</div>

<div id="tooltip"></div>
<script>
let scale = 1;
function showTab(idx) {{
  document.querySelectorAll('.tab').forEach((el, i) => el.classList.toggle('active', i === idx));
  document.querySelectorAll('.panel').forEach((el, i) => el.classList.toggle('active', i === idx));
}}
function zoom(f) {{
  scale = Math.max(0.5, Math.min(4, scale * f));
  const svg = document.querySelector('#svgWrap svg');
  if (svg) svg.style.transform = 'scale(' + scale + ')';
}}
function resetZoom() {{ scale = 1; zoom(1); }}
const tip = document.getElementById('tooltip');
document.querySelectorAll('.st-box').forEach(box => {{
  box.addEventListener('mousemove', e => {{
    tip.textContent = box.getAttribute('data-tip') || '';
    tip.style.display = 'block';
    tip.style.left = (e.clientX + 12) + 'px';
    tip.style.top = (e.clientY + 12) + 'px';
  }});
  box.addEventListener('mouseleave', () => {{ tip.style.display = 'none'; }});
}});
</script>
</body>
</html>
"""
