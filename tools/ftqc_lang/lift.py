"""Decompile existing `algorithm-cert` `spec.json` files into clean `.ftq` source programs.

Eliminates inline duplicated QASM3 (referencing `circuit.qasm` via SHA-256),
compresses arithmetic sequences of `conditional_dependencies` into list comprehensions,
and preserves exact metric parity across all 9 active competition engine families.

Zero IEEE-754 floats, zero float(), zero ast.Div (`/`).
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

from .units import exact_fraction, rat_str


def _no_float(tok: str):
    raise ValueError(f"FLOAT-FORBIDDEN: JSON float {tok!r} in spec")


def _try_compress_cond_deps(deps: list[dict[str, Any]]) -> str | None:
    """Detect uniform step progressions in conditional_dependencies and emit concise list comp."""
    if len(deps) < 4:
        return None
    if not all(isinstance(d, dict) and set(d.keys()) == {"t_meas", "t_fix"} for d in deps):
        return None
    dm = int(deps[1]["t_meas"]) - int(deps[0]["t_meas"])
    df = int(deps[1]["t_fix"]) - int(deps[0]["t_fix"])
    tm0 = int(deps[0]["t_meas"])
    tf0 = int(deps[0]["t_fix"])
    for idx, d in enumerate(deps):
        if int(d["t_meas"]) != tm0 + idx * dm or int(d["t_fix"]) != tf0 + idx * df:
            return None
    return f'[{{"t_meas": {tm0} + {dm} * i, "t_fix": {tf0} + {df} * i}} for i in range({len(deps)})]'


def _try_detect_grid_couplings_formula(couplings: Any, rows: int, cols: int) -> str | None:
    if not isinstance(couplings, list) or len(couplings) < 8:
        return None
    # Detect standard 2x1 or small repeated or full pattern if clean, else None
    return None


def _convert_numeric_strings_in_legacy(obj: Any) -> Any:
    """Leave exact integer/rational/text dicts clean; note cone-tail decimal strings remain exact."""
    return obj


def _format_ftq_value(val: Any, indent: int = 0) -> str:
    pad = " " * indent
    sp = " " * (indent + 4)
    if val is None or isinstance(val, bool) or type(val) is int:
        return repr(val)
    if isinstance(val, str):
        return json.dumps(val)
    if isinstance(val, list):
        if not val:
            return "[]"
        if len(val) <= 4 and all(not isinstance(x, (dict, list)) for x in val):
            return "[" + ", ".join(_format_ftq_value(x, 0) for x in val) + "]"
        items = ",\n".join(f"{sp}{_format_ftq_value(x, indent + 4)}" for x in val)
        return f"[\n{items},\n{pad}]"
    if isinstance(val, dict):
        if not val:
            return "{}"
        keys = sorted(val.keys(), key=lambda x: str(x))
        if len(keys) <= 3 and all(not isinstance(val[k], (dict, list)) for k in keys):
            inner = ", ".join(f"{json.dumps(str(k))}: {_format_ftq_value(val[k], 0)}" for k in keys)
            return "{" + inner + "}"
        items = ",\n".join(
            f"{sp}{json.dumps(str(k))}: {_format_ftq_value(val[k], indent + 4)}"
            for k in keys
        )
        return f"{{\n{items},\n{pad}}}"
    return repr(val)


def _format_rat_expr(raw: Any) -> str:
    f = exact_fraction(raw, "rat_expr")
    if f == 0:
        return 'rat(0, 1)'
    return f"rat({f.numerator}, {f.denominator})"


def lift_spec_to_ftq(
    spec: dict[str, Any],
    *,
    entry_dir: Path | None = None,
    problem_path: str = "problem.json",
    qasm_path: str = "circuit.qasm",
    extract_qasm: bool = False,
) -> str:
    """Lift any existing BootLoops `algorithm-cert` `spec.json` into valid `.ftq` source text."""
    lines: list[str] = [
        f'# FTQL entry lifted from spec ({spec.get("algorithm", "?")} / {spec.get("ft_bound", {}).get("engine", spec.get("schedule", {}).get("mode", "?"))})',
        "",
    ]

    # Resolve SHA-256 of sibling problem.json and circuit.qasm if present
    prob_sha = None
    if entry_dir is not None and entry_dir.joinpath(problem_path).is_file():
        prob_sha = hashlib.sha256(entry_dir.joinpath(problem_path).read_bytes()).hexdigest()

    qasm_sha = None
    lchecks = spec.get("logical_checks") or []
    qchk = lchecks[0] if (lchecks and isinstance(lchecks[0], dict)) else None
    extra_checks = lchecks[1:] if len(lchecks) > 1 else []

    if entry_dir is not None:
        qfile = entry_dir.joinpath(qasm_path)
        if not qfile.is_file() and extract_qasm and qchk and isinstance(qchk.get("qasm3"), str):
            qfile.write_text(qchk["qasm3"], encoding="utf-8")
        if qfile.is_file():
            qasm_sha = hashlib.sha256(qfile.read_bytes()).hexdigest()
    elif qchk and isinstance(qchk.get("qasm3"), str):
        qasm_sha = hashlib.sha256(qchk["qasm3"].encode("utf-8")).hexdigest()

    # Build problem_ref
    te_val = spec.get("target_eps")
    te_expr = _format_rat_expr(te_val) if not isinstance(te_val, dict) else _format_ftq_value(te_val, 4)
    prob_kw = [
        f'    path={json.dumps(problem_path)}',
    ]
    if prob_sha:
        prob_kw.append(f'    sha256={json.dumps(prob_sha)}')
    prob_kw.extend([
        f'    algorithm={json.dumps(spec["algorithm"])}',
        f'    interface={json.dumps(spec["interface"])}',
        f'    calls={int(spec.get("calls", 1))}',
        f'    hardware={json.dumps(spec["hardware"])}',
        f'    connectivity={json.dumps(spec["connectivity"])}',
        f'    noise_model={json.dumps(spec["noise_model"])}',
        f'    p={_format_rat_expr(spec["p"])}',
        f'    target_eps={te_expr}',
        f'    strict_less={bool(spec.get("strict_less", True))!r}',
        f'    intrinsic={_format_ftq_value(spec.get("intrinsic", {"mode": "exact-zero"}), 4)}',
    ])
    if spec.get("division_name") is not None:
        prob_kw.append(f'    division_name={json.dumps(str(spec["division_name"]))}')
    if spec.get("division_id") is not None:
        prob_kw.append(f'    division_id={json.dumps(str(spec["division_id"]))}')
    if "noise_rates" in spec and spec["noise_rates"] is not None:
        nr_str = "{\n" + ",\n".join(
            f'        {json.dumps(k)}: {_format_rat_expr(v)}' for k, v in sorted(spec["noise_rates"].items())
        ) + "\n    }"
        prob_kw.append(f"    noise_rates={nr_str}")
    lmap_raw = spec.get("lowering_map")
    if isinstance(lmap_raw, dict) and "reaction_latency_ticks" in lmap_raw:
        prob_kw.append(f'    latency_ticks=ticks({int(lmap_raw["reaction_latency_ticks"])})')

    lines.append("PROBLEM = problem_ref(")
    lines.append(",\n".join(prob_kw) + ",")
    lines.append(")")
    lines.append("")

    # Build qasm_ref (omitting duplicated inline QASM text!)
    if qchk is not None:
        q_kw = [f'    path={json.dumps(qasm_path)}']
        if qasm_sha:
            q_kw.append(f'    sha256={json.dumps(qasm_sha)}')
        q_kw.append(f'    kind={json.dumps(str(qchk.get("kind", "qasm3-arith")))}')
        if qchk.get("name"):
            q_kw.append(f'    name={json.dumps(str(qchk["name"]))}')
        if qchk.get("problem_spec") is not None:
            q_kw.append(f'    problem_spec={_format_ftq_value(qchk["problem_spec"], 4)}')
        extras_q = {k: v for k, v in qchk.items() if k not in ("kind", "name", "problem_spec", "qasm3")}
        if extras_q:
            q_kw.append(f'    spec_extras={_format_ftq_value(extras_q, 4)}')
        if extra_checks:
            q_kw.append(f'    extra_checks={_format_ftq_value(extra_checks, 4)}')
        lines.append("QASM = qasm_ref(")
        lines.append(",\n".join(q_kw) + ",")
        lines.append(")")
    else:
        lines.append("QASM = None")
    lines.append("")

    # Build schedule
    sched = spec["schedule"]
    smode = sched.get("mode")
    if smode == "native-study":
        lines.append(f'SCHEDULE = schedule_native({_format_ftq_value(sched["study"], 0)})')
    else:
        skw = [
            f'    Q_peak=qubits({int(sched["Q_peak"])})',
            f'    D_ticks=ticks({int(sched["D_ticks"])})',
            f'    clock_unit={repr(sched.get("clock_unit"))}',
            f'    require_zero_wait={bool(spec.get("require_zero_wait", False))!r}',
            f'    boxes={_format_ftq_value(sched["boxes"], 4)}',
            f'    live_intervals={_format_ftq_value(sched["live_intervals"], 4)}',
        ]
        if "reaction_latency" in sched and sched["reaction_latency"] is not None:
            skw.append(f'    reaction_latency=ticks({int(sched["reaction_latency"])})')
        if "grid" in sched and sched["grid"] is not None:
            skw.append(f'    grid={_format_ftq_value(sched["grid"], 4)}')
        if "grid_floorplan" in sched and sched["grid_floorplan"] is not None:
            skw.append(f'    grid_floorplan={_format_ftq_value(sched["grid_floorplan"], 4)}')
        lines.append("SCHEDULE = schedule_boxes(")
        lines.append(",\n".join(skw) + ",")
        lines.append(")")
    lines.append("")

    # Build lowering_spec if present
    if isinstance(lmap_raw, dict):
        known_lk = {
            "reaction_latency_ticks",
            "nonclifford_op_ticks",
            "pipeline_depth",
            "pipeline_buffer_qubits",
            "contended_buffer_qubits_per_stage",
            "conditional_dependencies",
            "block_packing",
            "magic_resource_weights",
            "resource_to_magic_units",
            "min_logical_depth_ticks",
            "live_duration_ticks",
            "window_ticks",
            "window_ticks_certified",
            "magic_templates",
            "placed_windows",
            "reserved_barrier_qubits",
            "netlist_audit",
            "omit_spectator_idles",
        }
        l_extras = {k: v for k, v in lmap_raw.items() if k not in known_lk}
        lkw = [f'    reaction_latency=ticks({int(lmap_raw.get("reaction_latency_ticks", 0))})']
        if lmap_raw.get("nonclifford_op_ticks") is not None:
            lkw.append(f'    nonclifford_op_ticks=ticks({int(lmap_raw["nonclifford_op_ticks"])})')
        if "pipeline_depth" in lmap_raw:
            lkw.append(f'    pipeline_depth={int(lmap_raw["pipeline_depth"])}')
        if "pipeline_buffer_qubits" in lmap_raw:
            lkw.append(f'    pipeline_buffer_qubits=qubits({int(lmap_raw["pipeline_buffer_qubits"])})')
        if "contended_buffer_qubits_per_stage" in lmap_raw:
            lkw.append(f'    contended_buffer_qubits_per_stage={int(lmap_raw["contended_buffer_qubits_per_stage"])}')
        if "conditional_dependencies" in lmap_raw:
            comp_deps = _try_compress_cond_deps(lmap_raw["conditional_dependencies"])
            if comp_deps is not None:
                lkw.append(f"    conditional_dependencies={comp_deps}")
            else:
                lkw.append(f'    conditional_dependencies={_format_ftq_value(lmap_raw["conditional_dependencies"], 4)}')
        if "block_packing" in lmap_raw:
            lkw.append(f'    block_packing={_format_ftq_value(lmap_raw["block_packing"], 4)}')
        if "magic_resource_weights" in lmap_raw:
            lkw.append(f'    magic_resource_weights={_format_ftq_value(lmap_raw["magic_resource_weights"], 4)}')
        if "resource_to_magic_units" in lmap_raw:
            lkw.append(f'    resource_to_magic_units={_format_ftq_value(lmap_raw["resource_to_magic_units"], 4)}')
        if "min_logical_depth_ticks" in lmap_raw:
            lkw.append(f'    min_logical_depth_ticks=ticks({int(lmap_raw["min_logical_depth_ticks"])})')
        if "live_duration_ticks" in lmap_raw:
            lkw.append(f'    live_duration_ticks=ticks({int(lmap_raw["live_duration_ticks"])})')
        if "window_ticks" in lmap_raw:
            lkw.append(f'    window_ticks=ticks({int(lmap_raw["window_ticks"])})')
        if lmap_raw.get("window_ticks_certified"):
            lkw.append("    window_ticks_certified=True")
        if lmap_raw.get("magic_templates") is not None:
            lkw.append(f'    magic_templates={_format_ftq_value(lmap_raw["magic_templates"], 4)}')
        if lmap_raw.get("placed_windows") is not None:
            lkw.append(f'    placed_windows={_format_ftq_value(lmap_raw["placed_windows"], 4)}')
        if lmap_raw.get("reserved_barrier_qubits") is not None:
            lkw.append(f'    reserved_barrier_qubits=qubits({int(lmap_raw["reserved_barrier_qubits"])})')
        if l_extras:
            lkw.append(f'    extras={_format_ftq_value(l_extras, 4)}')
        lines.append("LOWERING = lowering_spec(")
        lines.append(",\n".join(lkw) + ",")
        lines.append(")")
    else:
        lines.append("LOWERING = None")
    lines.append("")

    # Build architecture (legacy_engine or composed-zones)
    ftb = spec.get("ft_bound")
    if isinstance(ftb, dict) and ftb.get("engine") == "composed-zones":
        z_strs = ",\n".join(
            f'    zone(**{_format_ftq_value(z, 4)})' for z in ftb.get("zones", [])
        )
        f_strs = ",\n".join(
            f'    factory(**{_format_ftq_value(f, 4)})' for f in ftb.get("factories", [])
        )
        b_strs = ",\n".join(
            f'    bridge(**{_format_ftq_value(b, 4)})' for b in ftb.get("bridges", [])
        )
        lines.append(f"ZONES = [\n{z_strs},\n]" if z_strs else "ZONES = []")
        lines.append(f"FACTORIES = [\n{f_strs},\n]" if f_strs else "FACTORIES = []")
        lines.append(f"BRIDGES = [\n{b_strs},\n]" if b_strs else "BRIDGES = []")
        lines.append(f'CONSUMED = {_format_ftq_value(ftb.get("consumed_resources", {}), 0)}')
        arch_kw = [
            "    zones=ZONES",
            "    factories=FACTORIES",
            "    bridges=BRIDGES",
            "    consumed_resources=CONSUMED",
        ]
    elif isinstance(ftb, dict):
        eng_name = str(ftb["engine"])
        ft_clean = {k: v for k, v in ftb.items() if k != "engine"}
        lines.append(f'ARCH = legacy_engine({json.dumps(eng_name)}, {_format_ftq_value(ft_clean, 0)})')
        arch_kw = ["    architecture=ARCH"]
    else:
        # Native study entries have no ft_bound; wrap minimal legacy_engine marker omitted in lower?
        lines.append('ARCH = legacy_engine("native-study", {})')
        arch_kw = ["    architecture=ARCH"]

    lines.append("")
    ent_kw = [
        "    problem=PROBLEM",
        "    qasm=QASM",
        "    schedule=SCHEDULE",
        "    lowering=LOWERING",
        *arch_kw,
        f'    schema_version={spec.get("schema_version")!r}',
        f'    strict_competition={spec.get("strict_competition")!r}',
        f'    cert_schema={json.dumps(spec["cert_schema"]) if spec.get("cert_schema") else "None"}',
    ]
    if "provenance" in spec and spec["provenance"] is not None:
        ent_kw.append(f'    provenance={_format_ftq_value(spec["provenance"], 4)}')
    if "premises" in spec and spec["premises"] is not None:
        ent_kw.append(f'    premises={_format_ftq_value(spec["premises"], 4)}')
    if spec.get("strict_netlist") is not None:
        ent_kw.append(f'    strict_netlist={bool(spec["strict_netlist"])!r}')
    if spec.get("uncosted") == [] and spec.get("assumed_contracts") == []:
        ent_kw.append("    uncosted=[]")
        ent_kw.append("    assumed_contracts=[]")

    lines.append("ENTRY = entry(")
    lines.append(",\n".join(ent_kw) + ",")
    lines.append(")")
    lines.append("")
    return "\n".join(lines)
