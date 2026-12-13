"""Lower canonical `ftqc_cert_ir-1` to BootLoops `algorithm-cert` `spec.json`."""

from __future__ import annotations

import hashlib
from pathlib import Path
from typing import Any

from .types import RESERVED_SPEC_EXTRAS_KEYS
from .units import reject_floats


def _load_qasm_for_ir(ir_doc: dict[str, Any], entry_dir: Path | None, qasm_text: str | None) -> str | None:
    if qasm_text is not None:
        return qasm_text
    qspec = ir_doc.get("qasm")
    if not isinstance(qspec, dict) or not qspec.get("path") or entry_dir is None:
        return None
    root = entry_dir.resolve()
    qpath = root.joinpath(str(qspec["path"])).resolve()
    try:
        qpath.relative_to(root)
    except ValueError:
        raise ValueError(f"SANDBOX-FORBIDDEN: relative path {qspec['path']!r} escapes entry directory") from None
    if not qpath.is_file():
        raise ValueError(f"MISSING-EXTERNAL-FILE: qasm path {qspec['path']!r} missing")
    qbytes = qpath.read_bytes()
    actual_sha = hashlib.sha256(qbytes).hexdigest()
    if qspec.get("sha256") and qspec["sha256"] != actual_sha:
        raise ValueError(f"HASH-MISMATCH: qasm_ref sha256 {qspec['sha256']!r} != {actual_sha!r}")
    return qbytes.decode("utf-8")


def lower_ir_to_spec(
    ir_doc: dict[str, Any],
    *,
    entry_dir: Path | None = None,
    qasm_text: str | None = None,
) -> dict[str, Any]:
    """Lower `ftqc_cert_ir-1` deterministically into BootLoops `algorithm-cert` JSON spec."""
    reject_floats(ir_doc, "ir")
    meta = ir_doc["metadata"]
    prob = ir_doc["problem"]
    arch = ir_doc["architecture"]
    sched = dict(ir_doc["schedule"])
    lmap = ir_doc.get("lowering")

    spec: dict[str, Any] = {
        "kind": "algorithm-cert",
        "algorithm": meta["algorithm"],
        "interface": meta["interface"],
        "calls": int(meta.get("calls", 1)),
        "closed_box": bool(meta.get("closed_box", True)),
        "noise_model": meta["noise_model"],
        "p": meta["p"],
        "hardware": meta["hardware"],
        "connectivity": meta["connectivity"],
        "intrinsic": prob["intrinsic"],
        "target_eps": meta["target_eps"],
        "strict_less": bool(meta.get("strict_less", False)),
        "schedule": sched,
    }
    if meta.get("noise_rates") is not None:
        spec["noise_rates"] = meta["noise_rates"]
    if meta.get("schema_version") is not None:
        spec["schema_version"] = int(meta["schema_version"])
    if meta.get("strict_competition") is not None:
        spec["strict_competition"] = bool(meta["strict_competition"])
    if meta.get("cert_schema") is not None:
        spec["cert_schema"] = meta["cert_schema"]
    if meta.get("require_zero_wait"):
        spec["require_zero_wait"] = True
    if meta.get("provenance") is not None:
        spec["provenance"] = meta["provenance"]
    if meta.get("premises") is not None:
        spec["premises"] = meta["premises"]
    if meta.get("emit_division_in_spec"):
        if meta.get("division_name") is not None:
            spec["division_name"] = meta["division_name"]
        if meta.get("division_id") is not None:
            spec["division_id"] = meta["division_id"]
    if meta.get("emit_empty_contracts"):
        spec["uncosted"] = []
        spec["assumed_contracts"] = []
    if meta.get("window_binding") is not None:
        spec["window_binding"] = meta["window_binding"]
    if meta.get("strict_netlist") is not None:
        spec["strict_netlist"] = bool(meta["strict_netlist"])

    qspec = ir_doc.get("qasm")
    logical_checks: list[dict[str, Any]] = []
    if isinstance(qspec, dict):
        qtxt = _load_qasm_for_ir(ir_doc, entry_dir, qasm_text)
        chk: dict[str, Any] = {"kind": str(qspec.get("kind", "qasm3-arith"))}
        if qspec.get("name"):
            chk["name"] = qspec["name"]
        ps = qspec.get("problem_spec") or prob.get("problem_spec")
        if ps is not None:
            chk["problem_spec"] = ps
        if qtxt is not None:
            chk["qasm3"] = qtxt
        for ek, ev in (qspec.get("spec_extras") or {}).items():
            if str(ek) in RESERVED_SPEC_EXTRAS_KEYS:
                raise ValueError(f"SPEC-EXTRAS-RESERVED-KEY: forbidden key {ek!r} in qasm.spec_extras")
            chk[ek] = ev
        logical_checks.append(chk)
        for extra_chk in qspec.get("extra_checks") or []:
            logical_checks.append(extra_chk)
    spec["logical_checks"] = logical_checks

    if arch["mode"] == "legacy-engine":
        if sched.get("mode") != "native-study":
            ft_bound = dict(arch["ft_bound"])
            ft_bound["engine"] = arch["engine"]
            spec["ft_bound"] = ft_bound
        if lmap is not None:
            spec["lowering_map"] = _strip_ir_lowering(lmap)
    elif arch["mode"] == "composed-zones":
        lmap_clean = _strip_ir_lowering(lmap) if lmap is not None else {}
        if "block_packing" not in lmap_clean:
            req_k = sum(int(z["n_blocks"]) * int(z["k_block"]) for z in arch["zones"])
            max_k = max(int(z["k_block"]) for z in arch["zones"])
            n_blk = sum(int(z["n_blocks"]) for z in arch["zones"])
            lmap_clean["block_packing"] = {
                "required_logical_qubits": max(1, req_k),
                "k_block": max_k,
                "n_blocks": n_blk,
            }
        # Ensure lowering_map.block_packing aligns with zone block totals for _audit_lowering_v4
        if lmap_clean.get("live_duration_ticks") is None:
            lmap_clean["live_duration_ticks"] = int(sched["D_ticks"])
        spec["schema_version"] = 4
        spec["strict_competition"] = True
        spec["cert_schema"] = "ftqc_algo_cert-4"
        spec["lowering_map"] = lmap_clean
        pipe_q = int(lmap_clean.get("pipeline_buffer_qubits", 0))
        spec["ft_bound"] = {
            "engine": "composed-zones",
            "connectivity": meta["connectivity"],
            "zones": arch["zones"],
            "factories": arch["factories"],
            "bridges": arch["bridges"],
            "consumed_resources": arch["consumed_resources"],
            "pipeline_buffer_qubits": pipe_q,
            "reserved_barrier_qubits": int(lmap_clean.get("reserved_barrier_qubits", 0)),
            "live_duration_ticks": int(lmap_clean["live_duration_ticks"]),
        }
        if meta.get("division_name") is not None:
            spec["ft_bound"]["division_name"] = meta["division_name"]
        if meta.get("division_id") is not None:
            spec["ft_bound"]["division_id"] = meta["division_id"]
        if bool(meta.get("exhibition", False)):
            spec["ft_bound"]["exhibition"] = True
    else:
        raise ValueError(f"UNKNOWN-ARCH-MODE: {arch['mode']!r}")

    reject_floats(spec, "spec")
    return spec


def _strip_ir_lowering(lmap: dict[str, Any]) -> dict[str, Any]:
    out = dict(lmap)
    extras = out.pop("extras", None)
    if out.get("nonclifford_op_ticks") is None:
        out.pop("nonclifford_op_ticks", None)
    if out.get("min_logical_depth_ticks") is None:
        out.pop("min_logical_depth_ticks", None)
    if out.get("live_duration_ticks") is None:
        out.pop("live_duration_ticks", None)
    if out.get("window_ticks") is None:
        out.pop("window_ticks", None)
    if not out.get("window_ticks_certified"):
        out.pop("window_ticks_certified", None)
    for opt_k in ("pipeline_depth", "pipeline_buffer_qubits", "contended_buffer_qubits_per_stage"):
        if out.get(opt_k) is None:
            out.pop(opt_k, None)
    if out.get("magic_templates") is None:
        out.pop("magic_templates", None)
    if out.get("placed_windows") is None:
        out.pop("placed_windows", None)
    if out.get("reserved_barrier_qubits") is None:
        out.pop("reserved_barrier_qubits", None)
    if out.get("netlist_audit") is None:
        out.pop("netlist_audit", None)
    if out.get("block_packing") is None:
        out.pop("block_packing", None)
    out.pop("omit_spectator_idles", None)
    if isinstance(extras, dict):
        for k, v in extras.items():
            out[k] = v
    return out
