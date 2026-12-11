"""Canonical Core IR (`ftqc_cert_ir-1`) builder and cryptographic hash verifier."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any

from .ast_sandbox import eval_ftq_source
from .netlist_checker import verify_placed_netlist, windows_from_netlist
from .scheduler import compile_and_verify_schedule_and_lowering
from .types import (
    barrier,
    bridge,
    entry,
    factory,
    legacy_engine,
    lowering_spec,
    magic_template,
    normalize_exact,
    placed_window,
    problem_ref,
    qasm_ref,
    schedule_boxes,
    schedule_native,
    schedule_pooled,
    schedule_waves,
    windows_from_netlist_spec,
    zone,
)
from .units import exact_fraction, rat_str, reject_floats


def _no_float(tok: str):
    raise ValueError(f"FLOAT-FORBIDDEN: JSON float token {tok!r} is forbidden")


def canonical_json(obj: Any) -> str:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False)


def sha256_obj(obj: Any) -> str:
    return hashlib.sha256(canonical_json(obj).encode("utf-8")).hexdigest()


def _resolve_entry_file(entry_dir: Path, rel_path: str) -> Path:
    root = entry_dir.resolve()
    cand = root.joinpath(rel_path).resolve()
    try:
        cand.relative_to(root)
    except ValueError:
        raise ValueError(f"SANDBOX-FORBIDDEN: relative path {rel_path!r} escapes entry directory") from None
    if not cand.is_file():
        raise ValueError(f"MISSING-EXTERNAL-FILE: {rel_path!r} not found under {root}")
    return cand


def _resolve_problem_and_qasm(
    raw_entry: dict[str, Any],
    *,
    entry_dir: Path | None,
    problem_override: dict[str, Any] | None,
    qasm_override: str | None,
) -> tuple[dict[str, Any], str | None]:
    prob = dict(raw_entry["problem"])
    prob_disk: dict[str, Any] | None = dict(problem_override) if problem_override is not None else None
    if prob_disk is None and entry_dir is not None and prob.get("path"):
        root = entry_dir.resolve()
        ppath = root.joinpath(str(prob["path"])).resolve()
        try:
            ppath.relative_to(root)
        except ValueError:
            raise ValueError(f"SANDBOX-FORBIDDEN: relative path {prob['path']!r} escapes entry directory") from None
        if ppath.is_file():
            raw_bytes = ppath.read_bytes()
            actual_sha = hashlib.sha256(raw_bytes).hexdigest()
            loaded = json.loads(raw_bytes.decode("utf-8"), parse_float=_no_float)
            obj_sha = sha256_obj(loaded)
            if prob.get("sha256") and prob["sha256"] not in (actual_sha, obj_sha):
                raise ValueError(f"HASH-MISMATCH: problem_ref sha256 {prob['sha256']!r} != file {actual_sha!r} / obj {obj_sha!r}")
            prob_disk = loaded
            if prob.get("sha256") is None:
                prob["sha256"] = actual_sha
        elif prob.get("sha256"):
            raise ValueError(f"MISSING-EXTERNAL-FILE: pinned problem.json {prob['path']!r} missing")

    if prob_disk is not None:
        reject_floats(prob_disk, "problem")
        if prob.get("sha256") and problem_override is not None:
            raw_obj_sha = sha256_obj(prob_disk)
            if prob["sha256"] != raw_obj_sha and entry_dir is None:
                # Allow either canonical JSON sha256 or raw file sha256 when entry_dir present
                raise ValueError(f"HASH-MISMATCH: problem sha256 {prob['sha256']!r} != {raw_obj_sha!r}")
        for key in (
            "algorithm",
            "interface",
            "calls",
            "hardware",
            "connectivity",
            "noise_model",
            "strict_less",
            "latency_ticks",
            "division_name",
            "division_id",
        ):
            if prob.get(key) is not None and key in prob_disk and prob[key] != prob_disk[key]:
                raise ValueError(f"PROBLEM-MISMATCH: inline problem_ref.{key}={prob[key]!r} != pinned {prob_disk[key]!r}")
            if prob.get(key) is None and key in prob_disk:
                prob[key] = prob_disk[key]
        if "p" in prob_disk:
            p_disk = exact_fraction(prob_disk["p"], "problem.p")
            if prob.get("p") is not None and exact_fraction(prob["p"], "problem_ref.p") != p_disk:
                raise ValueError(f"PROBLEM-MISMATCH: inline problem_ref.p={prob['p']!r} != pinned {prob_disk['p']!r}")
            if prob.get("p") is None:
                prob["p"] = rat_str(p_disk)
        if "noise_rates" in prob_disk:
            nr_disk = {k: exact_fraction(v, f"problem.noise_rates.{k}") for k, v in prob_disk["noise_rates"].items()}
            if prob.get("noise_rates") is not None:
                nr_in = {k: exact_fraction(v, f"problem_ref.noise_rates.{k}") for k, v in prob["noise_rates"].items()}
                if nr_in != nr_disk:
                    raise ValueError("PROBLEM-MISMATCH: inline problem_ref.noise_rates != pinned problem.noise_rates")
            else:
                prob["noise_rates"] = {k: rat_str(v) for k, v in nr_disk.items()}
        if "target_eps" in prob_disk:
            te = prob_disk["target_eps"]
            norm_te = normalize_exact(te, "problem.target_eps") if isinstance(te, dict) else rat_str(exact_fraction(te, "problem.target_eps"))
            if prob.get("target_eps") is not None:
                norm_in = normalize_exact(prob["target_eps"], "problem_ref.target_eps") if isinstance(prob["target_eps"], dict) else rat_str(exact_fraction(prob["target_eps"], "problem_ref.target_eps"))
                if norm_in != norm_te:
                    raise ValueError(f"PROBLEM-MISMATCH: inline problem_ref.target_eps={norm_in!r} != pinned {norm_te!r}")
            else:
                prob["target_eps"] = norm_te
        if prob.get("intrinsic") is None:
            prob["intrinsic"] = prob_disk.get("intrinsic_spec", {"mode": "exact-zero"})
        if prob.get("problem_spec") is None and "problem_spec" in prob_disk:
            prob["problem_spec"] = prob_disk["problem_spec"]
    if prob.get("intrinsic") is None:
        prob["intrinsic"] = {"mode": "exact-zero"}

    qasm_text: str | None = qasm_override
    qspec = raw_entry.get("qasm")
    if qasm_text is None and qspec is not None and entry_dir is not None and qspec.get("path"):
        qpath = _resolve_entry_file(entry_dir, str(qspec["path"]))
        qbytes = qpath.read_bytes()
        qsha = hashlib.sha256(qbytes).hexdigest()
        if qspec.get("sha256") and qspec["sha256"] != qsha:
            raise ValueError(f"HASH-MISMATCH: qasm_ref sha256 {qspec['sha256']!r} != file {qsha!r}")
        qasm_text = qbytes.decode("utf-8")
        if qspec.get("sha256") is None:
            qspec["sha256"] = qsha

    return prob, qasm_text



def _derive_netlist_oracle_constraints(zones_list: list[dict[str, Any]]) -> tuple[dict[str, int], dict[int, int], dict[int, int]]:
    """Extract conservative oracle active window_ticks floors & per-block zone distance/stride."""
    oracle_min: dict[str, int] = {}
    dist_by_blk: dict[int, int] = {}
    stride_by_blk: dict[int, int] = {}
    reg_lookup = None
    try:
        from ftqc import registry as ftqc_reg
        reg_lookup = ftqc_reg
    except Exception:
        reg_lookup = None
    aft_zones = [z for z in zones_list if isinstance(z, dict) and z.get("kind") == "aft_lop_cw"]
    blk_off = 0
    for z in zones_list:
        if not isinstance(z, dict):
            continue
        zk = str(z.get("kind", ""))
        nb = int(z.get("n_blocks", 1) or 1)
        zd = z.get("distance")
        pb = z.get("physical_qubits_per_block")
        wins = z.get("windows") or z.get("terms") or []
        if zk == "surface_peierls" and not aft_zones and not any(
            isinstance(zz, dict) and zz.get("kind") in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert")
            for zz in zones_list
        ):
            sp_min = 6 * int(zd or 3)
            r_vals = [int(w.get("rounds", zd or 3)) for w in wins if isinstance(w, dict)]
            if r_vals:
                sp_min = 6 * min(r_vals)
            oracle_min["surface_peierls"] = max(oracle_min.get("surface_peierls", 0), sp_min)
            oracle_min["surface_lop"] = max(oracle_min.get("surface_lop", 0), sp_min)
        elif zk == "surface_peierls":
            sp_min = 6 * int(zd or 3)
            r_vals = [int(w.get("rounds", zd or 3)) for w in wins if isinstance(w, dict)]
            if r_vals:
                sp_min = 6 * min(r_vals)
            oracle_min["surface_peierls"] = max(oracle_min.get("surface_peierls", 0), sp_min)
        elif zk == "aft_lop_cw":
            cx_wt = 0
            d_z = int(zd or 3)
            st_z = int(pb or 0)
            for w in wins:
                if not isinstance(w, dict):
                    continue
                rid = w.get("registry_id")
                role = str(w.get("role", ""))
                wt_w = w.get("window_ticks")
                if rid and reg_lookup is not None and reg_lookup.has_active_registry():
                    try:
                        _ent_p, entry_p, _sha_p = reg_lookup._verify_entry_digest(str(rid), w.get("registry_sha256"))
                        res_p = entry_p.get("result", entry_p)
                        if "window_ticks" in res_p:
                            wt_w = int(res_p["window_ticks"])
                        if "d_circ" in res_p:
                            d_z = max(d_z, int(res_p["d_circ"]))
                        elif "distance" in res_p:
                            d_z = max(d_z, int(res_p["distance"]))
                        if "physical_qubits_per_block" in res_p:
                            st_z = max(st_z, int(res_p["physical_qubits_per_block"]))
                    except Exception:
                        pass
                if wt_w is not None and role in ("cnot", "cx", "active"):
                    cx_wt = max(cx_wt, int(wt_w))
            if cx_wt > 0:
                oracle_min["role:cnot"] = max(oracle_min.get("role:cnot", 0), cx_wt)
                oracle_min["surface_lop"] = max(oracle_min.get("surface_lop", 0), cx_wt)
            for bi in range(blk_off, blk_off + nb):
                dist_by_blk[bi] = max(dist_by_blk.get(bi, 0), d_z)
                if st_z > 0:
                    stride_by_blk[bi] = max(stride_by_blk.get(bi, 0), st_z)
            blk_off += nb
    return oracle_min, dist_by_blk, stride_by_blk


def eval_ftq_to_ir(
    source_text: str,
    *,
    entry_dir: Path | None = None,
    problem_override: dict[str, Any] | None = None,
    qasm_override: str | None = None,
) -> tuple[dict[str, Any], str | None]:
    """Evaluate `.ftq` source in the AST sandbox and compile into canonical `ftqc_cert_ir-1`."""
    from . import FTQL_VERSION, IR_SCHEMA

    api = {
        "problem_ref": problem_ref,
        "qasm_ref": qasm_ref,
        "zone": zone,
        "factory": factory,
        "bridge": bridge,
        "placed_window": placed_window,
        "barrier": barrier,
        "magic_template": magic_template,
        "windows_from_netlist": windows_from_netlist_spec,
        "schedule_waves": schedule_waves,
        "schedule_pooled": schedule_pooled,
        "schedule_boxes": schedule_boxes,
        "schedule_native": schedule_native,
        "lowering_spec": lowering_spec,
        "legacy_engine": legacy_engine,
        "entry": entry,
    }
    raw_entry = eval_ftq_source(source_text, extra_api=api)
    # Track whether division label came from .ftq itself vs inherited sibling problem.json
    prob_explicit_div = raw_entry["problem"].get("division_name") is not None or raw_entry["problem"].get("division_id") is not None
    prob, qasm_text = _resolve_problem_and_qasm(
        raw_entry,
        entry_dir=entry_dir,
        problem_override=problem_override,
        qasm_override=qasm_override,
    )
    if prob.get("problem_spec") is None and isinstance(raw_entry.get("qasm"), dict):
        prob["problem_spec"] = raw_entry["qasm"].get("problem_spec")

    arch_mode = raw_entry["architecture"]["mode"]
    strict_nl = raw_entry.get("strict_netlist")

    # R7 Division-label vs connectivity check (hard error in composed-zones / strict_netlist; flagged in unbound-legacy)
    div_lbl = str(prob.get("division_name") or prob.get("division_id") or "")
    legacy_flags: list[str] = []
    if div_lbl:
        low_div = div_lbl.lower()
        div_bad = (
            prob.get("connectivity") == "All-to-All" and ("2d-grid" in low_div or "2d_grid" in low_div or "grid surface" in low_div)
        ) or (prob.get("connectivity") == "2D-Grid" and "all-to-all" in low_div)
        if div_bad:
            if arch_mode == "composed-zones" or strict_nl is True:
                raise ValueError(
                    f"DIVISION-LABEL-MISMATCH: connectivity={prob.get('connectivity')!r} incompatible with division {div_lbl!r}"
                )
            legacy_flags.append(f"DIVISION-LABEL-MISMATCH:{div_lbl}")

    lcfg_in = dict(raw_entry["lowering"]) if isinstance(raw_entry.get("lowering"), dict) else None
    if lcfg_in is not None and isinstance(lcfg_in.get("placed_windows"), dict) and lcfg_in["placed_windows"].get("_ftql_kind") == "netlist_windows_auto":
        if qasm_text is None:
            raise ValueError("WINDOW-COVERAGE-GAP: windows_from_netlist requires pinned qasm3 circuit text")
        wcfg = lcfg_in["placed_windows"]
        mt_eff = wcfg.get("magic_templates") if wcfg.get("magic_templates") is not None else lcfg_in.get("magic_templates")
        if lcfg_in.get("magic_templates") is None and mt_eff is not None:
            lcfg_in["magic_templates"] = mt_eff
        synth = windows_from_netlist(
            qasm_text=qasm_text,
            magic_templates=mt_eff,
            max_support=int(wcfg["max_support"]),
            window_ticks_map=wcfg.get("window_ticks_map"),
            barrier_rounds=int(wcfg["barrier_rounds"]),
            barrier_ancilla_qubits=int(wcfg["barrier_ancilla_qubits"]),
            barrier_ticks=wcfg.get("barrier_ticks"),
            reaction_latency_ticks=int(wcfg.get("reaction_latency_ticks", lcfg_in.get("reaction_latency_ticks", 0))),
            reserved_barrier_qubits=(
                wcfg["reserved_barrier_qubits"]
                if wcfg.get("reserved_barrier_qubits") is not None
                else lcfg_in.get("reserved_barrier_qubits")
            ),
            default_cert_kind=wcfg.get("default_cert_kind"),
        )
        lcfg_in["placed_windows"] = synth["placed_windows"]
        if lcfg_in.get("reserved_barrier_qubits") is None:
            lcfg_in["reserved_barrier_qubits"] = synth["reserved_barrier_qubits"]

    schema_ver = raw_entry.get("schema_version")
    cert_schema = raw_entry.get("cert_schema")
    strict_v4 = bool(schema_ver == 4 or cert_schema == "ftqc_algo_cert-4" or raw_entry["architecture"]["mode"] == "composed-zones")
    strict_v3 = bool(strict_v4 or raw_entry.get("strict_competition", True) or schema_ver == 3 or cert_schema == "ftqc_algo_cert-3")
    req_zw = bool(raw_entry["schedule"].get("require_zero_wait", False))

    sched_out, lmap_out = compile_and_verify_schedule_and_lowering(
        sched_cfg=raw_entry["schedule"],
        lowering_cfg=lcfg_in,
        factories_decl=raw_entry["architecture"].get("factories", []),
        problem_meta=prob,
        qasm_text=qasm_text,
        strict_v3=strict_v3,
        strict_v4=strict_v4,
        require_zero_wait=req_zw,
    )

    arch_mode = raw_entry["architecture"]["mode"]
    strict_nl = raw_entry.get("strict_netlist")
    enforce_netlist = bool(strict_nl) or (
        isinstance(lmap_out, dict) and lmap_out.get("placed_windows") is not None
    ) or (arch_mode == "composed-zones" and strict_nl is not False and qasm_text is not None)

    window_binding = "unbound-legacy"
    if enforce_netlist:
        if qasm_text is None:
            raise ValueError("WINDOW-COVERAGE-GAP: strict_netlist requires pinned qasm3 netlist")
        if lmap_out is None:
            lmap_out = {"reaction_latency_ticks": 0, "omit_spectator_idles": False}
        pw = lmap_out.get("placed_windows") if isinstance(lmap_out.get("placed_windows"), list) else []
        act_boxes = [b for b in sched_out["boxes"] if b.get("kind") == "active"]
        act_span = (
            max(int(b["t_end"]) for b in act_boxes) - min(int(b["t_start"]) for b in act_boxes)
            if act_boxes
            else int(sched_out["D_ticks"])
        )
        bridges_nl = raw_entry["architecture"].get("bridges", [])
        res_bar = lmap_out.get("reserved_barrier_qubits")
        if res_bar is None:
            res_bar = sum(
                int(br.get("bridge_qubits", 0))
                for br in bridges_nl
                if br.get("kind") == "placement_b_knill"
            )
        res_br_q: int | None = None
        if arch_mode == "composed-zones":
            fac_q_nl = sum(
                int(b["q_end"]) - int(b["q_start"])
                for b in sched_out.get("boxes", [])
                if b.get("kind") == "factory"
            )
            zone_q_nl = sum(
                int(z.get("n_blocks", 1)) * int(z.get("physical_qubits_per_block") or 0)
                for z in raw_entry["architecture"].get("zones", [])
            )
            res_br_q = max(0, int(sched_out["Q_peak"]) - fac_q_nl - zone_q_nl - int(res_bar))
        oracle_min_wt, z_dist_blk, z_stride_blk = _derive_netlist_oracle_constraints(raw_entry["architecture"].get("zones", []))
        audit_nl = verify_placed_netlist(
            qasm_text=qasm_text,
            placed_windows=pw,
            magic_templates=lmap_out.get("magic_templates"),
            reaction_latency_ticks=int(lmap_out.get("reaction_latency_ticks", 0)),
            active_span_ticks=act_span,
            reserved_barrier_qubits=int(res_bar),
            bridges=bridges_nl,
            min_aft_windows_declared=(lmap_out.get("extras") or {}).get("min_aft_windows"),
            connectivity=prob.get("connectivity"),
            division_name=div_lbl or None,
            reserved_bridge_qubits=res_br_q,
            oracle_min_window_ticks=oracle_min_wt or None,
            zone_distance_by_block=z_dist_blk or None,
            zone_stride_by_block=z_stride_blk or None,
        )
        lmap_out["netlist_audit"] = audit_nl
        window_binding = "strict-placed"

    qasm_ir = None
    if raw_entry.get("qasm") is not None:
        qasm_ir = dict(raw_entry["qasm"])
        if qasm_ir.get("problem_spec") is None and prob.get("problem_spec") is not None:
            qasm_ir["problem_spec"] = prob["problem_spec"]

    src_sha = hashlib.sha256(source_text.encode("utf-8")).hexdigest()
    ir_core = {
        "schema": IR_SCHEMA,
        "ftql_version": FTQL_VERSION,
        "entry_source_sha256": src_sha,
        "metadata": normalize_exact({
            "algorithm": prob.get("algorithm"),
            "interface": prob.get("interface"),
            "calls": prob.get("calls", 1),
            "hardware": prob.get("hardware"),
            "connectivity": prob.get("connectivity"),
            "noise_model": prob.get("noise_model"),
            "p": prob.get("p"),
            "noise_rates": prob.get("noise_rates"),
            "target_eps": prob.get("target_eps"),
            "strict_less": prob.get("strict_less", True),
            "latency_ticks": prob.get("latency_ticks"),
            "schema_version": schema_ver,
            "strict_competition": raw_entry.get("strict_competition"),
            "cert_schema": cert_schema,
            "require_zero_wait": req_zw,
            "strict_netlist": strict_nl,
            "window_binding": window_binding,
            "legacy_audit_flags": legacy_flags,
            "division_name": prob.get("division_name"),
            "division_id": prob.get("division_id"),
            "emit_division_in_spec": bool(prob_explicit_div or window_binding == "strict-placed"),
            "emit_empty_contracts": bool(raw_entry.get("emit_empty_contracts", False)),
            "closed_box": raw_entry.get("closed_box", True),
            "provenance": raw_entry.get("provenance"),
            "premises": raw_entry.get("premises"),
        }, "ir.metadata"),
        "problem": normalize_exact({
            "path": prob.get("path"),
            "sha256": prob.get("sha256"),
            "intrinsic": prob.get("intrinsic"),
            "problem_spec": prob.get("problem_spec"),
        }, "ir.problem"),
        "qasm": normalize_exact(qasm_ir, "ir.qasm") if qasm_ir is not None else None,
        "architecture": normalize_exact(raw_entry["architecture"], "ir.architecture"),
        "lowering": normalize_exact(lmap_out, "ir.lowering") if lmap_out is not None else None,
        "schedule": normalize_exact(sched_out, "ir.schedule"),
    }
    reject_floats(ir_core, "ir")
    ir_sha = sha256_obj(ir_core)
    ir_core["ir_sha256"] = ir_sha
    return ir_core, qasm_text


def compile_ftq_source(
    source_text: str,
    *,
    entry_dir: Path | None = None,
    problem_override: dict[str, Any] | None = None,
    qasm_override: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Compile `.ftq` source text into `(ir_dict, algorithm_cert_spec_dict)`."""
    from .lower import lower_ir_to_spec

    ir_doc, qasm_text = eval_ftq_to_ir(
        source_text,
        entry_dir=entry_dir,
        problem_override=problem_override,
        qasm_override=qasm_override,
    )
    spec = lower_ir_to_spec(ir_doc, entry_dir=entry_dir, qasm_text=qasm_text)
    return ir_doc, spec


def compile_ftq_file(
    ftq_path: Path,
    *,
    problem_override: dict[str, Any] | None = None,
    qasm_override: str | None = None,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Compile a `.ftq` file on disk into `(ir_dict, algorithm_cert_spec_dict)`."""
    ftq_p = Path(ftq_path).resolve()
    src = ftq_p.read_text(encoding="utf-8")
    return compile_ftq_source(
        src,
        entry_dir=ftq_p.parent,
        problem_override=problem_override,
        qasm_override=qasm_override,
    )


def verify_ftq_ir_binding(ftq_path: Path, ir_doc: dict[str, Any], spec: dict[str, Any] | None = None) -> dict[str, Any]:
    """Verify cryptographic binding between `.ftq` source, `ir.json`, and optional `spec.json`."""
    from .lower import lower_ir_to_spec

    ftq_p = Path(ftq_path).resolve()
    src = ftq_p.read_text(encoding="utf-8")
    src_sha = hashlib.sha256(src.encode("utf-8")).hexdigest()
    if ir_doc.get("entry_source_sha256") != src_sha:
        raise ValueError(
            f"HASH-MISMATCH: ir.entry_source_sha256={ir_doc.get('entry_source_sha256')!r} != .ftq {src_sha!r}"
        )
    core = {k: v for k, v in ir_doc.items() if k != "ir_sha256"}
    calc_ir_sha = sha256_obj(core)
    if ir_doc.get("ir_sha256") != calc_ir_sha:
        raise ValueError(f"HASH-MISMATCH: ir.ir_sha256={ir_doc.get('ir_sha256')!r} != computed {calc_ir_sha!r}")
    re_ir, re_spec = compile_ftq_file(ftq_p)
    if re_ir.get("ir_sha256") != ir_doc.get("ir_sha256"):
        raise ValueError("HASH-MISMATCH: recompiled IR digest disagrees with stored ir.json")
    if spec is not None and canonical_json(re_spec) != canonical_json(spec):
        raise ValueError("HASH-MISMATCH: compiled spec.json diverges from .ftq compilation output")
    return {"entry_source_sha256": src_sha, "ir_sha256": calc_ir_sha, "spec_sha256": sha256_obj(re_spec)}
