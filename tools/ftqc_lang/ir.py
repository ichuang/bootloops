"""Canonical Core IR (`ftqc_cert_ir-1`) builder and cryptographic hash verifier."""

from __future__ import annotations

import base64
from contextlib import contextmanager, nullcontext
from fractions import Fraction
import gzip
import hashlib
import json
from pathlib import Path
from typing import Any

from .ast_sandbox import eval_ftq_source
from .netlist_checker import verify_placed_netlist, windows_from_netlist
from .oracle_queries import OracleQuerySession
from .receipt_contracts import verify_receipt_contract
from .scheduler import compile_and_verify_schedule_and_lowering
from .stdlib import STDLIB_API, STDLIB_FTQ_DIR
from .trust_boundary import audit_ir_trust_boundary
from .types import (
    barrier,
    borrowed_id_factory,
    bridge,
    entry,
    factory,
    legacy_engine,
    lowering_spec,
    magic_template,
    normalize_exact,
    placed_factory,
    placed_factory_box,
    placed_factory_edge,
    placed_factory_stage,
    placed_window,
    RESERVED_SPEC_EXTRAS_KEYS,
    problem_ref,
    qasm_ref,
    receipt_ref,
    schedule_boxes,
    schedule_placed_factories,
    schedule_native,
    schedule_pooled,
    schedule_waves,
    windows_from_netlist_spec,
    zone,
)
from .units import DEFAULT_MAX_ARITH_GAS, MAX_INT_BITS, NOISE_RATE_KEYS, ceil_div, exact_fraction, rat_str, reject_floats


def _no_float(tok: str):
    raise ValueError(f"FLOAT-FORBIDDEN: JSON float token {tok!r} is forbidden")


def _unique_object_pairs(pairs: list[tuple[str, Any]]) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"DUPLICATE-JSON-KEY: duplicate JSON key {k!r}")
        out[k] = v
    return out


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
    problem_override_raw_sha256: str | None,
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
            loaded = json.loads(raw_bytes.decode("utf-8"), parse_float=_no_float, parse_constant=_no_float, object_pairs_hook=_unique_object_pairs)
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
            ov_hashes = {sha256_obj(prob_disk).lower()}
            if problem_override_raw_sha256:
                ov_hashes.add(problem_override_raw_sha256.lower())
            if str(prob["sha256"]).lower() not in ov_hashes:
                raise ValueError(f"HASH-MISMATCH: problem sha256 {prob['sha256']!r} != override digest")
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
        if "p" in prob_disk and prob_disk["p"] is not None:
            dp = rat_str(exact_fraction(prob_disk["p"], "problem.json.p"))
            if prob.get("p") is not None and prob["p"] != dp:
                raise ValueError(f"PROBLEM-MISMATCH: inline p={prob['p']!r} != pinned {dp!r}")
            prob["p"] = dp
        if "target_eps" in prob_disk and prob_disk["target_eps"] is not None:
            dte_raw = prob_disk["target_eps"]
            dte = normalize_exact(dte_raw, "problem.json.target_eps") if isinstance(dte_raw, dict) else rat_str(exact_fraction(dte_raw, "problem.json.target_eps"))
            if prob.get("target_eps") is not None and prob["target_eps"] != dte:
                raise ValueError(f"PROBLEM-MISMATCH: inline target_eps={prob['target_eps']!r} != pinned {dte!r}")
            prob["target_eps"] = dte
        if "intrinsic_spec" in prob_disk and prob.get("intrinsic") is None:
            prob["intrinsic"] = normalize_exact(prob_disk["intrinsic_spec"], "problem.json.intrinsic_spec")
        if "noise_rates" in prob_disk and prob_disk["noise_rates"] is not None and prob.get("noise_rates") is None:
            prob["noise_rates"] = normalize_exact(prob_disk["noise_rates"], "problem.json.noise_rates")
        if "problem_spec" in prob_disk and prob_disk["problem_spec"] is not None:
            if prob.get("problem_spec") is not None and prob["problem_spec"] != normalize_exact(prob_disk["problem_spec"], "problem.json.problem_spec"):
                raise ValueError("PROBLEM-MISMATCH: inline problem_spec != pinned problem_spec")
            prob["problem_spec"] = normalize_exact(prob_disk["problem_spec"], "problem.json.problem_spec")

    for req_k in ("algorithm", "interface", "hardware", "connectivity", "noise_model", "p", "target_eps"):
        if prob.get(req_k) is None:
            raise ValueError(f"PROBLEM-MISMATCH: missing required field {req_k!r} on problem_ref")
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


def _derive_netlist_oracle_constraints(zones_list: list[dict[str, Any]], oracle_sess: Any | None = None) -> tuple[dict[str, int], dict[int, int], dict[int, int]]:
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
    has_non_sp_aft = bool(aft_zones) or any(
        isinstance(zz, dict) and zz.get("kind") in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert")
        for zz in zones_list
    )
    blk_off = 0
    for z in zones_list:
        if not isinstance(z, dict):
            continue
        zk = str(z.get("kind", ""))
        nb = int(z.get("n_blocks", 1) or 1)
        zd = z.get("distance")
        pb = z.get("physical_qubits_per_block")
        wins = z.get("windows") or z.get("terms") or []
        if zk == "surface_peierls" and not has_non_sp_aft:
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
        elif zk in ("cluster_cert", "percolation_cert", "symplectic_cluster_cert"):
            cl_wt = 0
            d_z = int(zd or 3)
            st_z = int(pb or 0)
            for w in wins:
                if not isinstance(w, dict):
                    continue
                rid = w.get("registry_id")
                wt_w = w.get("window_ticks")
                if rid and oracle_sess is not None:
                    try:
                        info = oracle_sess.derive_zone_window(str(rid), p=None)
                        wt_cand = info.get("window_ticks")
                        if wt_cand is not None and int(wt_cand) > 0:
                            wt_w = int(wt_cand)
                        pb_cand = info.get("physical_qubits_per_block")
                        if pb_cand is not None and int(pb_cand) > 0:
                            st_z = max(st_z, int(pb_cand))
                        d_cand = info.get("d_eff") or info.get("d_lb")
                        if d_cand is None and info.get("r_cert") is not None:
                            d_cand = 2 * int(info["r_cert"]) + 1
                        elif d_cand is None and info.get("t_core") is not None:
                            d_cand = 2 * int(info["t_core"]) + 1
                        elif d_cand is None and info.get("w_max") is not None:
                            d_cand = 2 * int(info["w_max"]) + 1
                        elif d_cand is None and info.get("distance") is not None:
                            d_cand = 2 * int(info["distance"]) + 1
                        if d_cand is not None and int(d_cand) > 0:
                            d_z = max(d_z, int(d_cand))
                    except Exception:
                        pass
                elif rid and reg_lookup is not None and reg_lookup.has_active_registry():
                    try:
                        _ent_p, entry_p, _sha_p = reg_lookup._verify_entry_digest(str(rid), w.get("registry_sha256"))
                        res_p = entry_p.get("result", entry_p)
                        wt_cand = _ent_p.get("window_ticks") or res_p.get("window_ticks")
                        if wt_cand is not None:
                            wt_w = int(wt_cand)
                        pb_cand = _ent_p.get("physical_qubits_per_block") or res_p.get("physical_qubits_per_block")
                        if pb_cand is not None:
                            st_z = max(st_z, int(pb_cand))
                        d_cand = _ent_p.get("d_eff") or res_p.get("d_eff") or _ent_p.get("d_lb") or res_p.get("d_lb")
                        if d_cand is None and res_p.get("certified_component_radius") is not None:
                            d_cand = 2 * int(res_p["certified_component_radius"]) + 1
                        elif d_cand is None and res_p.get("t_core") is not None:
                            d_cand = 2 * int(res_p["t_core"]) + 1
                        elif d_cand is None and res_p.get("w_max") is not None:
                            d_cand = 2 * int(res_p["w_max"]) + 1
                        if d_cand is not None and int(d_cand) > 0:
                            d_z = max(d_z, int(d_cand))
                    except Exception:
                        pass
                if wt_w is not None:
                    cl_wt = max(cl_wt, int(wt_w))
            if cl_wt > 0:
                oracle_min[zk] = max(oracle_min.get(zk, 0), cl_wt)
                oracle_min["cluster_cert"] = max(oracle_min.get("cluster_cert", 0), cl_wt)
            for bi in range(blk_off, blk_off + nb):
                dist_by_blk[bi] = max(dist_by_blk.get(bi, 0), d_z)
                if st_z > 0:
                    stride_by_blk[bi] = max(stride_by_blk.get(bi, 0), st_z)
            blk_off += nb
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
                bsup_w = int(w.get("blocks", w.get("blocks_support", 1)) or 1)
                ops_w = w.get("ops") or ()
                has_cx_w = any(isinstance(op, (list, tuple)) and op and str(op[0]).upper() in ("CX", "CNOT", "CZ", "SWAP") for op in ops_w)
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
                        if "active_support_size" in res_p:
                            bsup_w = max(bsup_w, int(res_p["active_support_size"]))
                    except Exception:
                        pass
                if wt_w is not None and (role in ("cnot", "cx", "active") or bsup_w >= 2 or has_cx_w):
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



def _resolve_single_receipt_ref(ref: Any, *, entry_dir: Path | None) -> None:
    if not isinstance(ref, dict) or ref.get("_ftql_kind") != "receipt_ref":
        return
    exp_sha = ref.get("sha256")
    if not isinstance(exp_sha, str) or len(exp_sha) != 64 or any(c not in "0123456789abcdefABCDEF" for c in exp_sha):
        raise ValueError("RECEIPT-DIGEST-MISMATCH: receipt_ref requires 64-hex sha256")
    if "path" in ref and ref["path"] is not None:
        rel_p = str(ref["path"])
        target = _resolve_entry_file(entry_dir, rel_p)
        raw_bytes = target.read_bytes()
        act_sha = hashlib.sha256(raw_bytes).hexdigest()
        if act_sha != exp_sha.lower():
            raise ValueError(f"RECEIPT-DIGEST-MISMATCH: receipt {rel_p!r} sha256 {act_sha} != {exp_sha.lower()}")
        obj = json.loads(raw_bytes.decode("utf-8"), parse_float=_no_float, parse_constant=_no_float, object_pairs_hook=_unique_object_pairs)
        if not isinstance(obj, dict):
            raise ValueError(f"RECEIPT-UNVERIFIED: receipt {rel_p!r} must be JSON object")
        reject_floats(obj, f"receipt_ref({rel_p})")
        ref["receipt"] = obj
        ref["canonical_sha256"] = sha256_obj(obj)
        ref.pop("path", None)
    elif isinstance(ref.get("receipt"), dict):
        canon = sha256_obj(ref["receipt"])
        if canon != exp_sha.lower():
            raise ValueError(f"RECEIPT-DIGEST-MISMATCH: inline receipt sha256 {canon} != {exp_sha.lower()}")
        ref["canonical_sha256"] = canon

    if "spec_path" in ref and ref["spec_path"] is not None:
        rel_s = str(ref["spec_path"])
        starget = _resolve_entry_file(entry_dir, rel_s)
        sbytes = starget.read_bytes()
        s_sha = hashlib.sha256(sbytes).hexdigest()
        if ref.get("spec_sha256") and s_sha != str(ref["spec_sha256"]).lower():
            raise ValueError(f"RECEIPT-DIGEST-MISMATCH: spec {rel_s!r} sha256 {s_sha} != {ref['spec_sha256']}")
        sobj = json.loads(sbytes.decode("utf-8"), parse_float=_no_float, parse_constant=_no_float, object_pairs_hook=_unique_object_pairs)
        if not isinstance(sobj, dict):
            raise ValueError(f"RECEIPT-UNVERIFIED: spec {rel_s!r} must be JSON object")
        reject_floats(sobj, f"receipt_ref.spec({rel_s})")
        ref["spec"] = sobj
        ref["spec_canonical_sha256"] = sha256_obj(sobj)
        ref.pop("spec_path", None)
    elif isinstance(ref.get("spec"), dict):
        sc = sha256_obj(ref["spec"])
        if ref.get("spec_sha256") and sc != str(ref["spec_sha256"]).lower():
            raise ValueError(f"RECEIPT-DIGEST-MISMATCH: inline spec sha256 {sc} != {ref['spec_sha256']}")
        ref["spec_canonical_sha256"] = sc

    if ref.get("dep_dir") is not None:
        if entry_dir is None:
            raise ValueError("SANDBOX-FORBIDDEN: relative dep_dir in receipt_ref requires entry_dir")
        droot = entry_dir.resolve()
        dtarget = droot.joinpath(str(ref["dep_dir"])).resolve()
        try:
            dtarget.relative_to(droot)
        except ValueError:
            raise ValueError(f"SANDBOX-FORBIDDEN: receipt_ref dep_dir {ref['dep_dir']!r} escapes entry_dir") from None
        ref["dep_dir"] = str(dtarget)


def _walk_resolve_receipt_refs(obj: Any, *, entry_dir: Path | None) -> None:
    if isinstance(obj, dict):
        if obj.get("_ftql_kind") == "receipt_ref":
            _resolve_single_receipt_ref(obj, entry_dir=entry_dir)
            return
        for v in obj.values():
            _walk_resolve_receipt_refs(v, entry_dir=entry_dir)
    elif isinstance(obj, list):
        for v in obj:
            _walk_resolve_receipt_refs(v, entry_dir=entry_dir)


def _resolve_external_entry_refs(raw_entry: dict[str, Any], *, entry_dir: Path | None) -> None:
    """Resolve external relative file refs (E1 lrat_proof) inside entry_dir and pin digests canonically."""
    arch = raw_entry.get("architecture") or {}
    sched_raw = raw_entry.get("schedule") or {}
    _walk_resolve_receipt_refs(arch, entry_dir=entry_dir)
    _walk_resolve_receipt_refs(sched_raw, entry_dir=entry_dir)
    # Also resolve placed_factories netlist inside fdecl or schedule
    pf_map = sched_raw.get("placed_factories") if isinstance(sched_raw, dict) else None
    if isinstance(pf_map, dict):
        for fdecl in arch.get("factories", []) or []:
            rk = str(fdecl.get("resource", ""))
            if fdecl.get("kind") == "placed_factory" and rk in pf_map and not (fdecl.get("params") or {}).get("netlist"):
                fdecl.setdefault("params", {})["netlist"] = pf_map[rk]
    for fdecl in arch.get("factories", []) or []:
        fp = fdecl.get("params") if isinstance(fdecl, dict) else None
        if isinstance(fp, dict) and isinstance(fp.get("netlist"), dict):
            for st in fp["netlist"].get("stages", []) or []:
                fspec = st.get("factory_spec") if isinstance(st, dict) else None
                if isinstance(fspec, dict) and isinstance(fspec.get("lrat_proof"), dict):
                    lp = fspec["lrat_proof"]
                    if "path" in lp and "b64gz" not in lp and "text" not in lp:
                        rel_p = str(lp["path"])
                        exp_s = lp.get("sha256")
                        if not isinstance(exp_s, str) or len(exp_s) != 64:
                            raise ValueError(f"LRAT-DIGEST-MISMATCH: stage lrat_proof({rel_p!r}) requires 64-hex sha256")
                        target = _resolve_entry_file(entry_dir, rel_p)
                        fbytes = target.read_bytes()
                        act_s = hashlib.sha256(fbytes).hexdigest()
                        if act_s != exp_s.lower():
                            raise ValueError(f"LRAT-DIGEST-MISMATCH: stage lrat_proof({rel_p!r}) sha256 {exp_s!r} != {act_s!r}")
                        raw_p = gzip.decompress(fbytes) if fbytes[:2] == b"\x1f\x8b" else fbytes
                        gz_b = fbytes if fbytes[:2] == b"\x1f\x8b" else gzip.compress(raw_p, mtime=0)
                        fspec["lrat_proof"] = {
                            "b64gz": base64.b64encode(gz_b).decode("ascii"),
                            "sha256": hashlib.sha256(raw_p).hexdigest(),
                            "file_sha256": act_s,
                        }
    for fdecl in arch.get("factories", []) or []:
        fparams = fdecl.get("params") if isinstance(fdecl, dict) else None
        if not isinstance(fparams, dict):
            continue
        lp = fparams.get("lrat_proof")
        if isinstance(lp, dict) and "path" in lp and "b64gz" not in lp and "text" not in lp:
            rel_p = str(lp["path"])
            exp_s = lp.get("sha256")
            if not isinstance(exp_s, str) or len(exp_s) != 64 or any(c not in "0123456789abcdefABCDEF" for c in exp_s):
                raise ValueError(f"LRAT-DIGEST-MISMATCH: lrat_proof({rel_p!r}) requires 64-hex sha256")
            target = _resolve_entry_file(entry_dir, rel_p)
            fbytes = target.read_bytes()
            actual_fsha = hashlib.sha256(fbytes).hexdigest()
            if actual_fsha != exp_s.lower():
                raise ValueError(f"LRAT-DIGEST-MISMATCH: lrat_proof({rel_p!r}) sha256 {exp_s!r} != {actual_fsha!r}")
            raw_p = gzip.decompress(fbytes) if fbytes[:2] == b"\x1f\x8b" else fbytes
            gz_b = fbytes if fbytes[:2] == b"\x1f\x8b" else gzip.compress(raw_p, mtime=0)
            fparams["lrat_proof"] = {
                "b64gz": base64.b64encode(gz_b).decode("ascii"),
                "sha256": hashlib.sha256(raw_p).hexdigest(),
                "file_sha256": actual_fsha,
            }


def _auto_fill_entry_A2(
    raw_entry: dict[str, Any],
    prob: dict[str, Any],
    oracle_sess: OracleQuerySession,
) -> dict[str, int]:
    """A2 Phase 1: Derive omitted/'auto' factory & zone physical_qubits_per_block."""
    arch = raw_entry["architecture"]
    if arch.get("mode") != "composed-zones":
        return {}
    raw_facs = arch.get("factories", [])
    prob_p = prob.get("p")
    prob_nm = str(prob.get("noise_model") or "IID-Dep")
    prob_nr = prob.get("noise_rates")
    sched_cu = str(raw_entry["schedule"].get("clock_unit") or "physical_ticks")

    for fdecl in raw_facs:
        wants_oracle = any(
            fdecl.get(k) is None for k in ("unit_qubits", "unit_ticks", "accept_prob_lower")
        )
        if wants_oracle and prob_p is not None and fdecl.get("kind") in ("surface_factory", "aft_factory", "qldpc_factory", "borrowed_id_factory"):
            der = oracle_sess.derive_factory(
                fdecl,
                p=prob_p,
                noise_model=prob_nm,
                noise_rates=prob_nr if fdecl.get("noise_rates") is None else fdecl["noise_rates"],
            )
            if fdecl.get("unit_qubits") is None:
                fdecl["unit_qubits"] = int(der["unit_qubits"])
            if fdecl.get("unit_rounds") is None:
                fdecl["unit_rounds"] = int(der["unit_rounds"])
            if fdecl.get("unit_ticks") is None:
                fdecl["unit_ticks"] = int(der["unit_rounds"]) if sched_cu == "surface_rounds" else int(der["unit_ticks"])
            if fdecl.get("outputs_per_delivery") is None:
                fdecl["outputs_per_delivery"] = int(der["outputs_per_delivery"])
            if fdecl.get("output_patches_per_delivery") is None:
                fdecl["output_patches_per_delivery"] = int(der["output_patches_per_delivery"])
            if fdecl.get("accept_prob_lower") is None:
                fdecl["accept_prob_lower"] = rat_str(der["accept_prob_lower"])
            if fdecl.get("batch_correlated") is None:
                fdecl["batch_correlated"] = bool(der["batch_correlated"])
        elif fdecl.get("kind") == "receipt_contract" and isinstance(fdecl.get("receipt"), dict) and prob_p is not None:
            p_frac = exact_fraction(prob_p, "problem.p")
            nr_frac = {rk: exact_fraction(prob_nr[rk], f"problem.noise_rates.{rk}") for rk in NOISE_RATE_KEYS} if isinstance(prob_nr, dict) else {rk: p_frac for rk in NOISE_RATE_KEYS}
            rc_info = verify_receipt_contract(
                fdecl["receipt"],
                expected_role="factory",
                problem_p=p_frac,
                problem_noise_model=prob_nm,
                problem_noise_rates=nr_frac,
                problem_connectivity=str(prob.get("connectivity") or "All-to-All"),
                exhibition=bool(prob.get("exhibition", False)),
            )
            if fdecl.get("unit_qubits") is None:
                fdecl["unit_qubits"] = int(rc_info["qubits"])
            if fdecl.get("unit_ticks") is None:
                fdecl["unit_ticks"] = int(rc_info["ticks"])
            if fdecl.get("outputs_per_delivery") is None:
                fdecl["outputs_per_delivery"] = int(rc_info["outputs_per_delivery"])
            if fdecl.get("output_patches_per_delivery") is None:
                fdecl["output_patches_per_delivery"] = int(rc_info["output_patches_per_delivery"])
            if fdecl.get("accept_prob_lower") is None:
                fdecl["accept_prob_lower"] = rc_info["accept_prob_lower_exact"]
            if fdecl.get("batch_correlated") is None:
                fdecl["batch_correlated"] = bool(rc_info["batch_correlated"])
            if fdecl.get("connectivity") is None:
                fdecl["connectivity"] = rc_info["connectivity"]
        elif fdecl.get("outputs_per_delivery") is None and fdecl.get("kind") != "placed_factory":
            fdecl["outputs_per_delivery"] = 1

    for z in arch.get("zones", []):
        if z.get("kind") == "receipt_contract" and isinstance(z.get("receipt"), dict) and prob_p is not None:
            p_frac = exact_fraction(prob_p, "problem.p")
            nr_frac = {rk: exact_fraction(prob_nr[rk], f"problem.noise_rates.{rk}") for rk in NOISE_RATE_KEYS} if isinstance(prob_nr, dict) else {rk: p_frac for rk in NOISE_RATE_KEYS}
            rc_info = verify_receipt_contract(
                z["receipt"],
                expected_role="memory",
                problem_p=p_frac,
                problem_noise_model=prob_nm,
                problem_noise_rates=nr_frac,
                problem_connectivity=str(prob.get("connectivity") or "All-to-All"),
                exhibition=bool(prob.get("exhibition", False)),
            )
            if z.get("physical_qubits_per_block") is None:
                z["physical_qubits_per_block"] = int(rc_info["qubits"])
            if z.get("distance") is None:
                z["distance"] = int(rc_info["d_eff"])
        if z.get("physical_qubits_per_block") is None:
            if z.get("kind") == "surface_peierls" and z.get("distance") is not None:
                zd_p = int(z["distance"])
                z["physical_qubits_per_block"] = 2 * zd_p * zd_p
            else:
                max_pb = 0
                for it in (z.get("windows") or z.get("terms") or []):
                    if isinstance(it, dict) and it.get("registry_id"):
                        try:
                            info = oracle_sess.derive_zone_window(
                                str(it["registry_id"]),
                                registry_sha256=it.get("registry_sha256"),
                            )
                            max_pb = max(max_pb, int(info.get("physical_qubits_per_block", 0)))
                        except Exception:
                            pass
                if max_pb > 0:
                    z["physical_qubits_per_block"] = max_pb
    return {}


def _auto_fill_schedule_and_bridges_A2(
    raw_entry: dict[str, Any],
    prob: dict[str, Any],
    lcfg_in: dict[str, Any] | None,
    oracle_sess: OracleQuerySession,
    z_dist_blk: dict[int, int],
    synth_min_active: int | None,
    synth_audit: dict[str, Any] | None,
) -> None:
    """A2 Phase 2: Derive omitted/'auto' bridge widths/cuts/qubits & schedule dimensions before scheduler validation."""
    arch = raw_entry["architecture"]
    zones_list = arch.get("zones", [])
    bridges = arch.get("bridges", [])
    raw_facs = arch.get("factories", [])

    for br in bridges:
        if br.get("kind") == "placement_b_knill":
            if br.get("distance") is None and z_dist_blk:
                br["distance"] = max(z_dist_blk.values())
            if br.get("b_rounds") is None:
                if synth_audit is not None and int(synth_audit.get("max_barrier_rounds", 0)) > 0:
                    br["b_rounds"] = max(int(br.get("distance") or 3), int(synth_audit["max_barrier_rounds"]))
                elif br.get("distance") is not None:
                    br["b_rounds"] = int(br["distance"])
            if br.get("count") is None and synth_audit is not None:
                br["count"] = max(
                    1,
                    int(synth_audit.get("total_barrier_cuts", 0)),
                    int(synth_audit.get("barrier_count", 0)),
                )
            if br.get("bridge_qubits") is None and br.get("distance") is not None:
                d_br = int(br["distance"])
                br["bridge_qubits"] = 2 * (2 * d_br * d_br - 1)
            if br.get("latency_ticks") is None:
                br["latency_ticks"] = 6 * int(br.get("b_rounds") or br.get("distance") or 3)
        elif br.get("kind") == "receipt_contract" and isinstance(br.get("receipt"), dict) and prob.get("p") is not None:
            p_frac = exact_fraction(prob["p"], "problem.p")
            pnr = prob.get("noise_rates")
            nr_frac = {rk: exact_fraction(pnr[rk], f"problem.noise_rates.{rk}") for rk in NOISE_RATE_KEYS} if isinstance(pnr, dict) else {rk: p_frac for rk in NOISE_RATE_KEYS}
            role_br = str(br["receipt"].get("role") or "surgery")
            rc_info = verify_receipt_contract(
                br["receipt"],
                expected_role=role_br,
                problem_p=p_frac,
                problem_noise_model=str(prob.get("noise_model") or "IID-Dep"),
                problem_noise_rates=nr_frac,
                problem_connectivity=str(prob.get("connectivity") or "All-to-All"),
                exhibition=bool(prob.get("exhibition", False)),
            )
            if br.get("bridge_qubits") is None:
                br["bridge_qubits"] = int(rc_info["qubits"])
            if br.get("latency_ticks") is None:
                br["latency_ticks"] = int(rc_info["ticks"])
            if br.get("count") is None:
                br["count"] = 1
        elif br.get("kind") in ("lattice_surgery_bus", "unpack_hallway"):
            if br.get("distance") is None and z_dist_blk:
                br["distance"] = max(z_dist_blk.values())
            if br.get("b_rounds") is None and br.get("distance") is not None:
                br["b_rounds"] = int(br["distance"])
            if br.get("bridge_qubits") is None and br.get("distance") is not None:
                d_br = int(br["distance"])
                br["bridge_qubits"] = 2 * d_br * d_br
            if br.get("latency_ticks") is None:
                br["latency_ticks"] = 6 * int(br.get("b_rounds") or br.get("distance") or 3)
            if br.get("bridge_qubits") is None:
                raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {br.get('bridge_id')!r} missing bridge_qubits")
            if br.get("count") is None:
                br["count"] = 1
        else:
            zinfo: dict[str, Any] | None = None
            if (br.get("bridge_qubits") is None or br.get("latency_ticks") is None) and br.get("registry_id"):
                zinfo = oracle_sess.derive_zone_window(
                    str(br["registry_id"]),
                    registry_sha256=br.get("registry_sha256"),
                )
                if br.get("bridge_qubits") is None and int(zinfo.get("physical_qubits_per_block", 0)) > 0:
                    br["bridge_qubits"] = int(zinfo["physical_qubits_per_block"])
            if br.get("latency_ticks") is None:
                if zinfo is not None and int(zinfo.get("window_ticks") or 0) > 0:
                    br["latency_ticks"] = int(zinfo["window_ticks"])
                elif br.get("b_rounds") is not None or br.get("distance") is not None:
                    br["latency_ticks"] = 6 * int(br.get("b_rounds") or br.get("distance") or 3)
                else:
                    raise ValueError(f"BRIDGE-LATENCY-BELOW-CERT: bridge {br.get('bridge_id')!r} missing certified latency")
            if br.get("bridge_qubits") is None:
                raise ValueError(f"HYBRID-UNCOSTED-BRIDGE: bridge {br.get('bridge_id')!r} missing bridge_qubits")
            if br.get("count") is None:
                br["count"] = 1

    sched_cfg = raw_entry["schedule"]
    skind = sched_cfg.get("sched_kind")
    if skind in ("waves", "pooled", "placed-factories"):
        if sched_cfg.get("data_qubits") is None and zones_list:
            sched_cfg["data_qubits"] = sum(
                int(z.get("n_blocks", 1)) * int(z.get("physical_qubits_per_block") or 0)
                for z in zones_list
            )
        if sched_cfg.get("bridge_qubits") is None:
            knill_q = sum(int(br.get("bridge_qubits") or 0) for br in bridges if br.get("kind") == "placement_b_knill")
            non_knill_q = sum(int(br.get("bridge_qubits") or 0) for br in bridges if br.get("kind") != "placement_b_knill")
            res_bar_q = int((lcfg_in or {}).get("reserved_barrier_qubits") or 0)
            sched_cfg["bridge_qubits"] = non_knill_q + max(knill_q, res_bar_q)

        te_raw = prob.get("target_eps", "1/1000000")
        te_eff = te_raw.get("alg_plus", "1/1000000") if isinstance(te_raw, dict) else te_raw
        max_tail = exact_fraction(te_eff, "target_eps") * Fraction(1, 100)
        fac_map = {str(f["resource"]): f for f in raw_facs}
        derived_rcaps: dict[str, int] = {}

        if skind in ("waves", "placed-factories"):
            waves_list = sched_cfg.get("waves", [])
            n_w = max(1, len(waves_list))
            for w in waves_list:
                if w.get("active_ticks") in (None, "auto") and synth_min_active is not None:
                    w["active_ticks"] = ceil_div(synth_min_active, n_w)
                max_box_dt = 0
                for fbox in w.get("factories", []):
                    rname = str(fbox.get("resource", ""))
                    fd = fac_map.get(rname, {})
                    p_acc_fb = (
                        fbox.get("accept_prob_lower")
                        if fbox.get("accept_prob_lower") not in (None, "auto")
                        else (fd.get("accept_prob_lower") or "1")
                    )
                    deliv_fb = int(fbox.get("deliveries", 1))
                    rmode_fb = str(fbox.get("retry_mode", fd.get("retry_mode", "parallel")))
                    if fbox.get("retry_cap") in (None, "auto") or (
                        "retry_cap" not in fbox and fd.get("retry_cap") is None
                    ):
                        rc_val = oracle_sess.retry_cap_for_budget(
                            p_acc_fb,
                            deliv_fb,
                            max_tail,
                            retry_mode=rmode_fb,
                        )
                        fbox["retry_cap"] = rc_val
                    else:
                        raw_rc = fbox.get("retry_cap") if fbox.get("retry_cap") not in (None, "auto") else fd.get("retry_cap", 1)
                        rc_val = int(raw_rc or 1)
                    derived_rcaps[rname] = max(derived_rcaps.get(rname, 1), rc_val)

                    ut_fb = int(
                        fbox.get("unit_ticks")
                        if fbox.get("unit_ticks") not in (None, "auto")
                        else (fd.get("unit_ticks") or 0)
                    )
                    if rmode_fb == "sequential":
                        dt_fb = deliv_fb * rc_val * ut_fb
                    elif rmode_fb == "pooled":
                        corr_d = int(fbox.get("corridor_distance", 3))
                        corr_w = int(fbox.get("corr_width", 1))
                        k_out = int(
                            fbox.get("output_patches_per_delivery")
                            or fd.get("output_patches_per_delivery")
                            or fbox.get("outputs_per_delivery")
                            or fd.get("outputs_per_delivery")
                            or 1
                        )
                        scale_6x = (fd.get("kind") == "surface_factory") or bool(fbox.get("surface_round_corridor", False))
                        drain_d = (6 if scale_6x else 1) * ceil_div(deliv_fb * k_out, corr_w) * corr_d
                        drain_fb = int(fbox.get("pool_drain_ticks", drain_d))
                        dt_fb = ut_fb + drain_fb
                    else:
                        dt_fb = ut_fb
                    max_box_dt = max(max_box_dt, dt_fb)
                if w.get("factory_lead_ticks") in (None, "auto") and max_box_dt > 0:
                    w["factory_lead_ticks"] = max_box_dt
        elif skind == "pooled":
            if sched_cfg.get("active_ticks") is None and synth_min_active is not None:
                sched_cfg["active_ticks"] = synth_min_active
            fp = sched_cfg.get("factory_pool")
            if isinstance(fp, dict):
                rname = str(fp.get("resource", ""))
                fd = fac_map.get(rname, {})
                p_acc_fp = (
                    fp.get("accept_prob_lower")
                    if fp.get("accept_prob_lower") not in (None, "auto")
                    else (fd.get("accept_prob_lower") or "1")
                )
                deliv_fp = int(fp.get("deliveries", 1))
                if fp.get("retry_cap") in (None, "auto") or (
                    "retry_cap" not in fp and fd.get("retry_cap") is None
                ):
                    rc_val = oracle_sess.retry_cap_for_budget(
                        p_acc_fp,
                        deliv_fp,
                        max_tail,
                        retry_mode="pooled",
                    )
                    fp["retry_cap"] = rc_val
                    derived_rcaps[rname] = max(derived_rcaps.get(rname, 1), rc_val)

        for fdecl in raw_facs:
            if fdecl.get("retry_cap") is None:
                fdecl["retry_cap"] = derived_rcaps.get(str(fdecl["resource"]), 1)
    else:
        for fdecl in raw_facs:
            if fdecl.get("retry_cap") is None:
                fdecl["retry_cap"] = 1


def _auto_fill_post_schedule_A2(
    raw_entry: dict[str, Any],
    sched_out: dict[str, Any],
    audit_nl: dict[str, Any] | None,
    oracle_sess: OracleQuerySession,
) -> None:
    """A2 Phase 3: Fill omitted/'auto' zone window counts & bridge cut counts after schedule & netlist audit."""
    arch = raw_entry["architecture"]
    d_live_eff = int(sched_out["D_ticks"])
    for z in arch.get("zones", []):
        nb_z = int(z.get("n_blocks", 1))
        for list_key in ("terms", "windows"):
            for item in (z.get(list_key) or []):
                if not isinstance(item, dict):
                    continue
                if item.get("count") in (None, "auto"):
                    role_i = str(item.get("role", ""))
                    wt_i = item.get("window_ticks")
                    if wt_i is None and item.get("registry_id"):
                        try:
                            info = oracle_sess.derive_zone_window(
                                str(item["registry_id"]),
                                registry_sha256=item.get("registry_sha256"),
                            )
                            wt_i = int(info.get("window_ticks", 0)) or None
                        except Exception:
                            wt_i = None
                    if role_i in ("cnot", "cx", "active") and audit_nl is not None:
                        base_cnt = max(1, int(audit_nl.get("nontrivial_lop_window_count", 1)))
                        if wt_i is not None and int(wt_i) > 0:
                            span_cnt = sum(
                                ceil_div(
                                    max(int(w.get("window_ticks", 0)), int(w.get("span_ticks", 0))),
                                    int(wt_i),
                                )
                                for w in (audit_nl.get("window_block_spans") or [])
                                if w.get("kind") == "surface_lop"
                                and not w.get("is_pauli")
                                and not w.get("is_meas")
                                and max(int(w.get("window_ticks", 0)), int(w.get("span_ticks", 0))) > 0
                            )
                            base_cnt = max(base_cnt, span_cnt)
                        item["count"] = base_cnt
                    else:
                        if wt_i is None:
                            if item.get("kind") == "surface_cw_partition":
                                wt_i = 6 * int(item.get("num_rounds", z.get("distance") or 3))
                            else:
                                wt_i = 6 * int(item.get("rounds", item.get("distance") or z.get("distance") or 3))
                        item["count"] = nb_z * max(1, ceil_div(d_live_eff, max(1, int(wt_i))))
    for br in arch.get("bridges", []):
        if br.get("count") is None:
            if br.get("kind") == "placement_b_knill" and audit_nl is not None:
                br["count"] = max(
                    1,
                    int(audit_nl.get("total_barrier_cuts", 0)),
                    int(audit_nl.get("barrier_count", 0)),
                )
            else:
                br["count"] = 1


def eval_ftq_to_ir(
    source_text: str,
    *,
    entry_dir: Path | None = None,
    problem_override: dict[str, Any] | None = None,
    problem_override_raw_sha256: str | None = None,
    qasm_override: str | None = None,
    registry_manifest: Path | None = None,
    max_int_bits: int | None = MAX_INT_BITS,
    max_arith_gas: int = DEFAULT_MAX_ARITH_GAS,
) -> tuple[dict[str, Any], str | None]:
    """Evaluate `.ftq` source in the AST sandbox and compile into canonical `ftqc_cert_ir-1`."""
    from . import FTQL_VERSION, IR_SCHEMA

    oracle_sess = OracleQuerySession(
        entry_dir=entry_dir,
        problem_override=problem_override,
        problem_override_raw_sha256=problem_override_raw_sha256,
        registry_manifest=registry_manifest,
    )

    includes_recorded: list[dict[str, str]] = []
    include_seen: dict[str, str] = {}
    include_active_stack: list[str] = []

    @contextmanager
    def _include_resolver(inc_path: str, exp_sha: Any):
        if not isinstance(exp_sha, str) or len(exp_sha) != 64 or not all(c in "0123456789abcdefABCDEF" for c in exp_sha):
            raise ValueError(f"INCLUDE-UNPINNED: include_ftq({inc_path!r}) requires 64-hex sha256 pin")
        want_sha = exp_sha.lower()
        if inc_path.startswith("stdlib:"):
            rel = inc_path[len("stdlib:"):]
            if not rel or rel.startswith("/") or "\\" in rel:
                raise ValueError(f"SANDBOX-FORBIDDEN: invalid stdlib include path {inc_path!r}")
            root = STDLIB_FTQ_DIR.resolve()
            target = root.joinpath(rel).resolve()
            canon_key = f"stdlib:{rel}"
        else:
            if entry_dir is None:
                raise ValueError(f"SANDBOX-FORBIDDEN: relative include_ftq({inc_path!r}) requires entry_dir")
            root = entry_dir.resolve()
            target = root.joinpath(inc_path).resolve()
            canon_key = f"entry:{inc_path}"
        try:
            target.relative_to(root)
        except ValueError:
            raise ValueError(f"SANDBOX-FORBIDDEN: include_ftq path {inc_path!r} escapes sandbox root") from None
        if canon_key in include_active_stack:
            raise ValueError(f"INCLUDE-CYCLE: cyclic include_ftq involving {inc_path!r}")
        if not target.is_file():
            raise ValueError(f"MISSING-EXTERNAL-FILE: include_ftq file {inc_path!r} not found")
        raw_bytes = target.read_bytes()
        actual_sha = hashlib.sha256(raw_bytes).hexdigest()
        if actual_sha != want_sha:
            raise ValueError(f"HASH-MISMATCH: include_ftq({inc_path!r}) sha256 {want_sha!r} != {actual_sha!r}")
        if canon_key not in include_seen:
            include_seen[canon_key] = actual_sha
            includes_recorded.append({"path": inc_path, "sha256": actual_sha})
        include_active_stack.append(canon_key)
        try:
            yield (inc_path, raw_bytes.decode("utf-8"))
        finally:
            include_active_stack.pop()

    api: dict[str, Any] = {
        "problem_ref": problem_ref,
        "qasm_ref": qasm_ref,
        "receipt_ref": receipt_ref,
        "zone": zone,
        "factory": factory,
        "borrowed_id_factory": borrowed_id_factory,
        "bridge": bridge,
        "placed_window": placed_window,
        "barrier": barrier,
        "magic_template": magic_template,
        "windows_from_netlist": windows_from_netlist_spec,
        "schedule_waves": schedule_waves,
        "schedule_pooled": schedule_pooled,
        "placed_factory": placed_factory,
        "placed_factory_stage": placed_factory_stage,
        "placed_factory_edge": placed_factory_edge,
        "placed_factory_box": placed_factory_box,
        "schedule_placed_factories": schedule_placed_factories,
        "schedule_boxes": schedule_boxes,
        "schedule_native": schedule_native,
        "lowering_spec": lowering_spec,
        "legacy_engine": legacy_engine,
        "entry": entry,
    }
    api.update(STDLIB_API)
    api.update(oracle_sess.sandbox_api())

    raw_entry = eval_ftq_source(
        source_text,
        extra_api=api,
        max_int_bits=max_int_bits,
        max_arith_gas=max_arith_gas,
        include_resolver=_include_resolver,
    )
    # Track whether division label came from .ftq itself vs inherited sibling problem.json
    prob_explicit_div = raw_entry["problem"].get("division_name") is not None or raw_entry["problem"].get("division_id") is not None
    prob, qasm_text = _resolve_problem_and_qasm(
        raw_entry,
        entry_dir=entry_dir,
        problem_override=problem_override,
        problem_override_raw_sha256=problem_override_raw_sha256,
        qasm_override=qasm_override,
    )
    if prob.get("problem_spec") is None and isinstance(raw_entry.get("qasm"), dict):
        prob["problem_spec"] = raw_entry["qasm"].get("problem_spec")
    if (
        isinstance(prob.get("problem_spec"), dict)
        and prob["problem_spec"].get("requires_qasm_arith_binding", False)
        and isinstance(raw_entry.get("qasm"), dict)
    ):
        q_ent = raw_entry["qasm"]
        if q_ent.get("kind") != "qasm3-arith":
            raise ValueError(
                f"ARITH-BINDING-FORBIDDEN-KIND: primary qasm_ref kind={q_ent.get('kind')!r} is forbidden for requires_qasm_arith_binding; require 'qasm3-arith'"
            )
        if q_ent.get("problem_spec") is not None and normalize_exact(q_ent["problem_spec"], "qasm.problem_spec") != normalize_exact(prob["problem_spec"], "problem.problem_spec"):
            raise ValueError(
                "ARITH-BINDING-SPLIT: primary qasm_ref.problem_spec differs from pinned problem.problem_spec"
            )
        for idx_ec, ec in enumerate(q_ent.get("extra_checks") or []):
            if (
                not isinstance(ec, dict)
                or ec.get("kind") in ("qasm3-arith", "block-program")
                or "qasm3" in ec
                or "problem_spec" in ec
            ):
                raise ValueError(
                    f"ARITH-BINDING-SPLIT: qasm.extra_checks[{idx_ec}] cannot supply separate qasm3/problem_spec/block-program on requires_qasm_arith_binding problems"
                )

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

    reg_ctx = nullcontext()
    if registry_manifest is not None:
        from ftqc import registry as ftqc_reg

        if not ftqc_reg.has_active_registry():
            reg_ctx = ftqc_reg.registry_scope(registry_manifest)

    _resolve_external_entry_refs(raw_entry, entry_dir=entry_dir)

    with reg_ctx:
        _auto_fill_entry_A2(raw_entry, prob, oracle_sess)

        oracle_min_wt: dict[str, int] = {}
        z_dist_blk: dict[int, int] = {}
        z_stride_blk: dict[int, int] = {}
        if arch_mode == "composed-zones":
            oracle_min_wt, z_dist_blk, z_stride_blk = _derive_netlist_oracle_constraints(
                raw_entry["architecture"].get("zones", []),
                oracle_sess=oracle_sess,
            )

        lcfg_in = dict(raw_entry["lowering"]) if isinstance(raw_entry.get("lowering"), dict) else None
        synth_min_active: int | None = None
        synth_audit: dict[str, Any] | None = None
        if lcfg_in is not None and isinstance(lcfg_in.get("placed_windows"), dict) and lcfg_in["placed_windows"].get("_ftql_kind") == "netlist_windows_auto":
            if qasm_text is None:
                raise ValueError("WINDOW-COVERAGE-GAP: windows_from_netlist requires pinned qasm3 circuit text")
            wcfg = lcfg_in["placed_windows"]
            mt_eff = wcfg.get("magic_templates") if wcfg.get("magic_templates") is not None else lcfg_in.get("magic_templates")
            if lcfg_in.get("magic_templates") is None and mt_eff is not None:
                lcfg_in["magic_templates"] = mt_eff
            b_dist_eff = wcfg.get("barrier_distance")
            if b_dist_eff is None and wcfg.get("endpoint_closed"):
                b_dist_eff = max([int(wcfg["barrier_rounds"])] + list(z_dist_blk.values()))
            b_anc_eff = wcfg.get("barrier_ancilla_qubits")
            if b_anc_eff is None:
                d_ref = int(b_dist_eff or wcfg["barrier_rounds"])
                b_anc_eff = max([2 * d_ref * d_ref, 2 * (2 * d_ref * d_ref - 1)] + [2 * int(st) for st in z_stride_blk.values()])
            synth = windows_from_netlist(
                qasm_text=qasm_text,
                magic_templates=mt_eff,
                max_support=int(wcfg["max_support"]),
                window_ticks_map=wcfg.get("window_ticks_map"),
                barrier_rounds=int(wcfg["barrier_rounds"]),
                barrier_ancilla_qubits=int(b_anc_eff),
                barrier_ticks=wcfg.get("barrier_ticks"),
                reaction_latency_ticks=int(wcfg.get("reaction_latency_ticks", lcfg_in.get("reaction_latency_ticks", 0))),
                reserved_barrier_qubits=(
                    wcfg["reserved_barrier_qubits"]
                    if wcfg.get("reserved_barrier_qubits") is not None
                    else lcfg_in.get("reserved_barrier_qubits")
                ),
                default_cert_kind=wcfg.get("default_cert_kind"),
                barrier_distance=b_dist_eff,
                barrier_ancilla_per_block=bool(wcfg.get("barrier_ancilla_per_block", False)),
                oracle_min_window_ticks=oracle_min_wt or None,
                endpoint_closed=bool(wcfg.get("endpoint_closed", False)),
            )
            lcfg_in["placed_windows"] = synth["placed_windows"]
            if lcfg_in.get("reserved_barrier_qubits") is None:
                lcfg_in["reserved_barrier_qubits"] = synth["reserved_barrier_qubits"]
            synth_min_active = int(synth["min_active_ticks"])
            synth_audit = synth["audit"]
        elif (
            lcfg_in is not None
            and isinstance(lcfg_in.get("placed_windows"), dict)
            and isinstance(lcfg_in["placed_windows"].get("placed_windows"), list)
        ):
            pw_dict = lcfg_in["placed_windows"]
            lcfg_in["placed_windows"] = pw_dict["placed_windows"]
            if lcfg_in.get("reserved_barrier_qubits") is None and pw_dict.get("reserved_barrier_qubits") is not None:
                lcfg_in["reserved_barrier_qubits"] = pw_dict["reserved_barrier_qubits"]

        _auto_fill_schedule_and_bridges_A2(
            raw_entry,
            prob,
            lcfg_in,
            oracle_sess,
            z_dist_blk,
            synth_min_active,
            synth_audit,
        )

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

        enforce_netlist = bool(strict_nl) or (
            isinstance(lmap_out, dict) and lmap_out.get("placed_windows") is not None
        ) or (arch_mode == "composed-zones" and strict_nl is not False and qasm_text is not None)

        window_binding = "unbound-legacy"
        audit_nl: dict[str, Any] | None = None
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
            if not oracle_min_wt and not z_dist_blk and not z_stride_blk:
                oracle_min_wt, z_dist_blk, z_stride_blk = _derive_netlist_oracle_constraints(raw_entry["architecture"].get("zones", []), oracle_sess=oracle_sess)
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

        if arch_mode == "composed-zones":
            _auto_fill_post_schedule_A2(raw_entry, sched_out, audit_nl, oracle_sess)

    qasm_ir = None
    if raw_entry.get("qasm") is not None:
        qasm_ir = dict(raw_entry["qasm"])
        se = qasm_ir.get("spec_extras") or {}
        if isinstance(se, dict):
            bad_reserved = sorted(k for k in se if str(k) in RESERVED_SPEC_EXTRAS_KEYS)
            if bad_reserved:
                raise ValueError(f"SPEC-EXTRAS-RESERVED-KEY: forbidden key(s) {bad_reserved!r} in qasm.spec_extras")
        if qasm_ir.get("problem_spec") is None and prob.get("problem_spec") is not None:
            qasm_ir["problem_spec"] = prob["problem_spec"]

    src_sha = hashlib.sha256(source_text.encode("utf-8")).hexdigest()
    ir_core: dict[str, Any] = {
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
            "strict_less": prob.get("strict_less", False),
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
            **({"exhibition": True} if bool(prob.get("exhibition", False)) else {}),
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
    if includes_recorded:
        ir_core["includes"] = normalize_exact(includes_recorded, "ir.includes")
    if max_int_bits is not None or max_arith_gas != DEFAULT_MAX_ARITH_GAS:
        ir_core["sandbox_limits"] = normalize_exact(
            {"max_int_bits": max_int_bits, "max_arith_gas": max_arith_gas},
            "ir.sandbox_limits",
        )
    reject_floats(ir_core, "ir")
    audit_ir_trust_boundary(ir_core, strict=True)
    ir_sha = sha256_obj(ir_core)
    ir_core["ir_sha256"] = ir_sha
    return ir_core, qasm_text


def compile_ftq_source(
    source_text: str,
    *,
    entry_dir: Path | None = None,
    problem_override: dict[str, Any] | None = None,
    problem_override_raw_sha256: str | None = None,
    qasm_override: str | None = None,
    registry_manifest: Path | None = None,
    max_int_bits: int | None = MAX_INT_BITS,
    max_arith_gas: int = DEFAULT_MAX_ARITH_GAS,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Compile `.ftq` source text into `(ir_dict, algorithm_cert_spec_dict)`."""
    from .lower import lower_ir_to_spec

    ir_doc, qasm_text = eval_ftq_to_ir(
        source_text,
        entry_dir=entry_dir,
        problem_override=problem_override,
        problem_override_raw_sha256=problem_override_raw_sha256,
        qasm_override=qasm_override,
        registry_manifest=registry_manifest,
        max_int_bits=max_int_bits,
        max_arith_gas=max_arith_gas,
    )
    spec = lower_ir_to_spec(ir_doc, entry_dir=entry_dir, qasm_text=qasm_text)
    return ir_doc, spec


def compile_ftq_file(
    ftq_path: Path,
    *,
    problem_override: dict[str, Any] | None = None,
    problem_override_raw_sha256: str | None = None,
    qasm_override: str | None = None,
    registry_manifest: Path | None = None,
    max_int_bits: int | None = MAX_INT_BITS,
    max_arith_gas: int = DEFAULT_MAX_ARITH_GAS,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Compile a `.ftq` file on disk into `(ir_dict, algorithm_cert_spec_dict)`."""
    ftq_p = Path(ftq_path).resolve()
    src = ftq_p.read_text(encoding="utf-8")
    return compile_ftq_source(
        src,
        entry_dir=ftq_p.parent,
        problem_override=problem_override,
        problem_override_raw_sha256=problem_override_raw_sha256,
        qasm_override=qasm_override,
        registry_manifest=registry_manifest,
        max_int_bits=max_int_bits,
        max_arith_gas=max_arith_gas,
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
    sl = ir_doc.get("sandbox_limits") if isinstance(ir_doc.get("sandbox_limits"), dict) else {}
    re_ir, re_spec = compile_ftq_file(
        ftq_p,
        max_int_bits=sl.get("max_int_bits", MAX_INT_BITS),
        max_arith_gas=int(sl.get("max_arith_gas", DEFAULT_MAX_ARITH_GAS)),
    )
    if re_ir.get("ir_sha256") != ir_doc.get("ir_sha256"):
        raise ValueError(f"HASH-MISMATCH: recompiled ir_sha256={re_ir.get('ir_sha256')!r} != {ir_doc.get('ir_sha256')!r}")
    if spec is not None and canonical_json(spec) != canonical_json(re_spec):
        raise ValueError("SPEC-FTQ-MISMATCH: spec.json differs canonically from recompiled .ftq")
    return {"verified": True, "ir_sha256": calc_ir_sha, "spec_sha256": sha256_obj(lower_ir_to_spec(re_ir, entry_dir=ftq_p.parent))}
