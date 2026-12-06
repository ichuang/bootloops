"""Tiered cross-version receipt verifier across all eight BootLoops FTQC tools.

Verdicts:
  - `EXACT`: recomputed receipt matches stored receipt byte-for-byte (canonical JSON).
  - `CLAIM-EQUIVALENT`: `input_sha256` and every mathematically decisive `claim`
    field match identically; only `bootloops` provenance or additive `diagnostics`
    fields differ.
  - `SOUND-STRONGER`: all non-bound claim fields match, and recomputed error
    bounds (`eps_ft_upper`, `eps_total_upper`) are strictly tighter than stored
    (accepted only when `mode="sound"`).
  - `REFUSED`: any input digest mismatch, weakened bound, changed resource/status,
    float literal, or security-invariant refusal.
"""

from __future__ import annotations

import base64
import gzip
from fractions import Fraction
from pathlib import Path
from typing import Any

from .compat import compare_claims, detect_schema, diff_dicts, extract_claim
from .provenance import (
    bootloops_provenance,
    canonical,
    digest,
    parse_strict_json,
    reject_floats,
)

SECURITY_REFUSAL_CODES = (
    "UNBOUND-CACHE-RECEIPT",
    "CACHE-RECEIPT-DIGEST-MISMATCH",
    "MISSING-CACHE-RECEIPT",
    "HEURISTIC-SURFACE-FORBIDDEN",
    "CULTIVATION-ESCAPE-GAP",
    "UNVERIFIED-RADIUS-FORBIDDEN",
    "NON-LOCAL-DECODER-REFUSED",
    "INSUFFICIENT-BUFFER",
    "MISSING-LIVE-IDLE",
    "NON-CAUSAL-FEEDFORWARD",
    "CLUSTER-UNVERIFIED",
    "CODE-RECEIPT-UNVERIFIED",
    "ENVELOPE-UNVERIFIED",
    "CONTRACT-UNVERIFIED",
    "FACTORY-FOOTPRINT-MISMATCH",
    "LOWERING-MISSING",
    "ACTIVE-LOCATIONS-UNDERSTATED",
    "INVALID-GRID-FLOORPLAN",
    "UNREGISTERED-COMPONENT",
    "REGISTRY-DIGEST-MISMATCH",
    "REGISTRY-PARAM-MISMATCH",
    "UNCOSTED-NONCSS-SPAM",
    "UNVERIFIED-NONCSS-SPAM",
    "FORGED-BIPARTITE-KP-WITNESS",
    "INCOMPLETE-TRAPPING-TABLE",
    "NON-WEIGHT-PRESERVING-AUTOMORPHISM",
    "UNCOSTED-ANCILLA-RETRY",
    "STAGE1-KP-BINDING-MISMATCH",
)


def _load_json_or_obj(val: Any, label: str, *, strict_json: bool = True) -> Any:
    if isinstance(val, (str, Path)):
        p = Path(val)
        txt = p.read_text(encoding="utf-8")
        if strict_json:
            return parse_strict_json(txt, allow_duplicate_keys=True)
        import json

        return json.loads(txt)
    if isinstance(val, dict):
        if strict_json:
            reject_floats(val, label)
        return val
    raise ValueError(f"{label}: expected dict or path, got {type(val).__name__}")


def _classify_refusal(exc: Exception) -> str:
    msg = str(exc)
    for code in SECURITY_REFUSAL_CODES:
        if code in msg:
            return "SECURITY-UPGRADE"
    if "FLOAT-LITERAL" in msg or "IEEE-754 float" in msg:
        return "FLOAT-LITERAL"
    return "EXECUTION-REFUSED"


def _provenance_comparison(stored: dict[str, Any], package: str) -> dict[str, Any]:
    stored_bl = stored.get("bootloops")
    cur_bl = bootloops_provenance(package)
    dirty_warn = bool(isinstance(stored_bl, dict) and stored_bl.get("git_dirty") is True)
    return {
        "stored_bootloops": stored_bl,
        "current_bootloops": cur_bl,
        "commit_match": (
            isinstance(stored_bl, dict)
            and stored_bl.get("git_commit") is not None
            and stored_bl.get("git_commit") == cur_bl.get("git_commit")
        ),
        "source_sha_match": (
            isinstance(stored_bl, dict)
            and stored_bl.get("package_source_sha256") is not None
            and stored_bl.get("package_source_sha256") == cur_bl.get("package_source_sha256")
        ),
        "dirty_warning": dirty_warn,
    }


def _refusal_report(
    *,
    schema: str | None,
    reason: str,
    category: str,
    provenance_cmp: dict[str, Any] | None = None,
    claim_diffs: list[dict[str, Any]] | None = None,
    diagnostics_diffs: list[dict[str, Any]] | None = None,
    hint: str | None = None,
) -> dict[str, Any]:
    rep: dict[str, Any] = {
        "verified": False,
        "verdict": "REFUSED",
        "schema": schema,
        "refusal_category": category,
        "reason": reason,
        "claim_diffs": claim_diffs or [],
        "diagnostics_diffs": diagnostics_diffs or [],
    }
    if provenance_cmp is not None:
        rep["provenance_comparison"] = provenance_cmp
    if hint:
        rep["hint"] = hint
    return rep


def _recompute_hint(stored: dict[str, Any]) -> str | None:
    bl = stored.get("bootloops")
    if isinstance(bl, dict) and bl.get("git_commit"):
        sha = str(bl["git_commit"])[:12]
        return (
            f"Receipt recorded commit {sha}. Replay historically with "
            f"`python3 -m ftqc replay-at <spec> <receipt> --commit {bl['git_commit']}`, "
            "or upgrade the spec with `python3 -m ftqc migrate-spec`."
        )
    return (
        "Legacy receipt has no recorded BootLoops commit. Use "
        "`python3 -m ftqc replay-at <spec> <receipt> --commit <sha>` or upgrade the spec with "
        "`python3 -m ftqc migrate-spec`."
    )


def verify_receipt(
    receipt_obj_or_path: Any,
    *,
    spec_obj_or_path: Any | None = None,
    mode: str = "claim",
    dep_dir: str | Path | None = None,
    strict_clean: bool = False,
    full: bool = False,
) -> dict[str, Any]:
    """Verify any BootLoops FTQC receipt with tiered compatibility semantics."""
    if mode not in ("exact", "claim", "sound"):
        raise ValueError(f"mode must be 'exact', 'claim', or 'sound', got {mode!r}")

    receipt_path = Path(receipt_obj_or_path) if isinstance(receipt_obj_or_path, (str, Path)) else None
    spec_path = Path(spec_obj_or_path) if isinstance(spec_obj_or_path, (str, Path)) else None

    try:
        stored = _load_json_or_obj(receipt_obj_or_path, "receipt", strict_json=True)
    except (ValueError, OSError) as exc:
        return _refusal_report(schema=None, reason=str(exc), category=_classify_refusal(exc))

    try:
        schema = detect_schema(stored)
    except ValueError as exc:
        return _refusal_report(schema=None, reason=str(exc), category="INVALID-SCHEMA")

    pkg = schema.split("-")[0] if "-" in schema else "ftqc_compose"
    if pkg == "phase2_qldpc_cluster_certification" or pkg == "phase3_qldpc_cluster_certification":
        pkg = "ftqc_decoders"
    prov_cmp = _provenance_comparison(stored, pkg)

    if strict_clean and prov_cmp["dirty_warning"]:
        return _refusal_report(
            schema=schema,
            reason="DIRTY-PROVENANCE: receipt was generated from a dirty BootLoops working tree",
            category="DIRTY-PROVENANCE",
            provenance_cmp=prov_cmp,
        )

    spec = None
    if spec_obj_or_path is not None:
        try:
            spec = _load_json_or_obj(spec_obj_or_path, "spec", strict_json=True)
        except (ValueError, OSError) as exc:
            return _refusal_report(
                schema=schema,
                reason=str(exc),
                category=_classify_refusal(exc),
                provenance_cmp=prov_cmp,
            )

    # --- 1. ftqc_compose receipts (v1 and v2) & algorithm-cert payloads (v1..v3) ---
    if schema in ("ftqc_compose-1", "ftqc_compose-2", "ftqc_algo_cert-1", "ftqc_algo_cert-2", "ftqc_algo_cert-3"):
        if spec is None:
            return _refusal_report(
                schema=schema,
                reason="SPEC-REQUIRED: ftqc_compose verification requires --spec <spec.json>",
                category="SPEC-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        if schema in ("ftqc_compose-1", "ftqc_compose-2"):
            want_sha = digest(spec)
            if stored.get("input_sha256") != want_sha:
                return _refusal_report(
                    schema=schema,
                    reason=f"INPUT-DIGEST-MISMATCH: receipt input_sha256 {stored.get('input_sha256')} != {want_sha}",
                    category="INPUT-DIGEST-MISMATCH",
                    provenance_cmp=prov_cmp,
                )

        from ftqc_compose.__main__ import receipt as compose_receipt
        from ftqc_compose.algorithm_cert import algorithm_cert_result
        from ftqc_compose.surface_magic_factory import dependency_dir_scope

        try:
            with dependency_dir_scope(str(dep_dir) if dep_dir else None):
                if schema in ("ftqc_algo_cert-1", "ftqc_algo_cert-2", "ftqc_algo_cert-3"):
                    recomp = algorithm_cert_result(spec)
                else:
                    recomp = compose_receipt(spec)
        except Exception as exc:
            cat = _classify_refusal(exc)
            return _refusal_report(
                schema=schema,
                reason=str(exc),
                category=cat,
                provenance_cmp=prov_cmp,
                hint=_recompute_hint(stored) if cat == "SECURITY-UPGRADE" else None,
            )

        if canonical(recomp) == canonical(stored):
            return {
                "verified": True,
                "verdict": "EXACT",
                "schema": schema,
                "recomputed_schema": recomp.get("schema", recomp.get("cert_schema")),
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }

        if mode == "exact":
            all_diffs = diff_dicts(recomp, stored)
            return _refusal_report(
                schema=schema,
                reason="EXACT-MISMATCH: recomputed receipt differs from stored receipt under --mode exact",
                category="EXACT-MISMATCH",
                provenance_cmp=prov_cmp,
                diagnostics_diffs=all_diffs,
                hint=_recompute_hint(stored),
            )

        try:
            stored_claim = extract_claim(stored)
            recomp_claim = extract_claim(recomp)
        except ValueError as exc:
            return _refusal_report(
                schema=schema,
                reason=str(exc),
                category="CLAIM-DIGEST-MISMATCH",
                provenance_cmp=prov_cmp,
            )

        tier, c_diffs = compare_claims(stored_claim, recomp_claim)
        diag_diffs = diff_dicts(recomp.get("result", recomp), stored.get("result", stored), "result")

        if tier == "CLAIM-EQUIVALENT":
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "recomputed_schema": recomp.get("schema", recomp.get("cert_schema")),
                "claim_diffs": [],
                "diagnostics_diffs": diag_diffs,
                "provenance_comparison": prov_cmp,
            }

        if tier == "SOUND-STRONGER":
            if mode == "sound":
                return {
                    "verified": True,
                    "verdict": "SOUND-STRONGER",
                    "schema": schema,
                    "recomputed_schema": recomp.get("schema", recomp.get("cert_schema")),
                    "claim_diffs": c_diffs,
                    "diagnostics_diffs": diag_diffs,
                    "provenance_comparison": prov_cmp,
                }
            return _refusal_report(
                schema=schema,
                reason="SOUND-STRONGER: recomputed error bound is strictly tighter than stored; pass --mode sound to accept",
                category="BOUND-TIGHTENED",
                provenance_cmp=prov_cmp,
                claim_diffs=c_diffs,
                diagnostics_diffs=diag_diffs,
                hint="Rerun with `--mode sound` to accept strictly tighter bounds, or use `replay-at` for exact match.",
            )

        return _refusal_report(
            schema=schema,
            reason="CLAIM-MISMATCH: decisive certified quantities differ from recomputed evidence",
            category="CLAIM-MISMATCH",
            provenance_cmp=prov_cmp,
            claim_diffs=c_diffs,
            diagnostics_diffs=diag_diffs,
            hint=_recompute_hint(stored),
        )

    # --- 2. ftqc_codes ---
    if schema == "ftqc_codes-receipt-1":
        from ftqc_codes.certify import Refusal, verify as codes_verify

        try:
            lines = codes_verify(stored, full=full)
            return {
                "verified": True,
                "verdict": "EXACT" if mode == "exact" else "CLAIM-EQUIVALENT",
                "schema": schema,
                "checks": lines,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (Refusal, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="CODES-REFUSED", provenance_cmp=prov_cmp)

    # --- 3. ftqc_faults.audit ---
    if schema == "ftqc_faults-audit-receipt-1":
        from ftqc_faults.audit.certify import Refusal as AuditRefusal, verify as audit_verify

        try:
            lines = audit_verify(stored, full=full)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "checks": lines,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (AuditRefusal, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="FAULTS-REFUSED", provenance_cmp=prov_cmp)

    # --- 4. ftqc_decoders ---
    if schema == "ftqc_decoders-receipt-1":
        from ftqc_decoders.certify import RefusalError as DecRefusal, verify_receipt as dec_verify

        try:
            res = dec_verify(stored, target_study=spec)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (DecRefusal, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="DECODERS-REFUSED", provenance_cmp=prov_cmp)

    # --- 5. ftqc_extractors ---
    if schema == "ftqc_extractors-1":
        if spec is None:
            return _refusal_report(
                schema=schema,
                reason="SPEC-REQUIRED: ftqc_extractors verification requires --spec",
                category="SPEC-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        from ftqc_extractors.__main__ import verify as ext_verify

        try:
            ext_verify(spec, stored)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="EXTRACTORS-REFUSED", provenance_cmp=prov_cmp)

    # --- 6. ftqc_gadgets ---
    if schema == "ftqc_gadgets-cones-1":
        from ftqc_gadgets.cones import ConeError, verify as cones_verify

        try:
            res = cones_verify(stored)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ConeError, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="GADGETS-REFUSED", provenance_cmp=prov_cmp)

    if schema == "ftqc_gadgets-surgery-1":
        from ftqc_gadgets.surgery import verify as surg_verify

        try:
            surg_verify(stored)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="GADGETS-REFUSED", provenance_cmp=prov_cmp)

    # --- 7. ftqc_magic ---
    if schema == "ftqc_magic-receipt-1":
        if spec is None:
            return _refusal_report(
                schema=schema,
                reason="SPEC-REQUIRED: ftqc_magic verification requires --spec",
                category="SPEC-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        from ftqc_magic.certify import verify_receipt as magic_verify
        from ftqc_magic.ir import MagicRefusalError

        try:
            res = magic_verify(spec, stored, strict_source_sha=(mode == "exact"))
            return {
                "verified": True,
                "verdict": "EXACT" if mode == "exact" else "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (MagicRefusalError, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="MAGIC-REFUSED", provenance_cmp=prov_cmp)

    # --- 8. ftqc_uncompute ---
    if schema == "ftqc_uncompute-receipt-1":
        if receipt_path is None:
            return _refusal_report(
                schema=schema,
                reason="PATH-REQUIRED: ftqc_uncompute receipt verifier requires a file path",
                category="PATH-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        from ftqc_uncompute.certify import verify_receipt_file

        ok, errs = verify_receipt_file(receipt_path, target_path=spec_path)
        if ok:
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        return _refusal_report(
            schema=schema,
            reason="; ".join(errs),
            category="UNCOMPUTE-REFUSED",
            provenance_cmp=prov_cmp,
        )

    if schema == "ftqc_uncompute-blocks-1":
        if spec is None:
            return _refusal_report(
                schema=schema,
                reason="SPEC-REQUIRED: ftqc_uncompute-blocks-1 requires --spec",
                category="SPEC-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        from ftqc_uncompute.blocks import receipt as blocks_receipt

        recomp = blocks_receipt(spec)
        if canonical(extract_claim(recomp)) == canonical(extract_claim(stored)):
            return {
                "verified": True,
                "verdict": "EXACT" if canonical(recomp) == canonical(stored) else "CLAIM-EQUIVALENT",
                "schema": schema,
                "claim_diffs": [],
                "diagnostics_diffs": diff_dicts(recomp, stored),
                "provenance_comparison": prov_cmp,
            }
        return _refusal_report(
            schema=schema,
            reason="CLAIM-MISMATCH: ftqc_uncompute blocks receipt differs",
            category="UNCOMPUTE-REFUSED",
            provenance_cmp=prov_cmp,
            claim_diffs=diff_dicts(extract_claim(recomp), extract_claim(stored)),
        )

    # --- 9. ftqc_non_css ---
    if schema == "ftqc_non_css-percolation-1":
        from .registry import reconstruct_non_css_model
        from ftqc_non_css.contraction import StageIConfig
        from ftqc_non_css.percolation_kp import verify_bipartite_perc_witness

        try:
            diag = stored.get("diagnostics", {})
            smeta = diag.get("scope_meta", {})
            if isinstance(spec, dict) and "code" in spec:
                code_nm = str(spec["code"])
                sc_nm = str(spec.get("scope", smeta.get("scope", "static")))
                p_s = str(spec["prior_p"])
                d_in = int(spec["d_lb"])
                s1 = spec.get("stage1_receipt")
            else:
                code_nm = str(diag["code"])
                sc_nm = str(smeta["scope"])
                d_in = int(smeta["d_lb_input"])
                if isinstance(spec, dict) and "prior_p" in spec:
                    p_s = str(spec["prior_p"])
                elif "prior_p" in diag:
                    p_s = str(diag["prior_p"])
                elif "per_qubit_read_budget" in diag.get("spam_audit", {}):
                    rb = Fraction(str(diag["spam_audit"]["per_qubit_read_budget"]))
                    p_est = rb * Fraction(10, 11)
                    p_s = f"{p_est.numerator}/{p_est.denominator}"
                else:
                    p_s = str(stored["witness"]["q_orb"][0])
                s1 = None
            _c, model, d_eff, _sm = reconstruct_non_css_model(code_nm, sc_nm, p_s, d_in)
            tc = int(stored["claim"]["t_core"])
            cfg = StageIConfig(d_lb=d_eff, t_core=tc, r_trap=max(1, tc), r_ball=max(1, (tc + 1) // 2))
            res = verify_bipartite_perc_witness(model, cfg, stored, stage1_receipt=s1)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc), provenance_cmp=prov_cmp)

    if schema == "ftqc_non_css-distance-1":
        from ftqc_non_css.distance_lrat import (
            verify_distance_lrat_receipt,
            verify_orbit_distance_bnb_receipt,
            verify_orbit_distance_lrat_receipt,
        )
        from ftqc_non_css.roster import get_code

        try:
            claim = stored["claim"]
            diag = stored.get("diagnostics", {})
            code, _ = get_code(str(claim["code"]))
            pm = str(claim.get("proof_method", ""))
            if "bnb" in pm:
                sp = {int(k): gzip.decompress(base64.b64decode(str(v).encode("ascii"))) for k, v in diag["shard_proofs_b64_gz"].items()}
                res = verify_orbit_distance_bnb_receipt(code, stored, sp)
            elif "orbit" in pm and "lrat" in pm:
                sp = {int(k): gzip.decompress(base64.b64decode(str(v).encode("ascii"))) for k, v in diag["shard_lrat_b64_gz"].items()}
                res = verify_orbit_distance_lrat_receipt(code, stored, sp)
            else:
                pf = gzip.decompress(base64.b64decode(str(diag["lrat_b64_gz"]).encode("ascii"))) if "lrat_b64_gz" in diag else spec["proof_bytes"]
                res = verify_distance_lrat_receipt(code, stored, pf)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc), provenance_cmp=prov_cmp)

    if schema == "ftqc_non_css-trapping-1":
        if not isinstance(spec, dict) or "proof_bytes" not in spec or "trap_table" not in spec:
            return _refusal_report(schema=schema, reason="SPEC-REQUIRED: ftqc_non_css-trapping-1 requires spec with trap_table and proof_bytes", category="SPEC-REQUIRED", provenance_cmp=prov_cmp)
        from .registry import reconstruct_non_css_model
        from ftqc_non_css.contraction import StageIConfig, verify_trapping_completeness_lrat

        try:
            _c, model, d_eff, _sm = reconstruct_non_css_model(str(spec["code"]), str(spec.get("scope", "static")), str(spec["prior_p"]), int(spec["d_lb"]))
            tc = int(spec["t_core"])
            cfg = StageIConfig(d_lb=d_eff, t_core=tc, r_trap=max(1, tc), r_ball=max(1, (tc + 1) // 2))
            res = verify_trapping_completeness_lrat(model, cfg, spec["trap_table"], stored, spec["proof_bytes"])
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc), provenance_cmp=prov_cmp)

    return _refusal_report(
        schema=schema,
        reason=f"UNSUPPORTED-SCHEMA: no automated replay verifier registered for {schema!r}",
        category="UNSUPPORTED-SCHEMA",
        provenance_cmp=prov_cmp,
    )
