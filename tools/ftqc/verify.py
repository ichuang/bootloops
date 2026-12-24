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
import hashlib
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
    "DISTANCE-UNBOUND",
    "DISTANCE-BUDGET-EXCEEDED",
    "DEPENDENCY-MISSING",
    "BNB-PROOF-DIGEST-MISMATCH",
    "INVALID-BNB-PROOF",
    "LRAT-DIGEST-MISMATCH",
    "DISTANCE-UNVERIFIED",
    "INVALID-CSS-AUTOMORPHISM",
    "NON-GRAPHLIKE-MECHANISM",
    "AFT-UNSOUND-HYPEREDGE-SPLIT",
    "AFT-LOP-WEIGHT-UNDERCOUNT",
    "AFT-CONNECTIVITY-VIOLATION",
    "AFT-DISTANCE-COLLAPSE",
    "AFT-UNPAID-WINDOW-CUT",
    "AFT-MWD-CEILING-FORBIDDEN",
    "AFT-NON-CSS-PULLBACK",
    "AFT-SPECTATOR-IDLE-MISSING",
    "AFT-CYCLE-HOLONOMY-VIOLATION",
    "AFT-PLAQUETTE-MISALIGNMENT",
    "AFT-RESOLVENT-UNVERIFIED",
    "CLOCK-UNIT-MISSING",
    "MIXED-CLOCK-FACTORY-UNIT",
    "FACTORY-BATCH-CORRELATION-MISMATCH",
    "DEPTH-BELOW-LOGICAL-DAG",
    "REACTION-LATENCY-VIOLATION",
    "UNANCHORED-CONDITIONAL-DEP",
    "WINDOW-WALL-UNDERCOUNT",
    "BERNOULLI-LS-FORBIDDEN",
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


def _exact_report(
    schema: str, stored: dict[str, Any], rebuilds: list[Any], prov_cmp: dict[str, Any], **extra: Any
) -> dict[str, Any]:
    """`EXACT` if a rebuilt receipt has the stored canonical bytes, otherwise a refusal.

    `rebuilds` are functions, tried in order. The first is the default way to build the receipt;
    the differences are reported against it. Later ones are optional settings that the receipt
    does not record, so one that cannot run here is passed over.
    """
    want, first = canonical(stored), None
    for i, rebuild in enumerate(rebuilds):
        try:
            recomp = rebuild()
        except Exception:
            if i == 0:
                raise
            continue
        if canonical(recomp) == want:
            return {
                "verified": True,
                "verdict": "EXACT",
                "schema": schema,
                **extra,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        first = recomp if first is None else first
    return _refusal_report(
        schema=schema,
        reason="EXACT-MISMATCH: recomputed receipt differs from stored receipt under --mode exact",
        category="EXACT-MISMATCH",
        provenance_cmp=prov_cmp,
        diagnostics_diffs=diff_dicts(first, stored),
        hint="Rerun with `--mode claim` to check the claims alone.",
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

    if schema.startswith("ftqc_non_css-") and receipt_path is not None:
        try:
            stored = parse_strict_json(receipt_path.read_text(encoding="utf-8"), allow_duplicate_keys=False)
        except (ValueError, OSError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc))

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
    if schema in ("ftqc_compose-1", "ftqc_compose-2", "ftqc_algo_cert-1", "ftqc_algo_cert-2", "ftqc_algo_cert-3", "ftqc_algo_cert-4"):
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
                if schema in ("ftqc_algo_cert-1", "ftqc_algo_cert-2", "ftqc_algo_cert-3", "ftqc_algo_cert-4"):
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
            if mode == "exact":
                from ftqc_codes.__main__ import exact_replay

                return _exact_report(schema, stored, [lambda: exact_replay(stored)], prov_cmp, checks=lines)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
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
            if mode == "exact":
                from ftqc_magic.certify import build_receipt as magic_build

                return _exact_report(
                    schema,
                    stored,
                    [lambda: magic_build(spec), lambda: magic_build(spec, crosscheck_external=True)],
                    prov_cmp,
                    details=res,
                )
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (MagicRefusalError, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="MAGIC-REFUSED", provenance_cmp=prov_cmp)

    # --- 7b. ftqc_borrowed_id ---
    if schema == "ftqc_borrowed_id-receipt-1":
        if spec is None:
            return _refusal_report(
                schema=schema,
                reason="SPEC-REQUIRED: ftqc_borrowed_id verification requires --spec",
                category="SPEC-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        from ftqc_borrowed_id.borrowed_id import BorrowedIdRefusalError
        from ftqc_borrowed_id.certify import verify_receipt as borrowed_id_verify

        try:
            res = borrowed_id_verify(spec, stored, strict_source_sha=(mode == "exact"))
            if mode == "exact":
                from ftqc_borrowed_id.certify import build_receipt as borrowed_id_build

                return _exact_report(
                    schema,
                    stored,
                    [lambda: borrowed_id_build(spec), lambda: borrowed_id_build(spec, crosscheck_statevector=True)],
                    prov_cmp,
                    details=res,
                )
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (BorrowedIdRefusalError, ValueError, KeyError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category="BORROWED-ID-REFUSED", provenance_cmp=prov_cmp)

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
    if schema in ("ftqc_non_css-percolation-1", "ftqc_non_css-percolation-2"):
        from ftqc_non_css.reconstruct import reconstruct_non_css_model
        from ftqc_compose.surface_magic_factory import _resolve_dependency_file, dependency_dir_scope
        from ftqc_non_css.contraction import StageIConfig
        from ftqc_non_css.distance_lrat import build_and_verify_distance_binding
        from ftqc_non_css.percolation_kp import verify_bipartite_perc_witness

        try:
            claim = stored.get("claim")
            if not isinstance(claim, dict):
                raise ValueError("CODE-RECEIPT-UNVERIFIED: missing claim object")
            diag = stored.get("diagnostics", {})
            if not isinstance(diag, dict):
                raise ValueError("CODE-RECEIPT-UNVERIFIED: diagnostics must be an object")
            smeta = diag.get("scope_meta", {})
            if not isinstance(smeta, dict):
                raise ValueError("CODE-RECEIPT-UNVERIFIED: diagnostics.scope_meta must be an object")

            if isinstance(spec, dict) and "code" in spec:
                code_nm = str(spec["code"])
                sc_nm = str(spec.get("scope", smeta.get("scope", "static")))
                p_s = str(spec["prior_p"])
                d_in_raw = spec["d_lb"]
                if type(d_in_raw) is not int or d_in_raw < 1:
                    raise ValueError("DISTANCE-UNVERIFIED: spec d_lb must be a positive exact int")
                d_in = d_in_raw
                s1 = spec.get("stage1_receipt")
                if "code" in diag and str(diag["code"]) != code_nm:
                    raise ValueError(f"CODE-RECEIPT-UNVERIFIED: spec code {code_nm!r} != diagnostics.code {diag['code']!r}")
                if "scope" in spec and "scope" in smeta and str(smeta["scope"]) != str(spec["scope"]):
                    raise ValueError(f"CODE-RECEIPT-UNVERIFIED: spec scope {spec['scope']!r} != diagnostics scope {smeta['scope']!r}")
                if "d_lb_input" in smeta:
                    smeta_din = smeta["d_lb_input"]
                    if type(smeta_din) is not int or smeta_din != d_in:
                        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: spec d_lb {d_in} != diagnostics d_lb_input {smeta_din!r}")
                if "prior_p" in diag and Fraction(str(diag["prior_p"])) != Fraction(p_s):
                    raise ValueError(f"CODE-RECEIPT-UNVERIFIED: spec prior_p {p_s!r} != diagnostics prior_p {diag['prior_p']!r}")
            else:
                code_nm = str(diag["code"])
                sc_nm = str(smeta["scope"])
                d_in_raw = smeta["d_lb_input"]
                if type(d_in_raw) is not int or d_in_raw < 1:
                    raise ValueError("DISTANCE-UNVERIFIED: diagnostics.scope_meta.d_lb_input must be a positive exact int")
                d_in = d_in_raw
                if isinstance(spec, dict) and "prior_p" in spec:
                    p_s = str(spec["prior_p"])
                    if "prior_p" in diag and Fraction(str(diag["prior_p"])) != Fraction(p_s):
                        raise ValueError("CODE-RECEIPT-UNVERIFIED: spec prior_p mismatch vs diagnostics")
                elif "prior_p" in diag:
                    p_s = str(diag["prior_p"])
                elif "per_qubit_read_budget" in diag.get("spam_audit", {}):
                    rb = Fraction(str(diag["spam_audit"]["per_qubit_read_budget"]))
                    p_est = rb * Fraction(10, 11)
                    p_s = f"{p_est.numerator}/{p_est.denominator}"
                else:
                    p_s = str(stored["witness"]["q_orb"][0])
                s1 = None

            nr_v = diag.get("noise_rates") if isinstance(diag.get("noise_rates"), dict) else (smeta.get("noise_rates") if isinstance(smeta.get("noise_rates"), dict) else None)
            af_v = smeta.get("ancilla_factory_params") if isinstance(smeta.get("ancilla_factory_params"), dict) else None
            _c, model, d_eff, _sm = reconstruct_non_css_model(
                code_nm, sc_nm, p_s, d_in, noise_rates=nr_v, ancilla_factory_params=af_v
            )
            if schema == "ftqc_non_css-percolation-2" or "code_sha256" in claim:
                if claim.get("code_sha256") != _c.canonical_sha256():
                    raise ValueError("CODE-RECEIPT-UNVERIFIED: percolation claim.code_sha256 mismatch")
            if "d_eff" in claim:
                if type(claim["d_eff"]) is not int or claim["d_eff"] != d_eff:
                    raise ValueError(f"CODE-RECEIPT-UNVERIFIED: percolation claim.d_eff {claim['d_eff']!r} != {d_eff}")

            tc = claim.get("t_core")
            if type(tc) is not int or tc < 0:
                raise ValueError("FORGED-BIPARTITE-KP-WITNESS: claim.t_core must be a non-negative exact int")
            has_d2_v = isinstance(claim.get("stage1_d2_cert"), dict)
            claims_s1_v = bool(diag.get("stage1_lrat_verified") is True) or has_d2_v
            rb_v = claim.get("r_ball")
            if has_d2_v:
                eff_rb_v = int(rb_v) if rb_v is not None else max(1, tc)
                cfg = StageIConfig(d_lb=d_eff, t_core=tc, r_trap=max(1, tc), r_ball=eff_rb_v, require_complete_ball=True)
                if s1 is None:
                    s1 = claim["stage1_d2_cert"]
            elif claims_s1_v and s1 is None and not isinstance(diag.get("stage1_trapping"), dict):
                raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: stage1_lrat_verified=True without LRAT or stage1_d2_cert")
            else:
                eff_rb_v = int(rb_v) if rb_v is not None else max(1, (tc + 1) // 2)
                cfg = StageIConfig(d_lb=d_eff, t_core=tc, r_trap=max(1, tc), r_ball=eff_rb_v)

            if schema == "ftqc_non_css-percolation-1" and "distance_binding" in claim:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: distance_binding requires schema ftqc_non_css-percolation-2")

            if schema == "ftqc_non_css-percolation-2":
                binding_claim = claim.get("distance_binding")
                if not isinstance(binding_claim, dict) or not isinstance(binding_claim.get("receipts"), list) or not binding_claim["receipts"]:
                    raise ValueError("DISTANCE-UNBOUND: ftqc_non_css-percolation-2 requires claim.distance_binding")
                if type(binding_claim.get("d_lb_proved")) is not int:
                    raise ValueError("CODE-RECEIPT-UNVERIFIED: distance_binding.d_lb_proved must be an exact int")
                loaded_items: list[tuple[str, dict[str, Any]]] = []
                dep_scope_val = str(dep_dir) if dep_dir is not None else None
                with dependency_dir_scope(dep_scope_val):
                    for idx, r_entry in enumerate(binding_claim["receipts"]):
                        if not isinstance(r_entry, dict):
                            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: distance_binding.receipts[{idx}] must be an object")
                        want_sha = r_entry.get("sha256")
                        if type(want_sha) is not str or len(want_sha) != 64 or want_sha != want_sha.lower() or any(ch not in "0123456789abcdef" for ch in want_sha):
                            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: invalid sha256 in distance_binding.receipts[{idx}]")
                        dep_file = _resolve_dependency_file(None, None, want_sha)
                        if dep_file is None or not Path(dep_file).is_file():
                            raise ValueError(
                                f"DEPENDENCY-MISSING: bound distance receipt {want_sha} not found (pass --dep-dir <dir>)"
                            )
                        raw_dep = Path(dep_file).read_bytes()
                        got_sha = hashlib.sha256(raw_dep).hexdigest()
                        if got_sha != want_sha:
                            raise ValueError(
                                f"CODE-RECEIPT-UNVERIFIED: distance receipt digest mismatch ({got_sha} != {want_sha})"
                            )
                        dep_obj = parse_strict_json(raw_dep.decode("utf-8"), allow_duplicate_keys=False)
                        if not isinstance(dep_obj, dict):
                            raise ValueError("CODE-RECEIPT-UNVERIFIED: bound distance receipt must be a JSON object")
                        loaded_items.append((want_sha, dep_obj))

                # Always enforce proved distance >= input d_in (prior to any circuit-hook d_eff reduction).
                rebuilt_binding = build_and_verify_distance_binding(_c, d_in, loaded_items)
                if canonical(rebuilt_binding) != canonical(binding_claim):
                    raise ValueError("CODE-RECEIPT-UNVERIFIED: stored distance_binding disagrees with replayed receipts")
                res = verify_bipartite_perc_witness(model, cfg, stored, stage1_receipt=s1)
                res = {
                    **res,
                    "distance_binding_verified": True,
                    "d_lb_proved": rebuilt_binding["d_lb_proved"],
                }
                return {
                    "verified": True,
                    "verdict": "CLAIM-EQUIVALENT",
                    "schema": schema,
                    "details": res,
                    "claim_diffs": [],
                    "diagnostics_diffs": [],
                    "provenance_comparison": prov_cmp,
                }

            # Unbound ftqc_non_css-percolation-1 (decision D-C)
            res = verify_bipartite_perc_witness(model, cfg, stored, stage1_receipt=s1)
            if mode == "sound":
                return _refusal_report(
                    schema=schema,
                    reason="DISTANCE-UNBOUND: ftqc_non_css-percolation-1 has no bound distance proof (refused in --mode sound)",
                    category="SECURITY-UPGRADE",
                    provenance_cmp=prov_cmp,
                )
            res = {**res, "conditional": ["d_lb unproved"]}
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError, TypeError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc), provenance_cmp=prov_cmp)

    if schema == "ftqc_non_css-distance-1":
        from ftqc_non_css.distance_lrat import verify_distance_receipt_payload
        from ftqc_non_css.roster import get_code

        try:
            claim = stored.get("claim")
            if not isinstance(claim, dict):
                raise ValueError("CODE-RECEIPT-UNVERIFIED: missing claim object")
            code_nm = claim.get("code")
            if type(code_nm) is not str or not code_nm:
                raise ValueError("CODE-RECEIPT-UNVERIFIED: claim.code must be a non-empty string")
            code, _ = get_code(code_nm)
            fallback_pf = spec.get("proof_bytes") if isinstance(spec, dict) else None
            res = verify_distance_receipt_payload(code, stored, fallback_proof_bytes=fallback_pf)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError, TypeError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc), provenance_cmp=prov_cmp)

    if schema == "ftqc_non_css-trapping-1":
        if not isinstance(spec, dict) or "proof_bytes" not in spec or "trap_table" not in spec:
            return _refusal_report(schema=schema, reason="SPEC-REQUIRED: ftqc_non_css-trapping-1 requires spec with trap_table and proof_bytes", category="SPEC-REQUIRED", provenance_cmp=prov_cmp)
        from ftqc_non_css.reconstruct import reconstruct_non_css_model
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

    if schema == "ftqc_non_css-cluster-1":
        from ftqc_non_css.reconstruct import reconstruct_non_css_model
        from ftqc_non_css.symplectic_cluster import verify_symplectic_cluster_receipt

        try:
            cl = stored["claim"]
            diag = stored["diagnostics"]
            p_str = str(spec["physical_p"]) if isinstance(spec, dict) and "physical_p" in spec else "1/10000"
            _c, model, _deff, _sm = reconstruct_non_css_model(
                str(cl["code"]),
                str(cl["model_scope"]),
                p_str,
                int(diag.get("d_lb_input", 3)),
                include_observables=True,
            )
            replay_full = bool(spec.get("replay_full", False)) if isinstance(spec, dict) else False
            res = verify_symplectic_cluster_receipt(model, stored, replay_full=replay_full)
            return {
                "verified": True,
                "verdict": "CLAIM-EQUIVALENT",
                "schema": schema,
                "details": res,
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        except (ValueError, KeyError, TypeError) as exc:
            return _refusal_report(schema=schema, reason=str(exc), category=_classify_refusal(exc), provenance_cmp=prov_cmp)

    if schema == "ftqc_non_css-ancilla-factory-1":
        from ftqc_non_css.ancilla_factory import verify_ancilla_factory_receipt
        from ftqc_non_css.roster import get_code

        try:
            code, _ = get_code(str(stored["claim"]["code"]))
            res = verify_ancilla_factory_receipt(code, stored)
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

    # --- 10. ftqc_aft ---
    if schema in ("ftqc_aft-circuit-1", "ftqc_aft-factory-1", "ftqc_aft-compose-1"):
        if spec is None:
            return _refusal_report(
                schema=schema,
                reason=f"SPEC-REQUIRED: {schema} verification requires --spec <spec.json>",
                category="SPEC-REQUIRED",
                provenance_cmp=prov_cmp,
            )
        want_sha = digest(spec)
        if stored.get("input_sha256") != want_sha:
            return _refusal_report(
                schema=schema,
                reason=f"INPUT-DIGEST-MISMATCH: receipt input_sha256 {stored.get('input_sha256')} != {want_sha}",
                category="INPUT-DIGEST-MISMATCH",
                provenance_cmp=prov_cmp,
            )
        from ftqc_aft.aft_compose import certify_aft_compose
        from ftqc_aft.aft_factories import certify_aft_factory
        from ftqc_aft.lop_projector import certify_lop_circuit
        from ftqc_compose.surface_magic_factory import dependency_dir_scope
        try:
            with dependency_dir_scope(str(dep_dir) if dep_dir else None):
                if schema == "ftqc_aft-circuit-1":
                    recomp = certify_lop_circuit(spec)
                elif schema == "ftqc_aft-factory-1":
                    recomp = certify_aft_factory(spec)
                else:
                    recomp = certify_aft_compose(spec)
        except Exception as exc:
            return _refusal_report(
                schema=schema,
                reason=str(exc),
                category=_classify_refusal(exc),
                provenance_cmp=prov_cmp,
            )
        if canonical(recomp) == canonical(stored):
            return {
                "verified": True,
                "verdict": "EXACT",
                "schema": schema,
                "recomputed_schema": recomp.get("schema"),
                "claim_diffs": [],
                "diagnostics_diffs": [],
                "provenance_comparison": prov_cmp,
            }
        if mode == "exact":
            return _refusal_report(
                schema=schema,
                reason="EXACT-MISMATCH: recomputed ftqc_aft receipt differs under --mode exact",
                category="EXACT-MISMATCH",
                provenance_cmp=prov_cmp,
                diagnostics_diffs=diff_dicts(recomp, stored),
            )
        tier, c_diffs = compare_claims(extract_claim(stored), extract_claim(recomp))
        if tier in ("CLAIM-EQUIVALENT", "SOUND-STRONGER") and (tier == "CLAIM-EQUIVALENT" or mode == "sound"):
            return {
                "verified": True,
                "verdict": tier,
                "schema": schema,
                "recomputed_schema": recomp.get("schema"),
                "claim_diffs": c_diffs,
                "diagnostics_diffs": diff_dicts(recomp.get("result", {}), stored.get("result", {}), "result"),
                "provenance_comparison": prov_cmp,
            }
        return _refusal_report(
            schema=schema,
            reason="CLAIM-MISMATCH: ftqc_aft receipt differs from recomputed evidence",
            category="CLAIM-MISMATCH",
            provenance_cmp=prov_cmp,
            claim_diffs=c_diffs,
        )

    return _refusal_report(
        schema=schema,
        reason=f"UNSUPPORTED-SCHEMA: no automated replay verifier registered for {schema!r}",
        category="UNSUPPORTED-SCHEMA",
        provenance_cmp=prov_cmp,
    )
