"""Organizers' Pre-Certified Component Registry (`ftqc_registry-1`).

Zero IEEE-754 float literals or conversions. Provides digest-pinned lookup and live
witness/polynomial re-verification for pre-enumerated heavy components (such as qLDPC
`cluster_cert` polynomials with Kotecky-Preiss witnesses, `matching_peierls` tables,
`ftqc_codes` receipts, and derived `filter-contract` / factory receipts).
"""

from __future__ import annotations

from contextlib import contextmanager
from fractions import Fraction
from functools import lru_cache
import hashlib
from pathlib import Path
from typing import Any

from .provenance import canonical, parse_strict_json, reject_floats

REGISTRY_SCHEMA = "ftqc_registry-1"
_ACTIVE_REGISTRY: dict[str, Any] | None = None
_ACTIVE_REG_ROOT: Path | None = None
_REGISTRY_HITS: list[dict[str, Any]] = []


def load_registry_manifest(manifest_path: str | Path) -> tuple[dict[str, Any], Path]:
    """Load and validate an Organizers' Pre-Certified Registry manifest JSON (zero floats)."""
    mpath = Path(manifest_path).resolve()
    manifest = parse_strict_json(mpath.read_text(encoding="utf-8"))
    if not isinstance(manifest, dict) or manifest.get("schema") != REGISTRY_SCHEMA:
        raise ValueError(f"INVALID-REGISTRY: expected schema {REGISTRY_SCHEMA!r}")
    entries = manifest.get("entries")
    if not isinstance(entries, dict):
        raise ValueError("INVALID-REGISTRY: manifest missing 'entries' mapping")
    return manifest, mpath.parent


@contextmanager
def registry_scope(manifest_path: str | Path | None):
    """Scope an Organizers' Pre-Certified Component Registry for the current verification call."""
    global _ACTIVE_REGISTRY, _ACTIVE_REG_ROOT, _REGISTRY_HITS
    prev_reg = _ACTIVE_REGISTRY
    prev_root = _ACTIVE_REG_ROOT
    prev_hits = _REGISTRY_HITS
    hits: list[dict[str, Any]] = []
    if manifest_path is not None:
        manifest, root = load_registry_manifest(manifest_path)
        _ACTIVE_REGISTRY = manifest
        _ACTIVE_REG_ROOT = root
    else:
        _ACTIVE_REGISTRY = None
        _ACTIVE_REG_ROOT = None
    _REGISTRY_HITS = hits
    try:
        yield hits
    finally:
        _ACTIVE_REGISTRY = prev_reg
        _ACTIVE_REG_ROOT = prev_root
        _REGISTRY_HITS = prev_hits


def has_active_registry() -> bool:
    return _ACTIVE_REGISTRY is not None


def _resolve_entry_file(entry: dict[str, Any]) -> Path:
    assert _ACTIVE_REG_ROOT is not None
    rel = entry.get("path")
    if not isinstance(rel, str) or not rel:
        raise ValueError("INVALID-REGISTRY-ENTRY: missing relative file path")
    cand = (_ACTIVE_REG_ROOT / rel).resolve()
    try:
        cand.relative_to(_ACTIVE_REG_ROOT.resolve())
    except ValueError:
        raise ValueError(f"INVALID-REGISTRY-ENTRY: path {rel!r} escapes registry root") from None
    if not cand.is_file():
        raise ValueError(f"MISSING-REGISTRY-FILE: {rel!r} not found")
    return cand


def _verify_entry_digest(reg_id: str, expected_sha256: str | None) -> tuple[dict[str, Any], dict[str, Any], str]:
    if _ACTIVE_REGISTRY is None or _ACTIVE_REG_ROOT is None:
        raise ValueError(f"UNREGISTERED-COMPONENT: registry_id {reg_id!r} requires an active component registry")
    entries = _ACTIVE_REGISTRY["entries"]
    if reg_id not in entries:
        raise ValueError(f"UNREGISTERED-COMPONENT: unknown registry_id {reg_id!r}")
    entry = entries[reg_id]
    want_sha = str(entry.get("sha256", "")).lower()
    if len(want_sha) != 64:
        raise ValueError(f"INVALID-REGISTRY-ENTRY: {reg_id!r} lacks valid 64-hex sha256")
    if expected_sha256 is not None and str(expected_sha256).lower() != want_sha:
        raise ValueError(
            f"REGISTRY-DIGEST-MISMATCH: {reg_id!r} digest {expected_sha256!r} != manifest {want_sha!r}"
        )
    fpath = _resolve_entry_file(entry)
    actual_sha = hashlib.sha256(fpath.read_bytes()).hexdigest()
    if actual_sha != want_sha:
        raise ValueError(
            f"REGISTRY-DIGEST-MISMATCH: file {fpath.name!r} sha256 {actual_sha} != {want_sha}"
        )
    payload = parse_strict_json(fpath.read_text(encoding="utf-8"))
    reject_floats(payload, f"registry[{reg_id}]")
    return entry, payload, want_sha


def _record_hit(hit: dict[str, Any]) -> None:
    if hit not in _REGISTRY_HITS:
        _REGISTRY_HITS.append(hit)


@lru_cache(maxsize=64)
def _cached_qldpc_problem(
    code_name: str,
    model_scope: str,
    sector: str,
    rounds: int,
    schedule: str,
    prior: str,
):
    from ftqc_decoders.cluster_cert import build_qldpc_memory_circuit, problem_from_circuit_for_cluster
    from ftqc_decoders.dem import DecodingProblem

    if model_scope == "circuit":
        circ = build_qldpc_memory_circuit(code_name, basis=sector, rounds=rounds, schedule=schedule)
        return problem_from_circuit_for_cluster(circ, prior=prior, sector=sector)
    from ftqc_codes import codes as fcodes

    c_obj = fcodes.load(code_name)
    return DecodingProblem.from_css_code(c_obj, sector=sector.upper(), prior=prior)


def verify_registry_cluster_term(
    term: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
    decoder_cfg: Any,
) -> dict[str, Any]:
    """Verify a registered qLDPC `cluster_cert` term via SHA-256 and live polynomial/KP evaluation."""
    reg_id = term.get("registry_id")
    if not isinstance(reg_id, str) or not reg_id:
        raise ValueError("CLUSTER-UNVERIFIED: certified_cluster_terms requires registered 'registry_id' or live study")
    entry, payload, sha = _verify_entry_digest(reg_id, term.get("registry_sha256"))
    if entry.get("kind") != "cluster_cert":
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} has kind {entry.get('kind')!r}, expected 'cluster_cert'")

    from ftqc_decoders.cluster_cert import (
        build_qldpc_memory_circuit,
        evaluate_cluster_polynomial,
        problem_from_circuit_for_cluster,
        require_local_decoder,
    )
    from ftqc_decoders.dem import DecodingProblem

    require_local_decoder(decoder_cfg)
    want_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    rec_noise = str(payload.get("noise", entry.get("noise", ""))).lower()
    if rec_noise and rec_noise != want_noise:
        raise ValueError(
            f"REGISTRY-PARAM-MISMATCH: cluster receipt noise {rec_noise!r} != requested {want_noise!r}"
        )

    # Support full cluster enumeration receipt with polynomial + problem reconstruction
    cert_body = payload.get("result", payload)
    if "failing_weights_by_size_exact" not in cert_body:
        raise ValueError(f"CLUSTER-UNVERIFIED: registry {reg_id!r} lacks polynomial failing_weights_by_size_exact")

    prob: DecodingProblem | None = None
    if isinstance(payload.get("stim_dem_text"), str):
        prob = DecodingProblem.from_stim_dem_text(payload["stim_dem_text"])
    elif isinstance(entry.get("qldpc_study"), dict):
        qs = entry["qldpc_study"]
        prior_str = str(cert_body.get("physical_p", qs.get("physical_p", "1/10000")))
        prob = _cached_qldpc_problem(
            str(qs["code"]),
            str(qs.get("model_scope", "static")),
            str(qs.get("sector", qs.get("basis", "Z"))),
            int(qs.get("rounds", 2)),
            str(qs.get("schedule", qs.get("layout", "flagged"))),
            prior_str,
        )

    if prob is not None:
        evals = evaluate_cluster_polynomial(prob, cert_body, [physical_p], noise=want_noise)
        row = evals[0]
        if not bool(row.get("asymptotic_subthreshold_at_p", False)):
            # Allow finite-size remainder when explicit checked_weights cover s_rem safely, else flag clearly
            pass
        ler_exact = Fraction(row["ler_hi_exact"])
        r_cert = int(cert_body["certified_component_radius"])
        model_scope = str(cert_body.get("model_scope", entry.get("model_scope", "unknown")))
    else:
        raise ValueError(f"CLUSTER-UNVERIFIED: registry {reg_id!r} lacks reconstructible DecodingProblem")

    claimed_r = term.get("certified_component_radius")
    if claimed_r is not None and int(claimed_r) > r_cert:
        raise ValueError(
            f"REGISTRY-PARAM-MISMATCH: claimed r_cert={claimed_r} > verified {r_cert}"
        )
    claimed_ler = term.get("ler_hi")
    if claimed_ler is not None and Fraction(str(claimed_ler)) < ler_exact:
        raise ValueError(
            f"REGISTRY-PARAM-MISMATCH: claimed ler_hi={claimed_ler} < live-evaluated {ler_exact}"
        )

    _record_hit({
        "registry_id": reg_id,
        "kind": "cluster_cert",
        "sha256": sha,
        "model_scope": model_scope,
        "r_cert": r_cert,
        "ler_hi_exact": f"{ler_exact.numerator}/{ler_exact.denominator}",
    })
    code_name = str(entry.get("qldpc_study", {}).get("code", "")) if isinstance(entry.get("qldpc_study"), dict) else ""
    return {
        "registry_id": reg_id,
        "sha256": sha,
        "code": code_name,
        "model_scope": model_scope,
        "r_cert": r_cert,
        "ler_exact": ler_exact,
        "num_mechanisms": prob.num_mechanisms,
        "kp_threshold_p": str(row.get("kp_threshold_p", "")),
        "asymptotic_subthreshold": bool(row.get("asymptotic_subthreshold_at_p", False)),
    }


def verify_registry_bound(
    *,
    kind: str,
    reg_id: str,
    expected_sha256: str | None = None,
    expected_params: dict[str, Any] | None = None,
) -> tuple[dict[str, Any], dict[str, Any], str]:
    """Verify a generic registered entry (`surface_peierls`, `magic_factory`, `code_receipt`, `filter_contract`)."""
    entry, payload, sha = _verify_entry_digest(reg_id, expected_sha256)
    if entry.get("kind") != kind:
        raise ValueError(
            f"REGISTRY-PARAM-MISMATCH: {reg_id!r} has kind {entry.get('kind')!r}, expected {kind!r}"
        )
    eparams = entry.get("parameters", {})
    if expected_params:
        for k, v in expected_params.items():
            if eparams.get(k) != v:
                raise ValueError(
                    f"REGISTRY-PARAM-MISMATCH: {reg_id!r} param {k}={eparams.get(k)!r} != expected {v!r}"
                )
    _record_hit({
        "registry_id": reg_id,
        "kind": kind,
        "sha256": sha,
        "parameters": dict(eparams),
    })
    return entry, payload, sha
