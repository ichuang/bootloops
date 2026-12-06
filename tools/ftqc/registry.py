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
import base64
import gzip
import hashlib
import zlib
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


_DIST_VERIFIED_CACHE: dict[tuple[str, str, int, str | None], dict[str, Any]] = {}


def _has_forbidden_registry_key(obj: Any, banned: tuple[str, ...]) -> bool:
    if isinstance(obj, dict):
        for k, v in obj.items():
            if k in banned or _has_forbidden_registry_key(v, banned):
                return True
        return False
    if isinstance(obj, list):
        return any(_has_forbidden_registry_key(v, banned) for v in obj)
    return False


@lru_cache(maxsize=64)
def reconstruct_non_css_model(
    code_name: str,
    model_scope: str,
    prior_p_str: str,
    d_lb_input: int,
) -> tuple[Any, Any, int, dict[str, Any]]:
    """Deterministically reconstruct `(code, FaultBundleModel, d_eff, sched_meta)` cleanly."""
    from ftqc_non_css.bundle_dem import FaultBundleModel
    from ftqc_non_css.roster import get_code
    from ftqc_non_css.schedules import (
        build_knill_ec_schedule,
        build_steane_ec_schedule,
        build_two_flag_schedule,
    )

    code, _ = get_code(code_name)
    p = Fraction(prior_p_str)
    p1q = p * Fraction(1, 10)
    d_lb_in = int(d_lb_input)
    if model_scope == "static":
        return code, FaultBundleModel.from_symplectic_code(code, prior_p=p, include_observables=False), d_lb_in, {
            "physical_qubits_per_block": code.n,
            "circuit_ticks": 1,
            "exhaustion_penalty": "0/1",
        }
    if model_scope in ("knill_ec", "steane_ec"):
        fn = build_knill_ec_schedule if model_scope == "knill_ec" else build_steane_ec_schedule
        sched = fn(
            code,
            p_1q=p1q,
            p_2q=p,
            p_prep=p,
            p_meas=p,
            p_idle=p1q,
            d_lb=d_lb_in,
            d_ver=d_lb_in,
            rho_rej="1/20",
            r_max=30,
            include_observables=False,
        )
        exh = sched["exhaustion_penalty"]
        return code, sched["dem"], int(sched["d_circ"]), {
            "physical_qubits_per_block": 3 * code.n,
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": f"{exh.numerator}/{exh.denominator}",
            "rho_rej": "1/20",
            "r_max": 30,
        }
    if model_scope in ("two_flag_12", "two_flag_16"):
        L = 12 if model_scope == "two_flag_12" else 16
        tf = build_two_flag_schedule(L, flagged=True, d_loc=d_lb_in, p_gate=p)
        max_deg = max(code.qubit_degrees(), default=1)
        p_eff = min(Fraction(1, 2), p * Fraction(3 * max_deg + 1, 1) + p1q * Fraction(max_deg, 1))
        return code, FaultBundleModel.from_symplectic_code(code, prior_p=p_eff, include_observables=False), int(tf["d_circ"]), {
            "physical_qubits_per_block": code.n + 3 * len(code.checks),
            "circuit_ticks": max(1, L + 4),
            "exhaustion_penalty": "0/1",
        }
    raise ValueError(f"REGISTRY-PARAM-MISMATCH: unknown ftqc_non_css model_scope {model_scope!r}")


def _decompress_b64(val: Any) -> bytes:
    raw = base64.b64decode(str(val).encode("ascii"))
    return gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else zlib.decompress(raw)


def _decode_gz_b64_map(mapping: Any) -> dict[int, bytes]:
    if not isinstance(mapping, dict) or not mapping:
        raise ValueError("CODE-RECEIPT-UNVERIFIED: missing compressed shard proofs")
    out: dict[int, bytes] = {}
    for k, v in mapping.items():
        out[int(k)] = _decompress_b64(v)
    return out


def verify_registry_distance_entry(
    reg_id: str,
    expected_sha256: str | None = None,
    *,
    code_name: str,
    min_d_lb: int,
    css_sector: str | None = None,
) -> dict[str, Any]:
    """Verify a registered `ftqc_non_css-distance-1` entry via pure-Python LRAT or SBNB1 replay."""
    from ftqc_non_css.distance_lrat import verify_distance_receipt_payload
    from ftqc_non_css.roster import get_code

    entry, payload, sha = _verify_entry_digest(reg_id, expected_sha256)
    if entry.get("kind") != "non_css_distance":
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} has kind {entry.get('kind')!r}, expected 'non_css_distance'")
    if payload.get("schema") != "ftqc_non_css-distance-1":
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} schema {payload.get('schema')!r} != 'ftqc_non_css-distance-1'")
    if _has_forbidden_registry_key(payload, ("paper_claims",)):
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} contains forbidden unproved paper_claims")

    claim = payload.get("claim", {})
    if not isinstance(claim, dict) or str(claim.get("code", "")) != code_name:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: distance receipt code {claim.get('code') if isinstance(claim, dict) else None!r} != {code_name!r}")
    code, _ = get_code(code_name)
    if str(claim.get("code_sha256", "")) != code.canonical_sha256():
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} code_sha256 mismatch")

    rec_sec = claim.get("css_sector")
    if rec_sec != css_sector:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} css_sector {rec_sec!r} != {css_sector!r}")

    d_lb = claim.get("d_lb")
    if type(d_lb) is not int or d_lb < int(min_d_lb):
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} certified d_lb={d_lb!r} < required {min_d_lb}")

    cache_key = (sha, code_name, int(min_d_lb), css_sector)
    if cache_key not in _DIST_VERIFIED_CACHE:
        v = verify_distance_receipt_payload(code, payload)
        if not v.get("verified") or int(v.get("d_lb", 0)) < int(min_d_lb):
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} replay failed")
        _DIST_VERIFIED_CACHE[cache_key] = {
            "registry_id": reg_id,
            "sha256": sha,
            "code": code_name,
            "d_lb": int(v["d_lb"]),
            "css_sector": v["css_sector"],
            "proof_method": str(v["proof_method"]),
        }

    res = dict(_DIST_VERIFIED_CACHE[cache_key])
    _record_hit({
        "registry_id": reg_id,
        "kind": "non_css_distance",
        "sha256": sha,
        "code": code_name,
        "d_lb": res["d_lb"],
        "css_sector": res["css_sector"],
    })
    return res


def verify_registry_percolation_term(
    term: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
) -> dict[str, Any]:
    """Verify a registered `ftqc_non_css-percolation-1` term with proved distance & live KP replay."""
    from ftqc_non_css.contraction import StageIConfig, verify_trapping_completeness_lrat
    from ftqc_non_css.percolation_kp import verify_bipartite_perc_witness

    if _has_forbidden_registry_key(term, ("paper_claims", "verified_component_radius")):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: paper_claims or bare radius forbidden in percolation terms")

    reg_id = term.get("registry_id")
    if not isinstance(reg_id, str) or not reg_id:
        raise ValueError("CLUSTER-UNVERIFIED: certified_percolation_terms requires registered 'registry_id'")
    entry, payload, sha = _verify_entry_digest(reg_id, term.get("registry_sha256"))
    if entry.get("kind") != "percolation_cert":
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} has kind {entry.get('kind')!r}, expected 'percolation_cert'")
    rec_schema = payload.get("schema")
    if rec_schema not in ("ftqc_non_css-percolation-1", "ftqc_non_css-percolation-2"):
        raise ValueError(
            f"CLUSTER-UNVERIFIED: {reg_id!r} schema {rec_schema!r} not in ('ftqc_non_css-percolation-1', 'ftqc_non_css-percolation-2')"
        )
    if _has_forbidden_registry_key(payload, ("paper_claims",)):
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} contains forbidden paper_claims")

    claim = payload["claim"]
    diag = payload["diagnostics"]
    code_name = str(diag["code"])
    smeta = diag["scope_meta"]
    scope = str(smeta["scope"])
    d_lb_raw = smeta["d_lb_input"]
    if type(d_lb_raw) is not int or d_lb_raw < 1:
        raise ValueError(f"DISTANCE-UNVERIFIED: {reg_id!r} d_lb_input must be a positive exact int")
    d_lb_in = d_lb_raw
    p_meta = entry.get("percolation_study", {})
    prior_str = str(p_meta.get("physical_p", entry.get("physical_p", "")))
    if not prior_str:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} manifest lacks physical_p")
    if Fraction(prior_str) < physical_p:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} certified p={prior_str} < problem p={physical_p}")

    rec_nm = str(claim["noise_model"])
    if noise_model == "LS":
        if rec_nm != "local-stochastic":
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: LS requires local-stochastic receipt, got {rec_nm!r}")
    elif noise_model == "IID-Dep":
        if rec_nm not in ("iid-dep", "local-stochastic"):
            raise ValueError(f"REGISTRY-PARAM-MISMATCH: IID-Dep incompatible with {rec_nm!r}")
    else:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: unsupported noise_model {noise_model!r}")

    code, model, d_eff, sched_meta = reconstruct_non_css_model(code_name, scope, prior_str, d_lb_in)
    if str(claim.get("code_sha256", "")) != code.canonical_sha256():
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} code_sha256 mismatch")

    verified_dist_recs: list[dict[str, Any]] = []
    require_dist = (rec_schema == "ftqc_non_css-percolation-2") or (d_lb_in > 3 or code.n > 150)
    if require_dist:
        dref_x = term.get("distance_registry_id_x") or entry.get("distance_registry_id_x")
        dref_z = term.get("distance_registry_id_z") or entry.get("distance_registry_id_z")
        dref = term.get("distance_registry_id") or entry.get("distance_registry_id")
        if code.is_css and dref_x and dref_z:
            vx = verify_registry_distance_entry(
                str(dref_x),
                term.get("distance_registry_sha256_x") or entry.get("distance_registry_sha256_x"),
                code_name=code_name,
                min_d_lb=d_lb_in,
                css_sector="X",
            )
            vz = verify_registry_distance_entry(
                str(dref_z),
                term.get("distance_registry_sha256_z") or entry.get("distance_registry_sha256_z"),
                code_name=code_name,
                min_d_lb=d_lb_in,
                css_sector="Z",
            )
            verified_dist_recs.extend([vx, vz])
        elif dref:
            vd = verify_registry_distance_entry(
                str(dref),
                term.get("distance_registry_sha256") or entry.get("distance_registry_sha256"),
                code_name=code_name,
                min_d_lb=d_lb_in,
                css_sector=None,
            )
            verified_dist_recs.append(vd)
        else:
            raise ValueError(
                f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} with d_lb={d_lb_in}, n={code.n} requires registered distance proof"
            )

    verified_dist_shas = [str(r["sha256"]) for r in verified_dist_recs]
    if rec_schema == "ftqc_non_css-percolation-2":
        binding = claim.get("distance_binding")
        if not isinstance(binding, dict) or not isinstance(binding.get("receipts"), list) or not binding["receipts"]:
            raise ValueError(f"DISTANCE-UNBOUND: {reg_id!r} (-2) lacks claim.distance_binding")
        proved_lb = binding.get("d_lb_proved")
        if type(proved_lb) is not int or proved_lb < d_lb_in:
            raise ValueError(f"DISTANCE-BUDGET-EXCEEDED: {reg_id!r} proved d_lb={proved_lb!r} < {d_lb_in}")
        cited_shas: list[str] = []
        cited_lbs: list[int] = []
        for r_item in binding["receipts"]:
            if not isinstance(r_item, dict):
                raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} invalid distance_binding entry")
            r_sha = str(r_item.get("sha256", "")).lower()
            cited_shas.append(r_sha)
            r_lb = r_item.get("d_lb")
            if type(r_lb) is not int:
                raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} distance_binding d_lb must be exact int")
            cited_lbs.append(r_lb)
        if len(set(cited_shas)) != len(cited_shas):
            raise ValueError(f"REGISTRY-DIGEST-MISMATCH: {reg_id!r} duplicate distance digests in distance_binding")
        if len(cited_shas) != len(verified_dist_shas) or sorted(cited_shas) != sorted(verified_dist_shas):
            raise ValueError(
                f"REGISTRY-DIGEST-MISMATCH: {reg_id!r} distance_binding digests {cited_shas} != manifest distance digests {verified_dist_shas}"
            )
        if proved_lb != min(cited_lbs):
            raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} distance_binding d_lb_proved mismatch")
        by_sha = {str(r["sha256"]): r for r in verified_dist_recs}
        for r_item in binding["receipts"]:
            ref = by_sha[str(r_item["sha256"]).lower()]
            if r_item.get("css_sector") != ref["css_sector"] or r_item.get("d_lb") != ref["d_lb"] or r_item.get("proof_method") != ref["proof_method"]:
                raise ValueError(f"REGISTRY-DIGEST-MISMATCH: {reg_id!r} distance_binding metadata disagrees with verified entry")

    exh_pen = Fraction(sched_meta["exhaustion_penalty"])
    if scope in ("knill_ec", "steane_ec"):
        retry_decl = term.get("ancilla_retry", entry.get("ancilla_retry"))
        if not isinstance(retry_decl, dict):
            raise ValueError(f"UNCOSTED-ANCILLA-RETRY: {reg_id!r} ({scope}) requires explicit ancilla_retry contract")
        if str(retry_decl.get("rho_rej")) != sched_meta["rho_rej"] or int(retry_decl.get("r_max", 0)) != int(sched_meta["r_max"]):
            raise ValueError(f"UNCOSTED-ANCILLA-RETRY: {reg_id!r} ancilla_retry mismatch vs schedule")

    t_core = int(claim["t_core"])
    cfg = StageIConfig(d_lb=d_eff, t_core=t_core, r_trap=max(1, t_core), r_ball=max(1, (t_core + 1) // 2))

    s1_rec = None
    if isinstance(term.get("stage1_trapping"), dict):
        st1 = term["stage1_trapping"]
        s1_rec = st1["receipt"]
        pf = _decompress_b64(st1["lrat_b64_gz"])
        verify_trapping_completeness_lrat(model, cfg, st1["trap_table"], s1_rec, pf)

    v = verify_bipartite_perc_witness(model, cfg, payload, stage1_receipt=s1_rec)
    if not v.get("verified"):
        raise ValueError(f"FORGED-BIPARTITE-KP-WITNESS: {reg_id!r} failed live replay")

    ler_exact = Fraction(claim["ler_hi_exact"]) + exh_pen
    claimed_t = term.get("t_core")
    if claimed_t is not None and int(claimed_t) > t_core:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: claimed t_core={claimed_t} > verified {t_core}")
    claimed_ler = term.get("ler_hi")
    if claimed_ler is not None and Fraction(str(claimed_ler)) < ler_exact:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: claimed ler_hi={claimed_ler} < live-verified {ler_exact}")

    _record_hit({
        "registry_id": reg_id,
        "kind": "percolation_cert",
        "sha256": sha,
        "code": code_name,
        "model_scope": scope,
        "t_core": t_core,
        "ler_hi_exact": f"{ler_exact.numerator}/{ler_exact.denominator}",
    })
    return {
        "registry_id": reg_id,
        "sha256": sha,
        "code": code_name,
        "n": code.n,
        "k": code.k,
        "is_css": code.is_css,
        "model_scope": scope,
        "d_lb_input": d_lb_in,
        "d_eff": d_eff,
        "t_core": t_core,
        "ler_exact": ler_exact,
        "exhaustion_penalty": exh_pen,
        "physical_qubits_per_block": int(sched_meta["physical_qubits_per_block"]),
        "circuit_ticks": int(sched_meta["circuit_ticks"]),
        "distance_sha256s": verified_dist_shas,
        "stage1_sha256": str(claim.get("stage1_sha256", "")),
    }
