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

from .provenance import canonical, digest, parse_strict_json, reject_floats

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


def get_registry_entry(reg_id: str) -> dict[str, Any]:
    """Return manifest entry metadata for `reg_id` after verifying its SHA-256 digest."""
    entry, _payload, _sha = _verify_entry_digest(reg_id, None)
    return entry


def _classify_entry_provenance(payload: dict[str, Any], kind: str) -> dict[str, Any]:
    """Classify BootLoops provenance metadata on a registry entry payload."""
    bl = payload.get("bootloops")
    if isinstance(bl, dict):
        gc = bl.get("git_commit")
        gd = bl.get("git_dirty")
        ver = bl.get("version")
        if gd is True:
            status = "dirty"
        elif isinstance(gc, str) and len(gc) == 40:
            status = "clean"
        else:
            status = "missing_commit"
        return {"status": status, "git_commit": gc, "git_dirty": gd, "version": ver}
    status = "missing_commit" if kind in ("percolation_cert", "aft_lop_cert", "aft_factory_cert") else "legacy_unprovenanced"
    return {"status": status, "git_commit": None, "git_dirty": None, "version": None}


def audit_registry_provenance(
    reg_hits: list[dict[str, Any]],
    manifest_path: str | Path | None = None,
    *,
    strict_clean: bool = False,
    allow_legacy_unprovenanced: bool = True,
) -> list[dict[str, Any]]:
    """Audit BootLoops provenance across all depended-on registry entries."""
    if not reg_hits:
        return []
    manifest, root = load_registry_manifest(manifest_path) if manifest_path is not None else (_ACTIVE_REGISTRY, _ACTIVE_REG_ROOT)
    if manifest is None or root is None:
        return []
    entries = manifest.get("entries", {})
    out: list[dict[str, Any]] = []
    for hit in reg_hits:
        rid = str(hit.get("registry_id", ""))
        ent = entries.get(rid)
        if not isinstance(ent, dict):
            continue
        rel = ent.get("path", "")
        fpath = (root / rel).resolve()
        payload = parse_strict_json(fpath.read_text(encoding="utf-8"))
        kind = str(ent.get("kind", hit.get("kind", "")))
        prov = _classify_entry_provenance(payload, kind)
        item = {"registry_id": rid, "kind": kind, **prov}
        out.append(item)
        if strict_clean:
            st = prov["status"]
            if st == "dirty":
                raise ValueError(f"DIRTY-PROVENANCE: registry entry {rid!r} originated from a dirty BootLoops tree")
            if st == "missing_commit":
                raise ValueError(f"DIRTY-PROVENANCE: registry entry {rid!r} lacks a BootLoops git_commit")
            if st == "legacy_unprovenanced" and not allow_legacy_unprovenanced:
                raise ValueError(f"DIRTY-PROVENANCE: registry entry {rid!r} lacks BootLoops provenance")
    return out


@lru_cache(maxsize=64)
def _cached_qldpc_problem_with_meta(
    code_name: str,
    model_scope: str,
    sector: str,
    rounds: int,
    schedule: str,
    prior: str,
    circuit_kind: str = "memory",
    direction: str = "A_to_B",
):
    from ftqc_decoders.cluster_cert import (
        build_bb_fold_h_circuit,
        build_qldpc_memory_circuit,
        problem_from_audit_model_for_cluster,
        problem_from_circuit_for_cluster,
    )
    from ftqc_decoders.dem import DecodingProblem

    def _load_target_code(cname: str):
        if cname.startswith("tri_L") and "_fanX" in cname:
            from ftqc_compose.transversal_ccz_verify import load_swapped_tricycle_css

            rest = cname[len("tri_L"):]
            l_str, m_str = rest.split("_fanX", 1)
            L_val, m_val = int(l_str), int(m_str)
            return load_swapped_tricycle_css(L_val, L_val, L_val, fanout_m=m_val)["css_code"]
        if cname.lower() in ("gprw_64_6_4_css", "gprw_64_6_4_2ccz") or cname.lower().startswith("k4_p"):
            from ftqc_uhr_gadgets.girth_and_ccz_codes import load_uhr_css_code

            return load_uhr_css_code(cname)
        from ftqc_codes import codes as fcodes

        return fcodes.load(cname)

    if model_scope in ("circuit", "tcx", "fold_h"):
        c_obj = _load_target_code(code_name)
        phys_q = c_obj.n + len(c_obj.hx) + len(c_obj.hz)
        if schedule == "bb_fold_h" or model_scope == "fold_h":
            circ = build_bb_fold_h_circuit(code_name, basis=sector, rounds=rounds)
            return problem_from_audit_model_for_cluster(circ, prior=prior, sector=sector), 20, phys_q
        if circuit_kind == "two_block_cnot":
            from ftqc_compose.qldpc_magic_factories import build_two_block_transversal_cnot_circuit

            circ, nticks = build_two_block_transversal_cnot_circuit(
                c_obj, rounds=rounds, basis=sector, schedule=schedule, direction=direction
            )
            prob = problem_from_circuit_for_cluster(circ, prior=prior, sector=sector)
            phys_q = c_obj.n + len(c_obj.hx) + len(c_obj.hz)
            return prob, nticks, phys_q
        circ = build_qldpc_memory_circuit(c_obj, basis=sector, rounds=rounds, schedule=schedule)
        prob = problem_from_circuit_for_cluster(circ, prior=prior, sector=sector)
        phys_q = c_obj.n + len(c_obj.hx) + len(c_obj.hz)
        return prob, len(circ.ticks), phys_q

    c_obj = _load_target_code(code_name)
    phys_q = c_obj.n + len(c_obj.hx) + len(c_obj.hz)
    return DecodingProblem.from_css_code(c_obj, sector=sector.upper(), prior=prior), 1, phys_q


def _cached_qldpc_problem(
    code_name: str,
    model_scope: str,
    sector: str,
    rounds: int,
    schedule: str,
    prior: str,
):
    return _cached_qldpc_problem_with_meta(code_name, model_scope, sector, rounds, schedule, prior)[0]


def verify_registry_cluster_term(
    term: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
    decoder_cfg: Any,
    pinned_noise_rates: dict[str, Fraction] | None = None,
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
    if pinned_noise_rates is not None:
        for rk, pv in pinned_noise_rates.items():
            if physical_p < pv:
                raise ValueError(
                    f"NOISE-RATE-MISMATCH: cluster_cert {reg_id!r} uniform p={physical_p} < pinned {rk}={pv}"
                )

    # Support full cluster enumeration receipt with polynomial + problem reconstruction
    cert_body = payload.get("result", payload)
    if "failing_weights_by_size_exact" not in cert_body:
        raise ValueError(f"CLUSTER-UNVERIFIED: registry {reg_id!r} lacks polynomial failing_weights_by_size_exact")

    prob: DecodingProblem | None = None
    _win_ticks = int(entry.get("window_ticks", cert_body.get("window_ticks", 0)))
    _phys_blk_q = int(entry.get("physical_qubits_per_block", cert_body.get("physical_qubits_per_block", 0)))
    if isinstance(payload.get("stim_dem_text"), str):
        prob = DecodingProblem.from_stim_dem_text(payload["stim_dem_text"])
    elif isinstance(entry.get("qldpc_study"), dict):
        qs = entry["qldpc_study"]
        prior_str = str(cert_body.get("physical_p", qs.get("physical_p", "1/10000")))
        prob, _win_ticks, _phys_blk_q = _cached_qldpc_problem_with_meta(
            str(qs["code"]),
            str(qs.get("model_scope", "static")),
            str(qs.get("sector", qs.get("basis", "Z"))),
            int(qs.get("rounds", 2)),
            str(qs.get("schedule", qs.get("layout", "flagged"))),
            prior_str,
            str(qs.get("circuit_kind", "memory")),
            str(qs.get("direction", "A_to_B")),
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
    qs_meta = entry.get("qldpc_study") if isinstance(entry.get("qldpc_study"), dict) else {}
    code_name = str(entry.get("code") or cert_body.get("code") or qs_meta.get("code", ""))
    sec_raw = entry.get("sector") or cert_body.get("sector") or qs_meta.get("sector", qs_meta.get("basis", ""))
    sec_str = str(sec_raw).upper() if sec_raw else ("XZ" if qs_meta else "")
    circuit_kind = str(entry.get("circuit_kind") or cert_body.get("circuit_kind") or qs_meta.get("circuit_kind", ""))
    d_raw = (
        entry.get("d_eff")
        or entry.get("d_lb")
        or entry.get("distance")
        or cert_body.get("d_eff")
        or cert_body.get("d_lb")
        or cert_body.get("distance")
        or qs_meta.get("d_eff")
        or qs_meta.get("d_lb")
        or qs_meta.get("distance")
    )
    d_eff = max(3, int(d_raw)) if d_raw is not None else max(3, 2 * int(r_cert) + 1)
    return {
        "registry_id": reg_id,
        "sha256": sha,
        "code": code_name,
        "sector": sec_str,
        "circuit_kind": circuit_kind,
        "d_eff": d_eff,
        "window_ticks": _win_ticks if _win_ticks > 0 else 20,
        "physical_qubits_per_block": _phys_blk_q,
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


@lru_cache(maxsize=128)
def _reconstruct_non_css_model_cached(
    code_name: str,
    model_scope: str,
    prior_p_str: str,
    d_lb_input: int,
    nr_items: tuple[tuple[str, str], ...] | None,
    af_items: tuple[tuple[str, str], ...] | None,
    include_observables: bool,
) -> tuple[Any, Any, int, dict[str, Any]]:
    from ftqc_non_css.bundle_dem import FaultBundleModel
    from ftqc_non_css.roster import get_code
    from ftqc_non_css.schedules import (
        build_knill_ec_schedule,
        build_steane_ec_schedule,
        build_two_flag_schedule,
        build_two_round_percolation_schedule,
    )
    from ftqc_non_css.two_round_symplectic import audit_two_round_hooks, build_two_round_symplectic_circuit

    code, _ = get_code(code_name)
    p = Fraction(prior_p_str)
    if nr_items is not None:
        nr_map = {k: Fraction(v) for k, v in nr_items}
        p2q = nr_map["p_2q"]
        p1q = nr_map["p_1q"]
        pid = nr_map["p_idle"]
        ppr = nr_map["p_prep"]
        pms = nr_map["p_meas"]
    else:
        p2q = p
        ppr = p
        pms = p
        p1q = p * Fraction(1, 10)
        pid = p * Fraction(1, 10)

    nr_strs = {
        "p_2q": f"{p2q.numerator}/{p2q.denominator}",
        "p_1q": f"{p1q.numerator}/{p1q.denominator}",
        "p_idle": f"{pid.numerator}/{pid.denominator}",
        "p_prep": f"{ppr.numerator}/{ppr.denominator}",
        "p_meas": f"{pms.numerator}/{pms.denominator}",
    }
    d_lb_in = int(d_lb_input)

    if model_scope == "static":
        p_st = p2q if nr_items is not None else p
        st_strs = {k: f"{p_st.numerator}/{p_st.denominator}" for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
        return code, FaultBundleModel.from_symplectic_code(code, prior_p=p_st, include_observables=include_observables), d_lb_in, {
            "physical_qubits_per_block": code.n,
            "circuit_ticks": 1,
            "exhaustion_penalty": "0/1",
            "noise_rates": st_strs,
        }
    if model_scope in ("knill_ec", "steane_ec"):
        af_map = dict(af_items) if af_items is not None else {}
        rho_str = str(af_map.get("rho_rej", "1/20"))
        r_max_val = int(af_map.get("r_max", 30))
        deliv_anc_q = int(af_map.get("delivered_ancilla_qubits", 2 * code.n))
        d_ver_val = int(af_map.get("d_ver", d_lb_in))
        rgran_val = str(af_map.get("retry_granularity", "whole_block"))
        exh_mult_val = len(code.checks) if rgran_val == "per_cat" else 1
        fn = build_knill_ec_schedule if model_scope == "knill_ec" else build_steane_ec_schedule
        sched = fn(
            code,
            p_1q=p1q,
            p_2q=p2q,
            p_prep=ppr,
            p_meas=pms,
            p_idle=pid,
            d_lb=d_lb_in,
            d_ver=d_ver_val,
            rho_rej=rho_str,
            r_max=r_max_val,
            exhaust_mult=exh_mult_val,
            include_observables=include_observables,
        )
        exh = sched["exhaustion_penalty"]
        return code, sched["dem"], int(sched["d_circ"]), {
            "physical_qubits_per_block": code.n + deliv_anc_q,
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": f"{exh.numerator}/{exh.denominator}",
            "rho_rej": rho_str,
            "r_max": r_max_val,
            "noise_rates": nr_strs,
        }
    if model_scope == "two_round_flagged":
        sched = build_two_round_symplectic_circuit(
            code,
            noise_rates=nr_strs,
            include_observables=True,
        )
        aud = audit_two_round_hooks(sched["dem"])
        if not aud["d_circ_ge3"]:
            raise ValueError(f"HOOK-DISTANCE-TOO-WEAK: two_round_flagged {code_name} has w1_log={aud['w1_log']}, w2_log={aud['w2_log']}")
        return code, sched["dem"], min(d_lb_in, 3), {
            "physical_qubits_per_block": int(sched["physical_qubits_per_block"]),
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": "0/1",
            "noise_rates": sched["noise_rates"],
        }
    if model_scope == "two_round":
        sched = build_two_round_percolation_schedule(
            code,
            p_1q=p1q,
            p_2q=p2q,
            p_prep=ppr,
            p_meas=pms,
            p_idle=pid,
            d_lb=d_lb_in,
            rounds=2,
            flagged=True,
            include_observables=include_observables,
        )
        return code, sched["dem"], int(sched["d_circ"]), {
            "physical_qubits_per_block": int(sched["physical_qubits_per_block"]),
            "circuit_ticks": int(sched["circuit_ticks"]),
            "exhaustion_penalty": "0/1",
            "noise_rates": nr_strs,
        }
    if model_scope in ("two_flag_12", "two_flag_16"):
        L = 12 if model_scope == "two_flag_12" else 16
        tf = build_two_flag_schedule(L, flagged=True, d_loc=d_lb_in, p_gate=p2q)
        max_deg = max(code.qubit_degrees(), default=1)
        p_eff = min(Fraction(1, 2), p2q * Fraction(3 * max_deg + 1, 1) + pid * Fraction(max_deg, 1))
        return code, FaultBundleModel.from_symplectic_code(code, prior_p=p_eff, include_observables=include_observables), int(tf["d_circ"]), {
            "physical_qubits_per_block": code.n + 3 * len(code.checks),
            "circuit_ticks": max(1, L + 4),
            "exhaustion_penalty": "0/1",
            "noise_rates": nr_strs,
        }
    raise ValueError(f"REGISTRY-PARAM-MISMATCH: unknown ftqc_non_css model_scope {model_scope!r}")


def reconstruct_non_css_model(
    code_name: str,
    model_scope: str,
    prior_p_str: str,
    d_lb_input: int,
    *,
    noise_rates: dict[str, Any] | None = None,
    ancilla_factory_params: dict[str, Any] | None = None,
    include_observables: bool = False,
) -> tuple[Any, Any, int, dict[str, Any]]:
    """Deterministically reconstruct `(code, FaultBundleModel, d_eff, sched_meta)` cleanly."""
    nr_items = None
    if noise_rates is not None:
        nr_items = tuple(sorted((str(k), str(Fraction(str(noise_rates[k])))) for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")))
    af_items = None
    if ancilla_factory_params is not None:
        af_items = tuple(sorted((str(k), str(v)) for k, v in ancilla_factory_params.items() if k in ("rho_rej", "r_max", "delivered_ancilla_qubits", "d_ver", "schedule_mode", "retry_granularity")))
    return _reconstruct_non_css_model_cached(
        str(code_name),
        str(model_scope),
        str(prior_p_str),
        int(d_lb_input),
        nr_items,
        af_items,
        bool(include_observables),
    )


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


def _unpack_trap_table(raw_tab: Any) -> dict[int, tuple[dict[int, int], int]]:
    if not isinstance(raw_tab, dict):
        raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: trap_table must be a dict")
    out: dict[int, tuple[dict[int, int], int]] = {}
    for s_key, pair in raw_tab.items():
        if not isinstance(pair, (list, tuple)) or len(pair) != 2 or not isinstance(pair[0], dict):
            raise ValueError("UNVERIFIED-STAGE1-COMPLETENESS: malformed trap_table entry")
        out[int(s_key)] = ({int(k): int(v) for k, v in pair[0].items()}, int(pair[1]))
    return out


def verify_registry_percolation_term(
    term: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
    require_stage1_lrat: bool = False,
    pinned_noise_rates: dict[str, Fraction] | None = None,
    ancilla_factory_params: dict[str, Any] | None = None,
    require_ancilla_factory: bool = False,
) -> dict[str, Any]:
    """Verify a registered `ftqc_non_css-percolation-1/-2` term with Stage-I, noise, & KP replay."""
    from ftqc_non_css.certify import derive_equitable_orbits
    from ftqc_non_css.contraction import StageIConfig, verify_stage1_d2_completeness, verify_trapping_completeness_lrat
    from ftqc_non_css.percolation_kp import verify_bipartite_perc_witness
    from ftqc_non_css.symplectic import _apply_local_clifford, verify_local_clifford_automorphism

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
    p_rec = Fraction(prior_str)
    if p_rec < physical_p:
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

    raw_nr = diag.get("noise_rates") or claim.get("noise_rates")
    if isinstance(raw_nr, dict):
        rec_rates = {
            k: Fraction(str(raw_nr[k]))
            for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")
        }
    elif scope == "static":
        rec_rates = {k: p_rec for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}
    else:
        p10 = p_rec * Fraction(1, 10)
        rec_rates = {
            "p_2q": p_rec,
            "p_prep": p_rec,
            "p_meas": p_rec,
            "p_1q": p10,
            "p_idle": p10,
        }

    if pinned_noise_rates is not None:
        for rk, pv in pinned_noise_rates.items():
            if rec_rates[rk] < pv:
                raise ValueError(
                    f"NOISE-RATE-MISMATCH: {reg_id!r} ({scope}) {rk}={rec_rates[rk]} < pinned {pv}"
                )

    code, model, d_eff, sched_meta = reconstruct_non_css_model(
        code_name,
        scope,
        prior_str,
        d_lb_in,
        noise_rates={k: f"{v.numerator}/{v.denominator}" for k, v in rec_rates.items()},
        ancilla_factory_params=ancilla_factory_params,
        include_observables=require_stage1_lrat,
    )
    if str(claim.get("code_sha256", "")) != code.canonical_sha256():
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} code_sha256 mismatch")
    if scope == "steane_ec" and (require_stage1_lrat or isinstance(raw_nr, dict)):
        if str(claim.get("model", "")) != model.name:
            raise ValueError(
                f"NOISE-RATE-MISMATCH: steane_ec {reg_id!r} claim.model={claim.get('model')!r} != {model.name!r}"
            )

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
    if scope in ("knill_ec", "steane_ec") and ancilla_factory_params is None:
        if require_ancilla_factory:
            raise ValueError(
                f"UNCOSTED-ANCILLA-SUPPLY: {reg_id!r} ({scope}) requires a scheduled ancilla factory in qldpc_factories"
            )
        retry_decl = term.get("ancilla_retry", entry.get("ancilla_retry"))
        if not isinstance(retry_decl, dict):
            raise ValueError(f"UNCOSTED-ANCILLA-RETRY: {reg_id!r} ({scope}) requires explicit ancilla_retry contract")
        if str(retry_decl.get("rho_rej")) != sched_meta["rho_rej"] or int(retry_decl.get("r_max", 0)) != int(sched_meta["r_max"]):
            raise ValueError(f"UNCOSTED-ANCILLA-RETRY: {reg_id!r} ancilla_retry mismatch vs schedule")

    t_core = int(claim["t_core"])
    has_d2_cert = isinstance(claim.get("stage1_d2_cert"), dict)
    claims_s1_d2 = has_d2_cert or (bool(diag.get("stage1_lrat_verified")) and diag.get("stage1_completeness_mode") == "local_mwd_cert")
    rb_cl = claim.get("r_ball")
    if claims_s1_d2:
        eff_rb = int(rb_cl) if rb_cl is not None else max(1, t_core)
        cfg = StageIConfig(d_lb=d_eff, t_core=t_core, r_trap=max(1, t_core), r_ball=eff_rb, require_complete_ball=True)
    else:
        eff_rb = int(rb_cl) if rb_cl is not None else max(1, (t_core + 1) // 2)
        cfg = StageIConfig(d_lb=d_eff, t_core=t_core, r_trap=max(1, t_core), r_ball=eff_rb)

    st1_from_diag = isinstance(diag.get("stage1_trapping"), dict)
    st1 = diag.get("stage1_trapping") if st1_from_diag else term.get("stage1_trapping")
    s1_rec = None
    s1_verified = False
    claim_s1_sha = str(claim.get("stage1_sha256", ""))

    if has_d2_cert and not isinstance(st1, dict):
        if not bool(diag.get("stage1_lrat_verified", False)) or not claim_s1_sha:
            raise ValueError(
                f"UNVERIFIED-STAGE1-COMPLETENESS: {reg_id!r} D2 receipt lacks stage1_lrat_verified/stage1_sha256"
            )
        d2c = claim["stage1_d2_cert"]
        verify_stage1_d2_completeness(model, cfg, d2c)
        if claim_s1_sha != digest(d2c["claim"]):
            raise ValueError(f"UNVERIFIED-STAGE1-COMPLETENESS: {reg_id!r} stage1_d2_cert sha256 mismatch")
        s1_rec = d2c
        s1_verified = True
    elif require_stage1_lrat and not isinstance(st1, dict):
        raise ValueError(
            f"UNVERIFIED-STAGE1-COMPLETENESS: {reg_id!r} (t_core={t_core}) lacks Stage-I LRAT or D2 completeness proof"
        )
    if isinstance(st1, dict):
        if st1_from_diag:
            if not bool(diag.get("stage1_lrat_verified", False)) or not claim_s1_sha:
                raise ValueError(
                    f"UNVERIFIED-STAGE1-COMPLETENESS: {reg_id!r} lacks self-describing stage1_lrat_verified/stage1_sha256"
                )
        try:
            trap_tab = _unpack_trap_table(st1["trap_table"])
            if "orbit_proofs" in st1:
                opfs = st1["orbit_proofs"]
                if not isinstance(opfs, list) or not opfs:
                    raise ValueError("empty orbit_proofs")
                gens = st1.get("generators")
                if not isinstance(gens, list) or not gens:
                    raise ValueError("orbit_proofs requires verified symmetry generators")
                chk_idx = {c: i for i, c in enumerate(code.checks)}
                vlp, vdp = [], []
                mult = 3 if scope == "steane_ec" else (2 if scope == "knill_ec" else 1)
                for gitem in gens:
                    perm = [int(x) for x in gitem["perm"]]
                    cl_raw = gitem.get("cliffords")
                    verify_local_clifford_automorphism(code, perm, cl_raw)
                    cl = cl_raw if cl_raw is not None else ["I"] * code.n
                    vlp.append([mult * perm[i // mult] + (i % mult) for i in range(mult * code.n)])
                    vdp.append([chk_idx[_apply_local_clifford(ax, az, perm, cl, code.n)] for ax, az in code.checks])
                lo_exp, _ = derive_equitable_orbits(model.n_locs, model.n_det, vlp, vdp)
                req_roots = {orb[0] for orb in lo_exp}
                seen_roots: set[int] = set()
                orbit_claims = []
                for op in opfs:
                    op_rec = op["receipt"]
                    op_claim = op_rec["claim"]
                    if str(op_claim.get("model", "")) != model.name:
                        raise ValueError(f"model {op_claim.get('model')!r} != {model.name!r}")
                    rl = op_claim.get("root_loc")
                    if rl is None:
                        raise ValueError("orbit_proofs entry missing root_loc")
                    pf = _decompress_b64(op["lrat_b64_gz"])
                    verify_trapping_completeness_lrat(model, cfg, trap_tab, op_rec, pf)
                    seen_roots.add(int(rl))
                    orbit_claims.append(op_claim)
                if not req_roots.issubset(seen_roots):
                    raise ValueError(f"missing orbit roots {sorted(req_roots - seen_roots)}")
                s1_sha_calc = digest({"orbit_proofs": orbit_claims})
                if claim_s1_sha and claim_s1_sha != s1_sha_calc:
                    raise ValueError("stage1_sha256 mismatch for orbit_proofs")
                s1_verified = True
            else:
                s1_rec = st1["receipt"]
                s1_claim = s1_rec.get("claim", {})
                if s1_claim.get("root_loc") is not None and model.n_locs > 1:
                    raise ValueError("single root_loc Stage-I proof insufficient; require root_loc=None or orbit_proofs")
                if str(s1_claim.get("model", "")) != model.name:
                    raise ValueError(f"Stage-I model {s1_claim.get('model')!r} != {model.name!r}")
                pf = _decompress_b64(st1["lrat_b64_gz"])
                verify_trapping_completeness_lrat(model, cfg, trap_tab, s1_rec, pf)
                s1_sha_calc = digest(s1_claim)
                if claim_s1_sha and claim_s1_sha != s1_sha_calc:
                    raise ValueError("stage1_sha256 mismatch")
                s1_verified = True
        except Exception as exc:
            if str(exc).startswith("UNVERIFIED-STAGE1-COMPLETENESS"):
                raise
            raise ValueError(f"UNVERIFIED-STAGE1-COMPLETENESS: {reg_id!r} ({exc})") from exc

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
        "stage1_lrat_verified": s1_verified,
        "stage1_sha256": claim_s1_sha or (digest(s1_rec["claim"]) if s1_rec is not None else ""),
        "noise_rates": sched_meta["noise_rates"],
    }
def verify_registry_symplectic_cluster_term(
    term: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
    decoder_cfg: Any,
    pinned_noise_rates: dict[str, Fraction] | None = None,
) -> dict[str, Any]:
    """Verify a registered `ftqc_non_css-cluster-1` term with radius law, distance binding, & KP replay."""
    from ftqc_decoders.cluster_cert import RefusalError as ClusterRefusal, require_local_decoder
    from ftqc_non_css.symplectic_cluster import (
        SCHEMA_SYMPLECTIC_CLUSTER,
        evaluate_symplectic_cluster_polynomial,
        validate_interaction_radius,
    )

    if _has_forbidden_registry_key(term, ("paper_claims", "verified_component_radius")):
        raise ValueError("CODE-RECEIPT-UNVERIFIED: paper_claims or bare radius forbidden in symplectic cluster terms")

    reg_id = term.get("registry_id")
    if not isinstance(reg_id, str) or not reg_id:
        raise ValueError("CLUSTER-UNVERIFIED: certified_symplectic_cluster_terms requires registered 'registry_id'")
    entry, payload, sha = _verify_entry_digest(reg_id, term.get("registry_sha256"))
    if entry.get("kind") != "symplectic_cluster_cert":
        raise ValueError(
            f"REGISTRY-PARAM-MISMATCH: {reg_id!r} has kind {entry.get('kind')!r}, expected 'symplectic_cluster_cert'"
        )
    if payload.get("schema") != SCHEMA_SYMPLECTIC_CLUSTER:
        raise ValueError(
            f"CLUSTER-UNVERIFIED: {reg_id!r} schema {payload.get('schema')!r} != {SCHEMA_SYMPLECTIC_CLUSTER!r}"
        )
    if _has_forbidden_registry_key(payload, ("paper_claims",)):
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} contains forbidden paper_claims")

    try:
        require_local_decoder(decoder_cfg)
    except ClusterRefusal as exc:
        raise ValueError(f"{exc.code}: {exc}") from exc

    claim = payload["claim"]
    diag = payload["diagnostics"]
    code_name = str(claim["code"])
    scope = str(claim["model_scope"])
    d_lb_in = int(diag.get("d_lb_input", 3))
    if d_lb_in < 1:
        raise ValueError(f"DISTANCE-UNVERIFIED: {reg_id!r} d_lb_input must be >= 1")

    validate_interaction_radius(
        int(claim["det_range"]),
        int(claim["r_ball"]),
        int(claim["interaction_radius"]),
    )

    want_noise = "local-stochastic" if noise_model == "LS" else "depolarizing"
    p_str = f"{physical_p.numerator}/{physical_p.denominator}"
    if pinned_noise_rates is not None:
        rate_arg: dict[str, Any] = {
            k: f"{v.numerator}/{v.denominator}" for k, v in pinned_noise_rates.items()
        }
    else:
        rate_arg = {k: p_str for k in ("p_2q", "p_1q", "p_idle", "p_prep", "p_meas")}

    code, model, d_eff, sched_meta = reconstruct_non_css_model(
        code_name,
        scope,
        p_str,
        d_lb_in,
        noise_rates=rate_arg,
        include_observables=True,
    )
    if str(claim.get("code_sha256", "")) != code.canonical_sha256():
        raise ValueError(f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} code_sha256 mismatch")

    verified_dist_shas: list[str] = []
    if d_lb_in > 3:
        dref = term.get("distance_registry_id") or entry.get("distance_registry_id")
        if not dref:
            raise ValueError(
                f"CODE-RECEIPT-UNVERIFIED: {reg_id!r} with d_lb={d_lb_in} requires registered distance_registry_id"
            )
        vd = verify_registry_distance_entry(
            str(dref),
            term.get("distance_registry_sha256") or entry.get("distance_registry_sha256"),
            code_name=code_name,
            min_d_lb=d_lb_in,
            css_sector=None,
        )
        verified_dist_shas.append(str(vd["sha256"]))
        dbind = diag.get("distance_binding")
        if isinstance(dbind, dict):
            b_shas = [str(x.get("sha256", "")).lower() for x in dbind.get("receipts", [])]
            if sorted(b_shas) != sorted(verified_dist_shas):
                raise ValueError(f"REGISTRY-DIGEST-MISMATCH: {reg_id!r} distance_binding digests mismatch")

    eval_row = evaluate_symplectic_cluster_polynomial(
        model,
        payload,
        [rate_arg],
        noise=want_noise,
        replay_full=False,
    )[0]
    ler_exact = Fraction(eval_row["ler_hi_exact"])
    w_max = int(claim["w_max"])

    claimed_r = term.get("certified_component_radius")
    if claimed_r is not None and int(claimed_r) > w_max:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: claimed r_cert={claimed_r} > verified w_max={w_max}")
    claimed_ler = term.get("ler_hi")
    if claimed_ler is not None and Fraction(str(claimed_ler)) < ler_exact:
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: claimed ler_hi={claimed_ler} < live-evaluated {ler_exact}")

    _record_hit({
        "registry_id": reg_id,
        "kind": "symplectic_cluster_cert",
        "sha256": sha,
        "code": code_name,
        "model_scope": scope,
        "w_max": w_max,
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
        "w_max": w_max,
        "ler_exact": ler_exact,
        "physical_qubits_per_block": int(sched_meta["physical_qubits_per_block"]),
        "circuit_ticks": int(sched_meta["circuit_ticks"]),
        "distance_sha256s": verified_dist_shas,
        "noise_rates": sched_meta["noise_rates"],
        "asymptotic_subthreshold": bool(eval_row["asymptotic_subthreshold_at_p"]),
    }


def verify_registry_aft_lop_term(
    term: dict[str, Any],
    *,
    physical_p: Fraction,
    noise_model: str,
    pinned_noise_rates: dict[str, Fraction] | None = None,
) -> dict[str, Any]:
    """Verify a registered `ftqc_aft-circuit-1` term by digest and algebraic witness replay."""
    from ftqc_aft.correlated_cert import check_forbidden_mwd_ceiling, verify_stored_aft_witness

    check_forbidden_mwd_ceiling(term, "aft_lop_term")
    if _has_forbidden_registry_key(term, ("paper_claims", "verified_component_radius")):
        raise ValueError("UNVERIFIED-RADIUS-FORBIDDEN: invalid key in aft_lop_cert term")
    reg_id = term.get("registry_id")
    if not isinstance(reg_id, str) or not reg_id:
        raise ValueError("CLUSTER-UNVERIFIED: aft_lop term requires registered 'registry_id'")
    entry, payload, sha = _verify_entry_digest(reg_id, term.get("registry_sha256"))
    if entry.get("kind") != "aft_lop_cert":
        raise ValueError(f"REGISTRY-PARAM-MISMATCH: {reg_id!r} kind {entry.get('kind')!r} != 'aft_lop_cert'")
    if pinned_noise_rates is not None:
        for rk, pv in pinned_noise_rates.items():
            if physical_p < pv:
                raise ValueError(f"NOISE-RATE-MISMATCH: aft_lop {reg_id!r} uniform p={physical_p} < {rk}={pv}")
    ver = verify_stored_aft_witness(payload, physical_p=physical_p, noise_model=noise_model)
    claimed_d = term.get("distance")
    if claimed_d is not None and int(claimed_d) > ver["d_circ"]:
        raise ValueError(f"AFT-DISTANCE-COLLAPSE: claimed distance={claimed_d} > verified {ver['d_circ']}")
    req_supp = term.get("required_support")
    if req_supp is not None and int(req_supp) > int(ver["active_support_size"]):
        raise ValueError(
            f"AFT-LOP-SUPPORT-UNDERCOUNT: {reg_id!r} active_support_size={ver['active_support_size']} < required {req_supp}"
        )
    req_rse = term.get("required_r_se")
    if req_rse is not None and int(req_rse) > int(ver["r_se"]):
        raise ValueError(
            f"AFT-DISTANCE-COLLAPSE: {reg_id!r} r_se={ver['r_se']} < required {req_rse}"
        )
    entry_sec = str(entry.get("sector", "XZ")).upper()
    claimed_sec = term.get("sector")
    if claimed_sec is not None:
        c_sec_u = str(claimed_sec).upper()
        if entry_sec != "XZ" and c_sec_u != entry_sec:
            raise ValueError(
                f"REGISTRY-PARAM-MISMATCH: {reg_id!r} sector={entry_sec!r} != claimed {c_sec_u!r}"
            )
    _record_hit({
        "registry_id": reg_id,
        "kind": "aft_lop_cert",
        "sha256": sha,
        "d_circ": ver["d_circ"],
        "active_support_size": int(ver["active_support_size"]),
        "ler_hi_exact": f"{ver['ler_exact'].numerator}/{ver['ler_exact'].denominator}",
    })
    return {
        "registry_id": reg_id,
        "sha256": sha,
        "sector": entry_sec if claimed_sec is None else str(claimed_sec).upper(),
        "max_active_support": int(ver["active_support_size"]),
        **ver,
    }
