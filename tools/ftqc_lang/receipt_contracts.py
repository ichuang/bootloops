"""Typed Receipt Contracts (`E2`) verified live via `ftqc.verify.verify_receipt` (Layer 3)."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
from typing import Any

from .units import (
    NOISE_RATE_KEYS,
    exact_fraction,
    exact_pos_int,
    raise_refusal,
    rat_str,
    reject_floats,
)

RECEIPT_ROLES = frozenset({"memory", "surgery", "extractor", "factory"})

SCHEMA_ALLOWED_ROLES: dict[str, frozenset[str]] = {
    "ftqc_non_css-percolation-1": frozenset({"memory"}),
    "ftqc_non_css-percolation-2": frozenset({"memory"}),
    "ftqc_non_css-cluster-1": frozenset({"memory"}),
    "ftqc_aft-circuit-1": frozenset({"memory", "surgery"}),
    "ftqc_decoders-receipt-1": frozenset({"memory", "surgery"}),
    "ftqc_gadgets-cones-1": frozenset({"surgery"}),
    "ftqc_gadgets-surgery-1": frozenset({"surgery"}),
    "ftqc_extractors-1": frozenset({"extractor"}),
    "ftqc_borrowed_id-receipt-1": frozenset({"factory"}),
    "ftqc_aft-factory-1": frozenset({"factory"}),
    "ftqc_magic-receipt-1": frozenset({"factory"}),
    "ftqc_non_css-ancilla-factory-1": frozenset({"factory"}),
}

_ALL_TO_ALL_SCHEMAS = frozenset({
    "ftqc_non_css-percolation-1",
    "ftqc_non_css-percolation-2",
    "ftqc_non_css-cluster-1",
    "ftqc_non_css-ancilla-factory-1",
    "ftqc_aft-circuit-1",
    "ftqc_aft-factory-1",
    "ftqc_extractors-1",
    "ftqc_decoders-receipt-1",
})


def _norm_noise_model(raw: Any) -> str | None:
    if raw is None:
        return None
    val = str(raw).strip().lower()
    if val in ("iid-dep", "dep", "depolarizing", "dep_bern"):
        return "DEP"
    if val in ("ls", "local-stochastic", "local_stochastic", "locstoch"):
        return "LS"
    return None


def _is_hex64(val: Any) -> bool:
    return (
        isinstance(val, str)
        and len(val) == 64
        and all(ch in "0123456789abcdefABCDEF" for ch in val)
    )


def _check_op_role_consistency(
    schema: str,
    expected_role: str,
    receipt_obj: dict[str, Any],
    spec_obj: dict[str, Any] | None,
    expected_op: str | None,
) -> str:
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}

    op_tok = str(
        res.get("name")
        or res.get("kind")
        or claim.get("model")
        or claim.get("factory_kind")
        or spec_d.get("kind")
        or receipt_obj.get("kind")
        or expected_role
    )
    low = op_tok.lower()
    if schema == "ftqc_aft-circuit-1":
        supp = res.get("active_support_size")
        is_surg = "_cx" in low or "cnot" in low or "surg" in low or (type(supp) is int and supp >= 2)
        is_mem = "_mem" in low or "idle" in low or (type(supp) is int and supp <= 1 and not is_surg)
        if expected_role == "memory" and is_surg and not is_mem:
            raise_refusal(
                "RECEIPT-OP-MISMATCH",
                f"RECEIPT-OP-MISMATCH: AFT surgery/CX receipt {op_tok!r} cannot fulfill memory role",
                explanation={"code": "RECEIPT-OP-MISMATCH", "role": expected_role, "op": op_tok, "schema": schema},
            )
        if expected_role == "surgery" and is_mem and not is_surg:
            raise_refusal(
                "RECEIPT-OP-MISMATCH",
                f"RECEIPT-OP-MISMATCH: AFT memory receipt {op_tok!r} cannot fulfill surgery role",
                explanation={"code": "RECEIPT-OP-MISMATCH", "role": expected_role, "op": op_tok, "schema": schema},
            )
    if expected_op is not None and str(expected_op).strip().lower() not in low:
        raise_refusal(
            "RECEIPT-OP-MISMATCH",
            f"RECEIPT-OP-MISMATCH: expected_op {expected_op!r} not reflected in receipt op {op_tok!r}",
            explanation={"code": "RECEIPT-OP-MISMATCH", "expected": str(expected_op), "actual": op_tok},
        )
    return op_tok


def _extract_receipt_noise_model(receipt_obj: dict[str, Any], spec_obj: dict[str, Any] | None) -> str | None:
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    diag = receipt_obj.get("diagnostics") if isinstance(receipt_obj.get("diagnostics"), dict) else {}
    smeta = diag.get("scope_meta") if isinstance(diag.get("scope_meta"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}
    for cand in (
        res.get("noise_model"),
        claim.get("noise_model"),
        diag.get("noise_model"),
        smeta.get("noise_model"),
        spec_d.get("noise_model"),
        spec_d.get("noise"),
        receipt_obj.get("noise_model"),
    ):
        nm = _norm_noise_model(cand)
        if nm is not None:
            return nm
    return None


def _extract_receipt_noise_rates(
    receipt_obj: dict[str, Any],
    spec_obj: dict[str, Any] | None,
) -> dict[str, Fraction]:
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    diag = receipt_obj.get("diagnostics") if isinstance(receipt_obj.get("diagnostics"), dict) else {}
    smeta = diag.get("scope_meta") if isinstance(diag.get("scope_meta"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}

    for container, label in (
        (diag.get("noise_rates"), "diagnostics.noise_rates"),
        (smeta.get("noise_rates"), "diagnostics.scope_meta.noise_rates"),
        (res.get("noise_rates"), "result.noise_rates"),
        (claim.get("noise_rates"), "claim.noise_rates"),
        (spec_d.get("noise_rates"), "spec.noise_rates"),
    ):
        if isinstance(container, dict):
            out: dict[str, Fraction] = {}
            for rk in NOISE_RATE_KEYS:
                if rk not in container:
                    raise_refusal(
                        "RECEIPT-NOISE-MISSING",
                        f"RECEIPT-NOISE-MISSING: {label} missing channel {rk!r}",
                        explanation={"code": "RECEIPT-NOISE-MISSING", "channel": rk, "source": label},
                    )
                out[rk] = exact_fraction(container[rk], f"{label}.{rk}")
            return out

    p_raw = None
    for cand in (
        res.get("physical_p"),
        diag.get("prior_p"),
        claim.get("prior_p"),
        spec_d.get("physical_p"),
        spec_d.get("p_phys"),
        spec_d.get("prior_p"),
        spec_d.get("p"),
        receipt_obj.get("physical_p"),
    ):
        if cand is not None:
            p_raw = cand
            break
    if p_raw is None:
        raise_refusal(
            "RECEIPT-NOISE-MISSING",
            "RECEIPT-NOISE-MISSING: verified receipt lacks explicit noise_rates or physical_p",
            explanation={"code": "RECEIPT-NOISE-MISSING"},
        )
    p_val = exact_fraction(p_raw, "receipt.physical_p")
    return {rk: p_val for rk in NOISE_RATE_KEYS}


def _extract_receipt_connectivity(
    schema: str,
    receipt_obj: dict[str, Any],
    spec_obj: dict[str, Any] | None,
) -> str:
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    diag = receipt_obj.get("diagnostics") if isinstance(receipt_obj.get("diagnostics"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}
    for cand in (
        res.get("connectivity"),
        claim.get("connectivity"),
        diag.get("connectivity"),
        spec_d.get("connectivity"),
    ):
        if cand in ("2D-Grid", "All-to-All"):
            return str(cand)
    rkind = str(receipt_obj.get("kind") or "")
    rmode = str(res.get("mode") or "")
    if schema == "ftqc_borrowed_id-receipt-1":
        if "surface" in rkind or "surface" in rmode:
            return "2D-Grid"
        return "All-to-All"
    if schema == "ftqc_magic-receipt-1":
        if "surface" in rkind or "surface" in str(spec_d.get("kind", "")):
            return "2D-Grid"
        return "All-to-All"
    if schema in _ALL_TO_ALL_SCHEMAS:
        cfam = str(res.get("code_family") or spec_d.get("code_family") or "").lower()
        if "2d" in cfam or cfam == "surface":
            return "2D-Grid"
        return "All-to-All"
    return "All-to-All"


def _extract_receipt_model_scope(
    receipt_obj: dict[str, Any],
    spec_obj: dict[str, Any] | None,
) -> str:
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    diag = receipt_obj.get("diagnostics") if isinstance(receipt_obj.get("diagnostics"), dict) else {}
    smeta = diag.get("scope_meta") if isinstance(diag.get("scope_meta"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}
    for cand in (
        smeta.get("scope"),
        res.get("model_scope"),
        claim.get("model_scope"),
        spec_d.get("scope"),
        spec_d.get("model_scope"),
        receipt_obj.get("model_scope"),
    ):
        if isinstance(cand, str) and cand.strip():
            return cand.strip()
    return "circuit"


def _derive_receipt_magic_kind(
    expected_role: str,
    receipt_obj: dict[str, Any],
    spec_obj: dict[str, Any] | None,
    op_tok: str,
) -> str:
    """Derive certified magic family ('ccz', 't', 'ancilla', or '') strictly from receipt/spec."""
    if expected_role != "factory":
        return ""
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}
    for cand in (
        res.get("target_kind"),
        res.get("magic_kind"),
        claim.get("target_kind"),
        claim.get("magic_kind"),
        spec_d.get("target_kind"),
        spec_d.get("magic_kind"),
    ):
        if isinstance(cand, str) and cand.strip():
            cl = cand.strip().lower()
            if cl in ("ccz", "ccx", "and"):
                return "ccz"
            if cl in ("t", "tdg"):
                return "t"
            if cl in ("ancilla", "std"):
                return "ancilla"
    for cand in (
        res.get("scheme"),
        res.get("catalog_name"),
        res.get("kind"),
        spec_d.get("scheme"),
        spec_d.get("kind"),
        receipt_obj.get("kind"),
        op_tok,
    ):
        if isinstance(cand, str) and cand.strip():
            cl = cand.strip().lower()
            if any(tok in cl for tok in ("ancilla", "steane", "knill", "cat")):
                return "ancilla"
            if any(tok in cl for tok in ("ccz", "ccx", "and2", "toffoli", "8_3_2", "cube_8")):
                return "ccz"
            if (
                any(tok in cl for tok in ("15-to-1", "15to1", "15_1_3", "jones", "litinski", "rm15", "surface-t", "bravyi", "distill-t", "sgj11"))
                or cl in ("t", "tdg")
                or cl.endswith(("-t", "_t"))
                or cl.startswith(("t_", "t-"))
            ):
                return "t"
    return "t"


def _extract_receipt_distance(
    receipt_obj: dict[str, Any],
    spec_obj: dict[str, Any] | None,
) -> int | None:
    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    diag = receipt_obj.get("diagnostics") if isinstance(receipt_obj.get("diagnostics"), dict) else {}
    smeta = diag.get("scope_meta") if isinstance(diag.get("scope_meta"), dict) else {}
    spec_d = spec_obj if isinstance(spec_obj, dict) else {}
    db = claim.get("distance_binding") if isinstance(claim.get("distance_binding"), dict) else {}
    dists = res.get("distances") if isinstance(res.get("distances"), dict) else {}

    for cand in (
        db.get("d_lb_proved"),
        res.get("d_eff"),
        claim.get("d_eff"),
        res.get("d_circ"),
        res.get("distance"),
        claim.get("d_lb"),
        res.get("d_fac"),
        res.get("d2"),
        dists.get("d_fac"),
        dists.get("d2"),
        diag.get("d_lb_input"),
        smeta.get("d_lb_input"),
        spec_d.get("d_fac"),
        spec_d.get("d2"),
        spec_d.get("d"),
    ):
        if type(cand) is int and cand >= 1:
            return cand
    return None


def verify_receipt_contract(
    contract: dict[str, Any],
    *,
    expected_role: str,
    problem_p: Fraction,
    problem_noise_model: str,
    problem_noise_rates: dict[str, Fraction],
    problem_connectivity: str,
    exhibition: bool = False,
    dep_dir: str | Path | None = None,
) -> dict[str, Any]:
    """Verify a pinned `receipt_ref` via live `ftqc.verify.verify_receipt` and enforce all E2 invariants."""
    from ftqc.provenance import digest
    from ftqc.hooks import service

    verify_receipt = service("verify_receipt")

    reject_floats(contract, "receipt_contract")
    if not isinstance(contract, dict) or contract.get("_ftql_kind") != "receipt_ref":
        raise_refusal("RECEIPT-CONTRACT-INVALID", "RECEIPT-CONTRACT-INVALID: expected receipt_ref object")
    if expected_role not in RECEIPT_ROLES:
        raise_refusal("RECEIPT-ROLE-MISMATCH", f"RECEIPT-ROLE-MISMATCH: invalid expected_role {expected_role!r}")
    c_role = contract.get("role")
    if c_role != expected_role:
        raise_refusal(
            "RECEIPT-ROLE-MISMATCH",
            f"RECEIPT-ROLE-MISMATCH: contract role={c_role!r} != expected {expected_role!r}",
            explanation={"code": "RECEIPT-ROLE-MISMATCH", "actual": c_role, "required": expected_role},
        )

    sha_pin = contract.get("sha256")
    if not _is_hex64(sha_pin):
        raise_refusal("RECEIPT-DIGEST-MISMATCH", "RECEIPT-DIGEST-MISMATCH: contract requires 64-hex sha256")
    receipt_obj = contract.get("receipt")
    if not isinstance(receipt_obj, dict):
        raise_refusal("RECEIPT-UNVERIFIED", "RECEIPT-UNVERIFIED: receipt_ref lacks resolved receipt payload")

    canon_pin = str(contract.get("canonical_sha256") or sha_pin).lower()
    actual_canon = digest(receipt_obj)
    if actual_canon != canon_pin:
        raise_refusal(
            "RECEIPT-DIGEST-MISMATCH",
            f"RECEIPT-DIGEST-MISMATCH: receipt digest {actual_canon} != pinned {canon_pin}",
            explanation={"code": "RECEIPT-DIGEST-MISMATCH", "actual": actual_canon, "required": canon_pin},
        )

    spec_obj = contract.get("spec")
    if spec_obj is not None:
        if not isinstance(spec_obj, dict):
            raise_refusal("RECEIPT-UNVERIFIED", "RECEIPT-UNVERIFIED: receipt_ref.spec must be a dict")
        if contract.get("spec_canonical_sha256") or contract.get("spec_sha256"):
            want_s = str(contract.get("spec_canonical_sha256") or contract.get("spec_sha256")).lower()
            act_s = digest(spec_obj)
            if act_s != want_s:
                raise_refusal(
                    "RECEIPT-DIGEST-MISMATCH",
                    f"RECEIPT-DIGEST-MISMATCH: spec digest {act_s} != pinned {want_s}",
                )

    eff_dep = contract.get("dep_dir") or dep_dir
    vres = verify_receipt(
        receipt_obj,
        spec_obj_or_path=spec_obj,
        mode="claim",
        dep_dir=eff_dep,
    )
    if not bool(vres.get("verified", False)):
        raise_refusal(
            "RECEIPT-UNVERIFIED",
            f"RECEIPT-UNVERIFIED: ftqc.verify refused receipt: {vres.get('reason')}",
            explanation={"code": "RECEIPT-UNVERIFIED", "category": vres.get("category"), "reason": vres.get("reason")},
        )

    schema = str(vres.get("schema") or receipt_obj.get("schema") or "")
    allowed_roles = SCHEMA_ALLOWED_ROLES.get(schema)
    if allowed_roles is None:
        raise_refusal(
            "RECEIPT-SCHEMA-UNSUPPORTED",
            f"RECEIPT-SCHEMA-UNSUPPORTED: schema {schema!r} is not supported in composed-zones receipt contracts",
        )
    if expected_role not in allowed_roles:
        raise_refusal(
            "RECEIPT-ROLE-MISMATCH",
            f"RECEIPT-ROLE-MISMATCH: schema {schema!r} cannot serve role {expected_role!r}",
            explanation={"code": "RECEIPT-ROLE-MISMATCH", "schema": schema, "role": expected_role},
        )

    op_tok = _check_op_role_consistency(
        schema,
        expected_role,
        receipt_obj,
        spec_obj,
        contract.get("expected_op"),
    )

    prob_nm_norm = _norm_noise_model(problem_noise_model)
    rec_nm_norm = _extract_receipt_noise_model(receipt_obj, spec_obj)
    if rec_nm_norm is None:
        raise_refusal(
            "RECEIPT-NOISE-MISSING",
            f"RECEIPT-NOISE-MISSING: verified receipt ({schema}) lacks noise_model",
        )
    if prob_nm_norm is not None and rec_nm_norm != prob_nm_norm:
        raise_refusal(
            "RECEIPT-NOISE-MODEL-MISMATCH",
            f"RECEIPT-NOISE-MODEL-MISMATCH: receipt noise_model={rec_nm_norm} != problem {prob_nm_norm}",
            explanation={"code": "RECEIPT-NOISE-MODEL-MISMATCH", "actual": rec_nm_norm, "required": prob_nm_norm},
        )

    rec_rates = _extract_receipt_noise_rates(receipt_obj, spec_obj)
    for rk in NOISE_RATE_KEYS:
        req_v = problem_noise_rates.get(rk, problem_p)
        if rec_rates[rk] < req_v:
            raise_refusal(
                "RECEIPT-NOISE-RATE-WEAKER",
                f"RECEIPT-NOISE-RATE-WEAKER: receipt {rk}={rat_str(rec_rates[rk])} < problem {rat_str(req_v)}",
                explanation={
                    "code": "RECEIPT-NOISE-RATE-WEAKER",
                    "channel": rk,
                    "actual": rat_str(rec_rates[rk]),
                    "required": rat_str(req_v),
                },
            )

    rec_conn = _extract_receipt_connectivity(schema, receipt_obj, spec_obj)
    if contract.get("connectivity") == "All-to-All":
        rec_conn = "All-to-All"
    if problem_connectivity == "2D-Grid" and rec_conn != "2D-Grid":
        raise_refusal(
            "RECEIPT-CONNECTIVITY-VIOLATION",
            f"RECEIPT-CONNECTIVITY-VIOLATION: {rec_conn} receipt invalid under 2D-Grid problem",
            explanation={"code": "RECEIPT-CONNECTIVITY-VIOLATION", "actual": rec_conn, "required": problem_connectivity},
        )

    target_d = max(3, exact_pos_int(contract.get("target_d", 3), "receipt_ref.target_d"))
    d_eff = _extract_receipt_distance(receipt_obj, spec_obj)
    if d_eff is None or d_eff < target_d:
        raise_refusal(
            "RECEIPT-DISTANCE-BELOW-TARGET",
            f"RECEIPT-DISTANCE-BELOW-TARGET: receipt d_eff={d_eff!r} < target_d={target_d}",
            explanation={"code": "RECEIPT-DISTANCE-BELOW-TARGET", "actual": d_eff or 0, "required": target_d},
        )

    model_scope = _extract_receipt_model_scope(receipt_obj, spec_obj)
    eff_exh = bool(exhibition)
    if model_scope.lower() == "static" and not eff_exh:
        raise_refusal(
            "RECEIPT-STATIC-SCOPE-FORBIDDEN",
            f"RECEIPT-STATIC-SCOPE-FORBIDDEN: static-noise receipt {schema!r} forbidden in non-exhibition circuit division",
            explanation={"code": "RECEIPT-STATIC-SCOPE-FORBIDDEN", "model_scope": model_scope, "schema": schema},
        )

    res = receipt_obj.get("result") if isinstance(receipt_obj.get("result"), dict) else {}
    claim = receipt_obj.get("claim") if isinstance(receipt_obj.get("claim"), dict) else {}
    diag = receipt_obj.get("diagnostics") if isinstance(receipt_obj.get("diagnostics"), dict) else {}
    smeta = diag.get("scope_meta") if isinstance(diag.get("scope_meta"), dict) else {}

    q_raw = None
    for cand in (
        res.get("unit_qubits"),
        res.get("physical_qubits_per_block"),
        claim.get("physical_qubits_per_block"),
        smeta.get("physical_qubits_per_block"),
    ):
        if cand is not None:
            q_raw = cand
            break
    if q_raw is None or type(q_raw) is not int or q_raw < 1:
        raise_refusal(
            "RECEIPT-INVALID-DIMENSIONS",
            f"RECEIPT-INVALID-DIMENSIONS: receipt qubits must be int >= 1, got {q_raw!r}",
        )
    qubits = int(q_raw)

    t_raw = None
    for cand in (
        res.get("unit_ticks"),
        res.get("window_ticks"),
        claim.get("circuit_ticks"),
        smeta.get("circuit_ticks"),
    ):
        if cand is not None:
            t_raw = cand
            break
    if t_raw is None and res.get("unit_rounds") is not None:
        t_raw = 6 * int(res["unit_rounds"])
    if t_raw is None or type(t_raw) is not int or t_raw < 1:
        raise_refusal(
            "RECEIPT-INVALID-DIMENSIONS",
            f"RECEIPT-INVALID-DIMENSIONS: receipt ticks must be int >= 1, got {t_raw!r}",
        )
    ticks = int(t_raw)

    err_raw = None
    for cand in (
        res.get("output_error_exact"),
        res.get("ler_hi_exact"),
        claim.get("ler_hi_exact"),
        res.get("output_error_upper"),
        res.get("ler_hi_upper"),
        res.get("error_upper"),
    ):
        if cand is not None:
            err_raw = cand
            break
    if err_raw is None:
        raise_refusal("RECEIPT-INVALID-ERROR", f"RECEIPT-INVALID-ERROR: receipt {schema!r} lacks exact error bound")
    error_upper = exact_fraction(err_raw, "receipt.error_upper")
    exh_raw = claim.get("exhaustion_budget") or smeta.get("exhaustion_penalty")
    if exh_raw is not None:
        error_upper += exact_fraction(exh_raw, "receipt.exhaustion_budget")
    if error_upper < 0 or error_upper > 1:
        raise_refusal(
            "RECEIPT-INVALID-ERROR",
            f"RECEIPT-INVALID-ERROR: error_upper={error_upper} out of [0, 1]",
        )

    out_per = 1
    out_patches = 1
    p_acc = Fraction(1, 1)
    batch_corr = False
    if expected_role == "factory":
        op_raw = res.get("outputs_per_batch", res.get("outputs_per_delivery", 1))
        out_per = exact_pos_int(op_raw, "receipt.outputs_per_delivery")
        opp_raw = res.get("output_patches_per_delivery", out_per)
        out_patches = exact_pos_int(opp_raw, "receipt.output_patches_per_delivery")
        acc_raw = res.get("accept_prob_lower_exact", res.get("accept_prob_lower", "1"))
        p_acc = exact_fraction(acc_raw, "receipt.accept_prob_lower")
        if p_acc <= 0 or p_acc > 1:
            raise_refusal("RECEIPT-INVALID-ERROR", f"RECEIPT-INVALID-ERROR: accept_prob_lower={p_acc} not in (0, 1]")
        batch_corr = bool(out_per > 1 or res.get("batch_correlated", False))

    magic_kind = _derive_receipt_magic_kind(expected_role, receipt_obj, spec_obj, op_tok)

    return {
        "verified": True,
        "schema": schema,
        "verdict": str(vres.get("verdict", "CLAIM-EQUIVALENT")),
        "role": expected_role,
        "op": op_tok,
        "magic_kind": magic_kind,
        "sha256": str(sha_pin).lower(),
        "canonical_sha256": actual_canon,
        "model_scope": model_scope,
        "connectivity": rec_conn,
        "noise_model": rec_nm_norm,
        "noise_rates": {k: rat_str(v) for k, v in rec_rates.items()},
        "d_eff": int(d_eff),
        "qubits": qubits,
        "ticks": ticks,
        "error_upper": error_upper,
        "error_upper_exact": rat_str(error_upper),
        "outputs_per_delivery": out_per,
        "output_patches_per_delivery": out_patches,
        "accept_prob_lower": p_acc,
        "accept_prob_lower_exact": rat_str(p_acc),
        "batch_correlated": batch_corr,
    }
