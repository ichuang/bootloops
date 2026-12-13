"""Schema compatibility registry, canonical claim extraction, and four-tier comparison.

Separates mathematically decisive `claim` fields from non-normative `bootloops`
provenance and `diagnostics`, enabling backward-compatible verification across
BootLoops code evolution while refusing any weakened bound or security defect.
"""

from __future__ import annotations

from fractions import Fraction
from typing import Any

from .provenance import canonical, digest

SCHEMA_REGISTRY: dict[str, dict[str, Any]] = {
    "ftqc_compose-1": {
        "tool": "ftqc_compose",
        "version": 1,
        "superseded_by": "ftqc_compose-2",
        "description": "Legacy composition receipt envelope (pre-provenance, unsplit result)",
    },
    "ftqc_compose-2": {
        "tool": "ftqc_compose",
        "version": 2,
        "superseded_by": None,
        "description": "Versioned composition receipt with bootloops provenance and split claim/diagnostics",
    },
    "ftqc_algo_cert-1": {
        "tool": "ftqc_compose",
        "version": 1,
        "superseded_by": "ftqc_algo_cert-2",
        "description": "Legacy algorithm-level certification payload",
    },
    "ftqc_algo_cert-2": {
        "tool": "ftqc_compose",
        "version": 2,
        "superseded_by": "ftqc_algo_cert-3",
        "description": "Versioned algorithm-level certification payload with ft_engine_version and schedule_layout",
    },
    "ftqc_algo_cert-3": {
        "tool": "ftqc_compose",
        "version": 3,
        "superseded_by": None,
        "description": "Competition-hardened algorithm certification with verified lowering, planar grid layout, and bound sub-receipts",
    },
    "ftqc_algo_cert-4": {
        "tool": "ftqc_compose",
        "version": 4,
        "superseded_by": None,
        "description": "Depth-anchored & circuit-certified factory competition schema (J7/J8/J9 + Tracks F1-F4)",
    },
    "ftqc_registry-1": {"tool": "ftqc", "version": 1, "superseded_by": None},
    "ftqc_codes-receipt-1": {"tool": "ftqc_codes", "version": 1, "superseded_by": None},
    "ftqc_codes-action-1": {"tool": "ftqc_codes", "version": 1, "superseded_by": None},
    "ftqc_codes-basis-1": {"tool": "ftqc_codes", "version": 1, "superseded_by": None},
    "ftqc_codes-construction-1": {"tool": "ftqc_codes", "version": 1, "superseded_by": None},
    "ftqc_codes-hier-1": {"tool": "ftqc_codes", "version": 1, "superseded_by": None},
    "ftqc_faults-audit-receipt-1": {"tool": "ftqc_faults", "version": 1, "superseded_by": None},
    "ftqc_faults-zx-contract-1": {"tool": "ftqc_faults", "version": 1, "superseded_by": None},
    "ftqc_faults-steane-1": {"tool": "ftqc_faults", "version": 1, "superseded_by": None},
    "ftqc_extractors-1": {"tool": "ftqc_extractors", "version": 1, "superseded_by": None},
    "ftqc_extractors-addressable-surgery-1": {"tool": "ftqc_extractors", "version": 1, "superseded_by": None},
    "ftqc-extractors-magic-installation-1": {"tool": "ftqc_extractors", "version": 1, "superseded_by": None},
    "ftqc_gadgets-cones-1": {"tool": "ftqc_gadgets", "version": 1, "superseded_by": None},
    "ftqc_gadgets-surgery-1": {"tool": "ftqc_gadgets", "version": 1, "superseded_by": None},
    "ftqc_decoders-receipt-1": {"tool": "ftqc_decoders", "version": 1, "superseded_by": None},
    "ftqc_decoders-cluster-cert-1": {"tool": "ftqc_decoders", "version": 1, "superseded_by": None},
    "phase2_qldpc_cluster_certification-1": {"tool": "ftqc_decoders", "version": 1, "superseded_by": None},
    "phase3_qldpc_cluster_certification-1": {"tool": "ftqc_decoders", "version": 1, "superseded_by": None},
    "ftqc_magic-receipt-1": {"tool": "ftqc_magic", "version": 1, "superseded_by": None},
    "ftqc_uncompute-receipt-1": {"tool": "ftqc_uncompute", "version": 1, "superseded_by": None},
    "ftqc_uncompute-blocks-1": {"tool": "ftqc_uncompute", "version": 1, "superseded_by": None},
    "ftqc_non_css-stabilizer-1": {"tool": "ftqc_non_css", "version": 1, "superseded_by": None},
    "ftqc_non_css-distance-1": {"tool": "ftqc_non_css", "version": 1, "superseded_by": None},
    "ftqc_non_css-trapping-1": {"tool": "ftqc_non_css", "version": 1, "superseded_by": None},
    "ftqc_non_css-percolation-1": {"tool": "ftqc_non_css", "version": 1, "superseded_by": "ftqc_non_css-percolation-2"},
    "ftqc_non_css-percolation-2": {"tool": "ftqc_non_css", "version": 2, "superseded_by": None},
    "ftqc_non_css-ancilla-factory-1": {"tool": "ftqc_non_css", "version": 1, "superseded_by": None},
    "ftqc_aft-circuit-1": {"tool": "ftqc_aft", "version": 1, "superseded_by": None},
    "ftqc_aft-factory-1": {"tool": "ftqc_aft", "version": 1, "superseded_by": None},
    "ftqc_aft-compose-1": {"tool": "ftqc_aft", "version": 1, "superseded_by": None},
    "ftqc_borrowed_id-receipt-1": {"tool": "ftqc_borrowed_id", "version": 1, "superseded_by": None},
}

DECISIVE_ALGO_FIELDS = (
    "status",
    "algorithm",
    "interface",
    "calls",
    "noise_model",
    "p",
    "hardware",
    "connectivity",
    "closed_box",
    "competition_eligible",
    "uncosted",
    "assumed_contracts",
    "Q_peak",
    "D_ticks",
    "D_per_call",
    "V_QxD",
    "V_QxD_per_call",
    "V_active",
    "eps_alg",
    "eps_ft_upper",
    "eps_total_upper",
    "target_eps",
    "strict_less",
    "target_met",
    "premises",
)

UPPER_BOUND_FIELDS = ("eps_ft_upper", "eps_total_upper")


def detect_schema(receipt: dict[str, Any]) -> str:
    """Identify the canonical schema string for any FTQC receipt."""
    if not isinstance(receipt, dict):
        raise ValueError("receipt must be a JSON object")
    schema = receipt.get("schema")
    if isinstance(schema, str) and schema:
        return schema
    if receipt.get("version") == 1 and "backend" in receipt and "input_sha256" in receipt and "result" in receipt:
        return "ftqc_extractors-1"
    if "cert_schema" in receipt:
        return str(receipt["cert_schema"])
    if isinstance(receipt.get("result"), dict) and "cert_schema" in receipt["result"]:
        return "ftqc_compose-1"
    raise ValueError("unable to determine receipt schema")


def _normalize_logical_checks(checks: Any) -> list[dict[str, Any]]:
    if not isinstance(checks, list):
        return []
    out: list[dict[str, Any]] = []
    for chk in checks:
        if not isinstance(chk, dict):
            continue
        item: dict[str, Any] = {
            "kind": chk.get("kind"),
            "name": chk.get("name"),
        }
        for key in ("valid", "status", "circuit_sha256", "program_sha256", "dag_sha256"):
            if key in chk:
                item[key] = chk[key]
        out.append(item)
    return out


def extract_algo_claim_from_result(result: dict[str, Any]) -> dict[str, Any]:
    """Project an `algorithm-cert` result dict onto its canonical normative `claim`."""
    claim: dict[str, Any] = {"kind": "algorithm-cert"}
    for k in DECISIVE_ALGO_FIELDS:
        if k in result:
            claim[k] = result[k]
    if result.get("cert_schema") == "ftqc_algo_cert-4":
        for k4 in ("clock_unit", "clock_kappa", "D_phys_ticks", "V_phys"):
            if k4 in result:
                claim[k4] = result[k4]
    ft_sum = result.get("ft_bound_summary", {})
    if isinstance(ft_sum, dict):
        if "engine" in ft_sum:
            claim["ft_engine"] = ft_sum["engine"]
        if "effective_fault_order" in ft_sum:
            claim["effective_fault_order"] = ft_sum["effective_fault_order"]
    claim["logical_checks"] = _normalize_logical_checks(result.get("logical_checks", []))
    if "external_bound_receipts" in result:
        ext = result["external_bound_receipts"]
        claim["external_bound_receipts"] = {
            "receipts": ext.get("receipts", []),
            "cached_bounds_used": ext.get("cached_bounds_used", []),
        }
    return claim


def extract_claim(receipt: dict[str, Any], *, verify_claim_sha: bool = True) -> dict[str, Any]:
    """Extract the normative claim dict from any v1 or v2 FTQC receipt."""
    schema = detect_schema(receipt)

    if schema == "ftqc_compose-2":
        if "claim" in receipt:
            claim = receipt["claim"]
            if verify_claim_sha and "claim_sha256" in receipt:
                got = digest(claim)
                if got != receipt["claim_sha256"]:
                    raise ValueError(
                        f"CLAIM-DIGEST-MISMATCH: claim_sha256 {receipt['claim_sha256']} != {got}"
                    )
            if isinstance(claim, dict) and claim.get("kind") == "compose-study" and "result" in receipt:
                res = receipt["result"]
                if "result_sha256" in claim and digest(res) != claim["result_sha256"]:
                    raise ValueError("CLAIM-RESULT-DIGEST-MISMATCH: result_sha256 mismatch")
                return {"kind": "compose-study", "study_kind": claim.get("study_kind"), "result": res}
            return claim
        res = receipt.get("result", {})
        if isinstance(res, dict) and str(res.get("cert_schema", "")).startswith("ftqc_algo_cert-"):
            return extract_algo_claim_from_result(res)
        return {"kind": "compose-study", "result": res}

    if schema == "ftqc_compose-1":
        res = receipt.get("result", {})
        if isinstance(res, dict) and str(res.get("cert_schema", "")).startswith("ftqc_algo_cert-"):
            return extract_algo_claim_from_result(res)
        return {"kind": "compose-study", "study_kind": None, "result": res}

    if schema in ("ftqc_algo_cert-1", "ftqc_algo_cert-2", "ftqc_algo_cert-3", "ftqc_algo_cert-4"):
        return extract_algo_claim_from_result(receipt)

    if schema == "ftqc_aft-factory-1":
        stripped = {
            k: v
            for k, v in receipt.items()
            if k not in ("bootloops", "tool", "source_sha256")
        }
        res = stripped.get("result")
        if isinstance(res, dict):
            res_c = dict(res)
            for skey in ("stage1", "stage2"):
                st_v = res_c.get(skey)
                if isinstance(st_v, dict):
                    st_c = dict(st_v)
                    if st_c.get("fac_barrier_ticks") == 0:
                        st_c.pop("fac_barrier_ticks", None)
                    if st_c.get("n_internal_barriers") == 0:
                        st_c.pop("n_internal_barriers", None)
                    placed_int = st_c.get("placed_internal_support")
                    if placed_int is False:
                        st_c.pop("placed_internal_support", None)
                    if st_c.get("internal_support_certified") == 2 and not placed_int:
                        st_c.pop("internal_support_certified", None)
                    res_c[skey] = st_c
            stripped["result"] = res_c
        return stripped

    # Other 7 ftqc_* packages: strip non-normative provenance/tool headers
    stripped = {
        k: v
        for k, v in receipt.items()
        if k not in ("bootloops", "tool", "source_sha256")
    }
    return stripped


def diff_dicts(new: Any, old: Any, prefix: str = "") -> list[dict[str, Any]]:
    """Compute a deterministic JSON-path diff between two JSON-like objects."""
    diffs: list[dict[str, Any]] = []
    if type(new) is not type(old):
        diffs.append({"path": prefix or "$", "kind": "changed", "stored": old, "recomputed": new})
        return diffs
    if isinstance(new, dict):
        for k in sorted(set(new) | set(old)):
            p = f"{prefix}.{k}" if prefix else str(k)
            if k not in old:
                diffs.append({"path": p, "kind": "added", "stored": None, "recomputed": new[k]})
            elif k not in new:
                diffs.append({"path": p, "kind": "removed", "stored": old[k], "recomputed": None})
            elif canonical(new[k]) != canonical(old[k]):
                if isinstance(new[k], (dict, list)) and isinstance(old[k], (dict, list)):
                    diffs.extend(diff_dicts(new[k], old[k], p))
                else:
                    diffs.append({"path": p, "kind": "changed", "stored": old[k], "recomputed": new[k]})
        return diffs
    if isinstance(new, list):
        if len(new) != len(old):
            diffs.append({"path": prefix or "$", "kind": "changed", "stored": old, "recomputed": new})
            return diffs
        for idx, (nv, ov) in enumerate(zip(new, old)):
            if canonical(nv) != canonical(ov):
                diffs.extend(diff_dicts(nv, ov, f"{prefix}[{idx}]"))
        return diffs
    if new != old:
        diffs.append({"path": prefix or "$", "kind": "changed", "stored": old, "recomputed": new})
    return diffs


def compare_claims(
    stored_claim: dict[str, Any],
    recomp_claim: dict[str, Any],
) -> tuple[str, list[dict[str, Any]]]:
    """Compare stored vs recomputed normative claims.

    Returns `(verdict, claim_diffs)` where `verdict` is one of:
      - `CLAIM-EQUIVALENT`: all normative claim fields match identically.
      - `SOUND-STRONGER`: all non-bound fields match, and recomputed error bounds
        are strictly tighter (<= stored on every bound, < on at least one).
      - `REFUSED`: any resource/status/premise difference or weakened bound.
    """
    if canonical(stored_claim) == canonical(recomp_claim):
        return "CLAIM-EQUIVALENT", []

    if (
        stored_claim.get("kind") == "compose-study"
        and recomp_claim.get("kind") == "compose-study"
        and canonical(stored_claim.get("result")) == canonical(recomp_claim.get("result"))
    ):
        return "CLAIM-EQUIVALENT", []

    diffs = diff_dicts(recomp_claim, stored_claim)
    if stored_claim.get("kind") != "algorithm-cert" or recomp_claim.get("kind") != "algorithm-cert":
        return "REFUSED", diffs

    # Check if every changed path is in UPPER_BOUND_FIELDS
    changed_paths = {d["path"] for d in diffs}
    if not changed_paths.issubset(set(UPPER_BOUND_FIELDS)):
        return "REFUSED", diffs

    strictly_tighter = False
    for fld in UPPER_BOUND_FIELDS:
        if fld not in stored_claim or fld not in recomp_claim:
            return "REFUSED", diffs
        s_val = Fraction(str(stored_claim[fld]))
        r_val = Fraction(str(recomp_claim[fld]))
        if r_val > s_val:
            return "REFUSED", diffs
        if r_val < s_val:
            strictly_tighter = True

    if strictly_tighter:
        return "SOUND-STRONGER", diffs
    return "CLAIM-EQUIVALENT", []
