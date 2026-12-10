"""Deterministic receipt builder & independent replay verifier (`ftqc_borrowed_id-receipt-1`)."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Mapping

from .borrowed_id import (
    BorrowedIdRefusalError,
    BorrowedIdentityFactory,
    build_malleable_parent_cuts,
    build_symmetric_factory,
    build_twogroup_factory,
    compute_active_qubits,
    get_sgj_catalog_factory,
)
from .catalytic import certify_catalytic_8_4_2_compressed, certify_catalytic_10_2_2, certify_catalytic_11_1_2
from .cyclotomic import parse_exact_fraction
from .surface_compile import certify_malleable_parent_surface, certify_surface_sgj_factory

SCHEMA = "ftqc_borrowed_id-receipt-1"


def canonical_json_bytes(obj: Any) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":")).encode("utf-8")


def canonical_json_sha256(obj: Any) -> str:
    return hashlib.sha256(canonical_json_bytes(obj)).hexdigest()


def reject_floats(obj: Any, path: str = "spec") -> None:
    if type(obj).__name__ in ("float", "complex"):
        raise BorrowedIdRefusalError(
            "FLOAT-FORBIDDEN",
            f"{path}: IEEE-754 float/complex {obj!r} forbidden in zero-float certifier",
        )
    if isinstance(obj, dict):
        for k, v in obj.items():
            reject_floats(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            reject_floats(v, f"{path}[{i}]")


def compute_package_source_sha256() -> str:
    pkg_root = Path(__file__).resolve().parent
    h = hashlib.sha256()
    for p in sorted(pkg_root.rglob("*.py")):
        if "__pycache__" in p.parts:
            continue
        rel = p.relative_to(pkg_root).as_posix()
        h.update(rel.encode("utf-8") + b"\0")
        h.update(p.read_bytes() + b"\0")
    return h.hexdigest()


def _build_factory_from_spec(spec: Mapping[str, Any]) -> BorrowedIdentityFactory:
    if "catalog" in spec:
        return get_sgj_catalog_factory(str(spec["catalog"]))
    if "gates" in spec:
        return BorrowedIdentityFactory.from_msf_gates(
            k=int(spec["k"]),
            n_wires=int(spec["n_wires"]),
            l=int(spec.get("l", 3)),
            gates=spec["gates"],
            name=str(spec.get("name", "custom_msf_factory")),
        )
    if "columns" in spec:
        cols = tuple(int(c) for c in spec["columns"])
        coeffs = tuple(int(c) for c in spec.get("coeffs", [1] * len(cols)))
        return BorrowedIdentityFactory(
            k=int(spec["k"]),
            r=int(spec["r"]),
            l=int(spec.get("l", 3)),
            columns=cols,
            coeffs=coeffs,
            name=str(spec.get("name", "custom_borrowed_id")),
        )
    if spec.get("family") == "symmetric":
        return build_symmetric_factory(
            int(spec["l"]), int(spec["n_wires"]), int(spec["s"]), int(spec.get("k", 1)), name=spec.get("name")
        )
    if spec.get("family") == "twogroup":
        return build_twogroup_factory(
            int(spec["l"]),
            int(spec["n_wires"]),
            int(spec["k"]),
            int(spec["s_total"]),
            int(spec["s_o"]),
            s_s=int(spec.get("s_s", 1)),
            neg_check_only=bool(spec.get("neg_check_only", False)),
            name=spec.get("name"),
        )
    raise ValueError("Factory spec must provide 'catalog', 'gates', 'columns', or 'family'")


def evaluate_spec(spec: Mapping[str, Any], *, crosscheck_statevector: bool = False) -> dict[str, Any]:
    reject_floats(spec, "spec")
    kind = str(spec.get("kind", "borrowed_id")).strip().lower()
    p_in = parse_exact_fraction(spec.get("p_phys", spec.get("p_input", spec.get("physical_p", "1/1000"))))

    if kind == "borrowed_id":
        fac = _build_factory_from_spec(spec)
        res = fac.evaluate_at_p(p_in, use_sat_if_available=bool(spec.get("use_sat", False)))
        if bool(spec.get("recycle", False)):
            res["recycling"] = compute_active_qubits(fac)
        if crosscheck_statevector and fac.n_wires <= 12:
            res["statevector_oracle"] = fac.verify_statevector_exact()
        return {"kind": kind, "result": res}

    if kind == "malleable_parent":
        cuts = build_malleable_parent_cuts(int(spec["l"]), int(spec["n_wires"]), int(spec["s"]))
        cut_reports = []
        for cfac in cuts:
            rep = cfac.evaluate_at_p(p_in)
            if crosscheck_statevector and cfac.n_wires <= 12:
                rep["statevector_oracle"] = cfac.verify_statevector_exact()
            cut_reports.append(rep)
        return {
            "kind": kind,
            "result": {
                "l": int(spec["l"]),
                "n_wires": int(spec["n_wires"]),
                "s": int(spec["s"]),
                "n_cuts": len(cut_reports),
                "cuts": cut_reports,
            },
        }

    if kind == "catalytic":
        variant = str(spec.get("variant", "10_2_2")).strip().lower()
        if variant in ("10_2_2", "sgj_10_2_2_catalytic_t2"):
            res = certify_catalytic_10_2_2(p_in)
        elif variant in ("11_1_2", "sgj_11_1_2_catalytic_t"):
            res = certify_catalytic_11_1_2(p_in)
        elif variant in ("8_4_2_c2t", "sgj_8_4_2_compressed_c2t"):
            res = certify_catalytic_8_4_2_compressed(p_in)
        else:
            raise ValueError(f"Unknown catalytic variant {variant!r}")
        return {"kind": kind, "result": res}

    if kind == "surface_sgj":
        res = certify_surface_sgj_factory(dict(spec))
        return {"kind": kind, "result": res}

    if kind == "malleable_parent_surface":
        res = certify_malleable_parent_surface(dict(spec))
        return {"kind": kind, "result": res}

    raise ValueError(f"Unknown ftqc_borrowed_id spec kind {kind!r}")


def build_receipt(spec: Mapping[str, Any], *, crosscheck_statevector: bool = False) -> dict[str, Any]:
    ev = evaluate_spec(spec, crosscheck_statevector=crosscheck_statevector)
    return {
        "schema": SCHEMA,
        "kind": ev["kind"],
        "spec_sha256": canonical_json_sha256(spec),
        "source_sha256": compute_package_source_sha256(),
        "result": ev["result"],
    }


def verify_receipt(
    spec: Mapping[str, Any],
    receipt: Mapping[str, Any],
    *,
    strict_source_sha: bool = True,
) -> dict[str, Any]:
    reject_floats(spec, "spec")
    reject_floats(receipt, "receipt")
    if receipt.get("schema") != SCHEMA:
        raise BorrowedIdRefusalError("SCHEMA-MISMATCH", f"Expected {SCHEMA!r}, got {receipt.get('schema')!r}")
    want_spec_sha = canonical_json_sha256(spec)
    if receipt.get("spec_sha256") != want_spec_sha:
        raise BorrowedIdRefusalError("SPEC-SHA-MISMATCH", "Receipt spec_sha256 does not match spec")
    cur_src_sha = compute_package_source_sha256()
    if strict_source_sha and receipt.get("source_sha256") != cur_src_sha:
        raise BorrowedIdRefusalError(
            "SOURCE-SHA-MISMATCH",
            f"Receipt source_sha256 {receipt.get('source_sha256')!r} != {cur_src_sha!r}",
        )
    rebuilt = build_receipt(spec, crosscheck_statevector=("statevector_oracle" in receipt.get("result", {})))
    if canonical_json_bytes(rebuilt["result"]) != canonical_json_bytes(receipt["result"]):
        raise BorrowedIdRefusalError("RESULT-MISMATCH", "Recomputed result differs from stored receipt")
    return {
        "verified": True,
        "schema": SCHEMA,
        "kind": receipt["kind"],
        "spec_sha256": want_spec_sha,
        "source_sha256_matched": receipt.get("source_sha256") == cur_src_sha,
    }
